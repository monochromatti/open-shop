//! Full-grid master and spatial refinement. Objective values are in
//! currency outside this module and scaled currency inside SCIP.
use super::{
    Candidate, Relaxation, Search,
    cuts::{Cut, EnergyRows},
    dispatcher::{Dispatch, Dispatcher, Laws, Start},
    gates::Gates,
    hydraulics,
    income::{Known, Objective, PricedBound, UpperBound, margin, smallest},
    linearized::LocalLaws,
    master::CommandColumns,
    program::Program,
    relative_gap,
    search::{order_equal_units, search},
};
use crate::numerics::accuracy::{GAP_SHARE, LINEAR, budget};
use crate::optimization::{commitment, master::Master};
use crate::{Controls, Error, PreparedProblem, deadline::Deadline};
use oximo::{ScipOptions, prelude::*, solvers::Scip};
use std::time::{Duration, Instant};

/// Most linear programs solved before the tree or SCIP takes over.
const CUT_ROUNDS: usize = 30;

/// SCIP's own tolerance, for rows that are not linear.
const CURVED: f64 = 1e-6;

fn solver_options(
    time_limit: Duration,
    feasible: Option<f64>,
    max_relative_gap: f64,
    scale: f64,
    tolerance: f64,
) -> ScipOptions {
    let options = ScipOptions::default()
        .time_limit(time_limit)
        .threads(1)
        // The interrupt signal belongs to the program that calls this library.
        .bool_param("misc/catchctrlc", false)
        .int_param("lp/scaling", 2)
        // Presolving after a restart reports a dual bound below the optimum,
        // which the limit below would accept.
        .int_param("presolving/maxrestarts", 0)
        // Its presolver counts on rows holding within this tolerance. The
        // reachable volumes can be a narrow part of a column's unit.
        .real_param("numerics/feastol", tolerance)
        .heuristics(oximo::ScipSetting::Off)
        .verbose(false);
    // SCIP's relative MIP gap uses its own primal solution. Here
    // the verified objective already provides a lower bound. Stop
    // when the dual bound alone meets the requested tolerance.
    if let Some(value) = feasible
        && max_relative_gap > 0.
    {
        let target = value + max_relative_gap * value.abs().max(1.);
        let limit = (target - margin(target)) / scale;
        if limit.is_finite() {
            options.real_param("limits/dual", limit)
        } else {
            options
        }
    } else {
        options
    }
}

impl PreparedProblem<'_> {
    /// Currency per unit of the objective in the models here.
    pub(super) fn income_unit(&self) -> f64 {
        let unit = commitment::income_unit(self);
        if unit > 0. { unit } else { 1. }
    }

    /// Upper bound of the case, or of a schedule's commitment. A search also
    /// passes the plans it finds to `dispatch`.
    pub(crate) fn solve_relaxation(
        &self,
        search: Search<'_>,
        deadline: Deadline,
        max_relative_gap: f64,
        dispatch: &Dispatch<'_>,
    ) -> Result<Relaxation, Error> {
        self.relax(search, deadline, max_relative_gap, dispatch, None)
    }

    /// With a verified schedule, the relaxation is solved roughly first, for
    /// the volumes that a better schedule can reach, and then on these. A bound
    /// alone repeats this with the closer prices while it still falls.
    pub(crate) fn relax(
        &self,
        search: Search<'_>,
        deadline: Deadline,
        max_relative_gap: f64,
        dispatch: &Dispatch<'_>,
        known: Option<Known>,
    ) -> Result<Relaxation, Error> {
        let income = Objective {
            unit: self.income_unit(),
            exceeds: known.as_ref().map(|k| k.income),
        };
        let (feasible, fixed) = (search.value(), search.fixed_commitment()?);

        // Conservation of water, commitment and income.
        let model = Model::new("hydropower objective bound");
        let (master, generation) = Master::new(self, &model, fixed.as_deref())?;
        let storage = master.water_balance(self, &model, known.as_ref().map(|k| &k.volumes[..]))?;
        let mut value =
            generation.energy + generation.value + master.inventory_value(self, &model)?;

        // Heads, energy and gate positions.
        let rows = hydraulics::MasterRows::new(self, &master);
        let head_unit = commitment::head_unit(self);
        let network = hydraulics::Network::new(&rows, &master, &generation, &storage, head_unit);
        let heads = network.reachable_heads(self)?;
        master.power_envelopes(self, &model, &heads, &storage);
        let mut gates = Gates::new(self, &model, &master, &generation.operating.on, &heads)?;
        let energy = network.conserve_energy(self, &model, &master, &mut gates, &heads)?;
        network.force_spill(self, &model);
        let target_levels = network.constrain_target_levels(self, &model, &storage)?;
        let volumes = master.vertex_volumes(self);
        let first = model.constraints().algebraic().len();
        let (limit_cost, river_on) =
            network.constrain_limits(self, &model, &volumes, &target_levels)?;
        let limits = first..model.constraints().algebraic().len();
        master.cover_minimums(self, &model, limits, &generation.implied_upper);
        value = value - limit_cost;
        objective!(model, Max, (value - gates.cost) / income.unit);

        let cuts = Cuts {
            model: &model,
            implied_upper: &generation.implied_upper,
            energy,
            income: &income,
            feasible,
            gap: max_relative_gap,
        };
        cuts.add(cuts.energy.initial());
        let learn = |value: f64, PricedBound { upper, columns }: &PricedBound| {
            let spare = (upper.income() - value + margin(value)).max(0.) / income.unit;
            Known {
                income: value,
                volumes: master.affordable_volumes(self, &model, columns, spare),
                upper: *upper,
            }
        };
        if known.is_none()
            && deadline.remaining() > 0.
            && let Some(value) = feasible
            && let Some(rough) = cuts.priced(deadline)
        {
            let known = Some(learn(value, &rough));
            return self.relax(search, deadline, max_relative_gap, dispatch, known);
        }
        let known_bound = known.as_ref().map(|k| k.upper);
        let prior = match search {
            Search::Tighten(_, bound) => Some(bound),
            Search::Bound(..) => None,
            Search::Cold(_) | Search::Improve(..) => {
                let columns = master.command_columns(
                    self,
                    &gates,
                    cuts.energy.energy_scale,
                    &river_on,
                    generation.reserve.as_ref().map(|r| r.columns().clone()),
                    // A given commitment tells equal units apart.
                    fixed.is_none(),
                );
                let local = LocalLaws::new(self, &model, &network, &gates, &heads, deadline);
                let laws = |controls: &Controls| {
                    let trajectory = self.reconstruct_before(controls, deadline);
                    local.as_ref()?.near(&trajectory.ok()?).ok()
                };
                // A verified plan may still have better flows, and an
                // infeasible warm start may become feasible once flows adjust.
                let first = match search {
                    Search::Improve(plan, _) => Some(Candidate::from_schedule(self, plan)?),
                    Search::Cold(seed) => seed.map(|c| *c),
                    _ => None,
                };
                let (upper_bound, first) =
                    cuts.search_plans(columns, dispatch, &laws, deadline, known_bound, first)?;
                return Ok(Relaxation {
                    upper_bound,
                    coupled_upper_bound: None,
                    known: first.map(|(value, bound)| learn(value, &bound)),
                });
            }
        };

        // Without plans to dispatch, SCIP may solve the relaxation alone and
        // branch on heads and flows of the coupled equations.
        let remaining = || Duration::from_secs_f64(deadline.remaining());
        let linear = cuts.tighten(deadline, deadline, |_| true)?;
        let linear_bound = linear.as_ref().map(|l| l.upper);
        let mut upper_bound = smallest(smallest(prior, known_bound), linear_bound);
        let mut coupled_upper_bound = None;
        let closed = |bound: Option<UpperBound>| matches!((bound, feasible), (Some(b), Some(v)) if relative_gap(b.income(), v) <= max_relative_gap);
        if let (Some(known), Some(bound), Some(value)) = (&known, &linear, feasible)
            && !closed(upper_bound)
            && known.upper.income() - bound.upper.income()
                > GAP_SHARE * (bound.upper.income() - value)
            && deadline.remaining() > 0.
        {
            let known = Some(learn(value, bound).and(known));
            return self.relax(search, deadline, max_relative_gap, dispatch, known);
        }
        let mut solver = Scip::new();
        let mut solve = |tolerance: f64| -> Result<Option<UpperBound>, Error> {
            let options = solver_options(
                remaining(),
                feasible,
                max_relative_gap,
                income.unit,
                tolerance,
            );
            let result = solver
                .solve(&model, &options)
                .map_err(|error| Error::Solver(error.to_string()))?;
            Ok(result.best_bound.and_then(|b| income.dual_bound(b)))
        };
        if !closed(upper_bound) && !remaining().is_zero() {
            // SCIP's presolver counts on rows holding within its tolerance,
            // and the reachable volumes can be a narrow part of a unit.
            upper_bound = smallest(upper_bound, solve(LINEAR)?);
            if !closed(upper_bound) && remaining().as_secs_f64() > 0.01 {
                let pressure = network.constrain_envelopes(self, &model, &heads)?;
                let gate_cost =
                    network.constrain(self, &model, &pressure, &target_levels, &gates)?;
                objective!(model, Max, (value - gate_cost) / income.unit);
                if remaining().as_secs_f64() > 0.01 {
                    // Its linear programs hold within 1e-9 at best. Asked for
                    // 1e-9 or 1e-8 in curved equations, SCIP has cut off good
                    // schedules, so it keeps its own tolerance here.
                    coupled_upper_bound = solve(CURVED)?;
                    upper_bound = smallest(upper_bound, coupled_upper_bound);
                }
            }
        }
        Ok(Relaxation {
            upper_bound: upper_bound.ok_or(Error::TimeLimit)?,
            coupled_upper_bound,
            known: None,
        })
    }
}

/// Linear programs whose prices narrow the volumes: the first has few cuts.
const PRICED_CUT_ROUNDS: usize = 2;

/// The linear relaxation, to which each solution adds the energy laws it
/// violates.
struct Cuts<'a> {
    model: &'a Model,
    implied_upper: &'a [(usize, f64)],
    energy: EnergyRows,
    income: &'a Objective,
    /// Verified objective.
    feasible: Option<f64>,
    gap: f64,
}

impl Cuts<'_> {
    fn add(&self, rows: Vec<Cut>) {
        for row in rows {
            if let Some(sum) = row.sum(self.model) {
                constraint!(self.model, sum <= row.upper);
            }
        }
    }

    /// The bound of a rough solution.
    fn priced(&self, deadline: Deadline) -> Option<PricedBound> {
        const PRICED_CUT_TIME_SHARE: f64 = 0.2;
        let value = self.feasible?;
        let cut_limit =
            deadline.within(Instant::now(), deadline.remaining() * PRICED_CUT_TIME_SHARE);
        let mut best: Option<PricedBound> = None;
        let mut accuracy = GAP_SHARE * GAP_SHARE;
        for round in 0..PRICED_CUT_ROUNDS {
            let limit = if round == 0 { deadline } else { cut_limit };
            let Some(program) = Program::new(self.model, self.implied_upper, accuracy) else {
                break;
            };
            let Some(solution) = program.optimum(limit) else {
                break;
            };
            let Some((bound, columns)) = solution.priced(self.model, &program.ranges()) else {
                break;
            };
            let Some(upper) = self.income.dual_bound(bound) else {
                break;
            };
            if best.as_ref().is_none_or(|b| upper < b.upper) {
                best = Some(PricedBound { upper, columns });
            }
            if round + 1 == PRICED_CUT_ROUNDS || cut_limit.check().is_err() {
                break;
            }
            let allowed = budget(self.gap.max(GAP_SHARE * GAP_SHARE), value);
            let rows = self.energy.violated(|v| solution.point[v.index()], allowed);
            if rows.is_empty() {
                break;
            }
            self.add(rows);
            accuracy *= GAP_SHARE;
        }
        best
    }

    /// Solve and cut until no law is violated by more than the gap allows or
    /// the bound settles. `visit` receives each linear program with its
    /// solution and tells whether to go on. Returns the smallest bound.
    fn tighten(
        &self,
        limit: Deadline,
        hard_limit: Deadline,
        mut visit: impl FnMut(Start) -> bool,
    ) -> Result<Option<PricedBound>, Error> {
        let mut smallest: Option<PricedBound> = None;
        let mut last = f64::INFINITY;
        // A linear program between cuts only shows where to cut and which
        // plan to try, so each is solved ten times as accurately as the one
        // before. Successive bounds are compared to a share of the gap.
        let finest = GAP_SHARE * budget(self.gap, 1.);
        let mut accuracy = GAP_SHARE * GAP_SHARE;
        for _ in 0..CUT_ROUNDS {
            if limit.check().is_err() {
                break;
            }
            let program = Program::new(self.model, self.implied_upper, accuracy.max(finest));
            let solve_limit = if smallest.is_none() {
                hard_limit
            } else {
                limit
            };
            let Some((program, solution)) = program.and_then(|p| {
                let solution = p.optimum(solve_limit)?;
                Some((p, solution))
            }) else {
                break;
            };
            let priced = solution.priced(self.model, &program.ranges());
            let point = solution.point.clone();
            let more = visit(Start { program, point });
            let Some((bound, columns)) = priced else {
                break;
            };
            let Some(upper) = self.income.dual_bound(bound) else {
                break;
            };
            if smallest.as_ref().is_none_or(|b| upper < b.upper) {
                smallest = Some(PricedBound { upper, columns });
            }
            if !more {
                break;
            }
            let bound = upper.income();
            let allowed = budget(self.gap, self.feasible.unwrap_or(bound));
            let rows = self.energy.violated(|v| solution.point[v.index()], allowed);
            let settled = rows.is_empty() || (last - bound).abs() <= allowed;
            if accuracy <= finest && settled {
                break;
            }
            self.add(rows);
            accuracy *= GAP_SHARE;
            last = bound;
        }
        Ok(smallest)
    }

    /// Dispatch plans near the solutions of the linear programs, then search
    /// every plan. A search without a schedule stops at the first bound after it
    /// has found one, and also returns its income with that bound.
    fn search_plans<'d>(
        self,
        columns: CommandColumns,
        dispatch: &'d Dispatch<'d>,
        laws: &'d Laws<'d>,
        deadline: Deadline,
        known: Option<UpperBound>,
        first: Option<Candidate>,
    ) -> Result<(UpperBound, Option<(f64, PricedBound)>), Error> {
        order_equal_units(self.model, &columns);
        // A recording ends before the search takes several threads.
        #[cfg(feature = "record")]
        if crate::record::recording() {
            crate::record::linear_problem(self.model, self.implied_upper);
            let record = |start: Start| {
                crate::record::linear_solution(&start.point);
                true
            };
            self.tighten(deadline, deadline, record)?;
            return Err(Error::TimeLimit);
        }
        std::thread::scope(|scope| {
            let mut dispatcher = Dispatcher::start(
                scope,
                dispatch,
                laws,
                columns.clone(),
                deadline,
                self.feasible.zip(first.as_ref().map(|c| c.plan.clone())),
                self.income.unit,
            );
            if let Some(plan) = first {
                dispatcher.submit(plan);
            }
            // The tree continues these cuts, so leave it half of the time.
            let half = deadline.within(Instant::now(), deadline.remaining() / 2.);
            let (cold, mut rounds) = (self.feasible.is_none(), 0);
            let upper = self.tighten(half, deadline, |start| {
                if !cold {
                    dispatcher.renew(&start.program);
                }
                dispatcher.plan_near(start);
                dispatcher.collect();
                rounds += 1;
                !(cold && rounds >= PRICED_CUT_ROUNDS && dispatcher.found())
            })?;
            let upper = match upper {
                Some(bound) if cold && dispatcher.found() => {
                    let value = dispatcher.best * self.income.unit;
                    return Ok((bound.upper, Some((value, bound))));
                }
                upper => upper.map(|bound| bound.upper),
            };
            let accuracy = GAP_SHARE * budget(self.gap, 1.);
            let program = Program::new(self.model, self.implied_upper, accuracy);
            search(
                self.model,
                self.energy,
                columns,
                program,
                dispatcher,
                self.income,
                smallest(known, upper),
                deadline,
                self.gap,
            )
            .map(|bound| (bound, None))
        })
    }
}
