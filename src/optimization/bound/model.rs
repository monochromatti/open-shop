//! Full-grid master and spatial refinement. Objective values are in
//! currency outside this module and scaled currency inside SCIP.
use super::{
    Candidate, Relaxation, Search,
    cuts::{Cut, EnergyRows},
    dispatcher::{Dispatch, Dispatcher, Laws, Start},
    dual::{Priced, Solution},
    gates::Gates,
    hydraulics,
    linearized::LocalLaws,
    master::CommandColumns,
    program::Program,
    relative_gap,
    search::{order_equal_units, search},
    windows::{Horizon, window_ends},
};
use crate::numerics::accuracy::{GAP_SHARE, LINEAR, PHYSICAL, budget};
use crate::optimization::{commitment, master::Master};
use crate::{Bounds, Controls, Error, PreparedProblem, deadline::Deadline};
use oximo::{ScipOptions, prelude::*, solvers::Scip};
use std::{
    ops::ControlFlow,
    time::{Duration, Instant},
};

/// Most linear programs solved before the tree or SCIP takes over.
const CUT_ROUNDS: usize = 30;

/// Share of the remaining time for windows of the horizon, before SCIP solves
/// the relaxation of the whole.
const WINDOW_SHARE: f64 = 0.8;

/// SCIP's own tolerance, for rows that are not linear.
const CURVED: f64 = 1e-6;

/// Shares of the bound's excess over the known schedule. Once a round of cuts
/// gains less than the first, narrower volumes gain more than another round;
/// below the second, more rounds are of no use either.
const SLOW: f64 = 0.2;
const SETTLED: f64 = 0.01;

/// The volumes are narrowed again if a better schedule can lose at most this
/// share of what it could lose before, and if the time left is this many times
/// the time since they were narrowed last.
const LESS_ROOM: f64 = 0.95;
const TIME_AGAIN: f64 = 1.2;

/// Income of a schedule that exceeds its limits by as much as replay accepts.
fn bound_margin(value: f64) -> f64 {
    PHYSICAL * value.abs().max(1.)
}

/// Income, in units of the objective, that a schedule at least as good as
/// `value` can lose against a program with this upper bound.
fn schedule_budget(upper_bound: f64, value: f64, income_unit: f64) -> f64 {
    (upper_bound - value + bound_margin(value)).max(0.) / income_unit
}

fn objective_upper_bound(dual: Option<f64>, scale: f64) -> Option<f64> {
    dual.map(|x| x * scale)
        .map(|x| x + bound_margin(x))
        .filter(|x| x.is_finite())
}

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
        let limit = (target - bound_margin(target)) / scale;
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

    /// With a verified schedule, the relaxation is solved twice: roughly, for
    /// the volumes that a better schedule can reach, and then on these.
    fn relax(
        &self,
        search: Search<'_>,
        deadline: Deadline,
        max_relative_gap: f64,
        dispatch: &Dispatch<'_>,
        known: Option<Known>,
    ) -> Result<Relaxation, Error> {
        let begun = Instant::now();
        let income_unit = self.income_unit();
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
        objective!(model, Max, (value - gates.cost) / income_unit);

        let cuts = Cuts {
            model: &model,
            implied_upper: &generation.implied_upper,
            energy,
            income_unit,
            feasible,
            gap: max_relative_gap,
        };
        cuts.add(cuts.energy.initial());
        if known.is_none()
            && deadline.remaining() > 0.
            && let Some((upper_bound, columns, budget)) = cuts.priced(deadline)
        {
            let volumes = master.affordable_volumes(self, &model, &columns, budget);
            let known = Some(Known {
                volumes,
                upper_bound,
                budget,
            });
            return self.relax(search, deadline, max_relative_gap, dispatch, known);
        }
        let allowed = known.as_ref().map(|k| k.budget);
        let known = known.map(|k| k.upper_bound);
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
                let upper_bound =
                    cuts.search_plans(columns, dispatch, &laws, deadline, known, first)?;
                return Ok(Relaxation {
                    upper_bound,
                    coupled_upper_bound: None,
                });
            }
        };

        // Without plans to dispatch, SCIP may solve the relaxation alone and
        // branch on heads and flows of the coupled equations.
        let remaining = || Duration::from_secs_f64(deadline.remaining());
        let mut last = None;
        let mut again = None;
        let mut before = f64::INFINITY;
        let linear = cuts.tighten(deadline, deadline, |program, solution| {
            let mut next = ControlFlow::Continue(());
            if let Some(value) = feasible
                && let Some((bound, columns)) = solution.priced(&model, &program.ranges())
                && let Some(bound) = objective_upper_bound(Some(bound), income_unit)
            {
                let gain = (before - bound).abs() / (bound - value).max(0.);
                before = bound;
                // Closer rows leave a better schedule less to lose, which
                // narrows the volumes, and these bring the rows closer.
                let room = schedule_budget(bound, value, income_unit);
                if gain <= SLOW
                    && allowed.is_some_and(|allowed| room <= LESS_ROOM * allowed)
                    && deadline.remaining() >= TIME_AGAIN * begun.elapsed().as_secs_f64()
                    && relative_gap(bound, value) > max_relative_gap
                {
                    let volumes = master.affordable_volumes(self, &model, &columns, room);
                    again = Some((volumes, room));
                }
                if again.is_some() || gain <= SETTLED {
                    next = ControlFlow::Break(());
                }
            }
            last = Some((program, solution));
            next
        })?;
        let mut upper_bound = smallest(smallest(prior, known), linear);
        if let (Some((volumes, budget)), Some(upper_bound)) = (again, upper_bound) {
            let known = Some(Known {
                volumes,
                upper_bound: feasible.map_or(upper_bound, |value| upper_bound.max(value)),
                budget,
            });
            return self.relax(search, deadline, max_relative_gap, dispatch, known);
        }
        let mut coupled_upper_bound = None;
        let closed = |bound: Option<f64>| matches!((bound, feasible), (Some(b), Some(v)) if relative_gap(b, v) <= max_relative_gap);
        let mut solver = Scip::new();
        let mut solve = |tolerance: f64| -> Result<Option<f64>, Error> {
            let options = solver_options(
                remaining(),
                feasible,
                max_relative_gap,
                income_unit,
                tolerance,
            );
            let result = solver
                .solve(&model, &options)
                .map_err(|error| Error::Solver(error.to_string()))?;
            Ok(objective_upper_bound(result.best_bound, income_unit))
        };
        let narrowed_floor = |bound: Option<f64>| {
            if known.is_some() {
                bound.map(|b| feasible.map_or(b, |v| b.max(v)))
            } else {
                bound
            }
        };
        // Days alone are closer to the physics than the whole horizon, which
        // the search for plans has tried already.
        let ends = window_ends(&self.mesh.vertices, &self.mesh.dt);
        if !closed(upper_bound)
            && ends.len() > 1
            && let Some((program, solution)) = last
            && let Some(value) = feasible
            && let Some(shared) = solution.bound(&model, &program.ranges())
        {
            let columns = master.command_columns(
                self,
                &gates,
                cuts.energy.energy_scale,
                &river_on,
                generation.reserve.as_ref().map(|r| r.columns().clone()),
                false,
            );
            let horizon = Horizon {
                model: &model,
                program: &program,
                prices: &solution.prices,
                energy: &cuts.energy,
                columns: &columns,
                times: master.times(&self.mesh.vertices, model.num_variables()),
                ends: &ends,
            };
            let target = value + budget(max_relative_gap, value);
            let excess = shared - target / income_unit;
            let limit = deadline.within(Instant::now(), deadline.remaining() * WINDOW_SHARE);
            let bound = shared + horizon.gain(excess, limit);
            let windows = objective_upper_bound(Some(bound), income_unit);
            upper_bound = smallest(upper_bound, narrowed_floor(windows));
        }
        if !closed(upper_bound) && !remaining().is_zero() {
            // Narrowed volumes only preserve schedules earning at least
            // `feasible`, so a lower bound there proves no schedule beats it.
            // SCIP's presolver counts on rows holding within its tolerance,
            // and the reachable volumes can be a narrow part of a unit.
            let linear_scip = narrowed_floor(solve(LINEAR)?);
            upper_bound = smallest(upper_bound, linear_scip);
            if !closed(upper_bound) && remaining().as_secs_f64() > 0.01 {
                let pressure = network.constrain_envelopes(self, &model, &heads)?;
                let gate_cost =
                    network.constrain(self, &model, &pressure, &target_levels, &gates)?;
                objective!(model, Max, (value - gate_cost) / income_unit);
                if remaining().as_secs_f64() > 0.01 {
                    // Its linear programs hold within 1e-9 at best. Asked for
                    // 1e-9 or 1e-8 in curved equations, SCIP has cut off good
                    // schedules, so it keeps its own tolerance here.
                    coupled_upper_bound = narrowed_floor(solve(CURVED)?);
                    upper_bound = smallest(upper_bound, coupled_upper_bound);
                }
            }
        }
        Ok(Relaxation {
            upper_bound: upper_bound.ok_or(Error::TimeLimit)?,
            coupled_upper_bound,
        })
    }
}

/// What a rough solution of the relaxation proves about better schedules.
struct Known {
    volumes: Vec<Vec<Bounds>>,
    upper_bound: f64,
    /// Income that a better schedule can lose against the program with the
    /// prices behind the volumes, in units of the objective.
    budget: f64,
}

fn smallest(a: Option<f64>, b: Option<f64>) -> Option<f64> {
    a.into_iter().chain(b).reduce(f64::min)
}

/// The linear relaxation, to which each solution adds the energy laws it
/// violates.
struct Cuts<'a> {
    model: &'a Model,
    implied_upper: &'a [(usize, f64)],
    energy: EnergyRows,
    income_unit: f64,
    /// Verified objective.
    feasible: Option<f64>,
    gap: f64,
}

impl Cuts<'_> {
    fn add(&self, rows: Vec<Cut>) {
        for row in rows {
            let terms = row
                .terms
                .iter()
                .map(|&(v, a)| self.model.variable_handle(v) * a);
            if let Some(sum) = terms.reduce(|a, b| a + b) {
                constraint!(self.model, sum <= row.upper);
            }
        }
    }

    /// A bound from a rough solution, the income that each column loses away
    /// from its best end, and the income that a schedule better than the
    /// verified one can lose, in units of the objective.
    fn priced(&self, deadline: Deadline) -> Option<(f64, Vec<Priced>, f64)> {
        const PRICED_CUT_ROUNDS: usize = 2;
        const PRICED_CUT_TIME_SHARE: f64 = 0.2;
        let value = self.feasible?;
        let cut_limit =
            deadline.within(Instant::now(), deadline.remaining() * PRICED_CUT_TIME_SHARE);
        let mut best: Option<(f64, Vec<Priced>)> = None;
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
            let Some(upper) = objective_upper_bound(Some(bound), self.income_unit) else {
                break;
            };
            if best.as_ref().is_none_or(|(b, _)| upper < *b) {
                best = Some((upper, columns));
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
        let (upper, columns) = best?;
        let budget = schedule_budget(upper, value, self.income_unit);
        Some((upper.max(value), columns, budget))
    }

    /// Solve and cut until no law is violated by more than the gap allows or
    /// the bound settles. `visit` receives each linear program with its
    /// solution and says whether to go on. Returns the smallest bound.
    fn tighten(
        &self,
        limit: Deadline,
        hard_limit: Deadline,
        mut visit: impl FnMut(Program, Solution) -> ControlFlow<()>,
    ) -> Result<Option<f64>, Error> {
        let mut smallest = None;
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
            let bound = solution.bound(self.model, &program.ranges());
            let point = solution.point.clone();
            let next = visit(program, solution);
            let Some(bound) = objective_upper_bound(bound, self.income_unit) else {
                break;
            };
            if self.feasible.is_none_or(|value| bound >= value) {
                smallest = Some(smallest.map_or(bound, |b: f64| b.min(bound)));
            }
            let allowed = budget(self.gap, self.feasible.unwrap_or(bound));
            let rows = self.energy.violated(|v| point[v.index()], allowed);
            let settled = rows.is_empty() || (last - bound).abs() <= allowed;
            if next.is_break() || accuracy <= finest && settled {
                break;
            }
            self.add(rows);
            accuracy *= GAP_SHARE;
            last = bound;
        }
        Ok(smallest)
    }

    /// Dispatch plans near the solutions of the linear programs, then search
    /// every plan.
    fn search_plans<'d>(
        self,
        columns: CommandColumns,
        dispatch: &'d Dispatch<'d>,
        laws: &'d Laws<'d>,
        deadline: Deadline,
        known: Option<f64>,
        first: Option<Candidate>,
    ) -> Result<f64, Error> {
        order_equal_units(self.model, &columns);
        // A recording ends before the search takes several threads.
        #[cfg(feature = "record")]
        if crate::record::recording() {
            crate::record::linear_problem(self.model, self.implied_upper);
            let record = |_, solution: Solution| {
                crate::record::linear_solution(&solution.point);
                ControlFlow::Continue(())
            };
            self.tighten(deadline, deadline, record)?;
            return Err(Error::TimeLimit);
        }
        let bound = std::thread::scope(|scope| {
            let mut dispatcher = Dispatcher::start(
                scope,
                dispatch,
                laws,
                columns.clone(),
                deadline,
                self.feasible,
                self.income_unit,
            );
            if let Some(plan) = first {
                dispatcher.submit(plan);
            }
            // The tree continues these cuts, so leave it half of the time.
            let half = deadline.within(Instant::now(), deadline.remaining() / 2.);
            let mut waiting = None;
            let upper = self.tighten(half, deadline, |program, solution| {
                let start: Start = Box::new((program, solution.point));
                if dispatcher.idle() {
                    dispatcher.complete(start);
                    waiting = None;
                } else {
                    waiting = Some(start);
                }
                ControlFlow::Continue(())
            })?;
            if let Some(start) = waiting {
                dispatcher.complete(start);
            }
            let accuracy = GAP_SHARE * budget(self.gap, 1.);
            let program = Program::new(self.model, self.implied_upper, accuracy);
            search(
                self.model,
                self.energy,
                columns,
                program,
                dispatcher,
                smallest(known, upper).unwrap_or(f64::INFINITY),
                deadline,
                self.gap,
            )
        })?;
        if bound.is_finite() {
            Ok(bound)
        } else if bound < 0. {
            Err(Error::Infeasible(
                "limits, water balances and operating ranges contradict each other".into(),
            ))
        } else if deadline.remaining() < 0.01 {
            Err(Error::TimeLimit)
        } else {
            Err(Error::NoSolution("the search found no upper bound".into()))
        }
    }
}
