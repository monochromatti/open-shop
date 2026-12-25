//! Full-grid master and spatial refinement. Objective values are in
//! currency outside this module and scaled currency inside SCIP.
use super::{
    Candidate, Relaxation, Search,
    cuts::{EnergyRows, Row},
    dispatcher::{Dispatch, Dispatcher, Laws, Start},
    dual::{Priced, Program},
    gates::Gates,
    hydraulics,
    linearized::LocalLaws,
    master::CommandColumns,
    relative_gap,
    search::search,
};
use crate::numerics::accuracy::{LINEAR, PHYSICAL, SHARE, budget};
use crate::optimization::{commitment, master::Master};
use crate::{
    Bounds, Controls, Error, PreparedProblem, deadline::Deadline,
    optimization::nlp::linear_expression,
};
use oximo::{ScipOptions, ScipPersistent, prelude::*, solvers::Scip};
use std::time::{Duration, Instant};

/// Most linear programs solved before the tree or SCIP takes over.
const CUT_ROUNDS: usize = 30;

/// Income of a schedule that exceeds its limits by as much as replay accepts.
fn bound_margin(value: f64) -> f64 {
    PHYSICAL * value.abs().max(1.)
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
) -> ScipOptions {
    let options = ScipOptions::default()
        .time_limit(time_limit)
        .threads(1)
        .int_param("lp/scaling", 2)
        // Presolving after a restart reports a dual bound below the optimum,
        // which the limit below would accept.
        .int_param("presolving/maxrestarts", 0)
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
    fn income_unit(&self) -> f64 {
        let unit = commitment::income_unit(self.case());
        if unit > 0. { unit } else { 1. }
    }

    /// With fixed tunnel positions, controlled withdrawals determine the
    /// remaining gate decisions by inversion of their linear law.
    pub(crate) fn gates_follow_withdrawals(&self) -> bool {
        let operating = &self.data.operating;
        operating
            .tunnels
            .iter()
            .flatten()
            .all(|t| t.positions.len() == 1)
            && self.routing.outlets.iter().all(|&r| {
                matches!(
                    self.case().system.rivers[r].law,
                    crate::RiverLaw::Controlled
                ) || operating.river_gate[r].iter().all(|b| b.min == b.max)
            })
    }

    /// A water-plan search on a restricted control partition, not an objective
    /// bound. Only independent hydraulic reconstruction can accept its commands.
    pub(crate) fn water_candidate(
        &self,
        cuts: &[usize],
        warm: Option<&crate::Controls>,
        allowance: f64,
    ) -> Result<Option<crate::Controls>, Error> {
        let started = Instant::now();
        let income_unit = self.income_unit();
        let deadline = crate::deadline::Deadline::after(started, allowance);
        deadline.check()?;
        let model = Model::new("affine river water plan");
        let mut master = Master::new(self, &model);
        let generation = master.commitment(self, &model, None)?;
        master.routing(self, &model)?;
        master.water_balance(self, &model, false, None)?;
        master.candidate_controls(self, &model, cuts, warm)?;
        self.observations
            .constrain(&model, &master.columns, master.zero);
        self.routing
            .paths
            .storage_control_points(&self.layout, deadline, |r, t, f, c| {
                let domain = self.case().system.reservoirs[r].storage;
                let scale = domain.max - domain.min;
                let bounds =
                    self.data.operating.reservoirs[r].interval_storage[self.mesh.interval[t]];
                let storage = master.storage[[r, t]] * (1. - f)
                    + master.storage[[r, t + 1]] * f
                    + linear_expression(c, &master.columns, master.zero) / scale;
                constraint!(model, storage >= (bounds.min - domain.min) / scale);
                constraint!(model, storage <= (bounds.max - domain.min) / scale);
            })?;
        let mut value = master.inventory_value(self, &model)?;
        for (g, unit) in self.case().system.units.iter().enumerate() {
            for (t, &j) in self.mesh.interval.iter().enumerate() {
                let flow = self.data.operating.units[g][j].flow;
                let q = (flow.min + flow.max) * 0.5;
                if q <= 0. {
                    continue;
                }
                let head = self.unit_head_bounds(g, j);
                let nominal_conversion = unit.trial_power(q, (head.min + head.max) * 0.5) / q;
                value = value
                    + generation.flow[g][t]
                        * (nominal_conversion
                            * unit.mode.power_sign()
                            * self.case().prices[j]
                            * self.mesh.dt[t]);
            }
        }
        objective!(model, Max, value / income_unit);
        deadline.check()?;
        let remaining = allowance - started.elapsed().as_secs_f64();
        if remaining <= 0. {
            return Ok(None);
        }
        let options = ScipOptions::default()
            .threads(1)
            .verbose(false)
            .mip_gap(0.05)
            .real_param("numerics/feastol", LINEAR)
            .real_param("heuristics/completesol/maxunknownrate", 1.0)
            .time_limit(Duration::from_secs_f64(remaining));
        // The persistent interface passes the warm commands as a partial start.
        let output = ScipPersistent::new()
            .solve(&model, &options)
            .map_err(|e| Error::Solver(e.to_string()))?;
        let Some(best) = output.best() else {
            return Ok(None);
        };
        let gates = Gates::fixed(self, master.zero);
        let reserve = generation.reserve.map(|r| r.ids());
        let columns = master.command_columns(self, &gates, 1., &[], reserve, true);
        Ok(Some(
            columns.candidate(|v| best.value(v).unwrap_or(0.)).controls,
        ))
    }

    /// Upper bound of the case, or of a schedule's commitment. A search also
    /// passes the plans it finds to `dispatch`.
    pub(crate) fn solve_relaxation(
        &self,
        search: Search<'_>,
        deadline: Deadline<'_>,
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
        deadline: Deadline<'_>,
        max_relative_gap: f64,
        dispatch: &Dispatch<'_>,
        known: Option<Known>,
    ) -> Result<Relaxation, Error> {
        let income_unit = self.income_unit();
        let (feasible, fixed) = (search.value(), search.fixed_commitment()?);

        // Conservation of water, commitment and income.
        let model = Model::new("hydropower objective bound");
        let mut master = Master::new(self, &model);
        let generation = master.commitment(self, &model, fixed.as_deref())?;
        master.routing(self, &model)?;
        let storage =
            master.water_balance(self, &model, true, known.as_ref().map(|k| &k.volumes[..]))?;
        let (zero, flows) = (master.zero, &master.columns);
        self.observations.constrain(&model, flows, zero);
        let mut value =
            generation.energy + generation.value + master.inventory_value(self, &model)?
                - self
                    .observations
                    .cost(&model, flows, Some(&master.column_bounds), zero, None)?;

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
        let (economics, river_on) = network.constrain_economics(self, &model, &target_levels)?;
        value = value - economics;
        objective!(model, Max, (value - gates.cost) / income_unit);

        let incumbent = match search {
            Search::Improve(plan, _) => Some(Candidate::from_schedule(self, plan)?),
            _ => None,
        };
        let cuts = Cuts {
            model: &model,
            implied_upper: &generation.implied_upper,
            energy,
            income_unit,
            feasible,
            incumbent,
            gap: max_relative_gap,
        };
        cuts.add(cuts.energy.initial());
        if known.is_none()
            && deadline.remaining() > 0.
            && let Some((upper_bound, columns, budget)) = cuts.priced()
        {
            let volumes = master.affordable_volumes(self, &model, &columns, budget);
            let known = Some(Known {
                volumes,
                upper_bound,
            });
            return self.relax(search, deadline, max_relative_gap, dispatch, known);
        }
        let known = known.map(|k| k.upper_bound);
        let first = matches!(search, Search::First);
        let prior = match search {
            Search::Tighten(_, bound) => Some(bound),
            Search::Bound(..) => None,
            Search::Cold | Search::First | Search::Improve(..) => {
                let columns = master.command_columns(
                    self,
                    &gates,
                    cuts.energy.energy_scale,
                    &river_on,
                    generation.reserve.as_ref().map(|r| r.columns().clone()),
                    // A given commitment tells equal units apart.
                    fixed.is_none(),
                );
                let local = LocalLaws::new(self, &model, &network, &gates, &heads);
                let laws = |controls: &Controls| {
                    let trajectory = self.reconstruct_before(controls, deadline);
                    local.as_ref()?.near(&trajectory.ok()?).ok()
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
        let linear = cuts.tighten(deadline, |_| Ok(false))?;
        let mut upper_bound = smallest(smallest(prior, known), linear);
        let mut coupled_upper_bound = None;
        let closed = |bound: Option<f64>| matches!((bound, feasible), (Some(b), Some(v)) if relative_gap(b, v) <= max_relative_gap);
        let mut solver = Scip::new();
        let mut solve = || -> Result<Option<f64>, Error> {
            let options = solver_options(remaining(), feasible, max_relative_gap, income_unit);
            let result = solver
                .solve(&model, &options)
                .map_err(|error| Error::Solver(error.to_string()))?;
            Ok(objective_upper_bound(result.best_bound, income_unit))
        };
        if !closed(upper_bound) && !remaining().is_zero() {
            upper_bound = smallest(upper_bound, solve()?);
            if !closed(upper_bound) && remaining().as_secs_f64() > 0.01 {
                let pressure = network.constrain_envelopes(self, &model, &heads)?;
                let gate_cost =
                    network.constrain(self, &model, &pressure, &target_levels, &gates)?;
                objective!(model, Max, (value - gate_cost) / income_unit);
                if remaining().as_secs_f64() > 0.01 {
                    coupled_upper_bound =
                        solve()?.filter(|&b| feasible.is_none_or(|value| b >= value));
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
    /// Verified plan to improve. It may still have better flows.
    incumbent: Option<Candidate>,
    gap: f64,
}

impl Cuts<'_> {
    fn add(&self, rows: Vec<Row>) {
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
    fn priced(&self) -> Option<(f64, Vec<Priced>, f64)> {
        let value = self.feasible?;
        let program = Program::new(self.model, self.implied_upper, SHARE * SHARE)?;
        let (bound, columns) = program.optimum()?.priced(self.model, &program.ranges())?;
        let upper = objective_upper_bound(Some(bound), self.income_unit)?;
        let budget = (upper - value + bound_margin(value)).max(0.) / self.income_unit;
        Some((upper.max(value), columns, budget))
    }

    /// Solve and cut until no law is violated by more than the gap allows or
    /// the bound settles. `visit` receives each linear program with its
    /// solution and says whether to stop. Returns the smallest bound.
    fn tighten(
        &self,
        limit: Deadline<'_>,
        mut visit: impl FnMut(Start) -> Result<bool, Error>,
    ) -> Result<Option<f64>, Error> {
        let mut smallest = None;
        let mut last = f64::INFINITY;
        // A linear program between cuts only shows where to cut and which
        // plan to try, so each is solved ten times as accurately as the one
        // before. Successive bounds are compared to a share of the gap.
        let finest = SHARE * budget(self.gap, 1.);
        let mut accuracy = SHARE * SHARE;
        for _ in 0..CUT_ROUNDS {
            if limit.check().is_err() {
                break;
            }
            let program = Program::new(self.model, self.implied_upper, accuracy.max(finest));
            let Some((program, solution)) = program.and_then(|p| {
                let solution = p.optimum()?;
                Some((p, solution))
            }) else {
                break;
            };
            let bound = solution.bound(self.model, &program.ranges());
            let stop = visit(Box::new((program, solution.point.clone())))?;
            let Some(bound) = objective_upper_bound(bound, self.income_unit) else {
                break;
            };
            if self.feasible.is_none_or(|value| bound >= value) {
                smallest = Some(smallest.map_or(bound, |b: f64| b.min(bound)));
            }
            let allowed = budget(self.gap, self.feasible.unwrap_or(bound));
            let rows = self.energy.violated(|v| solution.point[v.index()], allowed);
            let settled = rows.is_empty() || (last - bound).abs() <= allowed;
            if stop || (accuracy <= finest && settled) {
                break;
            }
            self.add(rows);
            accuracy *= SHARE;
            last = bound;
        }
        Ok(smallest)
    }

    /// Dispatch plans near the solutions of the linear programs, then search
    /// every plan. `first` tries them one by one, because any will do.
    fn search_plans<'d>(
        mut self,
        columns: CommandColumns,
        dispatch: &'d Dispatch<'d>,
        laws: &'d Laws<'d>,
        deadline: Deadline<'d>,
        known: Option<f64>,
        first: bool,
    ) -> Result<f64, Error> {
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
            if let Some(plan) = self.incumbent.take() {
                dispatcher.submit(plan);
            }
            // The tree continues these cuts, so leave it half of the time.
            let half = deadline.within(Instant::now(), deadline.remaining() / 2.);
            let mut waiting = None;
            let upper = self.tighten(half, |start| {
                waiting = dispatcher.complete(start);
                if first {
                    dispatcher.finish()?;
                }
                Ok(deadline.stopped())
            })?;
            if let Some(start) = waiting {
                dispatcher.queue(start);
            }
            let accuracy = SHARE * budget(self.gap, 1.);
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
        } else if deadline.check().is_err() {
            Err(Error::TimeLimit)
        } else {
            Err(Error::NoSolution("no plan satisfies the relaxation".into()))
        }
    }
}
