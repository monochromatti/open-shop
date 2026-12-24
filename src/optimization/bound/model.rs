//! Full-grid master and spatial refinement. Objective values are in
//! currency outside this module and scaled currency inside SCIP.
use super::{
    Candidate, Relaxation, Search, gates::Gates, hydraulics, linearized::LocalLaws, relative_gap,
};
use crate::numerics::accuracy::{LINEAR, PHYSICAL, SHARE, budget};
use crate::optimization::{commitment, master::Master};
use crate::{Error, PreparedProblem, deadline::Deadline, optimization::nlp::linear_expression};
use oximo::{ScipOptions, ScipPersistent, prelude::*, solvers::Scip};
use std::time::{Duration, Instant};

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
        master.water_balance(self, &model, false)?;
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
        let columns = master.command_columns(self, &gates, 1., &[], reserve);
        Ok(Some(
            columns.candidate(|v| best.value(v).unwrap_or(0.)).controls,
        ))
    }

    pub(crate) fn solve_relaxation(
        &self,
        search: Search<'_>,
        allowance: Duration,
        max_relative_gap: f64,
        dispatch: &super::search::Dispatch<'_>,
    ) -> Result<Relaxation, Error> {
        let started = Instant::now();
        let income_unit = self.income_unit();
        let (feasible, fixed) = search.reference()?;
        let fixed_unit_commitment = fixed.as_deref();

        // 1. Linear relaxation.
        let model = Model::new("hydropower objective bound");
        let mut master = Master::new(self, &model);
        let generation = master.commitment(self, &model, fixed_unit_commitment)?;
        let reserve_columns = generation.reserve.as_ref().map(|r| r.columns().clone());
        master.routing(self, &model)?;
        let storage_domains = master.water_balance(self, &model, true)?;
        let mut value = generation.energy + generation.value;
        let (zero, columns) = (master.zero, &master.columns);
        self.observations.constrain(&model, columns, zero);
        value = value + master.inventory_value(self, &model)?;
        value = value - self.observations.cost(&model, columns, zero, None)?;
        let rows = hydraulics::MasterRows::new(self, &master);
        let network = hydraulics::Network::new(
            &rows,
            &master,
            &generation,
            &storage_domains,
            commitment::head_unit(self),
        );
        let domains = network.reachable_heads(self)?;
        master.power_envelopes(self, &model, &domains, &storage_domains);
        let first = matches!(search, Search::First);
        let tree = first || matches!(search, Search::Cold | Search::Improve(..));
        let mut gates = Gates::new(self, &model, &master, &generation.operating.on, &domains)?;
        let energy = network.conserve_energy(self, &model, &master, &mut gates, &domains)?;
        network.force_spill(self, &model);
        let target_levels = network.constrain_target_levels(self, &model, &storage_domains)?;
        let (economics, river_on) = network.constrain_economics(self, &model, &target_levels)?;
        value = value - economics;
        objective!(model, Max, (value - gates.cost) / income_unit);
        let add = |rows: Vec<super::energy::Row>| {
            for row in rows {
                let sum = row
                    .terms
                    .iter()
                    .fold(zero, |sum, &(v, a)| sum + model.variable_handle(v) * a);
                constraint!(model, sum <= row.upper);
            }
        };
        add(energy.initial());
        let deadline = Deadline::after(started, allowance.as_secs_f64());
        let local = LocalLaws::new(self, &model, &network, &gates, &domains);
        let laws = |plan: &Candidate| {
            let trajectory = self.reconstruct_before(&plan.controls, deadline);
            local.as_ref()?.near(&trajectory.ok()?).ok()
        };
        // 2. Dual bound. Cold search needs integral controls. With a verified
        // objective, a continuous dual alone may already establish the gap.
        let mut early = match search {
            Search::Tighten(_, prior) => Some(prior),
            _ => None,
        };
        let columns = master.command_columns(
            self,
            &gates,
            energy.energy_scale,
            &river_on,
            reserve_columns,
        );
        let searched = std::thread::scope(|scope| -> Result<_, Error> {
            let mut dispatcher = super::search::Dispatcher::start(
                scope,
                dispatch,
                &laws,
                columns.clone(),
                started + allowance,
                feasible,
                income_unit,
            );
            let mut last = f64::INFINITY;
            let mut waiting = None;
            // A linear program between cuts only shows where to cut and which
            // plan to try, so each is solved ten times as accurately as the
            // one before. Successive bounds are compared to a share of the gap.
            let finest = SHARE * budget(max_relative_gap, 1.);
            let mut accuracy = SHARE * SHARE;
            for _ in 0..30 {
                // The tree continues these cuts, so leave it half of the time.
                let limit = if tree { allowance / 2 } else { allowance };
                if started.elapsed() >= limit {
                    break;
                }
                let Some(program) = super::dual::Program::new(
                    &model,
                    &generation.implied_upper,
                    accuracy.max(finest),
                ) else {
                    break;
                };
                let Some(solution) = program.optimum() else {
                    break;
                };
                let ranges = program.ranges();
                if tree {
                    waiting = dispatcher.complete(Box::new((program, solution.point.clone())));
                }
                let bound = objective_upper_bound(solution.bound(&model, &ranges), income_unit);
                let Some(bound) = bound else {
                    break;
                };
                if first {
                    // Try the next plan only if this one gives no schedule.
                    dispatcher.finish()?;
                    if dispatcher.found() {
                        return Ok(Some(bound));
                    }
                }
                let allowed = budget(max_relative_gap, feasible.unwrap_or(bound));
                let rows = energy.violated(|v| solution.point[v.index()], allowed);
                if feasible.is_none_or(|value| bound >= value) {
                    early = Some(early.map_or(bound, |prior| prior.min(bound)));
                }
                if accuracy <= finest && (rows.is_empty() || (last - bound).abs() <= allowed) {
                    break;
                }
                accuracy *= SHARE;
                last = bound;
                add(rows);
            }
            if !tree {
                return Ok(None);
            }
            if first {
                return Err(Error::NoSolution("no plan gave a schedule".into()));
            }
            if let Some(start) = waiting {
                dispatcher.queue(start);
            }
            let upper = early.unwrap_or(f64::INFINITY);
            super::search::search(
                &model,
                energy,
                columns,
                dispatcher,
                upper,
                allowance.saturating_sub(started.elapsed()),
                max_relative_gap,
                income_unit,
            )
            .map(Some)
        })?;
        if let Some(upper_bound) = searched {
            if !upper_bound.is_finite() {
                return Err(if started.elapsed() >= allowance {
                    Error::TimeLimit
                } else {
                    Error::NoSolution("no plan satisfies the relaxation".into())
                });
            }
            return Ok(Relaxation {
                upper_bound,
                coupled_upper_bound: None,
            });
        }
        let remaining = allowance.saturating_sub(started.elapsed());
        if let (Some(upper_bound), Some(value)) = (early, feasible)
            && (remaining.is_zero() || relative_gap(upper_bound, value) <= max_relative_gap)
        {
            return Ok(Relaxation {
                upper_bound,
                coupled_upper_bound: None,
            });
        }
        if remaining.is_zero() {
            return Err(Error::TimeLimit);
        }
        let mut solver = Scip::new();
        let mut solve = |time_limit| {
            let options = solver_options(time_limit, feasible, max_relative_gap, income_unit);
            solver
                .solve(&model, &options)
                .map_err(|error| Error::Solver(error.to_string()))
        };
        // 3. Search. Solve the water balance and power envelopes before allocating
        // the pressure variables and spatial nonlinear constraints. A
        // timeout can leave the continuous bound as the tightest one.
        let coarse = solve(remaining)?;
        let mut upper_bound = objective_upper_bound(coarse.best_bound, income_unit);
        if let Some(bound) = early {
            upper_bound = Some(upper_bound.map_or(bound, |old| old.min(bound)));
        }
        let mut coupled_upper_bound = None;
        if allowance.saturating_sub(started.elapsed()).as_secs_f64() > 0.01
            && upper_bound
                .is_none_or(|b| feasible.is_none_or(|v| relative_gap(b, v) > max_relative_gap))
        {
            let pressure = network.constrain_envelopes(self, &model, &domains)?;
            let gate_cost = network.constrain(self, &model, &pressure, &target_levels, &gates)?;
            objective!(model, Max, (value - gate_cost) / income_unit);
            let remaining = allowance.saturating_sub(started.elapsed());
            if remaining.as_secs_f64() > 0.01 {
                let coupled = solve(remaining)?;
                coupled_upper_bound = objective_upper_bound(coupled.best_bound, income_unit)
                    .filter(|&b| feasible.is_none_or(|v| b >= v));
                if let Some(b) = coupled_upper_bound {
                    upper_bound = Some(upper_bound.map_or(b, |old| old.min(b)));
                }
            }
        }
        let upper_bound = upper_bound
            .ok_or_else(|| Error::NoSolution("SCIP returned no finite objective bound".into()))?;
        Ok(Relaxation {
            upper_bound,
            coupled_upper_bound,
        })
    }
}
