//! Full-grid master and spatial refinement. Objective values are in
//! currency outside this module and scaled currency inside SCIP.
use super::{Relaxation, Search, hydraulics, relative_gap};
use crate::optimization::master::Master;
use crate::{Error, PreparedProblem, optimization::nlp::linear_expression};
use oximo::{ScipOptions, ScipPersistent, prelude::*, solvers::Scip};
use std::time::{Duration, Instant};

const OBJECTIVE_SCALE: f64 = 1000.;

fn bound_margin(value: f64) -> f64 {
    1e-8 * value.abs().max(1.)
}

fn objective_upper_bound(dual: Option<f64>) -> Option<f64> {
    dual.map(|x| x * OBJECTIVE_SCALE)
        .map(|x| x + bound_margin(x))
        .filter(|x| x.is_finite())
}

fn solver_options(
    time_limit: Duration,
    cold_master: bool,
    feasible: Option<f64>,
    max_relative_gap: f64,
) -> ScipOptions {
    let options = ScipOptions::default()
        .time_limit(time_limit)
        .threads(1)
        .int_param("lp/scaling", 2)
        .heuristics(oximo::ScipSetting::Off)
        .verbose(false);
    // Depth-first branch and bound reaches integral assignments
    // without a rounding heuristic. The MIP gap only terminates
    // this stage. Physical acceptance uses the external gap.
    let options = if cold_master {
        options
            .real_param("limits/gap", max_relative_gap.min(1.))
            .int_param("nodeselection/dfs/stdpriority", 10_000_000)
            .int_param("branching/mostinf/priority", 10_000_000)
            .separating(oximo::ScipSetting::Off)
    } else {
        options
    };
    // SCIP's relative MIP gap uses its own primal solution. Here
    // the verified objective already provides a lower bound. Stop
    // when the dual bound alone meets the requested tolerance.
    if let Some(value) = feasible
        && max_relative_gap > 0.
    {
        let target = value + max_relative_gap * value.abs().max(1.);
        let limit = (target - bound_margin(target)) / OBJECTIVE_SCALE;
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
        objective!(model, Max, value / OBJECTIVE_SCALE);
        deadline.check()?;
        let remaining = allowance - started.elapsed().as_secs_f64();
        if remaining <= 0. {
            return Ok(None);
        }
        let options = ScipOptions::default()
            .threads(1)
            .verbose(false)
            .mip_gap(0.05)
            .real_param("numerics/feastol", 1e-9)
            .real_param("heuristics/completesol/maxunknownrate", 1.0)
            .time_limit(Duration::from_secs_f64(remaining));
        // The persistent interface passes the warm commands as a partial start.
        let output = ScipPersistent::new()
            .solve(&model, &options)
            .map_err(|e| Error::Solver(e.to_string()))?;
        master.controls(self, Search::Cold, &output, generation.reserve, None)
    }

    pub(crate) fn solve_relaxation(
        &self,
        search: Search<'_>,
        allowance: Duration,
        max_relative_gap: f64,
        dispatch: &super::search::Dispatch<'_>,
    ) -> Result<Relaxation, Error> {
        let started = Instant::now();
        let (feasible, fixed) = search.reference()?;
        let fixed_unit_commitment = fixed.as_deref();

        // 1. Linear relaxation.
        let model = Model::new("hydropower objective bound");
        let mut master = Master::new(self, &model);
        let generation = master.commitment(self, &model, fixed_unit_commitment)?;
        master.routing(self, &model)?;
        let storage_domains = master.water_balance(self, &model, true)?;
        let mut value = generation.energy + generation.value;
        let (zero, columns) = (master.zero, &master.columns);
        self.observations.constrain(&model, columns, zero);
        value = value + master.inventory_value(self, &model)?;
        value = value - self.observations.cost(&model, columns, zero, None)?;
        let rows = hydraulics::MasterRows::new(self, &master);
        let network = hydraulics::Network::new(&rows, &master, &generation, &storage_domains);
        let domains = network.reachable_heads(self)?;
        master.power_envelopes(self, &model, &domains);
        let direct = self.gates_follow_withdrawals();
        let cold_master = direct && feasible.is_none();
        let energy = network.conserve_energy(self, &model, &master, &domains)?;
        let target_levels = network.constrain_target_levels(self, &model, &storage_domains)?;
        value = value - network.constrain_economics(self, &model, &target_levels)?;
        // Gate-movement costs are nonnegative and enter with the exact gate graph.
        objective!(model, Max, value / OBJECTIVE_SCALE);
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
        // 2. Dual bound. Cold search needs integral controls. With a verified
        // objective, a continuous dual alone may already establish the gap.
        let mut early = match search {
            Search::Tighten(_, prior) => Some(prior),
            _ => None,
        };
        let columns = master.command_columns(self);
        let searched = std::thread::scope(|scope| -> Result<_, Error> {
            let mut dispatcher = super::search::Dispatcher::start(scope, dispatch, OBJECTIVE_SCALE);
            let mut last = f64::INFINITY;
            let mut relaxed = None;
            for _ in 0..30 {
                // The tree continues these cuts, so leave it half of the time.
                let limit = if cold_master {
                    allowance / 2
                } else {
                    allowance
                };
                if started.elapsed() >= limit {
                    break;
                }
                let Some(solution) = super::dual::solve(&model, &generation.implied_upper) else {
                    break;
                };
                let bound = objective_upper_bound(Some(solution.upper)).unwrap();
                let rows = energy.violated(
                    |v| solution.point[v.index()],
                    super::search::law_tolerance(max_relative_gap),
                );
                if feasible.is_none_or(|value| bound >= value) {
                    early = Some(early.map_or(bound, |prior| prior.min(bound)));
                }
                if cold_master {
                    dispatcher.secure(|| columns.controls(|v| solution.point[v.index()]));
                }
                relaxed = Some(solution.point);
                if rows.is_empty()
                    || (last - bound).abs()
                        <= (0.02 * max_relative_gap).clamp(1e-7, 2e-5) * bound.abs()
                {
                    break;
                }
                last = bound;
                add(rows);
            }
            if cold_master && let (Some(point), Some(upper)) = (relaxed, early) {
                let controls = columns.controls(|v| point[v.index()]);
                let remaining = allowance.saturating_sub(started.elapsed());
                let upper_bound = super::search::search(
                    &model,
                    energy,
                    columns,
                    controls,
                    dispatcher,
                    upper,
                    remaining,
                    max_relative_gap,
                    OBJECTIVE_SCALE,
                )?;
                return Ok(Some(Relaxation {
                    proposal: None,
                    upper_bound,
                    controls: None,
                    coupled_upper_bound: None,
                }));
            }
            Ok(None)
        })?;
        if let Some(relaxation) = searched {
            return Ok(relaxation);
        }
        let remaining = allowance.saturating_sub(started.elapsed());
        if let (Some(upper_bound), Some(value)) = (early, feasible)
            && (remaining.is_zero() || relative_gap(upper_bound, value) <= max_relative_gap)
        {
            return Ok(Relaxation {
                proposal: None,
                upper_bound,
                controls: None,
                coupled_upper_bound: None,
            });
        }
        if remaining.is_zero() {
            return Err(Error::TimeLimit);
        }
        let mut solver = Scip::new();
        let mut solve = |time_limit| {
            let options = solver_options(time_limit, cold_master, feasible, max_relative_gap);
            solver
                .solve(&model, &options)
                .map_err(|error| Error::Solver(error.to_string()))
        };
        // 3. Search. Solve the water balance and power envelopes before allocating
        // the pressure variables and spatial nonlinear constraints. A
        // timeout can leave the continuous bound as the tightest one.
        let coarse = solve(remaining)?;
        let mut upper_bound = objective_upper_bound(coarse.best_bound);
        if let Some(bound) = early {
            upper_bound = Some(upper_bound.map_or(bound, |old| old.min(bound)));
        }
        let mut coupled_upper_bound = None;
        let mut result = coarse;
        let mut coupled_controls = None;
        if !(cold_master && result.has_solution())
            && allowance.saturating_sub(started.elapsed()).as_secs_f64() > 0.01
            && upper_bound
                .is_none_or(|b| feasible.is_none_or(|v| relative_gap(b, v) > max_relative_gap))
        {
            let pressure = network.constrain_envelopes(self, &model, &domains)?;
            let coupled_model = network.constrain(self, &model, &pressure, &target_levels)?;
            objective!(model, Max, (value - coupled_model.cost) / OBJECTIVE_SCALE);
            let remaining = allowance.saturating_sub(started.elapsed());
            if remaining.as_secs_f64() > 0.01 {
                let coupled = solve(remaining)?;
                coupled_upper_bound = objective_upper_bound(coupled.best_bound)
                    .filter(|&b| feasible.is_none_or(|v| b >= v));
                if let Some(b) = coupled_upper_bound {
                    upper_bound = Some(upper_bound.map_or(b, |old| old.min(b)));
                }
                if coupled.has_solution()
                    && coupled
                        .objective()
                        .is_some_and(|x| feasible.is_none_or(|v| x * OBJECTIVE_SCALE > v))
                {
                    result = coupled;
                    coupled_controls = Some((coupled_model, pressure));
                }
            }
        }
        let upper_bound = upper_bound
            .ok_or_else(|| Error::NoSolution("SCIP returned no finite objective bound".into()))?;
        let gates_defined = feasible.is_some() || coupled_controls.is_some() || direct;
        let controls = if gates_defined {
            master.controls(self, search, &result, generation.reserve, coupled_controls)?
        } else {
            None
        };
        let proposal = cold_master.then(|| {
            crate::optimization::proposal::summary(
                &result,
                allowance,
                usize::from(controls.is_some()),
                OBJECTIVE_SCALE,
            )
        });
        Ok(Relaxation {
            proposal,
            upper_bound,
            controls,
            coupled_upper_bound,
        })
    }
}
