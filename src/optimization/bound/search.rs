//! Branch and bound over on/off plans, valued by nonlinear dispatch.
//!
//! The tree branches on the units' on/off variables. Its relaxation is the
//! linear master with energy conserved through the pressure networks. At
//! every node the physics enters in three ways:
//!
//! ```text
//!   prune    bound of the node ≤ best dispatched value + tolerance
//!   cut      add the turbine and friction laws violated by its solution
//!   value    a complete plan is worth what nonlinear dispatch, reconstruction
//!            and replay make of it, never what the relaxation estimates
//! ```
//!
//! The best value therefore always belongs to a verified schedule. A plan
//! leaves the tree once dispatched, but local dispatch does not prove that
//! the plan has no better flows: the bound of its node stays in the reported
//! upper bound.
//!
//! SCIP and its callbacks own their data, so dispatch runs on this scope's
//! thread and the two exchange messages.

use super::{energy::EnergyRows, master::CommandColumns};
use crate::{Controls, Error};
use oximo::{
    ScipOptions, ScipSetting,
    expr::extract_linear,
    prelude::*,
    scip::{
        ConshdlrResult, ScipConstraintContext, ScipConstraintHandler, ScipContext, ScipLinearRow,
        ScipPluginOptions, ScipVarId,
    },
    solver::SolverError,
    solvers::Scip,
};
use std::{
    cell::RefCell,
    collections::HashMap,
    rc::Rc,
    sync::mpsc::{Receiver, Sender, channel},
    time::{Duration, Instant},
};

/// Megawatts by which a solution may exceed the physical laws.
const LAW_TOLERANCE: f64 = 0.02;
/// Replay accepts limits exceeded by a small tolerance, so a verified value
/// can pass the bound for exact limits by this fraction. A larger excess
/// would mean an invalid bound and is left for the caller to report.
const VALUE_TOLERANCE: f64 = 1e-5;
/// Rounds of cuts at one node before branching.
const CUT_ROUNDS: usize = 4;

type Plan = Vec<Vec<bool>>;

struct State {
    energy: EnergyRows,
    columns: CommandColumns,
    cost: Vec<(VarId, f64)>,
    cost_offset: f64,
    count: usize,
    request: Sender<Controls>,
    reply: Receiver<Option<f64>>,
    /// Best dispatched value, scaled as the master's objective.
    best: f64,
    /// Largest bound of a plan that left the tree after dispatch.
    removed: f64,
    dispatched: HashMap<Plan, Option<f64>>,
    gap: f64,
    node: (usize, usize),
    visits: usize,
    rows: usize,
    started: Instant,
}

impl State {
    fn target(&self) -> f64 {
        self.best + self.gap * self.best.abs()
    }

    fn covering(&self, bound: f64) -> f64 {
        let excess = self.best - bound;
        if excess > 0. && excess <= VALUE_TOLERANCE * (1e-3 + bound.abs()) {
            self.best
        } else {
            bound
        }
    }

    /// Value a plan by nonlinear dispatch, once.
    fn value(&mut self, controls: Controls) -> Result<Option<f64>, SolverError> {
        if let Some(&value) = self.dispatched.get(&controls.commitment) {
            return Ok(value);
        }
        let plan = controls.commitment.clone();
        let failed = |_| SolverError::Backend("dispatch thread ended".into());
        self.request.send(controls).map_err(|_| failed(()))?;
        let value = self.reply.recv().map_err(|_| failed(()))?;
        if let Some(v) = value {
            self.best = self.best.max(v);
        }
        self.dispatched.insert(plan, value);
        Ok(value)
    }
}

struct Physics(Rc<RefCell<State>>);

impl ScipConstraintHandler for Physics {
    /// Only a dispatched schedule has a value, so the relaxation never
    /// supplies an accepted solution.
    fn check(
        &mut self,
        _: &mut ScipContext<'_>,
        _: &rustc_hash::FxHashMap<VarId, f64>,
    ) -> Result<bool, SolverError> {
        Ok(false)
    }

    fn enforce(
        &mut self,
        solver: &mut ScipConstraintContext<'_>,
    ) -> Result<ConshdlrResult, SolverError> {
        let state = &mut *self.0.borrow_mut();
        let point: Vec<f64> = (0..state.count)
            .map(|i| {
                let id = VarId(u32::try_from(i).unwrap());
                solver.context.value(id).unwrap_or(0.)
            })
            .collect();
        let x = |v: VarId| point[v.index()];
        let bound = state.cost.iter().map(|&(v, c)| c * x(v)).sum::<f64>() + state.cost_offset;
        let node = solver.context.native().focus_node().number();
        if state.node.0 != node {
            state.node = (node, 0);
            state.visits += 1;
        }
        state.node.1 += 1;
        if std::env::var("TRACE").is_ok_and(|v| v == "2") {
            eprintln!(
                "node {node} round {} bound {:.3} best {:.3} t={:.2}",
                state.node.1,
                bound * 1000.,
                state.best * 1000.,
                state.started.elapsed().as_secs_f64()
            );
        }
        if bound <= state.target() {
            return Ok(ConshdlrResult::CutOff);
        }
        let integral = state
            .columns
            .on
            .iter()
            .flatten()
            .all(|&v| (x(v) - x(v).round()).abs() < 1e-6);
        if integral || state.node.1 <= CUT_ROUNDS {
            let rows = state.energy.violated(x, LAW_TOLERANCE);
            if !rows.is_empty() {
                for row in rows {
                    state.rows += 1;
                    add(solver, state.rows, row.terms, f64::NEG_INFINITY, row.upper)?;
                }
                return Ok(ConshdlrResult::ConsAdded);
            }
        }
        if integral {
            let plan: Plan = state
                .columns
                .on
                .iter()
                .map(|row| row.iter().map(|&v| x(v) > 0.5).collect())
                .collect();
            let mut controls = state.columns.controls(x);
            controls.commitment.clone_from(&plan);
            state.value(controls)?;
            state.removed = state.removed.max(bound);
            // Leave this plan and keep its neighbours: at least one state differs.
            let mut terms = Vec::new();
            let mut lower = 1.;
            for (ids, on) in state.columns.on.iter().zip(&plan) {
                for (&v, &on) in ids.iter().zip(on) {
                    terms.push((v, if on { -1. } else { 1. }));
                    lower -= f64::from(on);
                }
            }
            state.rows += 1;
            add(solver, state.rows, terms, lower, f64::INFINITY)?;
            return Ok(ConshdlrResult::ConsAdded);
        }
        if state.visits.is_power_of_two() && state.node.1 >= 1 {
            let controls = state.columns.controls(x);
            state.value(controls)?;
            if bound <= state.target() {
                return Ok(ConshdlrResult::CutOff);
            }
        }
        Ok(ConshdlrResult::Feasible)
    }
}

fn add(
    solver: &mut ScipConstraintContext<'_>,
    number: usize,
    terms: Vec<(VarId, f64)>,
    lower: f64,
    upper: f64,
) -> Result<(), SolverError> {
    solver.add_constraint(&ScipLinearRow {
        name: format!("law{number}"),
        coefficients: terms
            .into_iter()
            .map(|(v, a)| (ScipVarId::Original(v), a))
            .collect(),
        lower,
        upper,
        local: false,
    })
}

/// Search from a first plan. `dispatch` returns the value of a verified
/// schedule in currency. The result is an upper bound for the whole case.
#[allow(clippy::too_many_arguments)]
pub(super) fn search(
    model: &Model,
    energy: EnergyRows,
    columns: CommandColumns,
    first: Controls,
    dispatch: &(dyn Fn(&Controls) -> Option<f64> + Sync),
    upper: f64,
    allowance: Duration,
    gap: f64,
    scale: f64,
) -> Result<f64, Error> {
    let started = Instant::now();
    for branches in &columns.classes {
        for j in 0..columns.on[0].len() {
            let on = |g: usize| model.variable_handle(columns.on[g][j]);
            let zero: Expr<'_> = (on(0) * 0.).into();
            // Equal units start in one fixed order, and so do equal pipes.
            for pair in branches.iter().flat_map(|b| b.windows(2)) {
                constraint!(model, on(pair[1]) - on(pair[0]) <= 0.);
            }
            let running = |b: &[usize]| b.iter().fold(zero, |sum, &g| sum + on(g));
            for pair in branches.windows(2) {
                constraint!(model, running(&pair[1]) - running(&pair[0]) <= 0.);
            }
        }
    }
    let (cost, cost_offset) = {
        let arena = model.arena();
        let objective = model
            .try_objective()
            .map_err(|e| Error::Model(e.to_string()))?;
        let linear = extract_linear(&arena, objective.expr)
            .ok_or_else(|| Error::Model("the commitment objective must be linear".into()))?;
        (linear.coeffs.to_vec(), linear.constant)
    };
    let (request, requests) = channel::<Controls>();
    let (answer, reply) = channel();
    std::thread::scope(|scope| {
        scope.spawn(move || {
            for controls in requests {
                if answer
                    .send(dispatch(&controls).map(|v| v / scale))
                    .is_err()
                {
                    break;
                }
            }
        });
        let mut state = State {
            energy,
            columns,
            cost,
            cost_offset,
            count: model.num_variables(),
            request,
            reply,
            best: f64::NEG_INFINITY,
            removed: f64::NEG_INFINITY,
            dispatched: HashMap::new(),
            gap,
            node: (0, 0),
            visits: 0,
            rows: 0,
            started,
        };
        state
            .value(first)
            .map_err(|e| Error::Solver(e.to_string()))?;
        let remaining = allowance.saturating_sub(started.elapsed());
        if remaining.as_secs_f64() < 0.01 || upper / scale <= state.target() {
            return Ok(state.covering(upper / scale) * scale);
        }
        let state = Rc::new(RefCell::new(state));
        let shared = Rc::clone(&state);
        let mut solver = Scip::new().with_plugins(move |registry| {
            let mut options = ScipPluginOptions::new("hydropower physics");
            // Ahead of integrality, to see every node's solution.
            options.priority = 1_000_000;
            registry.constraint_handler(options, Physics(Rc::clone(&shared)))
        });
        let options = ScipOptions::default()
            .time_limit(remaining)
            .threads(1)
            .heuristics(ScipSetting::Off)
            .separating(ScipSetting::Off)
            // The handler's laws are unknown to SCIP's presolver, so it may
            // not discard solutions on grounds of optimality.
            .bool_param("misc/allowstrongdualreds", false)
            .bool_param("misc/allowweakdualreds", false)
            .int_param("presolving/maxrestarts", 0)
            // Flows start dispatch at the replay's limits, not beyond them.
            .real_param("numerics/feastol", 1e-9)
            .int_param("timing/clocktype", 2)
            // Trial branchings may use at most half the simplex iterations
            // spent on nodes, without SCIP's large allowance at the root.
            .int_param("branching/relpscost/sbiterofs", 1000)
            .verbose(std::env::var("TRACE").is_ok_and(|v| v == "3"));
        let result = solver
            .solve(model, &options)
            .map_err(|e| Error::Solver(e.to_string()))?;
        let state = state.borrow();
        if std::env::var("TRACE").is_ok() {
            eprintln!(
                "tree: nodes {} rows {} plans {} best {:.2} removed {:.2} scip {:?} {:?} t={:.1}",
                state.visits,
                state.rows,
                state.dispatched.len(),
                state.best * scale,
                state.removed * scale,
                result.best_bound.map(|b| b * scale),
                result.termination,
                started.elapsed().as_secs_f64()
            );
        }
        let open = match result.best_bound {
            Some(b) if b.is_finite() => b,
            _ if matches!(result.termination, TerminationStatus::Infeasible) => f64::NEG_INFINITY,
            _ => f64::INFINITY,
        };
        let tree = open.max(state.removed).max(state.target());
        Ok(state.covering(tree.min(upper / scale)) * scale)
    })
}
