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

use super::{
    cuts::{EnergyRows, Row, Store},
    dispatcher::Dispatcher,
    dual::Program,
    master::CommandColumns,
};
use crate::numerics::accuracy::{INCOME, LINEAR, PHYSICAL, SHARE, budget};
use crate::{Bounds, Error, deadline::Deadline};
use oximo::{
    ScipOptions, ScipSetting,
    expr::extract_linear,
    prelude::*,
    scip::{
        ConshdlrResult, ScipConstraintContext, ScipConstraintHandler, ScipContext, ScipLinearRow,
        ScipPluginOptions, ScipVarId,
        native::{Node, ffi},
    },
    solver::SolverError,
    solvers::Scip,
};
use std::{
    cell::RefCell,
    rc::Rc,
    time::{Duration, Instant},
};

/// Share of the overstated energy a tighter chord must remove to be added.
const CHORD_GAIN: f64 = 0.2;
/// Rounds of cuts at one node before branching.
const CUT_ROUNDS: usize = 4;

/// Objective values here are in units of the master's objective.
struct State {
    energy: EnergyRows,
    columns: CommandColumns,
    /// The relaxation before branching, in which plans are completed. `None`
    /// if its limits contradict each other, so that no plan exists.
    program: Option<Program>,
    cost: Vec<(VarId, f64)>,
    cost_offset: f64,
    count: usize,
    dispatcher: Dispatcher,
    /// Largest bound of a complete plan that left the tree for dispatch.
    removed: f64,
    /// Gap relative to the best verified value at which to stop.
    gap: f64,
    /// The node visited last and how often its relaxation was solved.
    node: usize,
    rounds: usize,
}

impl State {
    /// The bound at which the search may stop.
    fn target(&self) -> f64 {
        let best = self.dispatcher.best;
        if self.dispatcher.stopped {
            f64::INFINITY
        } else if !self.dispatcher.found() {
            f64::NEG_INFINITY
        } else {
            best + self.gap * best.abs()
        }
    }

    /// The objective of the master at a point.
    fn value(&self, x: impl Fn(VarId) -> f64) -> f64 {
        self.cost.iter().map(|&(v, c)| c * x(v)).sum::<f64>() + self.cost_offset
    }

    /// Whether a point decides everything.
    fn whole(&self, x: impl Fn(VarId) -> f64) -> bool {
        let distance = |v: VarId| (x(v) - x(v).round()).abs();
        self.columns.decisions().all(|v| distance(v) < PHYSICAL)
    }

    /// Income by which the laws may be exceeded at a node with this bound.
    fn budget(&self, bound: f64) -> f64 {
        let income = if self.dispatcher.found() {
            self.dispatcher.best
        } else {
            bound
        };
        budget(self.gap, income)
    }

    /// Value of the energy a point stores beyond the law of one reservoir.
    fn excess(&self, store: &Store, x: impl Fn(VarId) -> f64) -> f64 {
        (x(store.energy) - store.law(x(store.volume))) * store.price / self.dispatcher.scale
    }

    /// Replay accepts limits exceeded by `PHYSICAL`, so a verified value can
    /// pass the bound for exact limits by `INCOME`. A larger excess would
    /// mean an invalid bound and is left for the caller to report.
    fn covering(&self, bound: f64) -> f64 {
        let excess = self.dispatcher.best - bound;
        if excess > 0. && excess <= INCOME * (1e-3 + bound.abs()) {
            self.dispatcher.best
        } else {
            bound
        }
    }

    /// Add the laws violated at `x`. Returns whether there are any.
    fn cut(
        &self,
        solver: &mut ScipConstraintContext<'_>,
        x: impl Fn(VarId) -> f64,
        bound: f64,
    ) -> Result<bool, SolverError> {
        let budget = self.budget(bound);
        let part = budget / self.energy.stores.len() as f64;
        let here = solver.context.native().focus_node();
        let mut added = false;
        for store in &self.energy.stores {
            let excess = self.excess(store, &x);
            if excess <= part {
                continue;
            }
            // Propagation may have narrowed a volume since its chord was drawn.
            if let Some(range) = node_range(&solver.context, store.volume) {
                let chord = store.chord(range.min, range.max);
                if chord.excess(&x) * store.price / self.dispatcher.scale >= CHORD_GAIN * excess {
                    add_below(&solver.context, &here, &chord)?;
                    added = true;
                }
            }
        }
        for row in self.energy.violated(&x, budget * self.dispatcher.scale) {
            solver.add_constraint(&ScipLinearRow {
                name: "law".into(),
                coefficients: row
                    .terms
                    .into_iter()
                    .map(|(v, a)| (ScipVarId::Original(v), a))
                    .collect(),
                lower: f64::NEG_INFINITY,
                upper: row.upper,
                local: false,
            })?;
            added = true;
        }
        Ok(added)
    }

    /// The reservoir whose stored energy is overstated the most, with its
    /// range of volumes, unless this matters little to a gap.
    fn overstated(
        &self,
        context: &ScipContext<'_>,
        x: impl Fn(VarId) -> f64,
        gap: f64,
    ) -> Option<(&Store, Bounds)> {
        let stores = self.energy.stores.iter();
        stores
            .map(|store| (self.excess(store, &x), store))
            .filter(|(excess, _)| *excess > SHARE * gap)
            .filter_map(|(excess, store)| Some((excess, store, node_range(context, store.volume)?)))
            .max_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(_, store, range)| (store, range))
    }
}

/// Bounds of a column at the current node, unless they coincide.
fn node_range(context: &ScipContext<'_>, column: VarId) -> Option<Bounds> {
    let column = context.variable(column)?.transformed()?;
    let range = Bounds::new(column.lb_local(), column.ub_local());
    (range.max - range.min > PHYSICAL).then_some(range)
}

fn native_call(status: ffi::SCIP_RETCODE) -> Result<(), SolverError> {
    if status == ffi::SCIP_Retcode_SCIP_OKAY {
        Ok(())
    } else {
        Err(SolverError::Backend(format!("SCIP returned {status}")))
    }
}

/// Add a row that holds in the subtree of `node` only. It is declared so to
/// SCIP, which otherwise draws conclusions from it for the whole tree; the
/// safe wrappers have no such declaration.
fn add_below(context: &ScipContext<'_>, node: &Node, law: &Row) -> Result<(), SolverError> {
    let mut columns = Vec::with_capacity(law.terms.len());
    let mut values = Vec::with_capacity(law.terms.len());
    for &(v, a) in &law.terms {
        let column = context
            .variable(v)
            .and_then(|v| v.transformed())
            .ok_or_else(|| SolverError::Backend("a column left the search".into()))?;
        columns.push(column.inner());
        values.push(a);
    }
    let count = i32::try_from(columns.len()).map_err(|e| SolverError::Backend(e.to_string()))?;
    let scip = context.native().scip_ptr();
    let mut row = std::ptr::null_mut();
    let (yes, no) = (1, 0);
    // SAFETY: `scip` is being solved and owns `node` and every column. The
    // arrays hold `count` entries and SCIP copies them and the name. The
    // node keeps its own reference to the row, so ours is released once.
    unsafe {
        native_call(ffi::SCIPcreateConsLinear(
            scip,
            &raw mut row,
            c"node law".as_ptr(),
            count,
            columns.as_mut_ptr(),
            values.as_mut_ptr(),
            -ffi::SCIP_DEFAULT_INFINITY,
            law.upper,
            yes, // initial
            yes, // separate
            yes, // enforce
            yes, // check
            yes, // propagate
            yes, // local
            no,  // modifiable
            no,  // dynamic
            no,  // removable
            no,  // sticking at node
        ))?;
        native_call(ffi::SCIPaddConsNode(
            scip,
            node.inner(),
            row,
            std::ptr::null_mut(),
        ))?;
        native_call(ffi::SCIPreleaseCons(scip, &raw mut row))
    }
}

/// Divide the range of one volume, with a closer chord on each side.
fn divide(
    context: &mut ScipContext<'_>,
    store: &Store,
    range: Bounds,
    at: f64,
) -> Result<(), SolverError> {
    let margin = 0.2 * (range.max - range.min);
    let at = at.clamp(range.min + margin, range.max - margin);
    let volume = context
        .variable(store.volume)
        .and_then(|v| v.transformed())
        .expect("the volume has a node range");
    for part in [Bounds::new(range.min, at), Bounds::new(at, range.max)] {
        let native = context.native_mut();
        let child = native.create_child();
        native.set_lb_node(&child, &volume, part.min);
        native.set_ub_node(&child, &volume, part.max);
        add_below(context, &child, &store.chord(part.min, part.max))?;
    }
    Ok(())
}

/// At least one decision differs from the plan at `x`.
fn another_plan(columns: &CommandColumns, x: impl Fn(VarId) -> f64) -> Row {
    let terms: Vec<_> = columns
        .decisions()
        .map(|v| (v, if x(v) > 0.5 { 1. } else { -1. }))
        .collect();
    let on = terms.iter().filter(|(_, a)| *a > 0.).count();
    Row {
        terms,
        upper: on as f64 - 1.,
    }
}

struct Physics(Rc<RefCell<State>>);

impl ScipConstraintHandler for Physics {
    /// SCIP's own searches for a plan end here. Only a dispatched schedule has
    /// a value, so a plan goes to dispatch and the relaxation never supplies
    /// an accepted solution. SCIP asks before it checks the linear rows.
    fn check(
        &mut self,
        _: &mut ScipContext<'_>,
        point: &rustc_hash::FxHashMap<VarId, f64>,
    ) -> Result<bool, SolverError> {
        let state = &mut *self.0.borrow_mut();
        let point: Vec<f64> = (0..state.count)
            .map(|i| VarId(u32::try_from(i).unwrap()))
            .map(|id| point.get(&id).copied().unwrap_or(0.))
            .collect();
        let x = |v: VarId| point[v.index()];
        let possible = |program: &Program| program.holds(&point);
        if state.whole(x)
            && state.value(x) > state.target()
            && state.program.as_ref().is_some_and(possible)
        {
            state.dispatcher.submit(state.columns.exact(x));
        }
        Ok(false)
    }

    fn enforce(
        &mut self,
        solver: &mut ScipConstraintContext<'_>,
    ) -> Result<ConshdlrResult, SolverError> {
        let state = &mut *self.0.borrow_mut();
        state.dispatcher.collect();
        let point: Vec<f64> = (0..state.count)
            .map(|i| {
                let id = VarId(u32::try_from(i).unwrap());
                solver.context.value(id).unwrap_or(0.)
            })
            .collect();
        let x = |v: VarId| point[v.index()];
        let bound = state.value(x);
        if bound <= state.target() {
            return Ok(ConshdlrResult::CutOff);
        }

        let here = solver.context.native().focus_node();
        if state.node != here.number() {
            (state.node, state.rounds) = (here.number(), 0);
        }
        state.rounds += 1;
        let integral = state.whole(x);
        if (integral || state.rounds <= CUT_ROUNDS) && state.cut(solver, x, bound)? {
            return Ok(ConshdlrResult::ConsAdded);
        }

        let State {
            columns,
            program,
            dispatcher,
            ..
        } = state;
        // Plans seen on the way are valued whether or not their node still
        // overstates the stored energy.
        if integral {
            dispatcher.submit(columns.exact(x));
        } else if let Some(program) = program {
            dispatcher.offer(|| Box::new((program.clone(), point.clone())));
        }
        let gap = bound - state.target();
        if let Some((store, range)) = state.overstated(&solver.context, x, gap) {
            divide(&mut solver.context, store, range, x(store.volume))?;
            return Ok(ConshdlrResult::Branched);
        }
        if integral {
            // Leave this plan and keep its neighbours. The bound covers this
            // node's volumes only, so the plan stays possible elsewhere.
            state.removed = state.removed.max(bound);
            add_below(&solver.context, &here, &another_plan(&state.columns, x))?;
            return Ok(ConshdlrResult::ConsAdded);
        }
        Ok(ConshdlrResult::Feasible)
    }
}

/// Equal units start in one fixed order, and so do equal pipes.
fn order_equal_units(model: &Model, columns: &CommandColumns) {
    for branches in &columns.classes {
        for j in 0..columns.on[0].len() {
            let on = |g: usize| model.variable_handle(columns.on[g][j]);
            let zero: Expr<'_> = (on(0) * 0.).into();
            for pair in branches.iter().flat_map(|b| b.windows(2)) {
                constraint!(model, on(pair[1]) - on(pair[0]) <= 0.);
            }
            let running = |b: &[usize]| b.iter().fold(zero, |sum, &g| sum + on(g));
            for pair in branches.windows(2) {
                constraint!(model, running(&pair[1]) - running(&pair[0]) <= 0.);
            }
        }
    }
}

/// Search every plan. The result is an upper bound for the whole case, not
/// above the known one, `upper`.
#[allow(clippy::too_many_arguments)]
pub(super) fn search(
    model: &Model,
    energy: EnergyRows,
    columns: CommandColumns,
    program: Option<Program>,
    mut dispatcher: Dispatcher,
    upper: f64,
    deadline: Deadline<'_>,
    gap: f64,
) -> Result<f64, Error> {
    order_equal_units(model, &columns);
    let (cost, cost_offset) = {
        let arena = model.arena();
        let objective = model
            .try_objective()
            .map_err(|e| Error::Model(e.to_string()))?;
        let linear = extract_linear(&arena, objective.expr)
            .ok_or_else(|| Error::Model("the commitment objective must be linear".into()))?;
        (linear.coeffs.to_vec(), linear.constant)
    };
    dispatcher.collect();
    let state = State {
        energy,
        columns,
        program,
        cost,
        cost_offset,
        count: model.num_variables(),
        dispatcher,
        removed: f64::NEG_INFINITY,
        gap,
        node: 0,
        rounds: 0,
    };
    let scale = state.dispatcher.scale;
    if deadline.remaining() < 0.01 || upper / scale <= state.target() {
        return Ok(state.covering(upper / scale) * scale);
    }
    let end = Instant::now() + Duration::from_secs_f64(deadline.remaining());
    let state = Rc::new(RefCell::new(state));
    let shared = Rc::clone(&state);
    let mut solver = Scip::new().with_plugins(move |registry| {
        let mut options = ScipPluginOptions::new("hydropower physics");
        // Ahead of integrality, to see every node's solution.
        options.priority = 1_000_000;
        registry.constraint_handler(options, Physics(Rc::clone(&shared)))?;
        // SCIP's clock starts here, after it has copied the model.
        let (native, _) = registry.native();
        *native = std::mem::take(native)
            .set_real_param("limits/time", (end - Instant::now()).as_secs_f64())
            .map_err(|e| SolverError::Backend(format!("SCIP time limit: {e:?}")))?;
        Ok(())
    });
    // Without a schedule, any plan helps. With one, SCIP's searches for plans
    // would only delay the bound and the answer to better schedules.
    let heuristics = if state.borrow().dispatcher.found() {
        ScipSetting::Off
    } else {
        ScipSetting::Default
    };
    let options = ScipOptions::default()
        .threads(1)
        .heuristics(heuristics)
        .separating(ScipSetting::Off)
        // The handler's laws are unknown to SCIP's presolver, so it may
        // not discard solutions on grounds of optimality.
        .bool_param("misc/allowstrongdualreds", false)
        .bool_param("misc/allowweakdualreds", false)
        .int_param("presolving/maxrestarts", 0)
        // Keep the ranges of volumes readable at every node.
        .bool_param("presolving/donotaggr", true)
        .bool_param("presolving/donotmultaggr", true)
        // This presolver substitutes volumes in spite of the two settings above.
        .int_param("presolving/milp/maxrounds", 0)
        // Flows start dispatch at the replay's limits, not beyond them.
        .real_param("numerics/feastol", LINEAR)
        .int_param("timing/clocktype", 2)
        // Trial branchings may use at most half the simplex iterations
        // spent on nodes, without SCIP's large allowance at the root.
        .int_param("branching/relpscost/sbiterofs", 1000);
    let result = solver
        .solve(model, &options)
        .map_err(|e| Error::Solver(e.to_string()))?;
    let state = &mut *state.borrow_mut();
    if deadline.stopped() {
        return Ok(state.covering(upper / scale) * scale);
    }
    state.dispatcher.finish()?;
    let open = match result.best_bound {
        Some(b) if b.is_finite() => b,
        _ if matches!(result.termination, TerminationStatus::Infeasible) => f64::NEG_INFINITY,
        _ => f64::INFINITY,
    };
    let tree = open.max(state.removed).max(state.target());
    Ok(state.covering(tree.min(upper / scale)) * scale)
}
