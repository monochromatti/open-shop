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
//! SCIP and its callbacks own their data, so dispatch runs on other
//! threads, one plan on each, and they exchange messages.

use super::{
    completion::complete,
    dual::Program,
    energy::{EnergyRows, Store},
    linearized::Linearization,
    master::{Candidate, CommandColumns},
};
use crate::numerics::accuracy::{INCOME, LINEAR, PHYSICAL, SHARE, budget};
use crate::{Bounds, Error, optimization::start::DiscreteControls};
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
    collections::{HashSet, VecDeque},
    rc::Rc,
    sync::{
        Arc, Condvar, Mutex,
        mpsc::{Receiver, channel},
    },
    time::{Duration, Instant},
};

/// Share of the overstated energy a tighter chord must remove to be added.
const CHORD_GAIN: f64 = 0.2;
/// Rounds of cuts at one node before branching.
const CUT_ROUNDS: usize = 4;

/// Value of a plan's verified schedule in currency.
pub(crate) type Dispatch<'a> = dyn Fn(&Candidate) -> Option<f64> + Sync + 'a;

/// Tunnel and unit laws near the simulated trajectory of a plan.
pub(super) type Laws<'a> = dyn Fn(&Candidate) -> Option<Linearization<'a>> + Sync + 'a;

/// A continuous master and its solution.
pub(super) type Start = Box<(Program, Vec<f64>)>;

/// Work for a dispatch thread.
enum Request {
    /// Value a plan.
    Plan(Box<Candidate>),
    /// Find a complete plan near a point of the master and value it.
    Complete(Start),
}

/// Requests that no thread has taken yet.
#[derive(Default)]
struct Queue {
    requests: VecDeque<Request>,
    closed: bool,
}

#[derive(Default)]
struct Work {
    queue: Mutex<Queue>,
    changed: Condvar,
}

impl Work {
    fn add(&self, request: Request) {
        self.queue.lock().unwrap().requests.push_back(request);
        self.changed.notify_one();
    }

    /// Wait for a request. `None` once the queue is closed.
    fn take(&self) -> Option<Request> {
        let mut queue = self.queue.lock().unwrap();
        while !queue.closed && queue.requests.is_empty() {
            queue = self.changed.wait(queue).unwrap();
        }
        if queue.closed {
            return None;
        }
        queue.requests.pop_front()
    }

    /// Whether a complete plan waits because every thread is busy.
    fn plan_waits(&self) -> bool {
        let queue = self.queue.lock().unwrap();
        queue.requests.iter().any(|r| matches!(r, Request::Plan(_)))
    }

    fn close(&self) {
        self.queue.lock().unwrap().closed = true;
        self.changed.notify_all();
    }
}

/// Closes the queue if its thread panics, so that no one waits for its answer.
struct Worker(Arc<Work>);

impl Drop for Worker {
    fn drop(&mut self) {
        if std::thread::panicking() {
            self.0.close();
        }
    }
}

/// Nonlinear dispatch of several plans at once, each on its own thread.
/// Bounding and tree search submit plans and continue; values arrive when they
/// are ready.
pub(super) struct Dispatcher {
    work: Arc<Work>,
    reply: Receiver<Option<f64>>,
    threads: usize,
    pending: usize,
    /// Best dispatched value, scaled as the master's objective.
    best: f64,
}

impl Dispatcher {
    /// Dispatch until the returned handle is dropped, on every processor but
    /// the one that searches. A schedule already known sets the first value
    /// to exceed.
    pub fn start<'scope, 'env>(
        scope: &'scope std::thread::Scope<'scope, 'env>,
        dispatch: &'env Dispatch<'env>,
        laws: &'env Laws<'env>,
        columns: CommandColumns,
        deadline: Instant,
        known: Option<f64>,
        scale: f64,
    ) -> Self {
        let processors = std::thread::available_parallelism().map_or(1, |n| n.get());
        let threads = processors.saturating_sub(1).max(1);
        let work = Arc::new(Work::default());
        // The same plan can appear in several parts of the tree.
        let dispatched = Arc::new(Mutex::new(HashSet::<DiscreteControls>::new()));
        let (answer, reply) = channel();
        for _ in 0..threads {
            let (worker, dispatched) = (Worker(Arc::clone(&work)), Arc::clone(&dispatched));
            let (answer, columns) = (answer.clone(), columns.clone());
            scope.spawn(move || {
                let work = &worker.0;
                while let Some(request) = work.take() {
                    let candidate = match request {
                        Request::Plan(candidate) => Some(*candidate),
                        Request::Complete(start) => {
                            let (program, point) = *start;
                            // A complete plan from the tree takes precedence.
                            let abandon = || work.plan_waits() || Instant::now() >= deadline;
                            complete(program, point, &columns, laws, abandon)
                        }
                    };
                    let new = |c: &Candidate| dispatched.lock().unwrap().insert(c.plan.clone());
                    let value = candidate.filter(new).and_then(|c| dispatch(&c));
                    if answer.send(value.map(|v| v / scale)).is_err() {
                        break;
                    }
                }
            });
        }
        Self {
            work,
            reply,
            threads,
            pending: 0,
            best: known.map_or(f64::NEG_INFINITY, |v| v / scale),
        }
    }

    /// Use an idle thread to complete and value a plan near a point of the
    /// master.
    /// Returns the start if every thread is busy.
    pub fn complete(&mut self, start: Start) -> Option<Start> {
        self.collect();
        if self.pending >= self.threads {
            return Some(start);
        }
        self.send(Request::Complete(start));
        None
    }

    /// Complete and value a plan while the tree is set up.
    pub fn queue(&mut self, start: Start) {
        self.send(Request::Complete(start));
    }

    fn send(&mut self, request: Request) {
        self.work.add(request);
        self.pending += 1;
    }

    /// Queue a plan.
    fn submit(&mut self, candidate: Candidate) {
        self.send(Request::Plan(Box::new(candidate)));
    }

    /// Use an idle thread for a plan that need not be valued.
    fn offer(&mut self, candidate: impl FnOnce() -> Candidate) {
        self.collect();
        if self.pending < self.threads {
            self.submit(candidate());
        }
    }

    fn receive(&mut self, value: Option<f64>) {
        self.pending -= 1;
        if let Some(v) = value {
            self.best = self.best.max(v);
        }
    }

    fn collect(&mut self) {
        while let Ok(value) = self.reply.try_recv() {
            self.receive(value);
        }
    }

    /// Whether a plan gave a verified schedule.
    pub fn found(&self) -> bool {
        self.best.is_finite()
    }

    /// Wait for every submitted plan.
    pub fn finish(&mut self) -> Result<(), Error> {
        while self.pending > 0 {
            let value = self
                .reply
                .recv()
                .map_err(|_| Error::Solver("a dispatch thread ended".into()))?;
            self.receive(value);
        }
        Ok(())
    }
}

impl Drop for Dispatcher {
    fn drop(&mut self) {
        self.work.close();
    }
}

struct State {
    energy: EnergyRows,
    columns: CommandColumns,
    cost: Vec<(VarId, f64)>,
    cost_offset: f64,
    count: usize,
    dispatcher: Dispatcher,
    /// Largest bound of a complete plan that left the tree for dispatch.
    removed: f64,
    gap: f64,
    /// Whether any verified plan ends the search.
    first: bool,
    /// Currency per unit of the master's objective.
    scale: f64,
    node: (usize, usize),
    visits: usize,
    rows: usize,
}

impl State {
    /// The bound at which the search may stop.
    fn target(&self) -> f64 {
        let best = self.dispatcher.best;
        if !self.dispatcher.found() {
            f64::NEG_INFINITY
        } else if self.first {
            f64::INFINITY
        } else {
            best + self.gap * best.abs()
        }
    }

    /// Value of the energy a point stores beyond the law of one reservoir.
    fn excess(&self, store: &Store, x: impl Fn(VarId) -> f64) -> f64 {
        (x(store.energy) - store.law(x(store.volume))) * store.price / self.scale
    }

    /// Income to which the requested gap refers, at the bound of one node.
    fn income(&self, bound: f64) -> f64 {
        if self.dispatcher.best.is_finite() {
            self.dispatcher.best
        } else {
            bound
        }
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
}

/// Bounds of a column at the current node.
fn node_range(context: &ScipContext<'_>, column: VarId) -> Option<Bounds> {
    let column = context.variable(column)?.transformed()?;
    Some(Bounds::new(column.lb_local(), column.ub_local()))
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
fn add_below(
    context: &ScipContext<'_>,
    node: &Node,
    terms: &[(VarId, f64)],
    lower: f64,
    upper: f64,
) -> Result<(), SolverError> {
    let mut columns = Vec::with_capacity(terms.len());
    let mut values = Vec::with_capacity(terms.len());
    for &(v, a) in terms {
        let column = context
            .variable(v)
            .and_then(|v| v.transformed())
            .ok_or_else(|| SolverError::Backend("a column left the search".into()))?;
        columns.push(column.inner());
        values.push(a);
    }
    let count = i32::try_from(terms.len()).map_err(|e| SolverError::Backend(e.to_string()))?;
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
            lower.max(-ffi::SCIP_DEFAULT_INFINITY),
            upper.min(ffi::SCIP_DEFAULT_INFINITY),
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
        state.dispatcher.collect();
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
        if bound <= state.target() {
            return Ok(ConshdlrResult::CutOff);
        }
        let integral = state
            .columns
            .decisions()
            .all(|v| (x(v) - x(v).round()).abs() < PHYSICAL);
        if integral || state.node.1 <= CUT_ROUNDS {
            let rows = state
                .energy
                .violated(x, budget(state.gap, state.income(bound)) * state.scale);
            let mut added = !rows.is_empty();
            // Propagation may have narrowed a volume since its chord was drawn.
            let here = solver.context.native().focus_node();
            let stores = state.energy.stores.len().max(1);
            let part = budget(state.gap, state.income(bound)) / stores as f64;
            for store in &state.energy.stores {
                let excess = state.excess(store, x);
                let Some(range) = node_range(&solver.context, store.volume)
                    .filter(|r| r.max - r.min > PHYSICAL && excess > part)
                else {
                    continue;
                };
                let chord = store.chord(range.min, range.max);
                let above = chord.terms.iter().map(|&(v, a)| a * x(v)).sum::<f64>() - chord.upper;
                if above * store.price / state.scale >= CHORD_GAIN * excess {
                    state.rows += 1;
                    add_below(
                        &solver.context,
                        &here,
                        &chord.terms,
                        f64::NEG_INFINITY,
                        chord.upper,
                    )?;
                    added = true;
                }
            }
            if added {
                for row in rows {
                    state.rows += 1;
                    add(solver, state.rows, row.terms, f64::NEG_INFINITY, row.upper)?;
                }
                return Ok(ConshdlrResult::ConsAdded);
            }
        }
        let gap = bound - state.target();
        let mut widest: Option<(f64, &Store, Bounds)> = None;
        for store in &state.energy.stores {
            let excess = state.excess(store, x);
            // Excess energy too small to matter for this node's gap.
            if excess > SHARE * gap
                && widest.as_ref().is_none_or(|w| excess > w.0)
                && let Some(range) = node_range(&solver.context, store.volume)
                && range.max - range.min > PHYSICAL
            {
                widest = Some((excess, store, range));
            }
        }
        if let Some((_, store, range)) = widest {
            // Plans seen on the way are valued whether or not their node
            // still overstates the stored energy.
            if integral {
                state.dispatcher.submit(state.columns.candidate(x));
            } else {
                state.dispatcher.offer(|| state.columns.candidate(x));
            }
            let width = range.max - range.min;
            let at = x(store.volume).clamp(range.min + 0.2 * width, range.max - 0.2 * width);
            let volume = solver
                .context
                .variable(store.volume)
                .and_then(|v| v.transformed())
                .expect("the volume has a node range");
            for part in [Bounds::new(range.min, at), Bounds::new(at, range.max)] {
                let native = solver.context.native_mut();
                let child = native.create_child();
                native.set_lb_node(&child, &volume, part.min);
                native.set_ub_node(&child, &volume, part.max);
                let chord = store.chord(part.min, part.max);
                add_below(
                    &solver.context,
                    &child,
                    &chord.terms,
                    f64::NEG_INFINITY,
                    chord.upper,
                )?;
            }
            return Ok(ConshdlrResult::Branched);
        }
        if integral {
            let plan = state.columns.plan(x);
            let mut candidate = state.columns.candidate(x);
            candidate.controls.commitment.clone_from(&plan.unit_on);
            candidate.plan = plan;
            state.dispatcher.submit(candidate);
            state.removed = state.removed.max(bound);
            // Leave this plan and keep its neighbours: at least one state differs.
            let mut terms = Vec::new();
            let mut lower = 1.;
            for v in state.columns.decisions() {
                let on = x(v) > 0.5;
                terms.push((v, if on { -1. } else { 1. }));
                lower -= f64::from(on);
            }
            // The bound covers this node's volumes only, so the plan stays
            // possible elsewhere in the tree.
            state.rows += 1;
            let here = solver.context.native().focus_node();
            add_below(&solver.context, &here, &terms, lower, f64::INFINITY)?;
            return Ok(ConshdlrResult::ConsAdded);
        }
        let columns = &state.columns;
        state.dispatcher.offer(|| columns.candidate(x));
        Ok(ConshdlrResult::Feasible)
    }
}

fn linear_row(number: usize, terms: Vec<(VarId, f64)>, lower: f64, upper: f64) -> ScipLinearRow {
    ScipLinearRow {
        name: format!("law{number}"),
        coefficients: terms
            .into_iter()
            .map(|(v, a)| (ScipVarId::Original(v), a))
            .collect(),
        lower,
        upper,
        local: false,
    }
}

/// Add a row that holds for every schedule.
fn add(
    solver: &mut ScipConstraintContext<'_>,
    number: usize,
    terms: Vec<(VarId, f64)>,
    lower: f64,
    upper: f64,
) -> Result<(), SolverError> {
    solver.add_constraint(&linear_row(number, terms, lower, upper))
}

/// Search every plan. The result is an upper bound for the whole case.
#[allow(clippy::too_many_arguments)]
pub(super) fn search(
    model: &Model,
    energy: EnergyRows,
    columns: CommandColumns,
    mut dispatcher: Dispatcher,
    upper: f64,
    allowance: Duration,
    gap: f64,
    scale: f64,
    first: bool,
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
    dispatcher.collect();
    let state = State {
        energy,
        columns,
        cost,
        cost_offset,
        count: model.num_variables(),
        dispatcher,
        removed: f64::NEG_INFINITY,
        gap,
        first,
        scale,
        node: (0, 0),
        visits: 0,
        rows: 0,
    };
    let remaining = move || allowance.saturating_sub(started.elapsed()).as_secs_f64();
    if remaining() < 0.01 || upper / scale <= state.target() {
        return Ok(state.covering(upper / scale) * scale);
    }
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
            .set_real_param("limits/time", remaining())
            .map_err(|e| SolverError::Backend(format!("SCIP time limit: {e:?}")))?;
        Ok(())
    });
    let options = ScipOptions::default()
        .threads(1)
        .heuristics(ScipSetting::Off)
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
    if first && state.dispatcher.found() {
        return Ok(upper);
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
