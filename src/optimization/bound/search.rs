//! Branch and bound over on/off plans, valued by nonlinear dispatch.
//!
//! The tree branches on the units' on/off variables. Its relaxation is the
//! linear master with energy conserved through the pressure networks. At
//! every node the physics enters in four ways:
//!
//! ```text
//!   prune    bound of the node ≤ best value on the steps of the case + gap
//!   cut      add the turbine and friction laws violated by its solution,
//!            and planes around the laws over the ranges of the node, as
//!            long as they lower its bound
//!   divide   split a decision or, below a complete plan if a gap was asked
//!            for, halve the range of the volume, flow or head whose laws then
//!            take the most income from the solution
//!   value    a complete plan is worth what nonlinear dispatch, reconstruction
//!            and replay make of it, never what the relaxation estimates
//! ```
//!
//! The best value therefore always belongs to a verified schedule. The node with
//! the highest bound comes first, since only it limits the result. The bound
//! concerns the steps of the case, so a schedule that needs finer ones can be the
//! best but ends nothing.
//!
//! No approximation is refined beyond the requested gap. All laws together may
//! overstate income by a share of it, and each law by an equal part. A plan
//! leaves the tree once it breaks no law by more. Local dispatch does not prove
//! that the plan has no better flows, so the bound of its node then stays in the
//! reported upper bound.

use super::{
    Goal,
    cuts::{Cut, EnergyRows, Exclusion},
    dispatcher::{Dispatcher, Start},
    income::{UpperBound, smallest},
    local::Law,
    master::CommandColumns,
    model::Cuts,
    program::Program,
    scip::{Handled, Node, halves, narrow, set_cutoff},
};
use crate::numerics::accuracy::{GAP_SHARE, LINEAR, PHYSICAL, budget};
use crate::{Error, deadline::Deadline};
use oximo::{
    ScipOptions, ScipSetting,
    expr::extract_linear,
    prelude::*,
    scip::{
        ConshdlrResult, ScipConstraintContext, ScipConstraintHandler, ScipContext,
        ScipPluginOptions,
    },
    solver::SolverError,
    solvers::Scip,
};
use std::{
    cell::RefCell,
    collections::BTreeMap,
    rc::Rc,
    time::{Duration, Instant},
};

/// Objective values here are in units of the master's objective.
struct State {
    energy: EnergyRows,
    columns: CommandColumns,
    /// The relaxation before branching, in which plans are completed. `None`
    /// if its limits contradict each other, so that no plan exists, or if a
    /// column has no limit.
    program: Option<Program>,
    cost: Vec<(VarId, f64)>,
    cost_offset: f64,
    count: usize,
    dispatcher: Dispatcher,
    /// Largest bound of a complete plan that left the tree by [`Self::leave`].
    removed: f64,
    goal: Goal,
    /// The node visited last, and its bound before the latest rows.
    node: usize,
    cut: f64,
    /// Bound of the root before its ranges were narrowed last, for the target
    /// `narrowed_to`.
    narrowed: f64,
    narrowed_to: f64,
    /// When the root stops narrowing ranges.
    narrow_until: Instant,
}

/// The bound at which a search may stop, given the best income. The linear
/// programs hold their rows to a tolerance, so they cannot prove a schedule
/// optimal more closely than that.
fn target(best: f64, gap: f64) -> f64 {
    if best.is_finite() {
        // Slightly inside the gap, which is computed again in other units.
        best + ((1. - PHYSICAL) * gap).max(PHYSICAL) * best.abs()
    } else {
        f64::NEG_INFINITY
    }
}

impl State {
    /// The bound at which the search may stop.
    fn target(&self) -> f64 {
        target(self.dispatcher.on_case(), self.goal.gap)
    }

    /// The objective of the master at a point.
    fn value(&self, x: impl Fn(VarId) -> f64) -> f64 {
        self.cost.iter().map(|&(v, c)| c * x(v)).sum::<f64>() + self.cost_offset
    }

    /// The columns of the laws beyond which a node's solution lies by more than
    /// their part of `budget`, each with these laws.
    fn undivided(&self, node: &Node, budget: f64) -> BTreeMap<usize, Vec<&Law>> {
        let mut columns = BTreeMap::<_, Vec<_>>::new();
        let budget = budget * self.dispatcher.scale;
        for (law, _) in self.energy.exceeded(&node.region.point, budget) {
            for i in law.columns() {
                columns.entry(i).or_default().push(law);
            }
        }
        columns.retain(|&i, _| node.region.width(i) > PHYSICAL);
        columns
    }

    /// The column whose laws take the most income from a node's solution once its
    /// range is halved, or the widest if none takes any. `None` if every law is
    /// close enough. Ranges halve, so the divisions of a plan come to an end.
    fn division(&self, node: &Node, budget: f64) -> Option<usize> {
        let mut half = node.region.clone();
        let taken = self.undivided(node, budget).into_iter().map(|(i, laws)| {
            let range = half.ranges[i];
            let [low, high] = halves(range);
            half.ranges[i] = if half.point[i] < low.max { low } else { high };
            let taken: f64 = laws.iter().map(|law| law.taken(&half)).sum();
            half.ranges[i] = range;
            (i, taken)
        });
        let width = |i: usize| node.region.width(i);
        let most = taken.max_by(|a, b| {
            let widths = width(a.0).total_cmp(&width(b.0));
            a.1.total_cmp(&b.1).then(widths)
        });
        most.map(|(i, _)| i)
    }

    /// Closer rows around the laws beyond which a node's solution lies, and the
    /// tangents and planes it violates. `None` if there are none.
    fn cut(
        &self,
        solver: &mut ScipConstraintContext<'_>,
        node: &Node,
        budget: f64,
    ) -> Result<Option<Handled>, SolverError> {
        let budget = budget * self.dispatcher.scale;
        let laws = self.energy.exceeded(&node.region.point, budget);
        let closer = laws
            .into_iter()
            .filter_map(|(law, excess)| law.closer(node, excess));
        let everywhere = (self.energy).violated(|v| node.region.point[v.index()], budget);
        node.add(solver, everywhere, closer.collect())
    }

    /// Income by which the laws may be exceeded.
    fn budget(&self, bound: f64) -> f64 {
        let best = self.dispatcher.on_case();
        budget(self.goal.gap, if best.is_finite() { best } else { bound })
    }

    /// Take the complete plan of a node out of its subtree and keep its
    /// neighbours. Dispatch may have missed better flows for it, so the result
    /// stays above the bound of the node. That bound holds for the node's ranges
    /// only, so the plan stays possible elsewhere.
    fn leave(
        &mut self,
        context: &ScipContext<'_>,
        node: &Node,
        bound: f64,
    ) -> Result<Handled, SolverError> {
        self.removed = self.removed.max(bound);
        let plan = self.columns.plan(|v| node.region.point[v.index()]);
        let Exclusion(others) = self.columns.another_plan(&plan);
        node.leave(context, others)
    }

    /// Narrow the ranges at the root to those of schedules that earn more than
    /// the target. `None` if nothing changed.
    fn narrow(
        &self,
        context: &ScipContext<'_>,
        node: &Node,
        budget: f64,
    ) -> Result<Option<Handled>, SolverError> {
        let columns = self.undivided(node, budget).into_keys();
        let income = Cut {
            terms: self.cost.iter().map(|&(v, c)| (v, -c)).collect(),
            upper: self.cost_offset - self.target(),
        };
        narrow(context, columns, &income, self.narrow_until)
    }

    fn visit(&mut self, solver: &mut ScipConstraintContext<'_>) -> Result<Handled, SolverError> {
        let node = Node::visited(&solver.context, self.count)?;
        let x = |v: VarId| node.region.point[v.index()];
        let (bound, target) = (self.value(x), self.target());
        if target.is_finite() {
            set_cutoff(&solver.context, target)?;
        }
        if bound <= target {
            return Ok(node.cut_off());
        }

        // Rows and narrower ranges pay as long as they lower the bound by more
        // than the laws may overstate it.
        let budget = self.budget(bound);
        if self.node != node.number() {
            (self.node, self.cut) = (node.number(), f64::INFINITY);
        }
        if self.cut - bound > budget {
            self.cut = bound;
            if let Some(handled) = self.cut(solver, &node, budget)? {
                return Ok(handled);
            }
        }

        // Plans seen on the way are valued whether or not their node still
        // overstates the stored energy.
        let undecided = node.decide(self.columns.decisions());
        if undecided.is_none() {
            self.dispatcher.submit(self.columns.exact(x));
        } else if let Some(program) = &self.program
            && self.dispatcher.idle()
        {
            let (program, point) = (program.clone(), node.region.point.clone());
            self.dispatcher.plan_near(Start { program, point });
        }
        if self.narrowed_to < target {
            (self.narrowed_to, self.narrowed) = (target, f64::INFINITY);
        }
        if node.is_root()
            && self.narrowed - bound > budget
            && Instant::now() < self.narrow_until
            && target.is_finite()
        {
            (self.narrowed, self.cut) = (bound, f64::INFINITY);
            if let Some(handled) = self.narrow(&solver.context, &node, budget)? {
                return Ok(handled);
            }
        }
        if let Some(handled) = undecided {
            return Ok(handled);
        }
        // The result is no closer than the bound of a plan that left the tree.
        if self.goal.tighten
            && bound > self.removed
            && let Some(column) = self.division(&node, budget)
        {
            return node.halve(&mut solver.context, column);
        }
        self.leave(&solver.context, &node, bound)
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
        Ok(self.0.borrow_mut().visit(solver)?.into())
    }
}

/// Equal units start in one fixed order, and so do equal pipes.
pub(super) fn order_equal_units(model: &Model, columns: &CommandColumns) {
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
pub(super) fn search(
    cuts: Cuts<'_>,
    columns: CommandColumns,
    dispatcher: Dispatcher,
    upper: Option<UpperBound>,
    deadline: Deadline,
) -> Result<UpperBound, Error> {
    let Cuts {
        model,
        implied_upper,
        energy,
        income: objective,
        goal,
        ..
    } = cuts;
    let program = Program::new(model, implied_upper, GAP_SHARE * budget(goal.gap, 1.));
    let (cost, cost_offset) = {
        let arena = model.arena();
        let income = model
            .try_objective()
            .map_err(|e| Error::Model(e.to_string()))?;
        let linear = extract_linear(&arena, income.expr)
            .ok_or_else(|| Error::Model("the commitment objective must be linear".into()))?;
        (linear.coeffs.to_vec(), linear.constant)
    };
    let state = State {
        energy,
        columns,
        program,
        cost,
        cost_offset,
        count: model.num_variables(),
        dispatcher,
        removed: f64::NEG_INFINITY,
        goal,
        node: 0,
        cut: f64::INFINITY,
        narrowed: f64::INFINITY,
        narrowed_to: f64::NEG_INFINITY,
        // The tree needs time as well, so the root takes at most half.
        narrow_until: Instant::now() + Duration::from_secs_f64(deadline.remaining() / 2.),
    };
    let reached = |upper: UpperBound| upper.income() / objective.unit <= state.target();
    if deadline.remaining() < 0.01 || upper.is_some_and(reached) {
        return upper.ok_or(Error::TimeLimit);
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
    let options = ScipOptions::default()
        .threads(1)
        // A solution of the relaxation is not a schedule.
        .heuristics(ScipSetting::Off)
        .separating(ScipSetting::Off)
        .bool_param("misc/catchctrlc", false)
        // The handler's laws are unknown to SCIP's presolver, so it may
        // not discard solutions on grounds of optimality.
        .bool_param("misc/allowstrongdualreds", false)
        .bool_param("misc/allowweakdualreds", false)
        .int_param("presolving/maxrestarts", 0)
        .bool_param("propagating/redcost/continuous", true)
        // Keep the ranges of volumes, flows and heads readable at every node.
        .bool_param("presolving/donotaggr", true)
        .bool_param("presolving/donotmultaggr", true)
        // This presolver substitutes volumes in spite of the two settings above.
        .int_param("presolving/milp/maxrounds", 0)
        // Always go on with the highest bound.
        .int_param("nodeselection/bfs/stdpriority", 1_000_000)
        .int_param("nodeselection/bfs/maxplungedepth", 0)
        // Flows start dispatch at the replay's limits, not beyond them.
        .real_param("numerics/feastol", LINEAR)
        .int_param("timing/clocktype", 2);
    let result = solver
        .solve(model, &options)
        .map_err(|e| Error::Solver(e.to_string()))?;
    let state = &mut *state.borrow_mut();
    let open = match result.best_bound {
        Some(b) if b.is_finite() => b,
        _ if matches!(result.termination, TerminationStatus::Infeasible) => f64::NEG_INFINITY,
        _ => f64::INFINITY,
    };
    let open = open.max(state.removed);
    // Plans still in work can close what is left of the gap. If the steps of the
    // case allow no plan, dispatch may still find a schedule on finer ones.
    let closed = |best: f64| best.is_finite() && open <= target(best, goal.gap);
    state.dispatcher.finish(closed)?;
    let tree = objective.bound(open.max(state.target()));
    if open == f64::NEG_INFINITY && tree.is_none() {
        return Err(Error::Infeasible(
            "limits, water balances and operating ranges contradict each other".into(),
        ));
    }
    smallest(tree, upper).ok_or_else(|| {
        if deadline.remaining() < 0.01 {
            Error::TimeLimit
        } else {
            Error::NoSolution("the search found no upper bound".into())
        }
    })
}
