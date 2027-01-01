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
//!            for, halve the range of a volume, flow or head of the law that
//!            errs by most income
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
//! overstate income by a share of it, and each law by an equal part. An error
//! can be worth more than that through a limit, so if the bound of a plan is still
//! too high then, its errors are reduced as far as accuracy allows. It leaves the
//! tree after that, or at once if no gap was asked for or if another left with a
//! bound as high. Local dispatch does not prove that the
//! plan has no better flows, so the bound of its node then stays in the reported
//! upper bound.

use super::{
    Goal,
    cuts::{EnergyRows, Exclusion, Inequality},
    dispatcher::{Dispatcher, Start, Value},
    income::{CaseIncome, Objective, UpperBound, smallest},
    local::Law,
    master::CommandColumns,
    model::Cuts,
    program::Program,
    scip::{Handled, Node, halves, narrow, set_cutoff},
};
use crate::numerics::accuracy::{LINEAR, PHYSICAL};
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
    collections::BTreeSet,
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
    /// Largest bound of anything that left the tree: targets at which nodes were cut
    /// off, and complete plans.
    removed: f64,
    goal: Goal,
    objective: Objective,
    /// Rows added to one node.
    cutting: Rounds<usize>,
    /// Ranges narrowed at the root for one target.
    narrowing: Rounds<f64>,
    /// When the root stops narrowing ranges.
    narrow_until: Instant,
}

/// Steps that lower a bound one after the other, all at one node or for one target.
struct Rounds<K> {
    of: Option<K>,
    last: f64,
}

impl<K: PartialEq> Rounds<K> {
    const NONE: Self = Self {
        of: None,
        last: f64::INFINITY,
    };

    /// Whether to take another step at `bound`: if it is the first one for `of`, or
    /// if the last one lowered the bound by more than `least`.
    fn another(&mut self, of: K, bound: f64, least: f64) -> bool {
        if self.of.as_ref() != Some(&of) {
            *self = Self {
                of: Some(of),
                ..Self::NONE
            };
        }
        let pays = self.last - bound > least;
        if pays {
            self.last = bound;
        }
        pays
    }
}

impl State {
    /// The bound at which the search may stop with these incomes.
    fn target(&self, best: Value) -> Option<f64> {
        let enough = best.on_case.map(|v| self.goal.enough(v));
        enough.map(|income| self.objective.reaching(income))
    }

    /// The objective of the master at a point.
    fn value(&self, x: impl Fn(VarId) -> f64) -> f64 {
        self.cost.iter().map(|&(v, c)| c * x(v)).sum::<f64>() + self.cost_offset
    }

    /// The laws beyond which a node's solution lies by more than their part of `budget`.
    fn exceeded<'a>(&'a self, node: &'a Node, budget: f64) -> impl Iterator<Item = &'a dyn Law> {
        let laws = self.energy.exceeded(&node.region.point, budget);
        laws.map(|(law, _)| law)
    }

    /// The column to divide: one of the law that errs by most income, so that every law
    /// has its turn. Of its columns we take the one that, once halved around the solution,
    /// lets the planes of all laws take the most income from it. If none takes more than the
    /// `budget` that the laws may err by, one halving tells nothing, and we compare two,
    /// then three. `None` if every law is close enough. Ranges halve, so the divisions of a
    /// plan come to an end.
    fn division(&self, node: &Node, budget: f64) -> Option<usize> {
        let point = &node.region.point;
        let laws: Vec<_> = self.exceeded(node, budget).collect();
        let errors = laws.iter().filter_map(|law| {
            let columns = divisible(node, law.columns());
            (!columns.is_empty()).then(|| (law.error(point), columns))
        });
        let (_, columns) = errors.max_by(|(a, _), (b, _)| a.total_cmp(b))?;
        let widest = |&a: &usize, &b: &usize| node.region.width(a).total_cmp(&node.region.width(b));
        let widest = columns.iter().copied().max_by(widest);
        let mut parts: Vec<_> = columns.iter().map(|&i| (i, node.region.clone())).collect();
        loop {
            parts.retain(|(i, part)| part.width(*i) > PHYSICAL);
            let gains = parts.iter_mut().map(|(i, part)| {
                let [low, high] = halves(part.ranges[*i]);
                part.ranges[*i] = if point[*i] < low.max { low } else { high };
                let of = laws.iter().filter(|law| law.columns().contains(i));
                (*i, of.map(|law| law.taken(part)).sum::<f64>())
            });
            match gains.max_by(|(_, a), (_, b)| a.total_cmp(b)) {
                Some((_, gain)) if gain <= budget => (),
                Some((i, _)) => return Some(i),
                None => return widest,
            }
        }
    }

    /// Closer rows around the laws beyond which a node's solution lies, and the
    /// tangents and planes it violates. `None` if there are none.
    fn cut(
        &self,
        solver: &mut ScipConstraintContext<'_>,
        node: &Node,
        budget: f64,
    ) -> Result<Option<Handled>, SolverError> {
        let point = &node.region.point;
        let (everywhere, here) = self.energy.violated(point, Some(node), budget);
        node.add(solver, everywhere, here)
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
        (budget, target): (f64, f64),
    ) -> Result<Option<Handled>, SolverError> {
        let columns = self.exceeded(node, budget).flat_map(|law| law.columns());
        let columns = divisible(node, columns).into_iter();
        let income = Inequality {
            terms: self.cost.iter().map(|&(v, c)| (v, -c)).collect(),
            upper: self.cost_offset - target,
        };
        narrow(context, columns, &income, self.narrow_until)
    }

    fn visit(&mut self, solver: &mut ScipConstraintContext<'_>) -> Result<Handled, SolverError> {
        let node = Node::visited(&solver.context, self.count)?;
        let x = |v: VarId| node.region.point[v.index()];
        let best = self.dispatcher.found();
        let (bound, target) = (self.value(x), self.target(best));
        if let Some(target) = target {
            self.removed = self.removed.max(target);
            if bound <= target {
                return Ok(node.cut_off());
            }
            // SCIP cuts off nodes there as well.
            set_cutoff(&solver.context, target)?;
        }

        // Rows and narrower ranges pay as long as they lower the bound by more
        // than the laws may overstate it.
        let unit = self.objective.unit;
        let income = best.on_case.map_or(bound * unit, CaseIncome::income);
        let budget = self.goal.gap.budget(income);
        let least = budget / unit;
        let undecided = node.decide(self.columns.decisions());
        // The result is no closer than the bound of a plan that left the tree.
        let divides = undecided.is_none() && self.goal.tighten && bound > self.removed;
        // An error can be worth more than its energy, through a limit. Once none exceeds
        // its part and the bound still does not do, all of them count.
        let settled = divides && self.exceeded(&node, budget).next().is_none();
        let budget = if settled { 0. } else { budget };
        if (self.cutting).another(node.number(), bound, least)
            && let Some(handled) = self.cut(solver, &node, budget)?
        {
            return Ok(handled);
        }

        // Plans seen on the way are valued whether or not their node still
        // overstates the stored energy.
        if undecided.is_none() {
            let candidate = self.columns.exact(x);
            // All errors together may not explain why the plan promises more than the best
            // schedule. Then its last dispatch missed better flows, and these are close.
            let promises =
                |target: f64| (bound - target) * unit > self.energy.error(&node.region.point);
            if target.is_some_and(promises) && self.dispatcher.idle() {
                self.dispatcher.forget(&candidate.plan);
            }
            self.dispatcher.submit(candidate);
        } else if let Some(program) = &self.program
            && self.dispatcher.idle()
        {
            let (program, point) = (program.clone(), node.region.point.clone());
            self.dispatcher.plan_near(Start { program, point });
        }
        if let Some(target) = target
            && node.is_root()
            && Instant::now() < self.narrow_until
            && (self.narrowing).another(target, bound, least)
        {
            self.cutting = Rounds::NONE;
            if let Some(handled) = self.narrow(&solver.context, &node, (budget, target))? {
                return Ok(handled);
            }
        }
        if let Some(handled) = undecided {
            return Ok(handled);
        }
        if divides && let Some(column) = self.division(&node, budget) {
            return node.halve(&mut solver.context, column);
        }
        self.leave(&solver.context, &node, bound)
    }
}

/// The columns whose range a node can still divide.
fn divisible(node: &Node, columns: impl IntoIterator<Item = usize>) -> BTreeSet<usize> {
    let columns = columns.into_iter();
    columns
        .filter(|&i| node.region.width(i) > PHYSICAL)
        .collect()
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
    let finest = cuts.finest();
    let Cuts {
        model,
        implied_upper,
        energy,
        income: objective,
        goal,
        ..
    } = cuts;
    let program = Program::new(model, implied_upper, finest);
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
        objective: *objective,
        cutting: Rounds::NONE,
        narrowing: Rounds::NONE,
        // The tree needs time as well, so the root takes at most half.
        narrow_until: Instant::now() + Duration::from_secs_f64(deadline.remaining() / 2.),
    };
    let best = state.dispatcher.found().on_case;
    if deadline.check().is_err() || upper.is_some_and(|upper| goal.reached(upper, best)) {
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
        // The ranges that decide how close the laws are belong to continuous columns.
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
    let closed = |best| state.target(best).is_some_and(|target| open <= target);
    state.dispatcher.finish(closed)?;
    let tree = objective.bound(open);
    if open == f64::NEG_INFINITY && tree.is_none() {
        return Err(Error::Infeasible(
            "limits, water balances and operating ranges contradict each other".into(),
        ));
    }
    smallest(tree, upper).ok_or_else(|| {
        if deadline.check().is_err() {
            Error::TimeLimit
        } else {
            Error::NoSolution("the search found no upper bound".into())
        }
    })
}
