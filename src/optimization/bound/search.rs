//! Branch and bound over on/off plans, valued by nonlinear dispatch.
//!
//! The tree branches on the units' on/off variables. Its relaxation is the
//! linear master with energy conserved through the pressure networks. At
//! every node the physics enters in four ways:
//!
//! ```text
//!   prune    bound of the node ≤ best dispatched value + tolerance
//!   cut      add the turbine and friction laws violated by its solution,
//!            and planes around the laws over the ranges of the node
//!   divide   split the range of a volume, flow or head whose law is
//!            overstated the most, also below a complete plan
//!   value    a complete plan is worth what nonlinear dispatch, reconstruction
//!            and replay make of it, never what the relaxation estimates
//! ```
//!
//! The best value therefore always belongs to a verified schedule. A plan
//! leaves the tree once the laws explain too little of its gap for a division
//! to pay. Local dispatch does not prove that the plan has no better flows, so
//! the bound of its node then stays in the reported upper bound.

use super::{
    cuts::{Cut, EnergyRows, Exclusion},
    dispatcher::{Dispatcher, Start},
    income::{Objective, UpperBound, smallest},
    local::{Division, Law},
    master::CommandColumns,
    program::Program,
    scip::{Node, add_everywhere, multipliers, narrow, set_cutoff},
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
    rc::Rc,
    time::{Duration, Instant},
};

/// Share of a law's excess that a closer row must remove to be added.
const CUT_GAIN: f64 = 0.2;
/// Share of the income from all excesses, and of the income that the requested gap
/// allows, below which a law is left alone.
const LEAST_LOSS: f64 = 1e-3;
/// Share of the income from an excess that counts without a binding row.
const UNPRICED: f64 = 0.1;
/// Least share of a complete plan's gap that the laws must explain for a
/// division. The rest comes from laws outside the tree.
const EXPLAINED: f64 = 0.25;
/// Share of the time in which the root may narrow the ranges of flows, heads
/// and volumes.
const NARROWING: f64 = 0.4;
/// Mean share by which these ranges must shrink for another round.
const LEAST_SHRINK: f64 = 0.02;
/// Rounds of cuts at one node before branching.
const CUT_ROUNDS: usize = 4;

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
    /// Gap relative to the best verified value at which to stop.
    gap: f64,
    /// The node visited last and how often its relaxation was solved.
    node: usize,
    rounds: usize,
    /// Income that the row "income" demands.
    demanded: f64,
    /// When the root stops narrowing ranges.
    narrow_until: Instant,
}

/// The bound at which a search may stop, given the best income.
fn target(best: f64, gap: f64) -> f64 {
    if best.is_finite() {
        // Slightly inside the gap, which is computed again in other units.
        best + (1. - PHYSICAL) * gap * best.abs()
    } else {
        f64::NEG_INFINITY
    }
}

impl State {
    /// The bound at which the search may stop.
    fn target(&self) -> f64 {
        target(self.dispatcher.best, self.gap)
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

    /// Add closer rows around the laws beyond which a node's solution lies, and
    /// the tangents and planes it violates. Returns whether any was added.
    fn cut(
        &self,
        solver: &mut ScipConstraintContext<'_>,
        node: &Node,
        bound: f64,
    ) -> Result<bool, SolverError> {
        let mut added = false;
        let laws = self.exceeded(&node.point);
        let budget = self.budget(bound);
        let total: f64 = laws.iter().map(|l| l.income).sum();
        for Exceeded {
            law,
            excess,
            income,
        } in laws
        {
            if income < LEAST_LOSS * total.max(budget / GAP_SHARE) {
                continue;
            }
            if let Some(row) = self.energy.closer(law, node)
                && row.excess(|v| node.point[v.index()]) >= (CUT_GAIN * excess).max(PHYSICAL)
            {
                row.add(&solver.context)?;
                added = true;
            }
        }
        let x = |v: VarId| node.point[v.index()];
        for row in self.energy.violated(x, budget * self.dispatcher.scale) {
            add_everywhere(solver, row, "law")?;
            added = true;
        }
        Ok(added)
    }

    /// Income by which the laws may be exceeded.
    fn budget(&self, bound: f64) -> f64 {
        let best = self.dispatcher.best;
        budget(self.gap, if best.is_finite() { best } else { bound })
    }

    /// Every law beyond which a point lies.
    fn exceeded(&self, point: &[f64]) -> Vec<Exceeded> {
        let laws = self.energy.laws().map(|law| {
            let excess = self.energy.excess(law, point);
            let income = excess * self.energy.income(law, point) / self.dispatcher.scale;
            Exceeded {
                law,
                excess,
                income,
            }
        });
        laws.filter(|l| l.income > 0.).collect()
    }

    /// The range to divide first, or `None` if the laws are worth next to
    /// nothing or explain too little of the gap of a complete plan.
    ///
    /// A law matters as much as the linear program would lose if its rows met
    /// it: its excess times their multipliers. Rows that do not bind yet may do
    /// so after a division, so a share of the income counts too.
    fn division(
        &self,
        context: &ScipContext<'_>,
        node: &Node,
        bound: f64,
        complete: bool,
    ) -> Option<Division> {
        // The result is no closer than the bound of a plan that left the tree.
        if bound <= self.removed {
            return None;
        }
        let gap = bound - self.target();
        let multipliers = multipliers(context);
        let mut laws = self.exceeded(&node.point);
        for l in &mut laws {
            let priced = multipliers.get(&l.law).map_or(0., |price| price * l.excess);
            l.income = priced + UNPRICED * l.income;
        }
        let total: f64 = laws.iter().map(|l| l.income).sum();
        // Next to the target, excesses worth nearly nothing would still explain
        // the gap of a node, and dividing would go on for long.
        let least = LEAST_LOSS * self.budget(bound) / GAP_SHARE;
        if total < least || complete && total < EXPLAINED * gap {
            return None;
        }
        // A complete plan leaves nothing else to decide.
        let share = if complete { LEAST_LOSS } else { 1. };
        laws.retain(|l| l.income > share * GAP_SHARE * gap);
        laws.sort_by(|a, b| b.income.total_cmp(&a.income));
        laws.iter().find_map(|l| self.energy.division(l.law, node))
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
    ) -> Result<(), SolverError> {
        self.removed = self.removed.max(bound);
        let plan = self.columns.plan(|v| node.point[v.index()]);
        let Exclusion(others) = self.columns.another_plan(&plan);
        node.confine(others, "plan".into()).add(context)
    }

    /// Narrow the ranges at the root to those of schedules that earn more than
    /// the target. The first call at a new target demands that income by a row.
    /// The next one, with the linear program solved again, narrows the ranges.
    fn narrow(
        &mut self,
        solver: &mut ScipConstraintContext<'_>,
    ) -> Result<ConshdlrResult, SolverError> {
        if self.demanded < self.target() {
            self.demanded = self.target();
            // It cuts off schedules below the target, under which no result falls.
            let income = Cut {
                terms: self.cost.iter().map(|&(v, c)| (v, -c)).collect(),
                upper: self.cost_offset - self.demanded,
            };
            add_everywhere(solver, income, "income")?;
            return Ok(ConshdlrResult::ConsAdded);
        }
        let columns = self.energy.ranged();
        let shrunk = narrow(&solver.context, &columns, LEAST_SHRINK, self.narrow_until)?;
        self.rounds = 0;
        Ok(match shrunk {
            None => ConshdlrResult::CutOff,
            Some(share) => {
                if share <= LEAST_SHRINK {
                    self.narrow_until = Instant::now();
                }
                ConshdlrResult::ReducedDom
            }
        })
    }
}

/// A law beyond which a point lies.
struct Exceeded {
    law: Law,
    /// In units of the law's rows.
    excess: f64,
    /// What the excess is worth, in units of the objective.
    income: f64,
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
        let node = Node::visited(&solver.context, state.count)?;
        let x = |v: VarId| node.point[v.index()];
        let bound = state.value(x);
        if state.dispatcher.found() {
            set_cutoff(&solver.context, state.target())?;
        }
        if bound <= state.target() {
            return Ok(ConshdlrResult::CutOff);
        }

        if state.node != node.number() {
            (state.node, state.rounds) = (node.number(), 0);
        }
        state.rounds += 1;
        let integral = state.whole(x);
        if (integral || state.rounds <= CUT_ROUNDS) && state.cut(solver, &node, bound)? {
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
        } else if let Some(program) = program
            && dispatcher.idle()
        {
            let (program, point) = (program.clone(), node.point.clone());
            dispatcher.plan_near(Start { program, point });
        }
        if node.is_root() && state.dispatcher.found() && Instant::now() < state.narrow_until {
            return state.narrow(solver);
        }
        if let Some(division) = state.division(&solver.context, &node, bound, integral) {
            node.divide(&mut solver.context, &state.energy, division)?;
            return Ok(ConshdlrResult::Branched);
        }
        if integral {
            state.leave(&solver.context, &node, bound)?;
            return Ok(ConshdlrResult::ConsAdded);
        }
        Ok(ConshdlrResult::Feasible)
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
#[allow(clippy::too_many_arguments)]
pub(super) fn search(
    model: &Model,
    energy: EnergyRows,
    columns: CommandColumns,
    program: Option<Program>,
    mut dispatcher: Dispatcher,
    objective: &Objective,
    upper: Option<UpperBound>,
    deadline: Deadline,
    gap: f64,
) -> Result<UpperBound, Error> {
    let (cost, cost_offset) = {
        let arena = model.arena();
        let income = model
            .try_objective()
            .map_err(|e| Error::Model(e.to_string()))?;
        let linear = extract_linear(&arena, income.expr)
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
        demanded: f64::NEG_INFINITY,
        narrow_until: Instant::now() + Duration::from_secs_f64(deadline.remaining() * NARROWING),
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
    let open = match result.best_bound {
        Some(b) if b.is_finite() => b,
        _ if matches!(result.termination, TerminationStatus::Infeasible) => f64::NEG_INFINITY,
        _ => f64::INFINITY,
    };
    let open = open.max(state.removed);
    // Plans still in work can close what is left of the gap.
    let gap = state.gap;
    state.dispatcher.finish(|best| open <= target(best, gap))?;
    // The linear programs hold their rows to a tolerance, so they cannot prove
    // a schedule optimal more closely than that.
    let best = state.dispatcher.best;
    let resolved = if state.dispatcher.found() {
        best + PHYSICAL * best.abs()
    } else if open == f64::NEG_INFINITY {
        return Err(Error::Infeasible(
            "limits, water balances and operating ranges contradict each other".into(),
        ));
    } else {
        best
    };
    let tree = objective.bound(open.max(state.target()).max(resolved));
    smallest(tree, upper).ok_or_else(|| {
        if deadline.remaining() < 0.01 {
            Error::TimeLimit
        } else {
            Error::NoSolution("the search found no upper bound".into())
        }
    })
}
