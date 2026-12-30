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
//! leaves the tree once dispatched, but local dispatch does not prove that
//! the plan has no better flows: the bound of its node stays in the reported
//! upper bound.

use super::{
    cuts::{Cut, EnergyRows, Store},
    dispatcher::Dispatcher,
    local::{Affine, Division, divide as divide_law},
    master::CommandColumns,
    program::Program,
};
use crate::hydraulics::physics::WATER_WEIGHT;
use crate::numerics::accuracy::{GAP_SHARE, LINEAR, PHYSICAL, budget};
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
    /// Largest bound of a complete plan that left the tree for dispatch.
    removed: f64,
    /// Gap relative to the best verified value at which to stop.
    gap: f64,
    /// The node visited last and how often its relaxation was solved.
    node: usize,
    rounds: usize,
    /// Income that the linear program must exceed, and when to stop narrowing.
    limited: f64,
    narrow_until: Instant,
}

impl State {
    /// The bound at which the search may stop.
    fn target(&self) -> f64 {
        let best = self.dispatcher.best;
        if !self.dispatcher.found() {
            f64::NEG_INFINITY
        } else {
            // Slightly inside the gap, which is computed again in other units.
            best + (1. - PHYSICAL) * self.gap * best.abs()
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
        for (i, store) in self.energy.stores.iter().enumerate() {
            let excess = self.excess(store, &x);
            if excess <= part {
                continue;
            }
            // Propagation may have narrowed a volume since its chord was drawn.
            if let Some(range) = node_range(&solver.context, store.volume) {
                let chord = store.chord(range.min, range.max);
                if chord.excess(&x) * store.price / self.dispatcher.scale >= CHORD_GAIN * excess {
                    add_below(&solver.context, &here, &chord, &format!("s{i}_1"))?;
                    added = true;
                }
            }
        }
        let laws = self.laws(&x);
        let total: f64 = laws.iter().map(|l| l.0).sum();
        let column = |v: VarId| node_bounds(&solver.context, v);
        for &(excess, law) in &laws {
            if excess < (1e-3 * total).max(1e-2 * budget) {
                continue;
            }
            let Some(plane) = self.plane(law, &x, &column) else {
                continue;
            };
            if plane.excess(&x) * self.plane_worth(law, &x) >= CHORD_GAIN * excess {
                let name = match law {
                    Law::Product(i) => format!("p{i}_2"),
                    _ => "unit".into(),
                };
                add_below(&solver.context, &here, &plane, &name)?;
                added = true;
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

    /// Every law beyond which a point lies, with the income that this is worth
    /// in units of the objective.
    fn laws(&self, x: &impl Fn(VarId) -> f64) -> Vec<(f64, Law)> {
        let e = &self.energy;
        let worth = |t: usize| e.price_at(t) * e.hours[t] / self.dispatcher.scale;
        let stores = (0..e.stores.len()).map(|i| {
            (
                self.excess(&e.stores[i], x) * e.stores[i].gain / e.stores[i].price,
                Law::Store(i),
            )
        });
        let products = e.products.iter().enumerate();
        let products =
            products.map(|(i, p)| (p.excess(x) * WATER_WEIGHT * worth(p.t), Law::Product(i)));
        let units = (0..e.units.len()).flat_map(|g| (0..e.hours.len()).map(move |t| (g, t)));
        let units = units.filter_map(|(g, t)| {
            let unit = e.units[g].as_ref()?;
            Some((e.unit_excess(unit, t, x) * worth(t), Law::Unit(g, t)))
        });
        let drops = e.drops.iter().enumerate();
        let drops = drops.map(|(i, d)| (d.excess(x) * WATER_WEIGHT * worth(d.t), Law::Drop(i)));
        stores
            .chain(products)
            .chain(units)
            .chain(drops)
            .filter(|l| l.0 > 0.)
            .collect()
    }

    /// Highest income from one unit by which a point exceeds the plane of a law.
    fn plane_worth(&self, law: Law, x: &impl Fn(VarId) -> f64) -> f64 {
        let e = &self.energy;
        let worth = |t: usize| e.price_at(t) * e.hours[t] / self.dispatcher.scale;
        match law {
            Law::Store(_) => 0.,
            Law::Product(i) => e.energy_scale * WATER_WEIGHT * worth(e.products[i].t),
            Law::Drop(i) => {
                let drop = &e.drops[i];
                let scale = e.energy_scale / e.flow_scale;
                scale * drop.flux(x) * WATER_WEIGHT * worth(drop.t)
            }
            Law::Unit(g, t) => e.units[g].as_ref().map_or(0., |u| u.power_scale * worth(t)),
        }
    }

    /// Laws worth a division of their ranges, the one that matters most first.
    ///
    /// A law matters as much as the linear program would lose if its planes
    /// met it: its overstatement times the multipliers of its rows.
    fn overstated(
        &self,
        context: &ScipContext<'_>,
        x: &impl Fn(VarId) -> f64,
        gap: f64,
        integral: bool,
    ) -> Vec<(f64, Law)> {
        let e = &self.energy;
        let (products, stores) = multipliers(context, e);
        let mut laws = self.laws(x);
        for (worth, law) in &mut laws {
            let priced = match *law {
                Law::Store(i) => {
                    let store = &e.stores[i];
                    self.excess(store, x) * self.dispatcher.scale / store.price * stores[i]
                }
                Law::Product(i) => e.products[i].excess(x) * products[i] / e.energy_scale,
                Law::Unit(..) => *worth,
                Law::Drop(_) => 0.,
            };
            // A law whose rows do not bind yet may do so after a division.
            *worth = priced + 0.1 * *worth;
        }
        let total: f64 = laws.iter().map(|l| l.0).sum();
        if integral && total < EXPLAINED * gap {
            return Vec::new();
        }
        // A complete plan leaves nothing else to decide.
        let least = if integral { 1e-3 } else { 1. } * GAP_SHARE * gap;
        laws.retain(|l| l.0 > least);
        laws.sort_by(|a, b| b.0.total_cmp(&a.0));
        laws
    }

    /// Narrow the ranges at the root to those of schedules that earn more than
    /// the target.
    fn narrow(
        &mut self,
        solver: &mut ScipConstraintContext<'_>,
    ) -> Result<ConshdlrResult, SolverError> {
        if self.limited < self.target() {
            self.limited = self.target();
            let terms = self.cost.iter();
            solver.add_constraint(&ScipLinearRow {
                name: "income".into(),
                coefficients: terms.map(|&(v, c)| (ScipVarId::Original(v), c)).collect(),
                lower: self.limited - self.cost_offset,
                upper: f64::INFINITY,
                local: false,
            })?;
            return Ok(ConshdlrResult::ConsAdded);
        }
        let shrunk = narrow(&solver.context, &self.energy.ranged(), self.narrow_until)?;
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

    /// A closer plane for a law over the ranges of the node.
    fn plane(
        &self,
        law: Law,
        x: &impl Fn(VarId) -> f64,
        column: &impl Fn(VarId) -> Option<Bounds>,
    ) -> Option<Cut> {
        let e = &self.energy;
        match law {
            Law::Store(_) => None,
            Law::Product(i) => e.products[i].plane(x, column, e.energy_scale),
            Law::Drop(i) => e.drops[i].line(x, column, e.energy_scale / e.flow_scale),
            Law::Unit(g, t) => e.unit_plane(e.units[g].as_ref()?, t, x, column, 0.),
        }
    }

    /// The range to divide so that the planes of a law come closer.
    fn division(
        &self,
        law: Law,
        x: &impl Fn(VarId) -> f64,
        column: &impl Fn(VarId) -> Option<Bounds>,
    ) -> Option<Division> {
        let e = &self.energy;
        match law {
            Law::Store(i) => {
                let (column, range) = (e.stores[i].volume, column(e.stores[i].volume)?);
                (range.max - range.min > PHYSICAL).then_some(Division { column, range })
            }
            Law::Product(i) => e.products[i].division(x, column),
            Law::Drop(i) => e.drops[i].division(column),
            Law::Unit(g, t) => {
                let step = e.units[g].as_ref()?.steps[t].as_ref()?;
                let flow = Affine {
                    terms: vec![(step.flow, e.flow_scale)],
                    constant: 0.,
                };
                divide_law(
                    &flow,
                    Bounds::new(0., step.reach.flow.max),
                    &step.source,
                    x,
                    column,
                )
            }
        }
    }
}

/// A law of the energy account at one place and step.
#[derive(Clone, Copy, Debug)]
enum Law {
    Store(usize),
    Product(usize),
    Unit(usize, usize),
    Drop(usize),
}

/// Bounds of a column at the current node.
fn node_bounds(context: &ScipContext<'_>, column: VarId) -> Option<Bounds> {
    let column = context.variable(column)?.transformed()?;
    Some(Bounds::new(column.lb_local(), column.ub_local()))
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
fn add_below(
    context: &ScipContext<'_>,
    node: &Node,
    law: &Cut,
    name: &str,
) -> Result<(), SolverError> {
    let name = std::ffi::CString::new(name).expect("a name without zeros");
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
            name.as_ptr(),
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

/// Income per unit of each product's scaled flux and of each stored energy
/// that the planes of the law withhold in the linear program of the node.
fn multipliers(context: &ScipContext<'_>, energy: &EnergyRows) -> (Vec<f64>, Vec<f64>) {
    let mut products = vec![0.; energy.products.len()];
    let mut stores = vec![0.; energy.stores.len()];
    let scip = context.native().scip_ptr();
    // SAFETY: `scip` is at a node with a solved linear program, whose rows and
    // names it owns for the duration of this call.
    unsafe {
        let count = usize::try_from(ffi::SCIPgetNLPRows(scip)).unwrap_or(0);
        for &row in std::slice::from_raw_parts(ffi::SCIPgetLPRows(scip), count) {
            let price = ffi::SCIProwGetDualsol(row).abs();
            if price == 0. || !price.is_finite() || price > 1e50 {
                continue;
            }
            let name = std::ffi::CStr::from_ptr(ffi::SCIProwGetName(row)).to_bytes();
            let list = match name.first() {
                Some(b'p') => &mut products,
                Some(b's') => &mut stores,
                _ => continue,
            };
            let index = std::str::from_utf8(&name[1..])
                .ok()
                .and_then(|n| n.split('_').next()?.parse::<usize>().ok());
            if let Some(sum) = index.and_then(|i| list.get_mut(i)) {
                *sum += price;
            }
        }
    }
    (products, stores)
}

/// Tell SCIP the bound at which a node may be dropped, so that its reduced
/// costs narrow the ranges of what remains.
fn announce(context: &ScipContext<'_>, target: f64) -> Result<(), SolverError> {
    let scip = context.native().scip_ptr();
    // SAFETY: `scip` is being solved.
    unsafe {
        let cutoff = ffi::SCIPtransformObj(scip, target);
        if cutoff < ffi::SCIPgetCutoffbound(scip) {
            native_call(ffi::SCIPupdateCutoffbound(scip, cutoff))?;
        }
    }
    Ok(())
}

/// Narrow the range of each column to its least and greatest value in the
/// linear program of the node. Returns the mean share by which they shrink,
/// or `None` if no point is left.
fn narrow(
    context: &ScipContext<'_>,
    columns: &[VarId],
    end: Instant,
) -> Result<Option<f64>, SolverError> {
    let scip = context.native().scip_ptr();
    // Columns from all over the case come first, as a sample.
    let sample = (columns.len() / 16).max(8);
    let stride = columns.len().div_ceil(sample).max(1);
    let list: Vec<_> = (0..stride)
        .flat_map(|first| columns.iter().skip(first).step_by(stride))
        .filter_map(|&v| Some(context.variable(v)?.transformed()?.inner()))
        .collect();
    let mut found: Vec<(*mut ffi::SCIP_VAR, Bounds)> = Vec::new();
    let mut shrunk = 0.;
    // SAFETY: `scip` is at a node with a solved linear program and owns every
    // column. Probing is ended before anything else is changed.
    unsafe {
        native_call(ffi::SCIPstartProbing(scip))?;
        native_call(ffi::SCIPnewProbingNode(scip))?;
        let all = std::slice::from_raw_parts(
            ffi::SCIPgetVars(scip),
            usize::try_from(ffi::SCIPgetNVars(scip)).unwrap_or(0),
        );
        for &v in all {
            if ffi::SCIPvarGetObj(v) != 0. {
                native_call(ffi::SCIPchgVarObjProbing(scip, v, 0.))?;
            }
        }
        for v in list {
            let old = Bounds::new(ffi::SCIPvarGetLbLocal(v), ffi::SCIPvarGetUbLocal(v));
            let width = old.max - old.min;
            if width <= PHYSICAL {
                continue;
            }
            let mut new = old;
            for sign in [1., -1.] {
                if Instant::now() >= end {
                    break;
                }
                native_call(ffi::SCIPchgVarObjProbing(scip, v, sign))?;
                let (mut failed, mut cutoff) = (0, 0);
                native_call(ffi::SCIPsolveProbingLP(
                    scip,
                    -1,
                    &raw mut failed,
                    &raw mut cutoff,
                ))?;
                let optimal =
                    ffi::SCIPgetLPSolstat(scip) == ffi::SCIP_LPSolStat_SCIP_LPSOLSTAT_OPTIMAL;
                if failed == 0 && cutoff == 0 && optimal {
                    let value = sign * ffi::SCIPgetLPObjval(scip);
                    let pad = 1e-6 * width;
                    if sign > 0. {
                        new.min = new.min.max(value - pad);
                    } else {
                        new.max = new.max.min(value + pad);
                    }
                }
            }
            native_call(ffi::SCIPchgVarObjProbing(scip, v, 0.))?;
            if new.min <= new.max {
                shrunk += 1. - (new.max - new.min) / width;
                found.push((v, new));
            }
            if found.len() == sample && shrunk < LEAST_SHRINK * sample as f64 {
                break;
            }
        }
        native_call(ffi::SCIPendProbing(scip))?;
        let count = found.len().max(1) as f64;
        for (v, new) in found {
            let (mut empty, mut tightened) = (0, 0);
            native_call(ffi::SCIPtightenVarLb(
                scip,
                v,
                new.min,
                1,
                &raw mut empty,
                &raw mut tightened,
            ))?;
            if empty == 0 {
                native_call(ffi::SCIPtightenVarUb(
                    scip,
                    v,
                    new.max,
                    1,
                    &raw mut empty,
                    &raw mut tightened,
                ))?;
            }
            if empty != 0 {
                return Ok(None);
            }
        }
        Ok(Some(shrunk / count))
    }
}

/// Divide the range of one column. A volume gets a closer chord on each side.
fn divide(
    context: &mut ScipContext<'_>,
    stores: &[Store],
    column: VarId,
    range: Bounds,
    at: f64,
) -> Result<(), SolverError> {
    let margin = 0.2 * (range.max - range.min);
    let at = at.clamp(range.min + margin, range.max - margin);
    let native_column = context
        .variable(column)
        .and_then(|v| v.transformed())
        .expect("the column has a node range");
    for part in [Bounds::new(range.min, at), Bounds::new(at, range.max)] {
        let native = context.native_mut();
        let child = native.create_child();
        native.set_lb_node(&child, &native_column, part.min);
        native.set_ub_node(&child, &native_column, part.max);
        for (i, store) in stores
            .iter()
            .enumerate()
            .filter(|(_, s)| s.volume == column)
        {
            add_below(
                context,
                &child,
                &store.chord(part.min, part.max),
                &format!("s{i}_1"),
            )?;
        }
    }
    Ok(())
}

/// Least share of a complete plan's gap that the overstated laws must explain
/// for a division of their ranges. The rest comes from laws outside the tree.
const EXPLAINED: f64 = 0.25;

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
        let bound = state.value(x);
        if state.dispatcher.found() {
            announce(&solver.context, state.target())?;
        }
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
        } else if let Some(program) = program
            && dispatcher.idle()
        {
            dispatcher.complete(Box::new((program.clone(), point.clone())));
        }
        let gap = bound - state.target();
        if here.depth() == 0 && state.dispatcher.found() && Instant::now() < state.narrow_until {
            return state.narrow(solver);
        }
        let laws = state.overstated(&solver.context, &x, gap, integral);
        let column = |v: VarId| node_bounds(&solver.context, v);
        let place = laws.iter().find_map(|l| state.division(l.1, &x, &column));
        if let Some(Division { column, range }) = place {
            divide(
                &mut solver.context,
                &state.energy.stores,
                column,
                range,
                x(column),
            )?;
            return Ok(ConshdlrResult::Branched);
        }
        if integral {
            // Leave this plan and keep its neighbours. The bound covers this
            // node's volumes only, so the plan stays possible elsewhere.
            state.removed = state.removed.max(bound);
            let other = state.columns.another_plan(&state.columns.plan(x));
            add_below(&solver.context, &here, &other, "plan")?;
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
/// above the known one, `upper`. It is −∞ if the limits rule out every plan, and
/// +∞ if the search ended before it had a bound.
#[allow(clippy::too_many_arguments)]
pub(super) fn search(
    model: &Model,
    energy: EnergyRows,
    columns: CommandColumns,
    program: Option<Program>,
    mut dispatcher: Dispatcher,
    upper: f64,
    deadline: Deadline,
    gap: f64,
) -> Result<f64, Error> {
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
        limited: f64::NEG_INFINITY,
        narrow_until: Instant::now() + Duration::from_secs_f64(deadline.remaining() * NARROWING),
    };
    let scale = state.dispatcher.scale;
    if deadline.remaining() < 0.01 || upper / scale <= state.target() {
        return Ok(upper);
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
    state.dispatcher.finish()?;
    let open = match result.best_bound {
        Some(b) if b.is_finite() => b,
        _ if matches!(result.termination, TerminationStatus::Infeasible) => f64::NEG_INFINITY,
        _ => f64::INFINITY,
    };
    // The linear programs hold their rows to a tolerance, so they cannot prove
    // a schedule optimal more closely than that.
    let best = state.dispatcher.best;
    let resolved = if state.dispatcher.found() {
        best + PHYSICAL * best.abs()
    } else {
        best
    };
    let tree = open.max(state.removed).max(state.target()).max(resolved);
    Ok(tree.min(upper / scale) * scale)
}
