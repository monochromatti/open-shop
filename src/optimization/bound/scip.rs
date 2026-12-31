//! What the tree needs from SCIP beyond the safe interface of oximo.

use super::{
    cuts::{Cut, EnergyRows},
    local::{Division, Law, Region},
};
use crate::Bounds;
use crate::numerics::accuracy::PHYSICAL;
use oximo::{
    prelude::VarId,
    scip::{
        ScipConstraintContext, ScipContext, ScipLinearRow, ScipVarId,
        native::{self, Variable, ffi},
    },
    solver::SolverError,
};
use std::{collections::HashMap, ffi::CStr, time::Instant};

fn call(status: ffi::SCIP_RETCODE) -> Result<(), SolverError> {
    if status == ffi::SCIP_Retcode_SCIP_OKAY {
        Ok(())
    } else {
        Err(SolverError::Backend(format!("SCIP returned {status}")))
    }
}

/// A node of the search tree, with the range of every column there and the
/// solution of its linear program.
pub(super) struct Node {
    native: native::Node,
    pub point: Vec<f64>,
    ranges: Vec<Bounds>,
}

/// A row that holds in the subtree of one node only. It can be added nowhere
/// else, and cannot be turned back into a [`Cut`].
pub(super) struct LocalCut {
    node: native::Node,
    row: Cut,
    name: String,
}

impl Node {
    /// The node that SCIP visits, for a model with `count` columns.
    pub fn visited(context: &ScipContext<'_>, count: usize) -> Result<Self, SolverError> {
        let (mut point, mut ranges) = (Vec::with_capacity(count), Vec::with_capacity(count));
        for i in 0..count {
            let id = VarId(u32::try_from(i).expect("a model has fewer columns"));
            let column = column(context, id)?;
            point.push(context.value(id).ok_or_else(left)?);
            ranges.push(Bounds::new(column.lb_local(), column.ub_local()));
        }
        let native = context.native().focus_node();
        Ok(Self {
            native,
            point,
            ranges,
        })
    }

    pub fn region(&self) -> Region<'_> {
        Region {
            point: &self.point,
            ranges: &self.ranges,
        }
    }

    pub fn number(&self) -> usize {
        self.native.number()
    }

    pub fn is_root(&self) -> bool {
        self.native.depth() == 0
    }

    /// Declare that a row was drawn on the ranges of this node.
    pub fn confine(&self, row: Cut, name: String) -> LocalCut {
        LocalCut {
            node: self.native.clone(),
            row,
            name,
        }
    }

    /// Divide the range of one column near the solution. A volume gets a closer
    /// chord on each side.
    pub fn divide(
        &self,
        context: &mut ScipContext<'_>,
        energy: &EnergyRows,
        Division { column: id, range }: Division,
    ) -> Result<(), SolverError> {
        let margin = 0.2 * (range.max - range.min);
        let at = self.point[id.index()].clamp(range.min + margin, range.max - margin);
        let native_column = column(context, id)?;
        for part in [Bounds::new(range.min, at), Bounds::new(at, range.max)] {
            let native = context.native_mut();
            let child = native.create_child();
            native.set_lb_node(&child, &native_column, part.min);
            native.set_ub_node(&child, &native_column, part.max);
            let mut child = Self {
                native: child,
                point: self.point.clone(),
                ranges: self.ranges.clone(),
            };
            child.ranges[id.index()] = part;
            for chord in energy.chords(id, &child) {
                chord.add(context)?;
            }
        }
        Ok(())
    }
}

fn left() -> SolverError {
    SolverError::Backend("a column left the search".into())
}

/// The column that SCIP uses for one of the model. The rows and bounds of the
/// tree are wrong without any one of them.
fn column(context: &ScipContext<'_>, id: VarId) -> Result<Variable, SolverError> {
    let column = context.variable(id).and_then(|v| v.transformed());
    column.ok_or_else(left)
}

/// Add a row to the whole tree.
pub(super) fn add_everywhere(
    solver: &mut ScipConstraintContext<'_>,
    row: Cut,
    name: &str,
) -> Result<(), SolverError> {
    let terms = row.terms.into_iter();
    solver.add_constraint(&ScipLinearRow {
        name: name.into(),
        coefficients: terms.map(|(v, a)| (ScipVarId::Original(v), a)).collect(),
        lower: f64::NEG_INFINITY,
        upper: row.upper,
        local: false,
    })?;
    Ok(())
}

impl LocalCut {
    pub fn excess(&self, x: impl Fn(VarId) -> f64) -> f64 {
        self.row.excess(x)
    }

    /// Add the row below its node. It is declared local to SCIP, which otherwise
    /// draws conclusions from it for the whole tree; the safe wrappers have no
    /// such declaration.
    pub fn add(self, context: &ScipContext<'_>) -> Result<(), SolverError> {
        let name = std::ffi::CString::new(self.name).expect("a name without zeros");
        let mut columns = Vec::with_capacity(self.row.terms.len());
        let mut values = Vec::with_capacity(self.row.terms.len());
        for &(v, a) in &self.row.terms {
            columns.push(column(context, v)?.inner());
            values.push(a);
        }
        let count =
            i32::try_from(columns.len()).map_err(|e| SolverError::Backend(e.to_string()))?;
        let scip = context.native().scip_ptr();
        let mut row = std::ptr::null_mut();
        let (yes, no) = (1, 0);
        // SAFETY: `scip` is being solved and owns `node` and every column. The
        // arrays hold `count` entries and SCIP copies them and the name. The
        // node keeps its own reference to the row, so ours is released once.
        unsafe {
            call(ffi::SCIPcreateConsLinear(
                scip,
                &raw mut row,
                name.as_ptr(),
                count,
                columns.as_mut_ptr(),
                values.as_mut_ptr(),
                -ffi::SCIP_DEFAULT_INFINITY,
                self.row.upper,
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
            call(ffi::SCIPaddConsNode(
                scip,
                self.node.inner(),
                row,
                std::ptr::null_mut(),
            ))?;
            call(ffi::SCIPreleaseCons(scip, &raw mut row))
        }
    }
}

/// Income, in units of the objective, that one unit of each law withholds in the
/// linear program of the node: the multipliers of the rows around it.
pub(super) fn multipliers(context: &ScipContext<'_>) -> HashMap<Law, f64> {
    let mut sums = HashMap::new();
    let scip = context.native().scip_ptr();
    // SAFETY: `scip` is at a node with a solved linear program, whose rows and
    // names it owns for the duration of this call. A program without rows may
    // have no array.
    unsafe {
        let count = usize::try_from(ffi::SCIPgetNLPRows(scip)).unwrap_or(0);
        let rows = ffi::SCIPgetLPRows(scip);
        for i in 0..count {
            let row = *rows.add(i);
            let price = ffi::SCIProwGetDualsol(row).abs();
            if price == 0. || price >= ffi::SCIP_INVALID {
                continue;
            }
            let name = CStr::from_ptr(ffi::SCIProwGetName(row)).to_str();
            if let Some(law) = name.ok().and_then(Law::of_row) {
                *sums.entry(law).or_default() += price;
            }
        }
    }
    sums
}

/// Tell SCIP the bound at which a node may be dropped, so that its reduced
/// costs narrow the ranges of what remains.
pub(super) fn set_cutoff(context: &ScipContext<'_>, target: f64) -> Result<(), SolverError> {
    let scip = context.native().scip_ptr();
    // SAFETY: `scip` is being solved.
    unsafe {
        let cutoff = ffi::SCIPtransformObj(scip, target);
        if cutoff < ffi::SCIPgetCutoffbound(scip) {
            call(ffi::SCIPupdateCutoffbound(scip, cutoff))?;
        }
    }
    Ok(())
}

/// A column with the range it had and the one that the linear program leaves.
struct Narrowed {
    column: *mut ffi::SCIP_VAR,
    old: Bounds,
    new: Bounds,
}

impl Narrowed {
    /// Share by which the range shrinks.
    fn share(&self) -> f64 {
        1. - (self.new.max - self.new.min) / (self.old.max - self.old.min)
    }
}

/// Narrow the range of each column to its least and greatest value in the
/// linear program of the node. Returns the mean share by which they shrink,
/// or `None` if no point is left. Stops early if a sample from the whole case
/// shrinks by less than `least` on average.
pub(super) fn narrow(
    context: &ScipContext<'_>,
    columns: &[VarId],
    least: f64,
    end: Instant,
) -> Result<Option<f64>, SolverError> {
    let scip = context.native().scip_ptr();
    let sample = (columns.len() / 16).max(8);
    let stride = columns.len().div_ceil(sample).max(1);
    let spread = (0..stride).flat_map(|first| columns.iter().skip(first).step_by(stride));
    let mut found: Vec<Narrowed> = Vec::new();
    let mean = |found: &[Narrowed]| {
        found.iter().map(Narrowed::share).sum::<f64>() / found.len().max(1) as f64
    };
    // SAFETY: `scip` is at a node with a solved linear program and owns every
    // column. Probing is ended before anything else is changed.
    unsafe {
        call(ffi::SCIPstartProbing(scip))?;
        call(ffi::SCIPnewProbingNode(scip))?;
        let count = usize::try_from(ffi::SCIPgetNVars(scip)).unwrap_or(0);
        let all = ffi::SCIPgetVars(scip);
        for v in (0..count).map(|i| *all.add(i)) {
            if ffi::SCIPvarGetObj(v) != 0. {
                call(ffi::SCIPchgVarObjProbing(scip, v, 0.))?;
            }
        }
    }
    for &v in spread {
        if Instant::now() >= end || found.len() == sample && mean(&found) < least {
            break;
        }
        let column = column(context, v)?;
        let old = Bounds::new(column.lb_local(), column.ub_local());
        if old.max - old.min > PHYSICAL {
            let column = column.inner();
            // SAFETY: as above, and `column` belongs to `scip`.
            let new = unsafe { extremes(scip, column, old)? };
            if new.min <= new.max {
                found.push(Narrowed { column, old, new });
            }
        }
    }
    // SAFETY: as above. The range of a column may change once probing has ended.
    unsafe {
        call(ffi::SCIPendProbing(scip))?;
        for Narrowed { column, new, .. } in &found {
            let (mut empty, mut tightened) = (0, 0);
            let (empty, tightened) = (&raw mut empty, &raw mut tightened);
            call(ffi::SCIPtightenVarLb(
                scip, *column, new.min, 1, empty, tightened,
            ))?;
            if *empty == 0 {
                call(ffi::SCIPtightenVarUb(
                    scip, *column, new.max, 1, empty, tightened,
                ))?;
            }
            if *empty != 0 {
                return Ok(None);
            }
        }
    }
    Ok(Some(mean(&found)))
}

/// Least and greatest value of a column in the linear program of a probing node
/// without an objective, padded by more than the error of that program.
///
/// # Safety
/// `scip` must be probing and own `column`.
unsafe fn extremes(
    scip: *mut ffi::SCIP,
    column: *mut ffi::SCIP_VAR,
    old: Bounds,
) -> Result<Bounds, SolverError> {
    let pad = PHYSICAL.max(1e-6 * (old.max - old.min));
    let mut new = old;
    for sign in [1., -1.] {
        let (mut failed, mut cutoff) = (0, 0);
        // SAFETY: the caller's.
        let (optimal, value) = unsafe {
            call(ffi::SCIPchgVarObjProbing(scip, column, sign))?;
            call(ffi::SCIPsolveProbingLP(
                scip,
                -1,
                &raw mut failed,
                &raw mut cutoff,
            ))?;
            let state = ffi::SCIPgetLPSolstat(scip);
            let optimal = state == ffi::SCIP_LPSolStat_SCIP_LPSOLSTAT_OPTIMAL;
            (optimal, sign * ffi::SCIPgetLPObjval(scip))
        };
        if failed == 0 && cutoff == 0 && optimal {
            if sign > 0. {
                new.min = new.min.max(value - pad);
            } else {
                new.max = new.max.min(value + pad);
            }
        }
    }
    // SAFETY: the caller's.
    unsafe { call(ffi::SCIPchgVarObjProbing(scip, column, 0.))? };
    Ok(new)
}
