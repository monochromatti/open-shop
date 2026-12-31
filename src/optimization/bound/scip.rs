//! What the tree needs from SCIP beyond the safe interface of oximo.

use super::{
    cuts::Cut,
    local::{Law, Region},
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
use std::time::Instant;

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
    pub region: Region,
}

/// A row that holds in the subtree of one node only. It can be added nowhere
/// else, and cannot be turned back into a [`Cut`].
pub(super) struct LocalCut {
    node: native::Node,
    row: Cut,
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
        Ok(Self {
            native: context.native().focus_node(),
            region: Region { point, ranges },
        })
    }

    pub fn number(&self) -> usize {
        self.native.number()
    }

    pub fn is_root(&self) -> bool {
        self.native.depth() == 0
    }

    /// Declare that a row was drawn on the ranges of this node.
    pub fn confine(&self, row: Cut) -> LocalCut {
        LocalCut {
            node: self.native.clone(),
            row,
        }
    }

    /// Divide the range of one column near the solution. If it is a volume, the
    /// energy stored in it gets a closer chord on each side.
    pub fn divide(
        &self,
        context: &mut ScipContext<'_>,
        laws: &[Law],
        id: VarId,
    ) -> Result<(), SolverError> {
        let Region { point, ranges } = &self.region;
        let range = ranges[id.index()];
        let margin = 0.2 * (range.max - range.min);
        let at = point[id.index()].clamp(range.min + margin, range.max - margin);
        let native_column = column(context, id)?;
        let stored = |law: &&Law| matches!(law, Law::Store(store) if store.volume == id);
        for part in [Bounds::new(range.min, at), Bounds::new(at, range.max)] {
            let native = context.native_mut();
            let child = native.create_child();
            native.set_lb_node(&child, &native_column, part.min);
            native.set_ub_node(&child, &native_column, part.max);
            let mut child = Self {
                native: child,
                region: self.region.clone(),
            };
            child.region.ranges[id.index()] = part;
            for law in laws.iter().filter(stored) {
                if let Some(chord) = law.closer(&child) {
                    chord.add(context)?;
                }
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
                c"local".as_ptr(),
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

/// Mean share by which ranges must shrink for another round.
const LEAST_SHRINK: f64 = 0.02;

pub(super) enum Narrowed {
    /// No point is left.
    Empty,
    /// No range changed, so the linear program keeps its solution.
    Same,
    /// Another round is worth its time if the ranges shrank `further` than
    /// [`LEAST_SHRINK`].
    Changed { further: bool },
}

/// Narrow the range of each column to its least and greatest value in the
/// linear program of the node. Stops early if a sample from the whole case
/// hardly shrinks.
pub(super) fn narrow(
    context: &ScipContext<'_>,
    columns: &[VarId],
    end: Instant,
) -> Result<Narrowed, SolverError> {
    let scip = context.native().scip_ptr();
    let sample = (columns.len() / 16).max(8);
    let stride = columns.len().div_ceil(sample).max(1);
    let spread = (0..stride).flat_map(|first| columns.iter().skip(first).step_by(stride));
    let (mut found, mut shrunk) = (Vec::new(), 0.);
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
        if Instant::now() >= end || found.len() == sample && shrunk < LEAST_SHRINK * sample as f64 {
            break;
        }
        let column = column(context, v)?;
        let old = Bounds::new(column.lb_local(), column.ub_local());
        if old.max - old.min > PHYSICAL {
            let column = column.inner();
            // SAFETY: as above, and `column` belongs to `scip`.
            let new = unsafe { extremes(scip, column, old)? };
            if new.min <= new.max {
                shrunk += 1. - (new.max - new.min) / (old.max - old.min);
                found.push((column, new));
            }
        }
    }
    let mut changed = false;
    // SAFETY: as above. The range of a column may change once probing has ended.
    unsafe {
        call(ffi::SCIPendProbing(scip))?;
        for &(column, new) in &found {
            let (mut empty, mut tightened) = (0, 0);
            let (empty, tightened) = (&raw mut empty, &raw mut tightened);
            call(ffi::SCIPtightenVarLb(
                scip, column, new.min, 1, empty, tightened,
            ))?;
            changed |= *tightened != 0;
            if *empty == 0 {
                call(ffi::SCIPtightenVarUb(
                    scip, column, new.max, 1, empty, tightened,
                ))?;
                changed |= *tightened != 0;
            }
            if *empty != 0 {
                return Ok(Narrowed::Empty);
            }
        }
    }
    Ok(if changed {
        Narrowed::Changed {
            further: shrunk > LEAST_SHRINK * found.len() as f64,
        }
    } else {
        Narrowed::Same
    })
}

/// Least and greatest value of a column in the linear program of a probing node
/// without an objective, padded by more than the tolerance of its rows.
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
