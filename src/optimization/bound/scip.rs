//! What the tree needs from SCIP beyond the safe interface of oximo.

use super::{
    cuts::{Cut, Inequality},
    local::{Region, column_id},
};
use crate::Bounds;
use crate::numerics::accuracy::PHYSICAL;
use oximo::{
    prelude::VarId,
    scip::{
        ConshdlrResult, ScipConstraintContext, ScipContext, ScipLinearRow, ScipVarId,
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

pub(super) fn halves(range: Bounds) -> [Bounds; 2] {
    let middle = 0.5 * (range.min + range.max);
    [
        Bounds::new(range.min, middle),
        Bounds::new(middle, range.max),
    ]
}

/// Proof that a node was changed, divided or cut off, or that it has a decision
/// for SCIP to branch on. SCIP shows the solution of a linear program only once,
/// so it needs one of these for every node.
#[must_use]
pub(super) struct Handled(ConshdlrResult);

impl From<Handled> for ConshdlrResult {
    fn from(Handled(result): Handled) -> Self {
        result
    }
}

/// A row that holds in the subtree of one node only. It can be added nowhere
/// else.
pub(super) struct LocalCut {
    node: native::Node,
    row: Inequality,
}

impl Node {
    /// The part of the tree without a schedule worth finding.
    pub fn cut_off(&self) -> Handled {
        Handled(ConshdlrResult::CutOff)
    }

    /// The node that SCIP visits, for a model with `count` columns.
    pub fn visited(context: &ScipContext<'_>, count: usize) -> Result<Self, SolverError> {
        let (mut point, mut ranges) = (Vec::with_capacity(count), Vec::with_capacity(count));
        for i in 0..count {
            let column = column(context, column_id(i))?;
            point.push(context.value(column_id(i)).ok_or_else(left)?);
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
    pub fn confine(&self, row: Inequality) -> LocalCut {
        LocalCut {
            node: self.native.clone(),
            row,
        }
    }

    /// Leave the node to SCIP, which divides one of the decisions that its
    /// solution leaves open. `None` if there are none.
    pub fn decide(&self, mut decisions: impl Iterator<Item = VarId>) -> Option<Handled> {
        let distance = |x: f64| (x - x.round()).abs();
        let open = decisions.any(|v| distance(self.region.point[v.index()]) >= PHYSICAL);
        open.then_some(Handled(ConshdlrResult::Feasible))
    }

    /// Halve the range of one column.
    pub fn halve(
        &self,
        context: &mut ScipContext<'_>,
        index: usize,
    ) -> Result<Handled, SolverError> {
        let range = self.region.ranges[index];
        let column = column(context, column_id(index))?;
        let native = context.native_mut();
        for half in halves(range) {
            let child = native.create_child();
            native.set_lb_node(&child, &column, half.min);
            native.set_ub_node(&child, &column, half.max);
        }
        Ok(Handled(ConshdlrResult::Branched))
    }

    /// Take a complete plan out of the subtree with the row that all others obey.
    pub fn leave(
        &self,
        context: &ScipContext<'_>,
        others: Inequality,
    ) -> Result<Handled, SolverError> {
        self.confine(others).add(context)?;
        Ok(Handled(ConshdlrResult::ConsAdded))
    }

    /// Add rows, some to the whole tree. `None` if there are none.
    pub fn add(
        &self,
        solver: &mut ScipConstraintContext<'_>,
        everywhere: Vec<Cut>,
        here: Vec<LocalCut>,
    ) -> Result<Option<Handled>, SolverError> {
        let any = !everywhere.is_empty() || !here.is_empty();
        for Cut(row) in everywhere {
            let terms = row.terms.into_iter();
            solver.add_constraint(&ScipLinearRow {
                name: "law".into(),
                coefficients: terms.map(|(v, a)| (ScipVarId::Original(v), a)).collect(),
                lower: f64::NEG_INFINITY,
                upper: row.upper,
                local: false,
            })?;
        }
        for row in here {
            row.add(&solver.context)?;
        }
        Ok(any.then_some(Handled(ConshdlrResult::ConsAdded)))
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

impl LocalCut {
    /// Add the row below its node. It is declared local to SCIP, which otherwise
    /// draws conclusions from it for the whole tree; the safe wrappers have no
    /// such declaration.
    fn add(self, context: &ScipContext<'_>) -> Result<(), SolverError> {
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
        // SAFETY: `scip` is being solved and owns `node` and every column. The
        // arrays hold `count` entries and SCIP copies them and the name. The
        // node keeps its own reference to the row, so ours is released once.
        unsafe {
            call(ffi::SCIPcreateConsBasicLinear(
                scip,
                &raw mut row,
                c"local".as_ptr(),
                count,
                columns.as_mut_ptr(),
                values.as_mut_ptr(),
                -ffi::SCIP_DEFAULT_INFINITY,
                self.row.upper,
            ))?;
            call(ffi::SCIPsetConsLocal(scip, row, 1))?;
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

/// Narrow the range of each column to its least and greatest value in the
/// linear program of the node with the added row `income`. `None` if no range
/// changed.
pub(super) fn narrow(
    context: &ScipContext<'_>,
    columns: impl Iterator<Item = usize>,
    income: &Inequality,
    end: Instant,
) -> Result<Option<Handled>, SolverError> {
    let scip = context.native().scip_ptr();
    let native = |v: VarId| Ok::<_, SolverError>(column(context, v)?.inner());
    let mut found = Vec::new();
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
        let mut row = std::ptr::null_mut();
        call(ffi::SCIPcreateEmptyRowUnspec(
            scip,
            &raw mut row,
            c"income".as_ptr(),
            -ffi::SCIP_DEFAULT_INFINITY,
            income.upper,
            1, // local
            0, // modifiable
            1, // removable
        ))?;
        for &(v, a) in &income.terms {
            call(ffi::SCIPaddVarToRow(scip, row, native(v)?, a))?;
        }
        call(ffi::SCIPaddRowProbing(scip, row))?;
        call(ffi::SCIPreleaseRow(scip, &raw mut row))?;
    }
    for i in columns {
        if Instant::now() >= end {
            break;
        }
        let column = column(context, column_id(i))?;
        let range = Bounds::new(column.lb_local(), column.ub_local());
        if range.max - range.min > PHYSICAL {
            let column = column.inner();
            // SAFETY: as above, and `column` belongs to `scip`.
            let (least, greatest) =
                unsafe { (least(scip, column, 1.)?, -least(scip, column, -1.)?) };
            let new = Bounds::new(range.min.max(least), range.max.min(greatest));
            if new.min <= new.max {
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
                return Ok(Some(Handled(ConshdlrResult::CutOff)));
            }
        }
    }
    Ok(changed.then_some(Handled(ConshdlrResult::ReducedDom)))
}

/// Lower bound of `sign` times a column in the linear program of a probing node
/// without an objective.
///
/// For any multipliers `λ` of the rows `l ≤ a x ≤ u`, every solution obeys
///
/// ```text
///   c x = Σ λ (a x) + r x ≥ Σ min(λ l, λ u) + Σ_j min(r_j x_min, r_j x_max),
///   r = c − Σ λ a                                               (weak duality)
/// ```
///
/// The solver proposes them; those of its optimum give the least value. A
/// schedule that replay accepts can exceed each row and range by `PHYSICAL`,
/// which takes at most `PHYSICAL (Σ |λ| + Σ_j |r_j|)` from the sum.
///
/// # Safety
/// `scip` must be probing and own `column`.
unsafe fn least(
    scip: *mut ffi::SCIP,
    column: *mut ffi::SCIP_VAR,
    sign: f64,
) -> Result<f64, SolverError> {
    let (mut failed, mut cutoff) = (0, 0);
    let (mut rows, mut columns) = (std::ptr::null_mut(), std::ptr::null_mut());
    let (mut m, mut n) = (0, 0);
    let size = |n| usize::try_from(n).unwrap_or(0);
    // SAFETY: the caller's. SCIP returns arrays of `m` rows and `n` columns, and
    // for a row those of its nonzero coefficients.
    unsafe {
        let place = |column| usize::try_from(ffi::SCIPcolGetLPPos(column)).map_err(|_| left());
        call(ffi::SCIPchgVarObjProbing(scip, column, sign))?;
        call(ffi::SCIPsolveProbingLP(
            scip,
            -1,
            &raw mut failed,
            &raw mut cutoff,
        ))?;
        call(ffi::SCIPgetLPRowsData(scip, &raw mut rows, &raw mut m))?;
        call(ffi::SCIPgetLPColsData(scip, &raw mut columns, &raw mut n))?;
        let mut rest = vec![0.; size(n)];
        rest[place(ffi::SCIPvarGetCol(column))?] = sign;
        let mut bound = 0.;
        for row in (0..size(m)).map(|i| *rows.add(i)) {
            let price = ffi::SCIProwGetDualsol(row);
            let side = match price > 0. {
                true => ffi::SCIProwGetLhs(row),
                false => ffi::SCIProwGetRhs(row),
            };
            // Zero is the only multiplier of a side without a limit.
            if price == 0. || ffi::SCIPisInfinity(scip, side.abs()) != 0 {
                continue;
            }
            bound += price * (side - ffi::SCIProwGetConstant(row)) - PHYSICAL * price.abs();
            let (columns, values) = (ffi::SCIProwGetCols(row), ffi::SCIProwGetVals(row));
            for k in 0..size(ffi::SCIProwGetNNonz(row)) {
                rest[place(*columns.add(k))?] -= price * *values.add(k);
            }
        }
        for (j, r) in rest.into_iter().enumerate() {
            let column = *columns.add(j);
            let (min, max) = (ffi::SCIPcolGetLb(column), ffi::SCIPcolGetUb(column));
            bound += (r * min).min(r * max) - PHYSICAL * r.abs();
        }
        call(ffi::SCIPchgVarObjProbing(scip, column, 0.))?;
        Ok(bound)
    }
}
