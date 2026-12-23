//! Sparse local equality elimination, QP presolve, and exact dual multiplier recovery.
//!
//! Given a linearized local quadratic subproblem in original NLP increment coordinates `d`:
//!
//! `min g^T d + 0.5 d^T H d`
//! `s.t. A d = b`, `g_l <= G d <= g_u`, `d_l <= d <= d_u`,
//!
//! this module eliminates fixed variables and well-conditioned sparse local equalities
//! (`d = c + T s`), preserves physical bounds on eliminated variables as affine inequality
//! rows, transforms `(H, g)` into `(T^T H T, T^T (g + H c))`, absorbs singleton inequalities
//! into box bounds, merges identical inequality rows, and recovers exact primal increments
//! and original-coordinate KKT multipliers after solving the reduced QP.

use super::piqp::CscMatrix;
use crate::numerics::accuracy::{LINEAR, ROUNDING};
use std::collections::HashMap;

/// Maximum row length eligible for scalar equality elimination.
const MAX_PIVOT_ROW_LEN: usize = 8;
/// Maximum allowed Markowitz fill `(row_len - 1) * (eq_col_deg - 1)` per pivot.
const MAX_MARKOWITZ_FILL: usize = 4;
/// Maximum row length allowed in any equality row after pivot substitution.
const MAX_TARGET_ROW_LEN: usize = 16;
/// Maximum expansion nonzeros per eliminated variable in `T`.
const MAX_EXPAND_NNZ: usize = 6;
/// Maximum elimination chain depth (prevents condensing temporal storage chains).
const MAX_ELIM_DEPTH: usize = 4;
/// Minimum relative pivot magnitude `|a_pp| / max_j |a_pj|`.
const PIVOT_REL_TOL: f64 = 0.25;
/// Minimum absolute pivot magnitude.
const PIVOT_ABS_TOL: f64 = 1e-6;
/// Share of the trust radius within which a limit out of reach can still
/// become active. Corrections of a step for curvature reuse its reduced
/// problem and can leave the linearized range.
pub(crate) const NEARBY: f64 = 0.01;
/// Smallest coefficient by which a row is divided.
const MIN_ROW_SCALE: f64 = 1e-4;
/// Maximum allowed amplification bound on `|T[var, k]|` to preserve QP conditioning.
const MAX_COEFF_AMP: f64 = 50.0;

/// Sparse linear row `(variable_index, coefficient)`.
pub(crate) type SparseRow = Vec<(usize, f64)>;
/// Sparse equality row `(orig_constraint_idx, entries, rhs)`.
pub(crate) type EqualityRow = (usize, SparseRow, f64);
/// Sparse inequality row `(orig_constraint_idx, entries, lower, upper)`.
pub(crate) type InequalityRow = (usize, SparseRow, f64, f64);

/// Structural elimination order derived from the prepared physical model.
///
/// All indices refer to original NLP variable columns (`0..n`). Passing hints is
/// purely an algebraic ordering optimization: the reduced QP remains algebraically
/// identical to the original linearized subproblem.
#[derive(Clone, Default)]
pub(crate) struct ReductionHints {
    /// River-transfer output variables `rf[k]` in forward topological order.
    pub transfer_vars: Vec<usize>,
    /// Reservoir storage variables `v` so transfer elimination never
    /// mistakes a water-balance row for a transfer-defining equation.
    pub storage_vars: Vec<usize>,
    /// Operating-edge storage interface variables belonging to components that actually
    /// contain condensed local hydraulic blocks (retained to prevent cross-edge fill).
    pub protected_interfaces: Vec<usize>,
}

/// Input quadratic subproblem in original NLP coordinates `d in R^n`.
pub(crate) struct QpProblem<'a> {
    pub n: usize,
    pub grad: &'a [f64],
    /// Symmetric Hessian triplets `(row, col, value)` with each off-diagonal pair stored once
    /// (`row >= col` or `row <= col`; duplicates are summed).
    pub hessian: &'a [(usize, usize, f64)],
    /// Sparse equality rows: `(orig_constraint_idx, row_entries, rhs)`.
    pub equalities: &'a [EqualityRow],
    /// Sparse inequality rows: `(orig_constraint_idx, row_entries, lower, upper)`.
    pub inequalities: &'a [InequalityRow],
    /// Physical lower bounds `x_l - x` on `d`.
    pub d_l: &'a [f64],
    /// Physical upper bounds `x_u - x` on `d`.
    pub d_u: &'a [f64],
    /// Optional trust-region radius applied to retained coordinates (`|s_k| <= radius`).
    pub trust_radius: Option<f64>,
    /// Optional physical-structure elimination hints.
    pub hints: Option<&'a ReductionHints>,
    /// Number of trailing auxiliary variables (`n - n_aux .. n`) that must not be eliminated.
    pub n_aux: usize,
}

/// Origin of a pre-presolve reduced inequality row.
#[derive(Clone, Copy, Debug)]
enum IneqOrigin {
    /// Original NLP inequality row `(orig_con_idx, index_in_qp_inequalities)`.
    Original { orig_con: usize, ineq_idx: usize },
    /// Physical box bound on an eliminated variable `orig_var_idx`.
    ElimBound(usize),
}

/// Records a merged reduced inequality row (one or more original rows sharing the same
/// normalized sparse direction).
#[derive(Clone, Debug)]
struct MergedRow {
    /// `(origin, scale)` where `normalized_row = orig_row / scale`.
    lower_source: Option<(IneqOrigin, f64)>,
    upper_source: Option<(IneqOrigin, f64)>,
    /// All original rows merged into this normalized direction (for exact SOC bound shifts).
    sources: Vec<(IneqOrigin, f64)>,
}

/// Elementary elimination step recorded during sparse LU elimination of `A_E`.
#[derive(Clone, Debug)]
struct PivotStep {
    /// Original constraint index of the eliminated equality row.
    orig_con: usize,
    /// Positive infinity-norm scale applied to the original row before elimination.
    row_scale: f64,
    /// Eliminated original variable index.
    pivot_var: usize,
    /// Diagonal pivot `u_{k, k}` in `U`.
    pivot_val: f64,
    /// Remaining non-pivot entries in the eliminated row `(var, u_{k, var})`, where
    /// `pivot_val * d[pivot_var] + sum coeff * d[var] = rhs`.
    row_terms: Vec<(usize, f64)>,
    /// Row RHS after prior row operations.
    rhs: f64,
}

/// Reduced QP ready for PIQP, together with all maps needed for exact primal expansion
/// and original-coordinate dual multiplier recovery.
pub(crate) struct ReducedQp {
    pub n_orig: usize,
    pub n_red: usize,
    pub retained_vars: Vec<usize>,
    /// Affine expansion map `d[j] = c[j] + sum_{(k, t)} t * s[k]` for each `j in 0..n_orig`.
    pub expand_c: Vec<f64>,
    pub expand_t: Vec<Vec<(usize, f64)>>,
    /// Reduced QP matrices and vectors.
    pub p_upper: CscMatrix,
    pub g_red: Vec<f64>,
    /// Objective at s=0, i.e. at the particular step c, not at d=0.
    pub offset: f64,
    pub a_mat: CscMatrix,
    pub b_red: Vec<f64>,
    pub g_mat: CscMatrix,
    pub h_l: Vec<f64>,
    pub h_u: Vec<f64>,
    /// Positive normalization scale `|scale|` of each row in `g_mat` so elastic slack
    /// penalties weight rows in their original constraint units.
    pub ineq_scales: Vec<f64>,
    pub s_l: Vec<f64>,
    pub s_u: Vec<f64>,
    /// Indices into QpProblem::equalities and positive row-norm scales for remaining equality rows in `a_mat`.
    remaining_rows: Vec<usize>,
    pub eq_row_scales: Vec<f64>,
    /// Eliminated pivot steps (defining `U`).
    pivots: Vec<PivotStep>,
    /// Row operations `(target_step_idx, source_step_idx, multiplier)` between eliminated rows
    /// (defining the strict lower triangular part of `L` in `A_E = L U`).
    l_ops: Vec<(usize, usize, f64)>,
    /// Original inequality / eliminated-bound provenance for each row in `g_mat`.
    ineq_rows: Vec<MergedRow>,
    /// True if any eliminated constant equality or bound was contradictory before elastic slacks.
    pub detected_infeasible: bool,
}

impl ReducedQp {
    /// Identifiers of the original rows and bounds behind row `r` of `g_mat`.
    /// They stay the same between linearizations, whatever is eliminated.
    pub fn origins(&self, r: usize) -> impl Iterator<Item = usize> + '_ {
        self.ineq_rows[r]
            .sources
            .iter()
            .map(|&(origin, _)| match origin {
                IneqOrigin::Original { orig_con, .. } => orig_con,
                IneqOrigin::ElimBound(variable) => usize::MAX - variable,
            })
    }
}

/// Expanded primal step and recovered original-coordinate multipliers.
pub(crate) struct ExpandedSolution {
    /// Original increment `d = c + T s`.
    pub d: Vec<f64>,
    /// Recovered multipliers `lambda[i]` for original constraints (`i in 0..m_orig`),
    /// following the convention `grad + H d + J^T lambda + z_box = 0`, where:
    /// - for equalities `J_i d = b_i`, `lambda[i]` is free;
    /// - for inequalities `l_i <= J_i d <= u_i`, `lambda[i] = z_u - z_l` (`>= 0` on upper bound, `<= 0` on lower bound).
    pub lambda: Vec<f64>,
    /// Recovered box bound multipliers `z_box = z_bu - z_bl` on original variables.
    #[cfg(test)]
    pub z_box: Vec<f64>,
}

/// Reduce a local QP: substitute fixed variables, eliminate sparse local
/// equalities `d = c + T s`, keep the physical bounds of eliminated variables
/// as inequality rows, drop unreachable and merge duplicate inequality
/// directions, and transform the objective to `(Tᵀ H T, Tᵀ (g + H c))`.
pub(crate) fn reduce_qp(qp: &QpProblem<'_>) -> ReducedQp {
    let mut detected_infeasible = false;
    let fixed = FixedVariables::new(qp, &mut detected_infeasible);
    let mut elimination = Elimination::new(qp, &fixed, &mut detected_infeasible);
    let protected = elimination.eliminate_transfer_outputs(qp, &fixed);
    elimination.eliminate_sparse(&fixed, &protected, &mut detected_infeasible);
    let Elimination {
        eq_active,
        eliminated,
        pivots,
        l_ops,
        ..
    } = elimination;
    let expansion = Expansion::new(&fixed, &eliminated, &pivots);
    let equalities = remaining_equalities(qp, &eq_active, &expansion, &mut detected_infeasible);
    let (s_l, s_u) = step_box(qp, &expansion.retained_vars);
    let inequalities = presolve_inequalities(
        qp,
        &pivots,
        &expansion,
        (&s_l, &s_u),
        &mut detected_infeasible,
    );
    let (p_upper, g_red, offset) = reduced_objective(qp, &expansion);
    let Expansion {
        n_red,
        retained_vars,
        expand_c,
        expand_t,
    } = expansion;
    let RemainingEqualities {
        remaining_rows,
        eq_row_scales,
        a_mat,
        b_red,
    } = equalities;
    let ReducedInequalities {
        g_mat,
        h_l,
        h_u,
        ineq_scales,
        ineq_rows,
    } = inequalities;
    ReducedQp {
        n_orig: qp.n,
        n_red,
        retained_vars,
        expand_c,
        expand_t,
        p_upper,
        g_red,
        offset,
        a_mat,
        b_red,
        g_mat,
        h_l,
        h_u,
        ineq_scales,
        s_l,
        s_u,
        remaining_rows,
        eq_row_scales,
        pivots,
        l_ops,
        ineq_rows,
        detected_infeasible,
    }
}

/// Variables fixed by `d_l = d_u`, and their values.
struct FixedVariables {
    fixed: Vec<bool>,
    fixed_val: Vec<f64>,
}

impl FixedVariables {
    fn new(qp: &QpProblem<'_>, detected_infeasible: &mut bool) -> Self {
        let n = qp.n;
        let mut fixed = vec![false; n];
        let mut fixed_val = vec![0.0; n];

        for j in 0..n {
            if qp.d_l[j] > qp.d_u[j] + ROUNDING {
                *detected_infeasible = true;
            } else if (qp.d_u[j] - qp.d_l[j]).abs() <= ROUNDING && qp.d_l[j].is_finite() {
                fixed[j] = true;
                fixed_val[j] = 0.5 * (qp.d_l[j] + qp.d_u[j]);
            }
        }

        Self { fixed, fixed_val }
    }
}

/// Sparse LU elimination of the equality rows `A_E = L U`, with chain-depth,
/// fanout and amplification guards on every pivot.
struct Elimination<'a> {
    equalities: &'a [EqualityRow],
    eq_rows: Vec<SparseRow>,
    eq_rhs: Vec<f64>,
    eq_init_scale: Vec<f64>,
    eq_active: Vec<bool>,
    row_l_ops: Vec<Vec<(usize, f64)>>,
    eq_col_rows: Vec<Vec<usize>>,
    eq_col_deg: Vec<usize>,
    row_depth: Vec<usize>,
    row_amp: Vec<f64>,
    out_depth: Vec<usize>,
    out_amp: Vec<f64>,
    out_fanout: Vec<usize>,
    eliminated: Vec<bool>,
    pivots: Vec<PivotStep>,
    l_ops: Vec<(usize, usize, f64)>,
}

impl<'a> Elimination<'a> {
    fn commit_pivot(
        &mut self,
        r: usize,
        pivot_var: usize,
        pivot_val: f64,
        step_amp: f64,
        track_depth: bool,
    ) {
        self.eq_active[r] = false;
        self.eliminated[pivot_var] = true;

        let step_idx = self.pivots.len();
        for &(src_step, mult) in &self.row_l_ops[r] {
            self.l_ops.push((step_idx, src_step, mult));
        }

        let rhs = self.eq_rhs[r];
        let row_terms: Vec<(usize, f64)> = self.eq_rows[r]
            .iter()
            .copied()
            .filter(|&(v, _)| v != pivot_var)
            .collect();

        // Propagate backward expansion depth, fanout, and amplification to RHS variables.
        let inv_abs = 1.0 / pivot_val.abs();
        let next_out_depth = self.out_depth[pivot_var] + usize::from(track_depth);
        let piv_out_amp = self.out_amp[pivot_var];
        let piv_fanout = if row_terms.len() <= 1 || !track_depth {
            0
        } else {
            self.out_fanout[pivot_var]
        };
        for &(v, c) in &row_terms {
            self.out_depth[v] = self.out_depth[v].max(next_out_depth);
            self.out_amp[v] = self.out_amp[v].max(c.abs() * inv_abs * piv_out_amp);
            self.out_fanout[v] = self.out_fanout[v].saturating_add(piv_fanout);
        }

        // Decrement column degrees for row `r`.
        for &(v, _) in &self.eq_rows[r] {
            self.eq_col_deg[v] = self.eq_col_deg[v].saturating_sub(1);
        }

        // Substitute `pivot_var` out of all other active equality rows containing it.
        let targets = std::mem::take(&mut self.eq_col_rows[pivot_var]);
        for tr in targets {
            if tr == r || !self.eq_active[tr] {
                continue;
            }
            let Some(pos) = self.eq_rows[tr]
                .binary_search_by_key(&pivot_var, |&(v, _)| v)
                .ok()
            else {
                continue;
            };
            let a_tp = self.eq_rows[tr][pos].1;
            let mult = a_tp / pivot_val;
            self.row_l_ops[tr].push((step_idx, mult));
            if track_depth {
                self.row_depth[tr] = self.row_depth[tr].max(self.row_depth[r] + 1);
            }
            self.row_amp[tr] = self.row_amp[tr].max(mult.abs() * step_amp);
            self.eq_rhs[tr] -= mult * rhs;

            // Update row `tr` = row `tr` - mult * pivot_row (removing `pivot_var`),
            // updating `eq_col_deg` and `eq_col_rows` only on newly inserted or canceled
            // columns so `eq_col_rows` stays duplicate-free.
            let old_row = std::mem::take(&mut self.eq_rows[tr]);
            self.eq_col_deg[pivot_var] = self.eq_col_deg[pivot_var].saturating_sub(1);
            let mut merged = Vec::with_capacity(old_row.len() + row_terms.len());
            let (mut i, mut j) = (0, 0);
            while i < old_row.len() && j < row_terms.len() {
                let (vi, ci) = old_row[i];
                if vi == pivot_var {
                    i += 1;
                    continue;
                }
                let (vj, cj) = row_terms[j];
                if vi < vj {
                    merged.push((vi, ci));
                    i += 1;
                } else if vj < vi {
                    let val = -mult * cj;
                    if val.abs() > ROUNDING {
                        merged.push((vj, val));
                        self.eq_col_deg[vj] += 1;
                        self.eq_col_rows[vj].push(tr);
                    }
                    j += 1;
                } else {
                    let val = ci - mult * cj;
                    if val.abs() > ROUNDING {
                        merged.push((vi, val));
                    } else {
                        self.eq_col_deg[vi] = self.eq_col_deg[vi].saturating_sub(1);
                    }
                    i += 1;
                    j += 1;
                }
            }
            while i < old_row.len() {
                let (vi, ci) = old_row[i];
                if vi != pivot_var {
                    merged.push((vi, ci));
                }
                i += 1;
            }
            while j < row_terms.len() {
                let (vj, cj) = row_terms[j];
                let val = -mult * cj;
                if val.abs() > ROUNDING {
                    merged.push((vj, val));
                    self.eq_col_deg[vj] += 1;
                    self.eq_col_rows[vj].push(tr);
                }
                j += 1;
            }
            self.eq_rows[tr] = merged;
        }

        self.pivots.push(PivotStep {
            orig_con: self.equalities[r].0,
            row_scale: self.eq_init_scale[r],
            pivot_var,
            pivot_val,
            row_terms,
            rhs,
        });
    }

    /// Copy the equality rows after substituting fixed variables, each scaled to
    /// unit ∞-norm so pivot multipliers compare rows on a common scale.
    fn new(qp: &QpProblem<'a>, fixed: &FixedVariables, detected_infeasible: &mut bool) -> Self {
        let n = qp.n;
        let FixedVariables { fixed, fixed_val } = fixed;
        // Copy active equality rows after substituting fixed variables, pre-normalizing each row
        // to unit infinity norm so pivot multipliers compare rows on a common scale.
        let n_eq = qp.equalities.len();
        let mut eq_rows: Vec<Vec<(usize, f64)>> = Vec::with_capacity(n_eq);
        let mut eq_rhs: Vec<f64> = Vec::with_capacity(n_eq);
        let mut eq_init_scale: Vec<f64> = Vec::with_capacity(n_eq);
        let mut eq_active = vec![true; n_eq];
        // For tracking L operations: maps active equality row index -> row operations from prior pivot steps.
        let row_l_ops: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n_eq];

        let mut eq_col_rows: Vec<Vec<usize>> = vec![Vec::new(); n];
        let mut eq_col_deg = vec![0usize; n];

        for (r, &(_, ref entries, rhs)) in qp.equalities.iter().enumerate() {
            let mut row = Vec::with_capacity(entries.len());
            let mut b = rhs;
            for &(var, coeff) in entries {
                if coeff == 0.0 {
                    continue;
                }
                if fixed[var] {
                    b -= coeff * fixed_val[var];
                } else {
                    row.push((var, coeff));
                }
            }
            compress_row(&mut row);
            let max_abs = row.iter().map(|&(_, c)| c.abs()).fold(0.0_f64, f64::max);
            if row.is_empty() || max_abs < ROUNDING {
                if b.abs() > LINEAR {
                    *detected_infeasible = true;
                }
                eq_active[r] = false;
                eq_init_scale.push(1.0);
            } else {
                // Scale down large-magnitude rows (e.g. water balances with `range / dt >> 1`) to
                // unit infinity norm without amplifying near-singular small-gradient rows above
                // `PIVOT_ABS_TOL`.
                let scale = max_abs.max(1.0);
                if scale > 1.0 {
                    let inv = 1.0 / scale;
                    for &mut (_, ref mut c) in &mut row {
                        *c *= inv;
                    }
                    b *= inv;
                }
                for &(var, _) in &row {
                    eq_col_rows[var].push(r);
                    eq_col_deg[var] += 1;
                }
                eq_init_scale.push(scale);
            }
            eq_rows.push(row);
            eq_rhs.push(b);
        }

        // Track BOTH forward (per-row) and backward (per-variable) elimination chain depth,
        // fanout, and coefficient amplification. Forward guards prevent chaining `V_0 -> V_1 -> ...`
        // and backward guards prevent reverse-order degree-1 condensing `V_T -> V_{T-1} -> ...`.
        Self {
            equalities: qp.equalities,
            eq_rows,
            eq_rhs,
            eq_init_scale,
            eq_active,
            row_l_ops,
            eq_col_rows,
            eq_col_deg,
            row_depth: vec![0usize; n_eq],
            row_amp: vec![1.0_f64; n_eq],
            out_depth: vec![0usize; n],
            out_amp: vec![1.0_f64; n],
            out_fanout: vec![1usize; n],
            eliminated: vec![false; n],
            pivots: Vec::new(),
            l_ops: Vec::new(),
        }
    }

    /// Protected interface variables, and forward elimination of the river
    /// transfer outputs named by the hints.
    fn eliminate_transfer_outputs(
        &mut self,
        qp: &QpProblem<'_>,
        fixed: &FixedVariables,
    ) -> Vec<bool> {
        let n = qp.n;
        let fixed = &fixed.fixed;
        let mut protected = vec![false; n];
        protected[n.saturating_sub(qp.n_aux)..n].fill(true);
        if let Some(hints) = qp.hints {
            for &v in &hints.protected_interfaces {
                if v < n {
                    protected[v] = true;
                }
            }

            // Pass A: eliminate explicit river-transfer outputs (`rf[k]`) in forward topological
            // order. Each transfer output is a causal function of primary flows and earlier transfers,
            // so forward substitution collapses wide distributed-delay convolutions onto coarse flows
            // in one O(nnz) sweep without intermediate fill explosion.
            if !hints.transfer_vars.is_empty() {
                let mut transfer_rank = vec![usize::MAX; n];
                for (k, &v) in hints.transfer_vars.iter().enumerate() {
                    if v < n {
                        transfer_rank[v] = k;
                    }
                }
                let mut is_storage = vec![false; n];
                for &v in &hints.storage_vars {
                    if v < n {
                        is_storage[v] = true;
                    }
                }
                for (k, &var) in hints.transfer_vars.iter().enumerate() {
                    if var >= n || fixed[var] || self.eliminated[var] || protected[var] {
                        continue;
                    }
                    // Identify the unique defining equality row for `rf[k]`: contains `var`, no
                    // storage variables, and no later transfer variable `rf[m]` (`m > k`).
                    let mut def_row: Option<(usize, f64, f64)> = None;
                    for &r in &self.eq_col_rows[var] {
                        if !self.eq_active[r] {
                            continue;
                        }
                        let row = &self.eq_rows[r];
                        if row.is_empty() || row.len() > 64 {
                            continue;
                        }
                        if row.iter().any(|&(v, _)| {
                            is_storage[v]
                                || (transfer_rank[v] != usize::MAX && transfer_rank[v] > k)
                        }) {
                            continue;
                        }
                        let Ok(pos) = row.binary_search_by_key(&var, |&(v, _)| v) else {
                            continue;
                        };
                        let coeff = row[pos].1;
                        let max_abs = row.iter().map(|&(_, c)| c.abs()).fold(0.0_f64, f64::max);
                        let thresh = (PIVOT_REL_TOL * max_abs).max(PIVOT_ABS_TOL);
                        if coeff.abs() < thresh {
                            continue;
                        }
                        let inv_abs = 1.0 / coeff.abs();
                        let other_max = row
                            .iter()
                            .filter(|&&(v, _)| v != var)
                            .map(|&(_, c)| c.abs())
                            .fold(0.0_f64, f64::max);
                        let step_amp = (other_max * inv_abs * self.row_amp[r]).max(self.row_amp[r]);
                        if step_amp > MAX_COEFF_AMP
                            || other_max * inv_abs * self.out_amp[var] > MAX_COEFF_AMP
                        {
                            continue;
                        }
                        def_row = Some((r, coeff, step_amp));
                        break;
                    }
                    let Some((r, pivot_val, step_amp)) = def_row else {
                        continue;
                    };
                    let inv_abs = 1.0 / pivot_val.abs();
                    let targets_ok = self.eq_col_rows[var].iter().all(|&tr| {
                        if tr == r || !self.eq_active[tr] {
                            return true;
                        }
                        let Ok(pos) = self.eq_rows[tr].binary_search_by_key(&var, |&(v, _)| v)
                        else {
                            return true;
                        };
                        let mult_abs = self.eq_rows[tr][pos].1.abs() * inv_abs;
                        mult_abs <= 10.0 && mult_abs * step_amp <= MAX_COEFF_AMP
                    });
                    if targets_ok {
                        self.commit_pivot(r, var, pivot_val, step_amp, false);
                    }
                }
            }
        }

        protected
    }

    /// Sparse pivots on the remaining rows in phases of increasing fill.
    fn eliminate_sparse(
        &mut self,
        fixed: &FixedVariables,
        protected: &[bool],
        detected_infeasible: &mut bool,
    ) {
        let fixed = &fixed.fixed;
        // Apply generic sparse elimination to the remaining rows.
        // Phase 0: exact non-increasing nnz (`total_net_fill <= 0`, zero or negative fill, up to len 12).
        // Phase 1: small Markowitz fill (`total_net_fill <= MAX_MARKOWITZ_FILL`).
        // Phase 2: coalescing DAG pivots (`deg < max_other_deg`) when no hints were supplied.
        let mut pending: Vec<usize> = (0..self.eq_active.len())
            .filter(|&r| self.eq_active[r])
            .collect();
        let mut next_pending = Vec::new();
        let mut outer_passes = 0usize;

        while outer_passes < 16 {
            outer_passes += 1;
            let mut eliminated_any = false;
            next_pending.clear();

            for phase in 0..3 {
                let mut phase_eliminated = 0usize;
                let mut deferred = Vec::new();
                let max_row_len = if phase == 0 { 12 } else { MAX_PIVOT_ROW_LEN };
                for &r in &pending {
                    if !self.eq_active[r] {
                        continue;
                    }
                    let row_len = self.eq_rows[r].len();
                    if row_len == 0 {
                        if self.eq_rhs[r].abs() > LINEAR {
                            *detected_infeasible = true;
                        }
                        self.eq_active[r] = false;
                        continue;
                    }
                    if row_len > max_row_len || self.row_depth[r] >= MAX_ELIM_DEPTH {
                        deferred.push(r);
                        continue;
                    }

                    let max_abs = self.eq_rows[r]
                        .iter()
                        .map(|&(_, c)| c.abs())
                        .fold(0.0_f64, f64::max);
                    if max_abs < PIVOT_ABS_TOL {
                        deferred.push(r);
                        continue;
                    }
                    let thresh = (PIVOT_REL_TOL * max_abs).max(PIVOT_ABS_TOL);

                    // Select best pivot column in row `r`.
                    let mut best: Option<(isize, usize, f64, f64)> = None;
                    for &(var, coeff) in &self.eq_rows[r] {
                        if self.eliminated[var]
                            || fixed[var]
                            || protected[var]
                            || coeff.abs() < thresh
                        {
                            continue;
                        }
                        if self.out_depth[var] >= MAX_ELIM_DEPTH
                            || self.out_fanout[var] > MAX_EXPAND_NNZ
                        {
                            continue;
                        }
                        let deg = self.eq_col_deg[var];
                        if deg == 0 {
                            continue;
                        }
                        let max_other_deg = self.eq_rows[r]
                            .iter()
                            .filter(|&&(v, _)| v != var)
                            .map(|&(v, _)| self.eq_col_deg[v])
                            .max()
                            .unwrap_or(0);
                        let pessimistic_fill = row_len.saturating_sub(2) * deg.saturating_sub(1);
                        if phase == 0 && deg > 96 && pessimistic_fill > 0 {
                            continue;
                        }
                        if phase == 1 && deg > 16 && pessimistic_fill > MAX_MARKOWITZ_FILL {
                            continue;
                        }
                        if phase == 2
                            && (row_len > MAX_PIVOT_ROW_LEN || deg > 96 || deg >= max_other_deg)
                        {
                            continue;
                        }

                        let inv_abs = 1.0 / coeff.abs();
                        let other_max = self.eq_rows[r]
                            .iter()
                            .filter(|&&(v, _)| v != var)
                            .map(|&(_, c)| c.abs())
                            .fold(0.0_f64, f64::max);
                        let ratio_max = other_max * inv_abs;
                        let step_amp = (ratio_max * self.row_amp[r]).max(self.row_amp[r]);
                        if step_amp > MAX_COEFF_AMP || ratio_max * self.out_amp[var] > MAX_COEFF_AMP
                        {
                            continue;
                        }
                        // Guard backward chain depth and amplification into RHS variables.
                        // (`out_fanout` only constrains a variable if that variable itself is later
                        // chosen as a pivot, so many derived variables may share one hub variable.)
                        let back_too_bad = self.eq_rows[r].iter().any(|&(v, c)| {
                            v != var
                                && (self.out_depth[var] + 1 > MAX_ELIM_DEPTH
                                    || c.abs() * inv_abs * self.out_amp[var] > MAX_COEFF_AMP)
                        });
                        if back_too_bad {
                            continue;
                        }

                        // Compute exact merged fill and target row bounds across active target rows.
                        let mut total_net_fill: isize = 0;
                        let mut too_bad = false;
                        if deg > 1 {
                            let target_cap = if phase == 2 { 128 } else { MAX_TARGET_ROW_LEN };
                            for &tr in &self.eq_col_rows[var] {
                                if tr == r || !self.eq_active[tr] {
                                    continue;
                                }
                                if self.row_depth[tr].max(self.row_depth[r] + 1) > MAX_ELIM_DEPTH {
                                    too_bad = true;
                                    break;
                                }
                                let Ok(pos) =
                                    self.eq_rows[tr].binary_search_by_key(&var, |&(v, _)| v)
                                else {
                                    continue;
                                };
                                let mult_abs = self.eq_rows[tr][pos].1.abs() * inv_abs;
                                if mult_abs > 10.0 || mult_abs * step_amp > MAX_COEFF_AMP {
                                    too_bad = true;
                                    break;
                                }
                                let mut added = 0usize;
                                for &(ov, _) in &self.eq_rows[r] {
                                    if ov != var
                                        && self.eq_rows[tr]
                                            .binary_search_by_key(&ov, |&(v, _)| v)
                                            .is_err()
                                    {
                                        added += 1;
                                    }
                                }
                                let new_len = self.eq_rows[tr].len() - 1 + added;
                                // Strictly non-growing target rows are always allowed regardless of
                                // existing row length (coalesces wide distributed-delay rows).
                                if new_len > self.eq_rows[tr].len() && new_len > target_cap {
                                    too_bad = true;
                                    break;
                                }
                                total_net_fill += added as isize - 1;
                            }
                        }
                        if too_bad {
                            continue;
                        }
                        if phase == 0 && total_net_fill > 0 {
                            continue;
                        }
                        if phase == 1 && total_net_fill > MAX_MARKOWITZ_FILL as isize {
                            continue;
                        }
                        if phase == 2
                            && total_net_fill > ((row_len.saturating_sub(1)) * deg) as isize
                        {
                            continue;
                        }
                        let score = total_net_fill * 64
                            + (self.row_depth[r].max(self.out_depth[var]) * 16 + row_len) as isize;
                        if best.is_none_or(|(bs, _, bc, _)| {
                            score < bs || (score == bs && coeff.abs() > bc.abs())
                        }) {
                            best = Some((score, var, coeff, step_amp));
                        }
                    }

                    let Some((_, pivot_var, pivot_val, step_amp)) = best else {
                        deferred.push(r);
                        continue;
                    };

                    self.commit_pivot(r, pivot_var, pivot_val, step_amp, true);
                    eliminated_any = true;
                    phase_eliminated += 1;
                }
                pending = deferred;
                if phase == 0 && phase_eliminated >= 32 {
                    // Repeat zero-fill sweeps before moving to fill-creating pivots.
                    break;
                }
            }
            if !eliminated_any {
                break;
            }
            next_pending.extend(pending.iter().copied());
            std::mem::swap(&mut pending, &mut next_pending);
        }
    }
}

/// Exact affine expansion `d = c + T s` from reduced to original coordinates.
struct Expansion {
    n_red: usize,
    retained_vars: Vec<usize>,
    expand_c: Vec<f64>,
    expand_t: Vec<Vec<(usize, f64)>>,
}

impl Expansion {
    fn new(fixed: &FixedVariables, eliminated: &[bool], pivots: &[PivotStep]) -> Self {
        let FixedVariables { fixed, fixed_val } = fixed;
        let n = fixed.len();
        // Build retained variable index map.
        let mut retained_vars = Vec::with_capacity(n);
        let mut orig_to_red = vec![None; n];
        for j in 0..n {
            if !fixed[j] && !eliminated[j] {
                orig_to_red[j] = Some(retained_vars.len());
                retained_vars.push(j);
            }
        }
        let n_red = retained_vars.len();

        // Build exact affine expansion `d = expand_c + expand_t * s` in reverse pivot order.
        let mut expand_c = vec![0.0; n];
        let mut expand_t: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
        for j in 0..n {
            if fixed[j] {
                expand_c[j] = fixed_val[j];
            } else if let Some(k) = orig_to_red[j] {
                expand_t[j].push((k, 1.0));
            }
        }
        for step in pivots.iter().rev() {
            let inv_p = 1.0 / step.pivot_val;
            let mut c_p = step.rhs * inv_p;
            let mut acc: Vec<(usize, f64)> = Vec::new();
            for &(var, coeff) in &step.row_terms {
                let scale = -coeff * inv_p;
                c_p += scale * expand_c[var];
                for &(k, t_val) in &expand_t[var] {
                    acc.push((k, scale * t_val));
                }
            }
            compress_row(&mut acc);
            expand_c[step.pivot_var] = c_p;
            expand_t[step.pivot_var] = acc;
        }

        Self {
            n_red,
            retained_vars,
            expand_c,
            expand_t,
        }
    }
}

/// Equality rows left after elimination, rebuilt from the original equations.
struct RemainingEqualities {
    remaining_rows: Vec<usize>,
    eq_row_scales: Vec<f64>,
    a_mat: CscMatrix,
    b_red: Vec<f64>,
}

fn remaining_equalities(
    qp: &QpProblem<'_>,
    eq_active: &[bool],
    expansion: &Expansion,
    detected_infeasible: &mut bool,
) -> RemainingEqualities {
    let Expansion {
        n_red,
        expand_c,
        expand_t,
        ..
    } = expansion;
    let n_red = *n_red;
    // Transform remaining un-eliminated equality rows from the ORIGINAL equations (zero drift),
    // normalizing each row to unit infinity norm for numerical conditioning in PIQP.
    let mut remaining_rows = Vec::new();
    let mut eq_row_scales = Vec::new();
    let mut a_cols: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n_red];
    let mut b_red = Vec::new();
    for (r, &(_, ref orig_entries, orig_rhs)) in qp.equalities.iter().enumerate() {
        if !eq_active[r] {
            continue;
        }
        let (row_red, shift) = substitute_linear(orig_entries, expand_c, expand_t);
        let rhs = orig_rhs - shift;
        let max_abs = row_red
            .iter()
            .map(|&(_, v)| v.abs())
            .fold(0.0_f64, f64::max);
        if row_red.is_empty() || max_abs < ROUNDING {
            if rhs.abs() > LINEAR {
                *detected_infeasible = true;
            }
            continue;
        }
        let row_scale = max_abs.max(MIN_ROW_SCALE);
        let inv = 1.0 / row_scale;
        let red_row_idx = b_red.len();
        for &(k, v) in &row_red {
            let scaled = v * inv;
            if scaled.abs() >= ROUNDING {
                a_cols[k].push((red_row_idx, scaled));
            }
        }
        b_red.push(rhs * inv);
        remaining_rows.push(r);
        eq_row_scales.push(row_scale);
    }
    let a_mat = CscMatrix::from_columns(b_red.len(), a_cols);

    RemainingEqualities {
        remaining_rows,
        eq_row_scales,
        a_mat,
        b_red,
    }
}

/// Box on the reduced step: physical bounds, intersected with the trust radius.
fn step_box(qp: &QpProblem<'_>, retained_vars: &[usize]) -> (Vec<f64>, Vec<f64>) {
    let n_red = retained_vars.len();
    // Initialize reduced variable box bounds (including optional trust-region bounds on retained vars).
    let mut s_l = vec![f64::NEG_INFINITY; n_red];
    let mut s_u = vec![f64::INFINITY; n_red];
    for (k, &orig_var) in retained_vars.iter().enumerate() {
        let mut lo = qp.d_l[orig_var];
        let mut hi = qp.d_u[orig_var];
        if let Some(radius) = qp.trust_radius {
            lo = lo.max(-radius);
            hi = hi.min(radius);
        }
        s_l[k] = lo;
        s_u[k] = hi;
    }

    (s_l, s_u)
}

/// Inequality rows after presolve, with the origin of each merged bound.
struct ReducedInequalities {
    g_mat: CscMatrix,
    h_l: Vec<f64>,
    h_u: Vec<f64>,
    ineq_scales: Vec<f64>,
    ineq_rows: Vec<MergedRow>,
}

fn presolve_inequalities(
    qp: &QpProblem<'_>,
    pivots: &[PivotStep],
    expansion: &Expansion,
    (s_l, s_u): (&[f64], &[f64]),
    detected_infeasible: &mut bool,
) -> ReducedInequalities {
    let Expansion {
        n_red,
        expand_c,
        expand_t,
        ..
    } = expansion;
    let n_red = *n_red;
    // Collect reduced inequality rows: original inequalities + physical bounds on eliminated variables.
    let mut raw_ineqs: Vec<(IneqOrigin, SparseRow, f64, f64)> =
        Vec::with_capacity(qp.inequalities.len() + pivots.len());
    for (ineq_idx, &(orig_con, ref entries, lo, hi)) in qp.inequalities.iter().enumerate() {
        if !lo.is_finite() && !hi.is_finite() {
            continue;
        }
        let (row_red, shift) = substitute_linear(entries, expand_c, expand_t);
        raw_ineqs.push((
            IneqOrigin::Original { orig_con, ineq_idx },
            row_red,
            lo - shift,
            hi - shift,
        ));
    }
    for step in pivots {
        let p = step.pivot_var;
        let lo = qp.d_l[p];
        let hi = qp.d_u[p];
        if !lo.is_finite() && !hi.is_finite() {
            continue;
        }
        raw_ineqs.push((
            IneqOrigin::ElimBound(p),
            expand_t[p].clone(),
            lo - expand_c[p],
            hi - expand_c[p],
        ));
    }

    // Presolve inequalities: drop constant rows (flagging contradictions), normalize each row,
    // prune lower/upper sides strictly unreachable inside `[s_l, s_u]`, and merge identical
    // normalized directions.
    let mut non_singleton_ineqs: Vec<(IneqOrigin, SparseRow, f64, f64, f64)> =
        Vec::with_capacity(raw_ineqs.len());

    for (origin, row_red, lo, hi) in raw_ineqs {
        let max_abs = row_red
            .iter()
            .map(|&(_, v)| v.abs())
            .fold(0.0_f64, f64::max);
        if row_red.is_empty() || max_abs < ROUNDING {
            if (lo.is_finite() && lo > LINEAR) || (hi.is_finite() && hi < -LINEAR) {
                *detected_infeasible = true;
            }
            continue;
        }
        non_singleton_ineqs.push((origin, row_red, lo, hi, max_abs));
    }

    let mut merged_map: HashMap<Vec<(usize, u64)>, usize> = HashMap::new();
    let mut g_rows: Vec<Vec<(usize, f64)>> = Vec::new();
    let mut h_l: Vec<f64> = Vec::new();
    let mut h_u: Vec<f64> = Vec::new();
    let mut ineq_scales: Vec<f64> = Vec::new();
    let mut ineq_rows: Vec<MergedRow> = Vec::new();

    for (origin, row_red, lo, hi, max_abs) in non_singleton_ineqs {
        // Normalize row to unit infinity norm (floored to avoid amplifying tiny
        // near-zero gradient rows), signed by first significant entry so identical directions
        // share one canonical key.
        let lead_sign = row_red
            .iter()
            .find(|&&(_, v)| v.abs() >= ROUNDING * max_abs)
            .map_or(1.0, |&(_, v)| v.signum());
        let row_scale = max_abs.max(MIN_ROW_SCALE);
        let scale = row_scale * lead_sign;
        let inv = 1.0 / scale;
        let norm_row: Vec<(usize, f64)> = row_red
            .iter()
            .filter_map(|&(k, v)| {
                let sv = v * inv;
                (sv.abs() >= ROUNDING).then_some((k, sv))
            })
            .collect();
        let (mut nlo, mut nhi) = if scale > 0.0 {
            (lo * inv, hi * inv)
        } else {
            (hi * inv, lo * inv)
        };

        // Prune bounds that no `s in [s_l, s_u]` comes near. Without a trust
        // radius there are no corrections, only the error of the program.
        let nearby = qp.trust_radius.map_or(LINEAR, |radius| NEARBY * radius);
        let mut row_min = 0.0;
        let mut row_max = 0.0;
        let mut all_bounded = true;
        for &(k, v) in &norm_row {
            let sl = s_l[k];
            let su = s_u[k];
            if !sl.is_finite() || !su.is_finite() || sl > su {
                all_bounded = false;
                break;
            }
            if v >= 0.0 {
                row_min += v * sl;
                row_max += v * su;
            } else {
                row_min += v * su;
                row_max += v * sl;
            }
        }
        if all_bounded {
            let margin_lo = nearby * (1.0 + row_min.abs());
            let margin_hi = nearby * (1.0 + row_max.abs());
            if nlo.is_finite() && nlo < row_min - margin_lo {
                nlo = f64::NEG_INFINITY;
            }
            if nhi.is_finite() && nhi > row_max + margin_hi {
                nhi = f64::INFINITY;
            }
            if !nlo.is_finite() && !nhi.is_finite() {
                continue;
            }
        }

        let key: Vec<(usize, u64)> = norm_row.iter().map(|&(k, v)| (k, v.to_bits())).collect();
        if let Some(&idx) = merged_map.get(&key) {
            let cand_lo = h_l[idx].max(nlo);
            let cand_hi = h_u[idx].min(nhi);
            if cand_lo <= cand_hi + ROUNDING {
                if nlo > h_l[idx] {
                    h_l[idx] = cand_lo;
                    ineq_rows[idx].lower_source = Some((origin, scale));
                    ineq_scales[idx] = ineq_scales[idx].max(row_scale);
                }
                if nhi < h_u[idx] {
                    h_u[idx] = cand_hi;
                    ineq_rows[idx].upper_source = Some((origin, scale));
                    ineq_scales[idx] = ineq_scales[idx].max(row_scale);
                }
                ineq_rows[idx].sources.push((origin, scale));
                continue;
            }
        }
        let idx = g_rows.len();
        merged_map.insert(key, idx);
        g_rows.push(norm_row);
        h_l.push(nlo);
        h_u.push(nhi);
        ineq_scales.push(row_scale);
        ineq_rows.push(MergedRow {
            lower_source: if nlo.is_finite() {
                Some((origin, scale))
            } else {
                None
            },
            upper_source: if nhi.is_finite() {
                Some((origin, scale))
            } else {
                None
            },
            sources: vec![(origin, scale)],
        });
    }

    let mut g_cols: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n_red];
    for (r, row) in g_rows.iter().enumerate() {
        for &(k, v) in row {
            g_cols[k].push((r, v));
        }
    }
    let g_mat = CscMatrix::from_columns(g_rows.len(), g_cols);

    ReducedInequalities {
        g_mat,
        h_l,
        h_u,
        ineq_scales,
        ineq_rows,
    }
}

/// Reduced objective `P = Tᵀ H T` (upper triangle) and `g = Tᵀ (∇f + H c)`.
fn reduced_objective(qp: &QpProblem<'_>, expansion: &Expansion) -> (CscMatrix, Vec<f64>, f64) {
    let Expansion {
        n_red,
        expand_c,
        expand_t,
        ..
    } = expansion;
    let n_red = *n_red;
    // Transform quadratic objective:
    //   g_hat = T^T (g + H c)
    //   H_hat = T^T H T  (upper triangular CSC)
    let mut w = qp.grad.to_vec();
    for &(i, j, val) in qp.hessian {
        if val == 0.0 {
            continue;
        }
        if i == j {
            w[i] += val * expand_c[i];
        } else {
            w[i] += val * expand_c[j];
            w[j] += val * expand_c[i];
        }
    }
    let mut g_red = vec![0.0; n_red];
    for (j, &wj) in w.iter().enumerate() {
        if wj == 0.0 {
            continue;
        }
        for &(k, t_jk) in &expand_t[j] {
            g_red[k] += wj * t_jk;
        }
    }

    let mut p_cols: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n_red];
    for &(i, j, val) in qp.hessian {
        if val == 0.0 {
            continue;
        }
        let ti = &expand_t[i];
        if ti.is_empty() {
            continue;
        }
        if i == j {
            for idx_a in 0..ti.len() {
                let (a, va) = ti[idx_a];
                p_cols[a].push((a, val * va * va));
                for &(b, vb) in &ti[idx_a + 1..] {
                    // ti is sorted so a < b.
                    p_cols[b].push((a, val * va * vb));
                }
            }
        } else {
            let tj = &expand_t[j];
            if tj.is_empty() {
                continue;
            }
            for &(a, va) in ti {
                for &(b, vb) in tj {
                    let prod = val * va * vb;
                    if a == b {
                        p_cols[a].push((a, 2.0 * prod));
                    } else if a < b {
                        p_cols[b].push((a, prod));
                    } else {
                        p_cols[a].push((b, prod));
                    }
                }
            }
        }
    }
    let p_upper = CscMatrix::from_columns(n_red, p_cols);

    // ½ cᵀ(g + w) = gᵀc + ½ cᵀHc. This constant cancels from the
    // minimizer but not from the predicted reduction relative to d=0.
    let offset = expand_c
        .iter()
        .zip(qp.grad)
        .zip(w)
        .map(|((&c, &g), w)| 0.5 * c * (g + w))
        .sum();
    (p_upper, g_red, offset)
}

impl ReducedQp {
    /// Solve the pivot equations with retained increments fixed at zero.
    pub(crate) fn particular_correction(
        &self,
        values: &[f64],
        targets: &[f64],
        correction: &mut [f64],
    ) {
        correction.fill(0.);
        for p in &self.pivots {
            correction[p.pivot_var] = (targets[p.orig_con] - values[p.orig_con]) / p.row_scale;
        }
        for &(target, source, multiplier) in &self.l_ops {
            correction[self.pivots[target].pivot_var] -=
                multiplier * correction[self.pivots[source].pivot_var];
        }
        for p in self.pivots.iter().rev() {
            let rest = p
                .row_terms
                .iter()
                .map(|&(col, a)| a * correction[col])
                .sum::<f64>();
            correction[p.pivot_var] = (correction[p.pivot_var] - rest) / p.pivot_val;
        }
    }

    /// Expand a reduced step `s` to `d = c + T s` using a given particular vector `c`.
    pub(crate) fn expand_with_particular(&self, c: &[f64], s: &[f64], out: &mut [f64]) {
        out.copy_from_slice(c);
        for (j, t_row) in self.expand_t.iter().enumerate() {
            let mut sum = out[j];
            for &(k, v) in t_row {
                sum += v * s[k];
            }
            out[j] = sum;
        }
    }

    /// Compute the shifted reduced-QP right-hand sides `(b_soc, hl_soc, hu_soc)`
    /// for a Fletcher-Leyffer second-order correction from current trial
    /// `(y = x + d_cur, g_y)` with `d_cur = c_cur + T s_cur` and pivot increment
    /// `dc` (`c_next = c_cur + dc`).
    ///
    /// Preserves the exact matrices `A_red` and `G_red` so PIQP reuses its
    /// sparse factorization while conserving water across every remaining
    /// equality and respecting eliminated bounds and linearized inequalities.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn shifted_rhs(
        &self,
        qp: &QpProblem<'_>,
        g_y: &[f64],
        g_l: &[f64],
        g_u: &[f64],
        s_cur: &[f64],
        c_next: &[f64],
        dc: &[f64],
    ) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let m_a = self.b_red.len();
        let m_g = self.h_l.len();

        // Compute `a_s = A_red * s_cur`.
        let mut b_soc = vec![0.0; m_a];
        for (col, &sc) in s_cur.iter().enumerate() {
            if sc == 0.0 {
                continue;
            }
            let start = self.a_mat.col_ptr[col] as usize;
            let end = self.a_mat.col_ptr[col + 1] as usize;
            for idx in start..end {
                b_soc[self.a_mat.row_idx[idx] as usize] += self.a_mat.values[idx] * sc;
            }
        }
        for ((&row_idx, &scale), b_val) in self
            .remaining_rows
            .iter()
            .zip(&self.eq_row_scales)
            .zip(&mut b_soc)
        {
            let (orig_con, entries, _) = &qp.equalities[row_idx];
            let j_dc: f64 = entries.iter().map(|&(v, c)| c * dc[v]).sum();
            *b_val += ((g_l[*orig_con] - g_y[*orig_con]) - j_dc) / scale;
        }

        // Compute `g_s = G_red * s_cur`.
        let mut g_s = vec![0.0; m_g];
        for (col, &sc) in s_cur.iter().enumerate() {
            if sc == 0.0 {
                continue;
            }
            let start = self.g_mat.col_ptr[col] as usize;
            let end = self.g_mat.col_ptr[col + 1] as usize;
            for idx in start..end {
                g_s[self.g_mat.row_idx[idx] as usize] += self.g_mat.values[idx] * sc;
            }
        }

        let mut hl_soc = vec![f64::NEG_INFINITY; m_g];
        let mut hu_soc = vec![f64::INFINITY; m_g];
        for (r, meta) in self.ineq_rows.iter().enumerate() {
            let need_lo = self.h_l[r].is_finite();
            let need_hi = self.h_u[r].is_finite();
            let mut lo = f64::NEG_INFINITY;
            let mut hi = f64::INFINITY;
            let gs = g_s[r];
            for &(origin, scale) in &meta.sources {
                let inv = 1.0 / scale;
                let (nlo, nhi) = match origin {
                    IneqOrigin::ElimBound(p) => {
                        let a = if qp.d_l[p].is_finite() {
                            qp.d_l[p] - c_next[p]
                        } else {
                            f64::NEG_INFINITY
                        };
                        let b = if qp.d_u[p].is_finite() {
                            qp.d_u[p] - c_next[p]
                        } else {
                            f64::INFINITY
                        };
                        if scale > 0.0 {
                            (a * inv, b * inv)
                        } else {
                            (b * inv, a * inv)
                        }
                    }
                    IneqOrigin::Original { orig_con, ineq_idx } if orig_con >= g_y.len() => {
                        let (_, entries, q_lo, q_hi) = &qp.inequalities[ineq_idx];
                        let c_dot: f64 = entries.iter().map(|&(v, c)| c * c_next[v]).sum();
                        let a = if q_lo.is_finite() {
                            *q_lo - c_dot
                        } else {
                            f64::NEG_INFINITY
                        };
                        let b = if q_hi.is_finite() {
                            *q_hi - c_dot
                        } else {
                            f64::INFINITY
                        };
                        if scale > 0.0 {
                            (a * inv, b * inv)
                        } else {
                            (b * inv, a * inv)
                        }
                    }
                    IneqOrigin::Original { orig_con, ineq_idx } => {
                        let entries = &qp.inequalities[ineq_idx].1;
                        let j_dc: f64 = entries.iter().map(|&(v, c)| c * dc[v]).sum();
                        let a = if g_l[orig_con].is_finite() {
                            g_l[orig_con] - g_y[orig_con] - j_dc
                        } else {
                            f64::NEG_INFINITY
                        };
                        let b = if g_u[orig_con].is_finite() {
                            g_u[orig_con] - g_y[orig_con] - j_dc
                        } else {
                            f64::INFINITY
                        };
                        if scale > 0.0 {
                            (
                                if a.is_finite() {
                                    gs + a * inv
                                } else {
                                    f64::NEG_INFINITY
                                },
                                if b.is_finite() {
                                    gs + b * inv
                                } else {
                                    f64::INFINITY
                                },
                            )
                        } else {
                            (
                                if b.is_finite() {
                                    gs + b * inv
                                } else {
                                    f64::NEG_INFINITY
                                },
                                if a.is_finite() {
                                    gs + a * inv
                                } else {
                                    f64::INFINITY
                                },
                            )
                        }
                    }
                };
                if need_lo {
                    lo = lo.max(nlo);
                }
                if need_hi {
                    hi = hi.min(nhi);
                }
            }
            if need_lo && need_hi && lo > hi {
                let mid = 0.5 * (lo + hi);
                lo = mid;
                hi = mid;
            }
            if need_lo {
                hl_soc[r] = lo;
            }
            if need_hi {
                hu_soc[r] = hi;
            }
        }
        (b_soc, hl_soc, hu_soc)
    }

    /// Compute the shifted reduced objective gradient `g_red + T^T H (c_next - c_0)`
    /// for a Fletcher-Leyffer second-order correction.
    pub(crate) fn shifted_grad(&self, qp: &QpProblem<'_>, c_next: &[f64]) -> Vec<f64> {
        let mut g_soc = self.g_red.clone();
        if qp.hessian.is_empty() {
            return g_soc;
        }
        let mut w = vec![0.0; self.n_orig];
        for &(i, j, val) in qp.hessian {
            if val == 0.0 {
                continue;
            }
            let dci = c_next[i] - self.expand_c[i];
            let dcj = c_next[j] - self.expand_c[j];
            if i == j {
                w[i] += val * dci;
            } else {
                w[i] += val * dcj;
                w[j] += val * dci;
            }
        }
        for (j, &wj) in w.iter().enumerate() {
            if wj != 0.0 {
                for &(k, t_jk) in &self.expand_t[j] {
                    g_soc[k] += wj * t_jk;
                }
            }
        }
        g_soc
    }

    /// Expand a reduced step `s` to `d = c + T s`.
    pub(crate) fn expand_primal(&self, s: &[f64]) -> Vec<f64> {
        let mut d = self.expand_c.clone();
        for (j, t_row) in self.expand_t.iter().enumerate() {
            let mut sum = d[j];
            for &(k, v) in t_row {
                sum += v * s[k];
            }
            d[j] = sum;
        }
        d
    }

    /// Expand primal step `s` and recover exact original-coordinate KKT multipliers `(lambda, z_box)`
    /// satisfying `grad + H d + J^T lambda + z_box = 0`.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn expand_and_recover_duals(
        &self,
        qp: &QpProblem<'_>,
        m_orig: usize,
        s: &[f64],
        y_red: &[f64],
        z_l_red: &[f64],
        z_u_red: &[f64],
        z_bl_red: &[f64],
        z_bu_red: &[f64],
    ) -> ExpandedSolution {
        let d = self.expand_primal(s);
        let mut lambda = vec![0.0; m_orig];
        let mut z_box = vec![0.0; self.n_orig];

        // 1. Remaining equality multipliers map directly to their original constraints,
        //    unscaling by each row's infinity-norm factor.
        for ((&row, &row_scale), &y_val) in self
            .remaining_rows
            .iter()
            .zip(&self.eq_row_scales)
            .zip(y_red)
        {
            lambda[qp.equalities[row].0] = y_val / row_scale;
        }

        // 2. Reduced inequality row multipliers map back to original inequalities or eliminated bounds.
        for (r, meta) in self.ineq_rows.iter().enumerate() {
            let zl = z_l_red[r];
            let zu = z_u_red[r];
            // Normalized row is `orig_row / scale`.
            // In PIQP stationarity: `G_norm^T (zu - zl) = orig_row^T ((zu - zl) / scale)`.
            // For `scale > 0`: upper bound came from `upper_source` (`+zu / scale`), lower from `lower_source` (`-zl / scale`).
            // For `scale < 0`: `nlo = hi / scale`, `nhi = lo / scale`, so `zu` corresponds to lower bound of original row
            // (`+zu / scale < 0`) and `-zl` corresponds to upper bound of original row (`-zl / scale > 0`).
            // In both signs, `zu / scale` belongs to `upper_source` and `-zl / scale` belongs to `lower_source`!
            if zu != 0.0
                && let Some((origin, scale)) = meta.upper_source
            {
                let contrib = zu / scale;
                match origin {
                    IneqOrigin::Original { orig_con, .. } => lambda[orig_con] += contrib,
                    IneqOrigin::ElimBound(v) => z_box[v] += contrib,
                }
            }
            if zl != 0.0
                && let Some((origin, scale)) = meta.lower_source
            {
                let contrib = -zl / scale;
                match origin {
                    IneqOrigin::Original { orig_con, .. } => lambda[orig_con] += contrib,
                    IneqOrigin::ElimBound(v) => z_box[v] += contrib,
                }
            }
        }

        // 3. Retained box multipliers map directly to their original variables.
        for (k, &orig_var) in self.retained_vars.iter().enumerate() {
            z_box[orig_var] += z_bu_red[k] - z_bl_red[k];
        }

        // 4. Compute stationarity residual `r = grad + H d + A_rem^T lambda_rem + G_orig^T lambda_ineq + z_box`.
        let mut res = qp.grad.to_vec();
        for &(i, j, val) in qp.hessian {
            if val == 0.0 {
                continue;
            }
            if i == j {
                res[i] += val * d[i];
            } else {
                res[i] += val * d[j];
                res[j] += val * d[i];
            }
        }
        for &(orig_con, ref entries, _) in qp.equalities {
            let lam = lambda[orig_con];
            if lam != 0.0 {
                for &(var, coeff) in entries {
                    res[var] += coeff * lam;
                }
            }
        }
        for &(orig_con, ref entries, _, _) in qp.inequalities {
            let lam = lambda[orig_con];
            if lam != 0.0 {
                for &(var, coeff) in entries {
                    res[var] += coeff * lam;
                }
            }
        }
        for j in 0..self.n_orig {
            res[j] += z_box[j];
        }

        // 5. Recover eliminated equality multipliers via `A_E^T lambda_E = -r_E`,
        //    using `A_E = L U`:
        //    (a) Forward solve `U^T tilde_lam = -r_E`
        //    (b) Backward solve `L^T lambda_E = tilde_lam`
        let n_piv = self.pivots.len();
        let mut tilde = vec![0.0; n_piv];
        for (k, step) in self.pivots.iter().enumerate() {
            let t = -res[step.pivot_var] / step.pivot_val;
            tilde[k] = t;
            for &(var, coeff) in &step.row_terms {
                res[var] += coeff * t;
            }
        }
        for &(target, source, mult) in self.l_ops.iter().rev() {
            tilde[source] -= mult * tilde[target];
        }
        for (k, step) in self.pivots.iter().enumerate() {
            lambda[step.orig_con] = tilde[k] / step.row_scale;
        }

        // 6. Any fixed variable's box multiplier balances its remaining stationarity residual.
        //    `res[j]` already holds `grad[j] + (H d)[j] + (A_rem^T lambda_rem)[j] + (G^T lambda_ineq)[j]`
        //    because fixed variables never appear in `pivots`; adding `A_E^T lambda_E` completes it in O(nnz).
        #[cfg(test)]
        {
            let is_fixed: Vec<bool> = (0..self.n_orig)
                .map(|j| (qp.d_u[j] - qp.d_l[j]).abs() <= ROUNDING && qp.d_l[j].is_finite())
                .collect();
            if is_fixed.iter().any(|&f| f) {
                let mut is_elim_eq = vec![false; m_orig];
                for step in &self.pivots {
                    is_elim_eq[step.orig_con] = true;
                }
                for &(orig_con, ref entries, _) in qp.equalities {
                    if is_elim_eq[orig_con] {
                        let lam = lambda[orig_con];
                        if lam != 0.0 {
                            for &(var, coeff) in entries {
                                if is_fixed[var] {
                                    res[var] += coeff * lam;
                                }
                            }
                        }
                    }
                }
                for j in 0..self.n_orig {
                    if is_fixed[j] {
                        z_box[j] = -res[j];
                    }
                }
            }
        }

        ExpandedSolution {
            d,
            lambda,
            #[cfg(test)]
            z_box,
        }
    }
}

fn compress_row(row: &mut Vec<(usize, f64)>) {
    row.sort_unstable_by_key(|&(v, _)| v);
    let mut write = 0;
    let mut i = 0;
    while i < row.len() {
        let v = row[i].0;
        let mut sum = row[i].1;
        i += 1;
        while i < row.len() && row[i].0 == v {
            sum += row[i].1;
            i += 1;
        }
        if sum.abs() > ROUNDING {
            row[write] = (v, sum);
            write += 1;
        }
    }
    row.truncate(write);
}

fn substitute_linear(
    entries: &[(usize, f64)],
    expand_c: &[f64],
    expand_t: &[Vec<(usize, f64)>],
) -> (Vec<(usize, f64)>, f64) {
    let mut shift = 0.0;
    let mut acc = Vec::new();
    for &(var, coeff) in entries {
        if coeff == 0.0 {
            continue;
        }
        shift += coeff * expand_c[var];
        for &(k, t_val) in &expand_t[var] {
            acc.push((k, coeff * t_val));
        }
    }
    compress_row(&mut acc);
    (acc, shift)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::optimization::nlp::piqp::{PiqpConfig, PiqpSolver, PiqpStatus};

    #[test]
    fn reduced_qp_matches_full_qp_primal_objective_and_kkt_multipliers() {
        // 6 variables:
        // d0: fixed at 0.25
        // d1, d2: coupled eliminated equalities with nonzero L and U + nonzero RHS:
        //   eq0: d1 + 2 d2 + d3 + d0 = 0.5
        //   eq1: 3 d1 + 7 d2 + 4 d3 - d4 = 1.2
        // d5: eliminated output variable `d5 - 1.5 d3 + 0.5 d4 = -0.3` with active upper bound `d5 <= 0.4`
        // Remaining inequalities:
        //   ineq0: -0.5 <= d3 + d4 <= 1.5
        //   ineq1 (singleton on d3): -0.2 <= 2.0 * d3 <= 1.2
        //   ineq2 (duplicate of ineq0 scaled by -2): -2.0 <= -2 d3 - 2 d4 <= 0.8
        let n = 6;
        let grad = [1.0, -2.0, 0.5, -3.0, -1.5, 2.0];
        let hessian = vec![
            (0, 0, 2.0),
            (1, 1, 4.0),
            (1, 2, 0.5),
            (2, 2, 3.0),
            (3, 3, 5.0),
            (3, 4, -1.0),
            (4, 4, 4.0),
            (5, 5, 2.5),
            (3, 5, 0.3),
        ];
        let equalities = vec![
            (0, vec![(0, 1.0), (1, 1.0), (2, 2.0), (3, 1.0)], 0.5),
            (1, vec![(1, 3.0), (2, 7.0), (3, 4.0), (4, -1.0)], 1.2),
            (2, vec![(3, -1.5), (4, 0.5), (5, 1.0)], -0.3),
        ];
        let inequalities = vec![
            (3, vec![(3, 1.0), (4, 1.0)], -0.5, 1.5),
            (4, vec![(3, 2.0)], -0.2, 1.2),
            (5, vec![(3, -2.0), (4, -2.0)], -2.0, 0.8),
        ];
        let d_l = [0.25, -5.0, -5.0, -2.0, -2.0, -2.0];
        let d_u = [0.25, 5.0, 5.0, 2.0, 2.0, 0.4];

        let qp = QpProblem {
            n,
            grad: &grad,
            hessian: &hessian,
            equalities: &equalities,
            inequalities: &inequalities,
            d_l: &d_l,
            d_u: &d_u,
            trust_radius: None,
            hints: None,
            n_aux: 0,
        };
        let reduced = reduce_qp(&qp);
        assert!(!reduced.detected_infeasible);
        assert_eq!(reduced.n_red, 2, "expected only d3 and d4 to remain");

        // 1. Verify exact algebraic equivalence on an arbitrary reduced vector `s = [0.3, -0.4]`.
        let s_test = [0.3, -0.4];
        let d_test = reduced.expand_primal(&s_test);
        for &(_, ref entries, rhs) in &equalities {
            let lhs: f64 = entries.iter().map(|&(v, c)| c * d_test[v]).sum();
            assert!((lhs - rhs).abs() < 1e-12, "eq mismatch: {lhs} vs {rhs}");
        }
        // Check the entire objective, including the nonzero particular step.
        let eval_orig = |d: &[f64]| -> f64 {
            let lin: f64 = grad.iter().zip(d).map(|(g, x)| g * x).sum();
            let mut quad = 0.0;
            for &(i, j, val) in &hessian {
                quad += if i == j {
                    0.5 * val * d[i] * d[i]
                } else {
                    val * d[i] * d[j]
                };
            }
            lin + quad
        };
        let eval_red = |s: &[f64]| -> f64 {
            let lin: f64 = reduced.g_red.iter().zip(s).map(|(g, x)| g * x).sum();
            let mut quad = 0.0;
            for col in 0..reduced.p_upper.ncols {
                let start = reduced.p_upper.col_ptr[col] as usize;
                let end = reduced.p_upper.col_ptr[col + 1] as usize;
                for idx in start..end {
                    let row = reduced.p_upper.row_idx[idx] as usize;
                    let val = reduced.p_upper.values[idx];
                    quad += if row == col {
                        0.5 * val * s[col] * s[col]
                    } else {
                        val * s[row] * s[col]
                    };
                }
            }
            lin + quad
        };
        assert!((eval_orig(&reduced.expand_c) - reduced.offset).abs() < 1e-12);
        assert!((eval_orig(&d_test) - eval_red(&s_test) - reduced.offset).abs() < 1e-12);

        // 2. Solve both reduced and full QPs with PIQP and compare primal & full KKT stationarity.
        let mut solver = PiqpSolver::new();
        let red_sol = solver
            .solve_qp(
                &reduced.p_upper,
                &reduced.g_red,
                &reduced.a_mat,
                &reduced.b_red,
                &reduced.g_mat,
                &reduced.h_l,
                &reduced.h_u,
                &reduced.s_l,
                &reduced.s_u,
                PiqpConfig::default(),
            )
            .unwrap();
        assert_eq!(red_sol.status, PiqpStatus::Solved);
        let expanded = reduced.expand_and_recover_duals(
            &qp,
            6,
            &red_sol.x,
            &red_sol.y,
            &red_sol.z_l,
            &red_sol.z_u,
            &red_sol.z_bl,
            &red_sol.z_bu,
        );

        // Solve full unreduced QP directly for reference.
        let p_full = CscMatrix::from_triplets(
            n,
            n,
            hessian
                .iter()
                .map(|&(i, j, v)| if i <= j { (i, j, v) } else { (j, i, v) }),
        );
        let a_full = CscMatrix::from_triplets(
            equalities.len(),
            n,
            equalities
                .iter()
                .enumerate()
                .flat_map(|(r, (_, entries, _))| entries.iter().map(move |&(c, v)| (r, c, v))),
        );
        let b_full: Vec<f64> = equalities.iter().map(|&(_, _, rhs)| rhs).collect();
        let g_full = CscMatrix::from_triplets(
            inequalities.len(),
            n,
            inequalities
                .iter()
                .enumerate()
                .flat_map(|(r, (_, entries, _, _))| entries.iter().map(move |&(c, v)| (r, c, v))),
        );
        let hl_full: Vec<f64> = inequalities.iter().map(|&(_, _, lo, _)| lo).collect();
        let hu_full: Vec<f64> = inequalities.iter().map(|&(_, _, _, hi)| hi).collect();
        let mut full_solver = PiqpSolver::new();
        let full_sol = full_solver
            .solve_qp(
                &p_full,
                &grad,
                &a_full,
                &b_full,
                &g_full,
                &hl_full,
                &hu_full,
                &d_l,
                &d_u,
                PiqpConfig::default(),
            )
            .unwrap();
        assert_eq!(full_sol.status, PiqpStatus::Solved);

        for j in 0..n {
            assert!(
                (expanded.d[j] - full_sol.x[j]).abs() < 1e-7,
                "primal mismatch at {j}: {} vs {}",
                expanded.d[j],
                full_sol.x[j]
            );
        }

        // Verify full KKT stationarity: grad + H d + J^T lambda + z_box = 0
        let mut stat = grad.to_vec();
        for &(i, j, val) in &hessian {
            if i == j {
                stat[i] += val * expanded.d[i];
            } else {
                stat[i] += val * expanded.d[j];
                stat[j] += val * expanded.d[i];
            }
        }
        for &(orig_con, ref entries, _) in &equalities {
            for &(v, c) in entries {
                stat[v] += c * expanded.lambda[orig_con];
            }
        }
        for &(orig_con, ref entries, _, _) in &inequalities {
            for &(v, c) in entries {
                stat[v] += c * expanded.lambda[orig_con];
            }
        }
        for (j, sj) in stat.iter_mut().enumerate().take(n) {
            *sj += expanded.z_box[j];
            assert!(
                sj.abs() < 1e-7,
                "KKT stationarity violation at var {j}: {}",
                *sj
            );
        }
    }

    #[test]
    fn coalescing_dag_reduction_prunes_unreachable_bounds_and_recovers_exact_duals() {
        // Two hub controls (0, 1) feed 6 intermediate transfer variables (2..8), which all feed
        // 3 downstream high-scale balance equations (rows 6..9) referencing storage variables (8..11).
        // Also includes an unreachable physical inequality bound (<= 1e9) that must be pruned.
        let n = 11;
        let grad = [-2.0, -1.5, 0.1, -0.2, 0.05, 0.1, -0.1, 0.2, 0.3, -0.4, 0.2];
        let mut hessian: Vec<(usize, usize, f64)> = (0..n).map(|i| (i, i, 2.0)).collect();
        hessian.push((0, 1, 0.4));

        let mut equalities = Vec::new();
        // Derived transfers: rf_k = w0 * q0 + w1 * q1 + rhs_k (unit scale)
        for k in 0..6 {
            let var = 2 + k;
            let w0 = 0.2 + 0.1 * k as f64;
            let w1 = 0.8 - 0.1 * k as f64;
            equalities.push((
                k,
                vec![(0, -w0), (1, -w1), (var, 1.0)],
                0.05 * (k as f64 - 2.0),
            ));
        }
        // High-scale balance rows summing all 6 transfers (scaled by 5000, mimicking range/dt)
        for j in 0..3 {
            let mut row = vec![(8 + j, 5000.0)];
            for k in 0..6 {
                row.push((2 + k, -250.0 * (1.0 + 0.1 * j as f64)));
            }
            equalities.push((6 + j, row, 100.0 * (j as f64 + 1.0)));
        }
        // Inequalities: one tight constraint on q0 + q1, one strictly unreachable huge bound.
        let inequalities = vec![
            (9, vec![(0, 1.0), (1, 1.0)], -1.0, 0.8),
            (10, vec![(0, 1.0), (1, -1.0)], -1e9, 1e9),
        ];
        let d_l = vec![-1.0; n];
        let d_u = vec![1.0; n];

        let qp = QpProblem {
            n,
            grad: &grad,
            hessian: &hessian,
            equalities: &equalities,
            inequalities: &inequalities,
            d_l: &d_l,
            d_u: &d_u,
            trust_radius: Some(0.9),
            hints: None,
            n_aux: 0,
        };
        let reduced = reduce_qp(&qp);
        assert!(!reduced.detected_infeasible);
        assert_eq!(
            reduced.n_red, 2,
            "all 6 transfers and 3 states should eliminate"
        );
        assert!(
            reduced
                .h_l
                .iter()
                .chain(&reduced.h_u)
                .all(|&v| !v.is_finite() || v.abs() < 1e3),
            "unreachable 1e9 bound should be pruned"
        );

        let mut solver = PiqpSolver::new();
        let red_sol = solver
            .solve_qp(
                &reduced.p_upper,
                &reduced.g_red,
                &reduced.a_mat,
                &reduced.b_red,
                &reduced.g_mat,
                &reduced.h_l,
                &reduced.h_u,
                &reduced.s_l,
                &reduced.s_u,
                PiqpConfig::default(),
            )
            .unwrap();
        assert_eq!(red_sol.status, PiqpStatus::Solved);
        let expanded = reduced.expand_and_recover_duals(
            &qp,
            11,
            &red_sol.x,
            &red_sol.y,
            &red_sol.z_l,
            &red_sol.z_u,
            &red_sol.z_bl,
            &red_sol.z_bu,
        );

        // Verify original equalities and KKT stationarity including high-scale pre-normalized rows.
        for &(_, ref entries, rhs) in &equalities {
            let lhs: f64 = entries.iter().map(|&(v, c)| c * expanded.d[v]).sum();
            assert!((lhs - rhs).abs() < 1e-6, "eq mismatch: {lhs} vs {rhs}");
        }
        let mut stat = grad.to_vec();
        for &(i, j, val) in &hessian {
            if i == j {
                stat[i] += val * expanded.d[i];
            } else {
                stat[i] += val * expanded.d[j];
                stat[j] += val * expanded.d[i];
            }
        }
        for &(orig_con, ref entries, _) in &equalities {
            for &(v, c) in entries {
                stat[v] += c * expanded.lambda[orig_con];
            }
        }
        for &(orig_con, ref entries, _, _) in &inequalities {
            for &(v, c) in entries {
                stat[v] += c * expanded.lambda[orig_con];
            }
        }
        for (j, sj) in stat.iter_mut().enumerate().take(n) {
            *sj += expanded.z_box[j];
            assert!(
                sj.abs() < 1e-6,
                "KKT stationarity violation at var {j}: {}",
                *sj
            );
        }
    }

    #[test]
    fn structure_hints_collapse_transfer_dag_and_long_substep_chain_preserving_interfaces() {
        // Controls q0 (0), q1 (1) feed a 2-stage transfer DAG rf0 (2), rf1 (3), rf2 (4),
        // which arrives into a 7-substep storage cell: v_start (5) -> vs0..vs5 (6..12) -> v_end (12).
        // `v_start` and `v_end` are protected interfaces, while all 3 transfers and all 6 substeps
        // (> MAX_ELIM_DEPTH) must collapse into a single endpoint balance with exact dual recovery.
        let n = 13;
        let grad = [
            -2.0, -1.5, 0.0, 0.0, 0.0, 0.2, 0.1, -0.1, 0.05, 0.0, -0.05, 0.1, -0.3,
        ];
        let hessian: Vec<(usize, usize, f64)> = (0..n).map(|i| (i, i, 2.0)).collect();
        let mut equalities = Vec::new();
        // Transfer DAG: rf0 = 0.6 q0, rf1 = 0.4 q1, rf2 = 0.5 rf0 + 0.5 rf1
        equalities.push((0, vec![(0, -0.6), (2, 1.0)], 0.02));
        equalities.push((1, vec![(1, -0.4), (3, 1.0)], -0.01));
        equalities.push((2, vec![(2, -0.5), (3, -0.5), (4, 1.0)], 0.03));
        // 7-substep storage chain: vs_{j+1} - vs_j = 0.1 * rf2 - 0.05 * q0
        let chain_vars = [5, 6, 7, 8, 9, 10, 11, 12];
        for j in 0..7 {
            equalities.push((
                3 + j,
                vec![
                    (0, 50.0),
                    (4, -100.0),
                    (chain_vars[j], -1000.0),
                    (chain_vars[j + 1], 1000.0),
                ],
                10.0 * (j as f64 - 3.0),
            ));
        }
        let inequalities = vec![];
        let d_l = vec![-1.0; n];
        let mut d_u = vec![1.0; n];
        // Tighten an interior sub-step bound to verify physical limits remain enforced.
        d_u[9] = 0.08;
        let hints = ReductionHints {
            transfer_vars: vec![2, 3, 4],
            storage_vars: chain_vars.to_vec(),
            protected_interfaces: vec![5, 12],
        };
        let qp = QpProblem {
            n,
            grad: &grad,
            hessian: &hessian,
            equalities: &equalities,
            inequalities: &inequalities,
            d_l: &d_l,
            d_u: &d_u,
            trust_radius: Some(0.9),
            hints: Some(&hints),
            n_aux: 0,
        };
        let reduced = reduce_qp(&qp);
        assert!(!reduced.detected_infeasible);
        // Controls (0, 1) and protected interfaces (5, 12) remain; all 3 transfers and 6 substeps vanish.
        assert_eq!(reduced.retained_vars, vec![0, 1, 5, 12]);
        assert_eq!(reduced.remaining_rows.len(), 1);

        let mut solver = PiqpSolver::new();
        let red_sol = solver
            .solve_qp(
                &reduced.p_upper,
                &reduced.g_red,
                &reduced.a_mat,
                &reduced.b_red,
                &reduced.g_mat,
                &reduced.h_l,
                &reduced.h_u,
                &reduced.s_l,
                &reduced.s_u,
                PiqpConfig::default(),
            )
            .unwrap();
        assert_eq!(red_sol.status, PiqpStatus::Solved);

        // Verify Fletcher-Leyffer second-order correction via shifted_rhs /
        // shifted_grad and factorization reuse (`solve_updated_rhs`): perturb
        // both pivot rows and the remaining water-balance row and confirm the
        // corrected step satisfies every equality and the interior bound d[9] <= 0.08.
        let targets = [0.02, -0.03, 0.04, 1., 4., 7., 2., -5., 8., 3.];
        let mut g_y = vec![0.0; 10];
        let mut d_cur = vec![0.0; n];
        reduced.expand_with_particular(&reduced.expand_c, &red_sol.x, &mut d_cur);
        for &(i, ref entries, _) in &equalities {
            let lhs: f64 = entries.iter().map(|&(j, a)| a * d_cur[j]).sum();
            g_y[i] = lhs;
        }
        // Inject a nonlinear defect on a pivot row and on the remaining row.
        g_y[3] += 0.015;
        g_y[0] -= 0.012;
        let mut dc = vec![0.0; n];
        reduced.particular_correction(&g_y, &targets, &mut dc);
        let c_next: Vec<f64> = reduced
            .expand_c
            .iter()
            .zip(&dc)
            .map(|(a, b)| a + b)
            .collect();
        let (b_soc, hl_soc, hu_soc) =
            reduced.shifted_rhs(&qp, &g_y, &targets, &targets, &red_sol.x, &c_next, &dc);
        let g_soc = reduced.shifted_grad(&qp, &c_next);
        let soc_sol = solver
            .solve_updated_rhs(
                &g_soc,
                &b_soc,
                &hl_soc,
                &hu_soc,
                None,
                None,
                PiqpConfig::default(),
            )
            .unwrap();
        assert_eq!(soc_sol.status, PiqpStatus::Solved);
        let mut d_soc = vec![0.0; n];
        reduced.expand_with_particular(&c_next, &soc_sol.x, &mut d_soc);
        let delta: Vec<f64> = d_soc.iter().zip(&d_cur).map(|(a, b)| a - b).collect();
        for &(i, ref entries, _) in &equalities {
            let linearized = g_y[i] + entries.iter().map(|&(j, a)| a * delta[j]).sum::<f64>();
            assert!(
                (linearized - targets[i]).abs() < 1e-8,
                "SOC violated equality {i}: {linearized} vs {}",
                targets[i]
            );
        }
        assert!(
            d_soc[9] <= 0.08 + 1e-7,
            "SOC violated eliminated substep bound d[9]: {}",
            d_soc[9]
        );
        let expanded = reduced.expand_and_recover_duals(
            &qp,
            10,
            &red_sol.x,
            &red_sol.y,
            &red_sol.z_l,
            &red_sol.z_u,
            &red_sol.z_bl,
            &red_sol.z_bu,
        );
        assert!(
            expanded.d[9] <= 0.08 + 1e-7,
            "interior substep bound violated: {}",
            expanded.d[9]
        );
        for &(_, ref entries, rhs) in &equalities {
            let lhs: f64 = entries.iter().map(|&(v, c)| c * expanded.d[v]).sum();
            assert!((lhs - rhs).abs() < 1e-6, "eq mismatch: {lhs} vs {rhs}");
        }
        let mut stat = grad.to_vec();
        for &(i, _, val) in &hessian {
            stat[i] += val * expanded.d[i];
        }
        for &(orig_con, ref entries, _) in &equalities {
            for &(v, c) in entries {
                stat[v] += c * expanded.lambda[orig_con];
            }
        }
        for (j, sj) in stat.iter_mut().enumerate().take(n) {
            *sj += expanded.z_box[j];
            assert!(
                sj.abs() < 1e-6,
                "KKT stationarity violation at var {j}: {}",
                *sj
            );
        }
    }
}
