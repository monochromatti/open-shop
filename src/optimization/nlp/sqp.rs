//! Structure-exploiting trust-region SQP solver backed by sparse equality elimination and PIQP.
//!
//! At each iterate `x`, the solver evaluates exact sparse first and second derivatives, eliminates
//! fixed variables and well-conditioned local equalities (`reduce.rs`), prepares a strictly
//! positive-definite reduced Hessian via congruence-scaled Gershgorin regularization, and solves
//! one unified exact L1 + L2 elastic convex QP (always primal feasible, algebraically identical
//! to the hard QP whenever constraints are consistent and the exact penalty parameter exceeds the
//! multiplier norm, and strictly convex on constraint residuals so conflicting linearizations
//! never stall). Steps are globalized with a Fletcher-Leyffer filter, trust region, and Maratos
//! second-order correction using the same unified subproblem.

use crate::{
    Error, SolveOptions,
    optimization::nlp::{
        NlpSolution, PhysicalFeasibility, Termination,
        piqp::{CscMatrix, PiqpConfig, PiqpSolution, PiqpSolver, PiqpStatus},
        reduce::{QpProblem, ReducedQp, ReductionHints, reduce_qp},
    },
};
use pounce_nlp::tnlp::{BoundsInfo, SparsityRequest, StartingPoint, TNLP};
use std::time::Instant;

const INF_BOUND: f64 = 1e19;

/// Persistent sparse sparsity structure cached once per NLP.
struct NlpStructure {
    n: usize,
    m: usize,
    x_l: Vec<f64>,
    x_u: Vec<f64>,
    g_l: Vec<f64>,
    g_u: Vec<f64>,
    is_eq: Vec<bool>,
    jac_rows: Vec<i32>,
    jac_cols: Vec<i32>,
    /// For each constraint row `r`, the list of `(jac_val_idx, col)` entries.
    row_jac_map: Vec<Vec<(usize, usize)>>,
    hess_rows: Vec<i32>,
    hess_cols: Vec<i32>,
}

impl NlpStructure {
    fn from_evaluator(evaluator: &mut dyn TNLP) -> Result<(Self, Vec<f64>), Error> {
        let info = evaluator
            .get_nlp_info()
            .ok_or_else(|| Error::Model("invalid nonlinear dimensions".into()))?;
        let (n, m) = (info.n as usize, info.m as usize);
        let (mut x_l, mut x_u) = (vec![0.0; n], vec![0.0; n]);
        let (mut g_l, mut g_u) = (vec![0.0; m], vec![0.0; m]);
        if !evaluator.get_bounds_info(BoundsInfo {
            x_l: &mut x_l,
            x_u: &mut x_u,
            g_l: &mut g_l,
            g_u: &mut g_u,
        }) {
            return Err(Error::Model("invalid nonlinear bounds".into()));
        }
        // Normalize large finite sentinels (>= 1e19) to true infinities.
        for v in x_l.iter_mut().chain(g_l.iter_mut()) {
            if *v <= -INF_BOUND {
                *v = f64::NEG_INFINITY;
            }
        }
        for v in x_u.iter_mut().chain(g_u.iter_mut()) {
            if *v >= INF_BOUND {
                *v = f64::INFINITY;
            }
        }
        let is_eq: Vec<bool> = (0..m)
            .map(|i| g_l[i].is_finite() && g_u[i].is_finite() && (g_u[i] - g_l[i]).abs() <= 1e-14)
            .collect();

        let (mut x0, mut zl, mut zu, mut lam) =
            (vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; m]);
        if !evaluator.get_starting_point(StartingPoint {
            init_x: true,
            x: &mut x0,
            init_z: false,
            z_l: &mut zl,
            z_u: &mut zu,
            init_lambda: false,
            lambda: &mut lam,
        }) {
            return Err(Error::Model("invalid nonlinear start".into()));
        }
        // Project initial point into finite box bounds to avoid invalid curve domains.
        for j in 0..n {
            if x_l[j] <= x_u[j] {
                x0[j] = x0[j].clamp(x_l[j], x_u[j]);
            }
        }

        let nnz_jac = info.nnz_jac_g.max(0) as usize;
        let mut jac_rows = vec![0i32; nnz_jac];
        let mut jac_cols = vec![0i32; nnz_jac];
        if nnz_jac > 0
            && !evaluator.eval_jac_g(
                None,
                false,
                SparsityRequest::Structure {
                    irow: &mut jac_rows,
                    jcol: &mut jac_cols,
                },
            )
        {
            return Err(Error::Model("failed to query Jacobian sparsity".into()));
        }
        let mut row_jac_map: Vec<Vec<(usize, usize)>> = vec![Vec::new(); m];
        for (k, (&r, &c)) in jac_rows.iter().zip(&jac_cols).enumerate() {
            row_jac_map[r as usize].push((k, c as usize));
        }

        let nnz_h = info.nnz_h_lag.max(0) as usize;
        let mut hess_rows = vec![0i32; nnz_h];
        let mut hess_cols = vec![0i32; nnz_h];
        if nnz_h > 0
            && !evaluator.eval_h(
                None,
                false,
                1.0,
                None,
                false,
                SparsityRequest::Structure {
                    irow: &mut hess_rows,
                    jcol: &mut hess_cols,
                },
            )
        {
            return Err(Error::Model("failed to query Hessian sparsity".into()));
        }

        Ok((
            Self {
                n,
                m,
                x_l,
                x_u,
                g_l,
                g_u,
                is_eq,
                jac_rows,
                jac_cols,
                row_jac_map,
                hess_rows,
                hess_cols,
            },
            x0,
        ))
    }

    fn violations(&self, x: &[f64], g: &[f64]) -> (f64, f64) {
        let mut v_inf = 0.0_f64;
        let mut v_l1 = 0.0_f64;
        for (j, &xj) in x.iter().enumerate().take(self.n) {
            let v = (self.x_l[j] - xj).max(xj - self.x_u[j]).max(0.0);
            v_inf = v_inf.max(v);
            v_l1 += v;
        }
        for (i, &gi) in g.iter().enumerate().take(self.m) {
            let v = if self.is_eq[i] {
                (gi - self.g_l[i]).abs()
            } else {
                (self.g_l[i] - gi).max(gi - self.g_u[i]).max(0.0)
            };
            v_inf = v_inf.max(v);
            v_l1 += v;
        }
        (v_inf, v_l1)
    }
}

/// Filter storing forbidden `(v_l1, obj)` pairs for SQP globalization.
struct Filter {
    entries: Vec<(f64, f64)>,
    max_viol: f64,
    max_v_inf: f64,
}

impl Filter {
    fn new(v0_l1: f64, v0_inf: f64) -> Self {
        Self {
            entries: Vec::new(),
            max_viol: (10.0_f64).max(2.0 * v0_l1),
            max_v_inf: (5.0_f64).max(5.0 * v0_inf),
        }
    }

    fn acceptable(&self, v_l1: f64, v_inf: f64, f: f64) -> bool {
        if !v_l1.is_finite()
            || !v_inf.is_finite()
            || !f.is_finite()
            || v_l1 > self.max_viol
            || v_inf > self.max_v_inf
        {
            return false;
        }
        const GAMMA_V: f64 = 1e-5;
        const GAMMA_F: f64 = 1e-5;
        self.entries
            .iter()
            .all(|&(vf, ff)| v_l1 <= (1.0 - GAMMA_V) * vf || f <= ff - GAMMA_F * v_l1)
    }

    fn add(&mut self, v: f64, f: f64) {
        self.entries.retain(|&(vf, ff)| !(v <= vf && f <= ff));
        self.entries.push((v, f));
    }
}

/// Add diagonal shift `diag_add` to upper-triangular CSC matrix `p`, ensuring every column has
/// a diagonal entry. Returns a new CSC matrix with sorted rows.
fn add_diagonal(p: &CscMatrix, diag_add: &[f64]) -> CscMatrix {
    let n = p.ncols;
    let mut cols: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
    for (col, col_entries) in cols.iter_mut().enumerate() {
        let start = p.col_ptr[col] as usize;
        let end = p.col_ptr[col + 1] as usize;
        let mut has_diag = false;
        for idx in start..end {
            let row = p.row_idx[idx] as usize;
            let mut val = p.values[idx];
            if row == col {
                val += diag_add[col];
                has_diag = true;
            }
            col_entries.push((row, val));
        }
        if !has_diag {
            col_entries.push((col, diag_add[col]));
        }
    }
    CscMatrix::from_columns_keep_pattern(n, cols)
}

/// Ensure every diagonal entry of `p` is at least `min_diag` without inflating off-diagonal
/// coupled SPD blocks.
fn clamp_min_diagonal(p: &CscMatrix, min_diag: f64) -> CscMatrix {
    let n = p.ncols;
    let mut diag = vec![0.0; n];
    for (col, d_col) in diag.iter_mut().enumerate() {
        let start = p.col_ptr[col] as usize;
        let end = p.col_ptr[col + 1] as usize;
        for idx in start..end {
            if p.row_idx[idx] as usize == col {
                *d_col = p.values[idx];
            }
        }
    }
    let diag_add: Vec<f64> = diag
        .iter()
        .map(|&d| if d < min_diag { min_diag - d } else { 0.0 })
        .collect();
    add_diagonal(p, &diag_add)
}

/// Make an upper-triangular symmetric CSC matrix strictly positive definite using
/// congruence-scaled Gershgorin diagonal modification (`D^{-1} (P + Delta) D^{-1}` strictly
/// diagonally dominant with `D_ii = w_i > 0`) while preserving its sparsity pattern.
fn convexify_scaled_gershgorin(p: &CscMatrix, min_diag: f64) -> CscMatrix {
    let n = p.ncols;
    let mut diag = vec![0.0; n];
    for (col, d_col) in diag.iter_mut().enumerate() {
        let start = p.col_ptr[col] as usize;
        let end = p.col_ptr[col + 1] as usize;
        for idx in start..end {
            if p.row_idx[idx] as usize == col {
                *d_col = p.values[idx];
            }
        }
    }
    let w: Vec<f64> = diag
        .iter()
        .map(|&d| {
            if d > 1e-6 {
                d.sqrt().clamp(1e-3, 1e4)
            } else {
                1.0
            }
        })
        .collect();
    let mut needed = vec![0.0; n];
    for col in 0..n {
        let start = p.col_ptr[col] as usize;
        let end = p.col_ptr[col + 1] as usize;
        for idx in start..end {
            let row = p.row_idx[idx] as usize;
            if row < col {
                let a = p.values[idx].abs();
                needed[row] += a * (w[row] / w[col]);
                needed[col] += a * (w[col] / w[row]);
            }
        }
    }
    let diag_add: Vec<f64> = (0..n)
        .map(|i| (needed[i] + min_diag - diag[i]).max(0.0))
        .collect();
    add_diagonal(p, &diag_add)
}

/// Evaluate quadratic form `0.5 s^T P s` for upper-triangular CSC `P`.
fn quad_form_upper(p: &CscMatrix, s: &[f64]) -> f64 {
    let mut sum = 0.0;
    for col in 0..p.ncols {
        let sc = s[col];
        if sc == 0.0 {
            continue;
        }
        let start = p.col_ptr[col] as usize;
        let end = p.col_ptr[col + 1] as usize;
        for idx in start..end {
            let row = p.row_idx[idx] as usize;
            let val = p.values[idx];
            if row == col {
                sum += 0.5 * val * sc * sc;
            } else {
                sum += val * s[row] * sc;
            }
        }
    }
    sum
}

/// Solution of the unified exact L1 + L2 elastic subproblem.
struct UnifiedQpSolution {
    sol: PiqpSolution,
    /// Maximum elastic constraint slack across all equalities and active inequalities.
    r_inf: f64,
}

/// Solve the unified exact L1 + L2 elastic reduced QP:
///
/// `min  0.5 s^T P s + g^T s + sum_i (mu w_i r_i + 0.5 gamma w_i r_i^2)`
/// `s.t. A s + r_a^+ - r_a^- = b`,
/// `     h_l <= G s + r_{gl} - r_{gu} <= h_u`,
/// `     s_l <= s <= s_u`, `r >= 0`.
///
/// Because `0 in [s_l, s_u]`, this subproblem is always primal feasible. Whenever the linearized
/// constraints are consistent and `mu * w_i > |lambda_i^*|`, the exact linear penalty forces
/// `r^* = 0` so the solution matches the hard QP identically. Because `gamma > 0`, conflicting
/// linearizations remain strictly convex in `r` and never stall.
///
/// An exact working-set loop solves over near-active and sticky-history inequality rows and
/// verifies every omitted row against `G * s` so the returned KKT point is globally optimal for
/// the full subproblem while keeping the PIQP sparsity pattern stable across iterations.
#[allow(clippy::too_many_arguments)]
fn solve_unified_qp(
    solver: &mut PiqpSolver,
    p_psd: &CscMatrix,
    reduced: &ReducedQp,
    mu: f64,
    gamma: f64,
    trust_radius: f64,
    cfg: PiqpConfig,
    active: &mut Vec<bool>,
    freeze_active: bool,
) -> Result<UnifiedQpSolution, Error> {
    let n_base = reduced.n_red;
    let m_a = reduced.b_red.len();
    let m_g = reduced.h_l.len();

    if !freeze_active || active.len() != m_g {
        active.clear();
        active.resize(m_g, false);
        let margin = (0.05 * trust_radius).max(1e-3);
        let mut n_active = 0usize;
        for (r, is_active) in active.iter_mut().enumerate() {
            if (reduced.h_l[r].is_finite() && reduced.h_l[r] > -margin)
                || (reduced.h_u[r].is_finite() && reduced.h_u[r] < margin)
            {
                *is_active = true;
                n_active += 1;
            }
        }
        if n_active >= (3 * m_g) / 4 {
            active.fill(true);
        }
    }

    let ws_tol = cfg.eps_abs.min(1e-7);
    let mut row_map = vec![usize::MAX; m_g];
    let mut ws_rows = Vec::with_capacity(m_g.min(256));
    let mut g_s = vec![0.0; m_g];

    for round in 0..5 {
        if round == 4 {
            active.fill(true);
        }
        ws_rows.clear();
        row_map.fill(usize::MAX);
        for (r, &is_act) in active.iter().enumerate() {
            if is_act {
                row_map[r] = ws_rows.len();
                ws_rows.push(r);
            }
        }
        let n_ws = ws_rows.len();

        // Count elastic slack variables: two per equality row, one per finite inequality side.
        let mut n_ineq_slacks = 0usize;
        for &orig_r in &ws_rows {
            if reduced.h_l[orig_r].is_finite() {
                n_ineq_slacks += 1;
            }
            if reduced.h_u[orig_r].is_finite() {
                n_ineq_slacks += 1;
            }
        }
        let n_slacks = 2 * m_a + n_ineq_slacks;
        let n_total = n_base + n_slacks;

        let mut c_aug = Vec::with_capacity(n_total);
        c_aug.extend_from_slice(&reduced.g_red);

        // Assemble P_aug = diag(p_psd, diag(quad_slacks)) directly in flat CSC format.
        let p_nnz_base = p_psd.values.len();
        let mut p_col_ptr = Vec::with_capacity(n_total + 1);
        p_col_ptr.extend_from_slice(&p_psd.col_ptr);
        let mut p_row_idx = Vec::with_capacity(p_nnz_base + n_slacks);
        p_row_idx.extend_from_slice(&p_psd.row_idx);
        let mut p_values = Vec::with_capacity(p_nnz_base + n_slacks);
        p_values.extend_from_slice(&p_psd.values);

        // Assemble A_aug = [A_base, +I, -I, 0] directly in flat CSC format.
        let a_nnz_base = reduced.a_mat.values.len();
        let mut a_col_ptr = Vec::with_capacity(n_total + 1);
        a_col_ptr.extend_from_slice(&reduced.a_mat.col_ptr);
        let mut a_row_idx = Vec::with_capacity(a_nnz_base + 2 * m_a);
        a_row_idx.extend_from_slice(&reduced.a_mat.row_idx);
        let mut a_values = Vec::with_capacity(a_nnz_base + 2 * m_a);
        a_values.extend_from_slice(&reduced.a_mat.values);

        // Assemble G_aug = [G_ws_base, 0, S_ineq] directly in flat CSC format.
        // Because `row_map` is strictly increasing on active rows, column sort order is preserved.
        let mut g_col_ptr = Vec::with_capacity(n_total + 1);
        let mut g_row_idx =
            Vec::with_capacity(reduced.g_mat.values.len().min(n_ws * 8) + n_ineq_slacks);
        let mut g_values =
            Vec::with_capacity(reduced.g_mat.values.len().min(n_ws * 8) + n_ineq_slacks);
        g_col_ptr.push(0);
        for col in 0..n_base {
            let start = reduced.g_mat.col_ptr[col] as usize;
            let end = reduced.g_mat.col_ptr[col + 1] as usize;
            for idx in start..end {
                let mapped = row_map[reduced.g_mat.row_idx[idx] as usize];
                if mapped != usize::MAX {
                    g_row_idx.push(mapped as i32);
                    g_values.push(reduced.g_mat.values[idx]);
                }
            }
            g_col_ptr.push(g_row_idx.len() as i32);
        }

        // Equality slack columns: 2 per equality row (`+r_a^+`, `-r_a^-`).
        let g_nnz_after_base = g_row_idx.len() as i32;
        let mut next_col = n_base;
        for row in 0..m_a {
            let w = reduced.eq_row_scales[row].clamp(1.0, 100.0);
            let lin = mu * w;
            let quad = (gamma * w).min(1e7);

            // r_a^+
            a_row_idx.push(row as i32);
            a_values.push(1.0);
            a_col_ptr.push(a_row_idx.len() as i32);
            p_row_idx.push(next_col as i32);
            p_values.push(quad);
            p_col_ptr.push(p_row_idx.len() as i32);
            g_col_ptr.push(g_nnz_after_base);
            c_aug.push(lin);
            next_col += 1;

            // r_a^-
            a_row_idx.push(row as i32);
            a_values.push(-1.0);
            a_col_ptr.push(a_row_idx.len() as i32);
            p_row_idx.push(next_col as i32);
            p_values.push(quad);
            p_col_ptr.push(p_row_idx.len() as i32);
            g_col_ptr.push(g_nnz_after_base);
            c_aug.push(lin);
            next_col += 1;
        }

        // Inequality slack columns: 1 per finite bound side (`+r_{gl}`, `-r_{gu}`).
        let a_nnz_after_eq = a_row_idx.len() as i32;
        let mut hl_ws = Vec::with_capacity(n_ws);
        let mut hu_ws = Vec::with_capacity(n_ws);
        for (ws_i, &orig_r) in ws_rows.iter().enumerate() {
            let lo = reduced.h_l[orig_r];
            let hi = reduced.h_u[orig_r];
            hl_ws.push(lo);
            hu_ws.push(hi);
            let w = reduced.ineq_scales[orig_r].clamp(1.0, 100.0);
            let lin = mu * w;
            let quad = (gamma * w).min(1e7);
            if lo.is_finite() {
                g_row_idx.push(ws_i as i32);
                g_values.push(1.0);
                g_col_ptr.push(g_row_idx.len() as i32);
                p_row_idx.push(next_col as i32);
                p_values.push(quad);
                p_col_ptr.push(p_row_idx.len() as i32);
                a_col_ptr.push(a_nnz_after_eq);
                c_aug.push(lin);
                next_col += 1;
            }
            if hi.is_finite() {
                g_row_idx.push(ws_i as i32);
                g_values.push(-1.0);
                g_col_ptr.push(g_row_idx.len() as i32);
                p_row_idx.push(next_col as i32);
                p_values.push(quad);
                p_col_ptr.push(p_row_idx.len() as i32);
                a_col_ptr.push(a_nnz_after_eq);
                c_aug.push(lin);
                next_col += 1;
            }
        }
        debug_assert_eq!(next_col, n_total);

        let p_aug = CscMatrix {
            nrows: n_total,
            ncols: n_total,
            col_ptr: p_col_ptr,
            row_idx: p_row_idx,
            values: p_values,
        };
        let a_aug = CscMatrix {
            nrows: m_a,
            ncols: n_total,
            col_ptr: a_col_ptr,
            row_idx: a_row_idx,
            values: a_values,
        };
        let g_aug = CscMatrix {
            nrows: n_ws,
            ncols: n_total,
            col_ptr: g_col_ptr,
            row_idx: g_row_idx,
            values: g_values,
        };

        let mut x_l_aug = Vec::with_capacity(n_total);
        x_l_aug.extend_from_slice(&reduced.s_l);
        x_l_aug.resize(n_total, 0.0);
        let mut x_u_aug = Vec::with_capacity(n_total);
        x_u_aug.extend_from_slice(&reduced.s_u);
        x_u_aug.resize(n_total, f64::INFINITY);

        let mut res = solver.solve_qp(
            &p_aug,
            &c_aug,
            &a_aug,
            &reduced.b_red,
            &g_aug,
            &hl_ws,
            &hu_ws,
            &x_l_aug,
            &x_u_aug,
            cfg,
        )?;
        let r_inf = res.x[n_base..]
            .iter()
            .copied()
            .fold(0.0_f64, |acc, v| acc.max(v.abs()));

        if n_ws < m_g && matches!(res.status, PiqpStatus::Solved | PiqpStatus::MaxIterReached) {
            g_s.fill(0.0);
            for col in 0..n_base {
                let sc = res.x[col];
                if sc == 0.0 {
                    continue;
                }
                let start = reduced.g_mat.col_ptr[col] as usize;
                let end = reduced.g_mat.col_ptr[col + 1] as usize;
                for idx in start..end {
                    let r = reduced.g_mat.row_idx[idx] as usize;
                    g_s[r] += reduced.g_mat.values[idx] * sc;
                }
            }
            let mut added = 0usize;
            for r in 0..m_g {
                if !active[r] {
                    let lo_viol = if reduced.h_l[r].is_finite() {
                        reduced.h_l[r] - g_s[r]
                    } else {
                        0.0
                    };
                    let hi_viol = if reduced.h_u[r].is_finite() {
                        g_s[r] - reduced.h_u[r]
                    } else {
                        0.0
                    };
                    if lo_viol > ws_tol || hi_viol > ws_tol {
                        active[r] = true;
                        added += 1;
                    }
                }
            }
            if added > 0 {
                if n_ws + added >= (3 * m_g) / 4 {
                    active.fill(true);
                }
                continue;
            }
        }

        if n_ws < m_g {
            let mut full_zl = vec![0.0; m_g];
            let mut full_zu = vec![0.0; m_g];
            for (ws_i, &orig_r) in ws_rows.iter().enumerate() {
                full_zl[orig_r] = res.z_l[ws_i];
                full_zu[orig_r] = res.z_u[ws_i];
            }
            res.z_l = full_zl;
            res.z_u = full_zu;
        }
        return Ok(UnifiedQpSolution { sol: res, r_inf });
    }

    unreachable!("working-set loop always terminates on round 4 with all rows active")
}

/// Solve an NLP using unified proximal-elastic trust-region SQP with sparse equality elimination
/// and PIQP.
pub(crate) fn solve<'a, 'f>(
    evaluator: &'a mut dyn TNLP,
    options: &SolveOptions,
    termination: Termination,
    mut physical_feasibility: Option<&'a mut PhysicalFeasibility<'f>>,
    hints: Option<&ReductionHints>,
) -> Result<NlpSolution, Error> {
    let started = Instant::now();
    let (structure, mut x) = NlpStructure::from_evaluator(evaluator)?;
    let (n, m) = (structure.n, structure.m);

    // Working numerical buffers reused across SQP iterations.
    let mut g_val = vec![0.0; m];
    let mut grad = vec![0.0; n];
    let mut jac_vals = vec![0.0; structure.jac_rows.len()];
    let mut hess_vals = vec![0.0; structure.hess_rows.len()];
    let mut lambda = vec![0.0; m];
    let mut have_multipliers = false;

    let mut f = evaluator
        .eval_f(&x, true)
        .filter(|v| v.is_finite())
        .ok_or_else(|| Error::Solver("initial objective evaluation failed".into()))?;
    if !evaluator.eval_g(&x, false, &mut g_val) {
        return Err(Error::Solver("initial constraint evaluation failed".into()));
    }
    let (mut v_inf, mut v_l1) = structure.violations(&x, &g_val);
    let mut best_feasible_x: Option<Vec<f64>> = None;
    let mut best_feasible_f = f64::INFINITY;
    if v_inf <= options.tolerance {
        best_feasible_x = Some(x.clone());
        best_feasible_f = f;
        if let Some(check) = physical_feasibility.as_deref_mut()
            && check(&x)
            && termination == Termination::Feasibility
        {
            return Ok(NlpSolution {
                x,
                status: 0,
                iterations: 0,
            });
        }
        if termination == Termination::Feasibility {
            return Ok(NlpSolution {
                x,
                status: 0,
                iterations: 0,
            });
        }
    }

    let mut filter = Filter::new(v_l1, v_inf);
    let mut trust_radius = 0.5_f64;
    let mut reg_diag = 1e-4_f64;
    let mut mu = 1e2_f64;
    let mut prev_step_inf = 1.0_f64;
    let mut solver = PiqpSolver::new();
    let mut iter_active: Vec<bool> = Vec::new();

    let max_iter = options.max_iterations.max(0) as usize;
    let tol = options.tolerance;
    let mut iterations = 0usize;
    let mut final_status = -1i32;

    // Buffers for trial evaluations and sparse diagonal secant curvature on nonsmooth kinks.
    let mut x_trial = vec![0.0; n];
    let mut g_trial = vec![0.0; m];
    let mut d_l = vec![0.0; n];
    let mut d_u = vec![0.0; n];
    let mut prev_x = vec![0.0; n];
    let mut prev_grad = vec![0.0; n];
    let mut prev_jac_vals = vec![0.0; structure.jac_rows.len()];
    let mut secant_diag = vec![0.0; n];
    let mut have_prev = false;
    let mut last_iter_s = 0.0_f64;
    let mut kink_stall_count = 0usize;
    let mut kink_feasible_hits = 0usize;
    let mut prev_kink_best_f = f64::INFINITY;
    let mut proximal_steps_left = 0usize;

    while iterations < max_iter {
        let elapsed_s = started.elapsed().as_secs_f64();
        let remaining_s = options.time_limit - elapsed_s;
        if elapsed_s >= options.time_limit
            || (termination == Termination::Optimality
                && iterations >= 2
                && proximal_steps_left == 0
                && elapsed_s + 0.5 * last_iter_s >= options.time_limit)
        {
            final_status = -4;
            break;
        }
        // Reserve the final 2-3 iterations before timeout for strong proximal feasibility
        // centering when holding a near-feasible iterate with better objective than any
        // previously feasible point.
        if termination == Termination::Optimality
            && iterations >= 2
            && proximal_steps_left == 0
            && v_inf > tol
            && v_inf <= 0.1
            && (best_feasible_x.is_none() || f < best_feasible_f - 1e-3 * (1.0 + f.abs()))
            && remaining_s > 0.02
            && remaining_s <= (4.0 * last_iter_s).min(0.2 * options.time_limit)
        {
            proximal_steps_left = 3;
            reg_diag = reg_diag.max(1e4);
            mu = mu.max(1e6);
        }
        let iter_started = Instant::now();

        // 1. Evaluate gradient, Jacobian, and exact Lagrangian Hessian at `x`.
        if !evaluator.eval_grad_f(&x, true, &mut grad) || grad.iter().any(|v| !v.is_finite()) {
            final_status = -8;
            break;
        }
        if !jac_vals.is_empty()
            && (!evaluator.eval_jac_g(
                Some(&x),
                false,
                SparsityRequest::Values {
                    values: &mut jac_vals,
                },
            ) || jac_vals.iter().any(|v| !v.is_finite()))
        {
            final_status = -8;
            break;
        }

        let mut hess_triplets: Vec<(usize, usize, f64)> = Vec::new();
        if termination == Termination::Optimality && !hess_vals.is_empty() {
            let zeros;
            let lam_slice = if have_multipliers {
                lambda.as_slice()
            } else {
                zeros = vec![0.0; m];
                &zeros
            };
            if evaluator.eval_h(
                Some(&x),
                false,
                1.0,
                Some(lam_slice),
                true,
                SparsityRequest::Values {
                    values: &mut hess_vals,
                },
            ) && hess_vals.iter().all(|v| v.is_finite())
            {
                let g_inf = grad.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
                let hess_entry_cap = (2e5_f64).max(100.0 * (1.0 + g_inf));
                hess_triplets.reserve(hess_vals.len());
                for (k, &val) in hess_vals.iter().enumerate() {
                    if val != 0.0 {
                        hess_triplets.push((
                            structure.hess_rows[k] as usize,
                            structure.hess_cols[k] as usize,
                            val.clamp(-hess_entry_cap, hess_entry_cap),
                        ));
                    }
                }
            }
        }

        // Update sparse diagonal secant curvature for coordinates with unmodeled curvature
        // (e.g. piecewise-linear table kinks where exact second derivatives vanish).
        if termination == Termination::Optimality && have_prev && have_multipliers {
            let mut y_diff = vec![0.0; n];
            for j in 0..n {
                y_diff[j] = grad[j] - prev_grad[j];
            }
            for (k, (&jv, &pjv)) in jac_vals.iter().zip(&prev_jac_vals).enumerate() {
                let djv = jv - pjv;
                if djv != 0.0 {
                    let r = structure.jac_rows[k] as usize;
                    let lam = lambda[r];
                    if lam != 0.0 {
                        let c = structure.jac_cols[k] as usize;
                        y_diff[c] += djv * lam;
                    }
                }
            }
            let mut hd = vec![0.0; n];
            for &(i, j, val) in &hess_triplets {
                let di = x[i] - prev_x[i];
                let dj = x[j] - prev_x[j];
                if i == j {
                    hd[i] += val * di;
                } else {
                    hd[i] += val * dj;
                    hd[j] += val * di;
                }
            }
            for j in 0..n {
                let dj = x[j] - prev_x[j];
                if dj.abs() > 1e-8 {
                    let rj = y_diff[j] - hd[j];
                    if rj * dj > 1e-12 {
                        let cur = (rj / dj).min(1e5);
                        secant_diag[j] = (0.5 * secant_diag[j] + 0.5 * cur).min(1e5);
                    } else if rj * dj < -1e-12 {
                        let cur = (0.5 * (rj / dj).abs()).min(1e5);
                        secant_diag[j] = (0.5 * secant_diag[j] + 0.5 * cur).min(1e5);
                    } else {
                        secant_diag[j] *= 0.5;
                    }
                } else {
                    secant_diag[j] *= 0.8;
                }
                if secant_diag[j] > 1e-6 {
                    hess_triplets.push((j, j, secant_diag[j]));
                }
            }
        }
        prev_x.copy_from_slice(&x);
        prev_grad.copy_from_slice(&grad);
        prev_jac_vals.copy_from_slice(&jac_vals);
        have_prev = true;

        // Check KKT optimality residual when feasible with current multipliers.
        if have_multipliers && v_inf <= tol && termination == Termination::Optimality {
            let mut dual_inf = 0.0_f64;
            let mut grad_lag = grad.clone();
            for (k, &val) in jac_vals.iter().enumerate() {
                let r = structure.jac_rows[k] as usize;
                let c = structure.jac_cols[k] as usize;
                grad_lag[c] += val * lambda[r];
            }
            for j in 0..n {
                if (structure.x_u[j] - structure.x_l[j]).abs() <= 1e-14 {
                    continue;
                }
                let at_lower =
                    structure.x_l[j].is_finite() && x[j] <= structure.x_l[j] + 10.0 * tol;
                let at_upper =
                    structure.x_u[j].is_finite() && x[j] >= structure.x_u[j] - 10.0 * tol;
                let proj_g = if (at_lower && grad_lag[j] > 0.0) || (at_upper && grad_lag[j] < 0.0) {
                    0.0
                } else {
                    grad_lag[j].abs()
                };
                dual_inf = dual_inf.max(proj_g);
            }
            let dual_scale = 1.0 + grad.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
            if dual_inf <= tol * dual_scale {
                final_status = 0;
                break;
            }
        }

        // 2. Assemble local linearized equalities, inequalities, and physical box increments.
        for j in 0..n {
            d_l[j] = if structure.x_l[j].is_finite() {
                structure.x_l[j] - x[j]
            } else {
                f64::NEG_INFINITY
            };
            d_u[j] = if structure.x_u[j].is_finite() {
                structure.x_u[j] - x[j]
            } else {
                f64::INFINITY
            };
        }

        let mut equalities = Vec::new();
        let mut inequalities = Vec::new();
        for (i, &gi) in g_val.iter().enumerate().take(m) {
            let row_entries: Vec<(usize, f64)> = structure.row_jac_map[i]
                .iter()
                .filter_map(|&(k, col)| {
                    let v = jac_vals[k];
                    (v != 0.0).then_some((col, v))
                })
                .collect();
            if structure.is_eq[i] {
                equalities.push((i, row_entries, structure.g_l[i] - gi));
            } else {
                let lo = if structure.g_l[i].is_finite() {
                    structure.g_l[i] - gi
                } else {
                    f64::NEG_INFINITY
                };
                let hi = if structure.g_u[i].is_finite() {
                    structure.g_u[i] - gi
                } else {
                    f64::INFINITY
                };
                inequalities.push((i, row_entries, lo, hi));
            }
        }

        let qp = QpProblem {
            n,
            grad: &grad,
            hessian: &hess_triplets,
            equalities: &equalities,
            inequalities: &inequalities,
            d_l: &d_l,
            d_u: &d_u,
            trust_radius: Some(trust_radius),
            hints,
        };

        // Adaptive QP accuracy forcing sequence: coarse far from solution, tight near feasibility
        // or convergence.
        let mut qp_tol = (0.01 * prev_step_inf.powi(2).max(v_inf))
            .min(1e-3)
            .max(1e-10_f64.min(tol * 0.01));
        if v_inf <= 1e-4 || prev_step_inf <= 1e-3 || proximal_steps_left > 0 {
            qp_tol = qp_tol.min(1e-9_f64.min(tol * 0.05));
        }
        let mut piqp_cfg = PiqpConfig {
            eps_abs: qp_tol,
            eps_rel: qp_tol,
            eps_duality_gap_abs: qp_tol,
            eps_duality_gap_rel: qp_tol,
            max_iter: 100,
        };

        // 3. Reduce the linearized QP once at `x`. Keeping inequalities out of hard box bounds
        // guarantees `0 in [s_l, s_u]` so the unified elastic subproblem is always primal feasible.
        let mut reduced = reduce_qp(&qp);
        if reduced.detected_infeasible && v_inf > tol {
            // Contradictory constant constraint after eliminating fixed variables.
            final_status = -2;
            break;
        }
        if reduced.n_red == 0 {
            let d = reduced.expand_primal(&[]);
            let d_inf = d.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
            for j in 0..n {
                x_trial[j] = x[j] + d[j];
            }
            if let Some(f_new) = evaluator.eval_f(&x_trial, true).filter(|v| v.is_finite())
                && evaluator.eval_g(&x_trial, false, &mut g_trial)
            {
                let (vt_inf, vt_l1) = structure.violations(&x_trial, &g_trial);
                if vt_inf < v_inf || (vt_inf <= tol && f_new < f) {
                    x.copy_from_slice(&x_trial);
                    g_val.copy_from_slice(&g_trial);
                    f = f_new;
                    v_inf = vt_inf;
                    v_l1 = vt_l1;
                    iterations += 1;
                    if v_inf <= tol && f < best_feasible_f {
                        best_feasible_x = Some(x.clone());
                        best_feasible_f = f;
                    }
                    if v_inf > tol && d_inf > tol * 0.1 {
                        continue;
                    }
                }
            }
            final_status = if v_inf <= tol { 0 } else { -2 };
            break;
        }

        let grad_norm = grad
            .iter()
            .chain(&reduced.g_red)
            .map(|v| v.abs())
            .fold(0.0_f64, f64::max);
        let jac_max = jac_vals.iter().map(|v| v.abs()).fold(1.0_f64, f64::max);

        // Prepare reduced Hessian:
        // - In Feasibility mode: pure minimum-norm identity `P = I, g = 0`.
        // - In Optimality mode: preserve exact Newton curvature with a minimal diagonal floor
        //   (`reg`), using scaled Gershgorin convexification if a trial step is indefinite or
        //   stalls in PIQP.
        let mut gershgorin_used =
            termination == Termination::Feasibility || !have_multipliers || proximal_steps_left > 0;
        let mut p_psd = if termination == Termination::Feasibility {
            reduced.g_red.fill(0.0);
            CscMatrix::from_columns_keep_pattern(
                reduced.n_red,
                (0..reduced.n_red).map(|k| vec![(k, 1.0)]).collect(),
            )
        } else {
            let reg = if proximal_steps_left > 0 {
                reg_diag.max(1e3 * (1.0 + grad_norm))
            } else if have_multipliers {
                reg_diag.max(1e-6)
            } else if reduced.p_upper.nnz() == 0 {
                (1e-4 * (1.0 + grad_norm)).clamp(reg_diag.max(1e-4), 1.0)
            } else {
                reg_diag.max(1e-4)
            };
            if gershgorin_used {
                convexify_scaled_gershgorin(&reduced.p_upper, reg)
            } else {
                clamp_min_diagonal(&reduced.p_upper, reg)
            }
        };

        let min_mu = if termination == Termination::Feasibility {
            1e3_f64
        } else {
            (1e2_f64).max(10.0 * (1.0 + grad_norm))
        };
        mu = mu.max(min_mu);

        // 4. Inner trust-region step loop at iterate `x`.
        let mut step_accepted = false;
        let mut inner_tries = 0usize;
        let mut mu_bumped_here = false;

        while inner_tries < 12 && trust_radius >= 1e-11 {
            if started.elapsed().as_secs_f64() >= options.time_limit {
                final_status = -4;
                break;
            }
            inner_tries += 1;

            if inner_tries > 1 {
                for (k, &orig_var) in reduced.retained_vars.iter().enumerate() {
                    reduced.s_l[k] = d_l[orig_var].max(-trust_radius);
                    reduced.s_u[k] = d_u[orig_var].min(trust_radius);
                    if reduced.s_l[k] > reduced.s_u[k] {
                        let mid = 0.5 * (reduced.s_l[k] + reduced.s_u[k]);
                        reduced.s_l[k] = mid;
                        reduced.s_u[k] = mid;
                    }
                }
            }

            let gamma = (2.0 * mu).min(1e6);
            let unified = solve_unified_qp(
                &mut solver,
                &p_psd,
                &reduced,
                mu,
                gamma,
                trust_radius,
                piqp_cfg,
                &mut iter_active,
                inner_tries > 1,
            )?;
            let qp_sol = unified.sol;
            let r_inf = unified.r_inf;
            if qp_sol.status == PiqpStatus::MaxIterReached && !gershgorin_used {
                reg_diag = (reg_diag * 10.0).clamp(1e-2, 1e4);
                p_psd = convexify_scaled_gershgorin(&reduced.p_upper, reg_diag);
                gershgorin_used = true;
                continue;
            }
            if !matches!(
                qp_sol.status,
                PiqpStatus::Solved | PiqpStatus::MaxIterReached
            ) {
                reg_diag = (reg_diag * 10.0).clamp(1e-2, 1e4);
                p_psd = convexify_scaled_gershgorin(&reduced.p_upper, reg_diag);
                gershgorin_used = true;
                trust_radius *= 0.5;
                continue;
            }

            let s = &qp_sol.x[..reduced.n_red];
            let s_inf = s.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);

            // If elastic slacks are nonzero while `x` is already feasible (or the objective
            // gradient exceeds the penalty scale), increase `mu` so exactness `r = 0` holds
            // whenever the linearized constraints are consistent.
            if r_inf > 1e-8
                && !mu_bumped_here
                && mu < 1e6
                && (v_inf <= tol || (s_inf > 1e-4 && s_inf < 0.99 * trust_radius))
            {
                mu = (mu * 10.0).min(1e6);
                mu_bumped_here = true;
                continue;
            }

            let expanded = reduced.expand_and_recover_duals(
                &qp,
                m,
                s,
                &qp_sol.y,
                &qp_sol.z_l,
                &qp_sol.z_u,
                &qp_sol.z_bl[..reduced.n_red],
                &qp_sol.z_bu[..reduced.n_red],
            );
            let d = &expanded.d;
            let d_inf = d.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);

            let lin_term: f64 = reduced.g_red.iter().zip(s).map(|(g, v)| g * v).sum();
            let quad_term = quad_form_upper(&p_psd, s);
            let pred_red = -(lin_term + quad_term);

            // Early optimal termination when feasible, exact (`r_inf ~ 0`), and interior.
            if r_inf <= 1e-8
                && v_inf <= tol
                && s_inf < 0.5 * trust_radius
                && d_inf <= 10.0 * tol
                && pred_red <= 1e-8 * (1.0 + f.abs())
            {
                lambda = expanded.lambda;
                have_multipliers = true;
                final_status = 0;
                step_accepted = true;
                break;
            }

            let tiny_step = if v_inf <= tol {
                d_inf <= tol * 0.1
            } else {
                d_inf <= 1e-14 || d_inf * jac_max <= tol * 0.1
            };
            if tiny_step {
                if v_inf > tol && qp_tol > 1e-11 {
                    qp_tol = 1e-11;
                    piqp_cfg.eps_abs = qp_tol;
                    piqp_cfg.eps_rel = qp_tol;
                    piqp_cfg.eps_duality_gap_abs = qp_tol;
                    piqp_cfg.eps_duality_gap_rel = qp_tol;
                    continue;
                }
                lambda = expanded.lambda;
                have_multipliers = true;
                if v_inf <= tol {
                    final_status = 0;
                    step_accepted = true;
                    break;
                }
                final_status = -2;
                break;
            }

            // Evaluate actual nonlinear objective and constraints at `x_trial = x + d`.
            for j in 0..n {
                let mut xj = x[j] + d[j];
                if structure.x_l[j] <= structure.x_u[j] {
                    if structure.x_l[j].is_finite()
                        && xj < structure.x_l[j]
                        && xj >= structure.x_l[j] - 1e-10
                    {
                        xj = structure.x_l[j];
                    }
                    if structure.x_u[j].is_finite()
                        && xj > structure.x_u[j]
                        && xj <= structure.x_u[j] + 1e-10
                    {
                        xj = structure.x_u[j];
                    }
                }
                x_trial[j] = xj;
            }
            let eval_ok = evaluator
                .eval_f(&x_trial, true)
                .filter(|v| v.is_finite())
                .and_then(|f_new| {
                    evaluator
                        .eval_g(&x_trial, false, &mut g_trial)
                        .then_some(f_new)
                });

            let Some(f_new) = eval_ok else {
                trust_radius = (0.25 * s_inf).max(1e-12);
                continue;
            };
            let (vt_inf, vt_l1) = structure.violations(&x_trial, &g_trial);

            if vt_inf <= tol && f_new < best_feasible_f {
                best_feasible_x = Some(x_trial.clone());
                best_feasible_f = f_new;
            }

            let act_red = f - f_new;
            let filter_ok = filter.acceptable(vt_l1, vt_inf, f_new);
            let f_type = filter_ok
                && v_inf <= tol
                && vt_inf <= tol
                && pred_red > 0.0
                && act_red >= 1e-4 * pred_red;
            let accepted = if termination == Termination::Feasibility || proximal_steps_left > 0 {
                vt_inf <= tol || vt_l1 < (1.0 - 1e-4) * v_l1 || (vt_l1 <= v_l1 + tol && f_new < f)
            } else if f_type {
                true
            } else {
                filter_ok
                    && (vt_l1 < (1.0 - 1e-5) * v_l1
                        || f_new < f - 1e-5 * vt_l1
                        || (v_inf <= tol && vt_inf <= tol && act_red > 0.0)
                        || (act_red >= -1e-11 * (1.0 + f.abs()) && vt_inf < v_inf))
            };

            if accepted {
                let prev_v_l1 = v_l1;
                let prev_v_inf = v_inf;
                let prev_f = f;
                if !f_type && v_l1 > 0.0 {
                    filter.add(v_l1, f);
                }
                x.copy_from_slice(&x_trial);
                g_val.copy_from_slice(&g_trial);
                f = f_new;
                v_inf = vt_inf;
                v_l1 = vt_l1;
                lambda = expanded.lambda;
                have_multipliers = true;
                prev_step_inf = d_inf;
                iterations += 1;

                if proximal_steps_left > 0 {
                    proximal_steps_left -= 1;
                    if v_inf <= tol {
                        proximal_steps_left = 0;
                        kink_feasible_hits += 1;
                        if kink_feasible_hits >= 2
                            && best_feasible_f
                                >= prev_kink_best_f - 1e-4 * (1.0 + best_feasible_f.abs())
                        {
                            final_status = 1;
                            step_accepted = true;
                            break;
                        }
                        prev_kink_best_f = best_feasible_f;
                        reg_diag = 1e-4;
                        trust_radius = (trust_radius * 4.0).clamp(1e-3, 0.25);
                    }
                } else if termination == Termination::Optimality
                    && v_inf > tol
                    && v_inf <= 5e-3
                    && (f - prev_f).abs() <= 1e-4 * (1.0 + f.abs())
                    && v_inf > 0.25 * prev_v_inf
                {
                    kink_stall_count += 1;
                    if kink_stall_count >= 3 && iterations >= 6 {
                        // Drive proximal centering inside the same unified subproblem so a
                        // nonsmooth table kink snaps cleanly onto the feasible manifold.
                        kink_stall_count = 0;
                        proximal_steps_left = 3;
                        reg_diag = reg_diag.max(1e4);
                        mu = mu.max(1e6);
                    }
                } else {
                    kink_stall_count = 0;
                }

                // Update trust region radius and proximal regularization.
                let restoring_feas = prev_v_l1 > 0.0 && vt_l1 < 0.5 * prev_v_l1;
                let viol_worsened = vt_inf > tol && vt_l1 > prev_v_l1;
                if proximal_steps_left == 0 {
                    if restoring_feas {
                        if vt_l1 < 0.2 * prev_v_l1 && s_inf >= 0.8 * trust_radius {
                            trust_radius = (trust_radius * 1.5).min(1e3);
                        }
                    } else if pred_red > 1e-12 {
                        let ratio = act_red / pred_red;
                        if !viol_worsened && ratio >= 0.75 && s_inf >= 0.8 * trust_radius {
                            trust_radius = (trust_radius * 2.0).min(1e3);
                        } else if !viol_worsened && ratio >= 0.25 {
                            trust_radius = (trust_radius * 1.25).min(1e3);
                        } else if ratio < 0.05 && vt_l1 > 1e-6 {
                            trust_radius = (trust_radius * 0.5).max(1e-8);
                        }
                    } else if r_inf <= 1e-8 && !viol_worsened {
                        trust_radius = (trust_radius * 1.25).min(1e3);
                    }
                    reg_diag = (reg_diag * 0.5).max(1e-8);
                }
                step_accepted = true;

                if let Some(check) = physical_feasibility.as_deref_mut()
                    && (v_inf <= tol
                        || (termination == Termination::Feasibility && v_inf <= 10.0 * tol))
                    && check(&x)
                    && termination == Termination::Feasibility
                {
                    final_status = 0;
                    break;
                }
                if termination == Termination::Feasibility && v_inf <= tol {
                    final_status = 0;
                    break;
                }
                break;
            }

            // Try one Second-Order Correction (SOC) step on Maratos rejections using the same
            // unified elastic subproblem.
            if r_inf <= 1e-8
                && inner_tries == 1
                && v_inf <= 1e-2
                && s_inf <= 0.15
                && f_new < f
                && vt_l1 > v_l1
                && vt_l1 < 10.0 * v_l1.max(1e-4)
            {
                let mut soc_eq = Vec::with_capacity(equalities.len());
                for &(orig_con, ref entries, _) in &equalities {
                    let jd: f64 = entries.iter().map(|&(col, coeff)| coeff * d[col]).sum();
                    soc_eq.push((
                        orig_con,
                        entries.clone(),
                        structure.g_l[orig_con] - g_trial[orig_con] + jd,
                    ));
                }
                let mut soc_ineq = Vec::with_capacity(inequalities.len());
                for &(orig_con, ref entries, _, _) in &inequalities {
                    let jd: f64 = entries.iter().map(|&(col, coeff)| coeff * d[col]).sum();
                    let lo = if structure.g_l[orig_con].is_finite() {
                        structure.g_l[orig_con] - g_trial[orig_con] + jd
                    } else {
                        f64::NEG_INFINITY
                    };
                    let hi = if structure.g_u[orig_con].is_finite() {
                        structure.g_u[orig_con] - g_trial[orig_con] + jd
                    } else {
                        f64::INFINITY
                    };
                    soc_ineq.push((orig_con, entries.clone(), lo, hi));
                }
                let soc_qp = QpProblem {
                    n,
                    grad: &grad,
                    hessian: &hess_triplets,
                    equalities: &soc_eq,
                    inequalities: &soc_ineq,
                    d_l: &d_l,
                    d_u: &d_u,
                    trust_radius: Some(trust_radius),
                    hints,
                };
                let soc_red = reduce_qp(&soc_qp);
                if !soc_red.detected_infeasible && soc_red.n_red == reduced.n_red {
                    let soc_p = if soc_red.p_upper.same_pattern(&p_psd) {
                        p_psd.clone()
                    } else {
                        convexify_scaled_gershgorin(&soc_red.p_upper, reg_diag.max(1e-4))
                    };
                    let mut soc_active = if soc_red.h_l.len() == iter_active.len() {
                        iter_active.clone()
                    } else {
                        Vec::new()
                    };
                    let freeze_soc = soc_active.len() == soc_red.h_l.len();
                    if let Ok(soc_u) = solve_unified_qp(
                        &mut solver,
                        &soc_p,
                        &soc_red,
                        mu,
                        gamma,
                        trust_radius,
                        piqp_cfg,
                        &mut soc_active,
                        freeze_soc,
                    ) && soc_u.sol.status == PiqpStatus::Solved
                    {
                        let soc_s = &soc_u.sol.x[..soc_red.n_red];
                        let soc_exp = soc_red.expand_and_recover_duals(
                            &soc_qp,
                            m,
                            soc_s,
                            &soc_u.sol.y,
                            &soc_u.sol.z_l,
                            &soc_u.sol.z_u,
                            &soc_u.sol.z_bl[..soc_red.n_red],
                            &soc_u.sol.z_bu[..soc_red.n_red],
                        );
                        for j in 0..n {
                            x_trial[j] = x[j] + soc_exp.d[j];
                        }
                        if let Some(f_soc) =
                            evaluator.eval_f(&x_trial, true).filter(|v| v.is_finite())
                            && evaluator.eval_g(&x_trial, false, &mut g_trial)
                        {
                            let (vs_inf, vs_l1) = structure.violations(&x_trial, &g_trial);
                            if vs_inf <= tol && f_soc < best_feasible_f {
                                best_feasible_x = Some(x_trial.clone());
                                best_feasible_f = f_soc;
                            }
                            let soc_ok = filter.acceptable(vs_l1, vs_inf, f_soc)
                                && (vs_l1 <= (1e-4_f64).max(v_l1) && f - f_soc >= 1e-4 * pred_red
                                    || vs_l1 < (1.0 - 1e-4) * v_l1);
                            if soc_ok {
                                x.copy_from_slice(&x_trial);
                                g_val.copy_from_slice(&g_trial);
                                f = f_soc;
                                v_inf = vs_inf;
                                v_l1 = vs_l1;
                                lambda = soc_exp.lambda;
                                have_multipliers = true;
                                prev_step_inf =
                                    soc_exp.d.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
                                iterations += 1;
                                step_accepted = true;
                                break;
                            }
                        }
                    }
                }
            }

            // Backtrack along `d` (damping both `expand_c` and `T s`) before contracting `trust_radius`.
            if inner_tries <= 2 && d_inf > 1e-10 {
                let mut alpha = 0.5;
                let mut bt_accepted = false;
                while alpha >= 0.015625 {
                    for j in 0..n {
                        let mut xj = x[j] + alpha * d[j];
                        if structure.x_l[j] <= structure.x_u[j] {
                            if structure.x_l[j].is_finite()
                                && xj < structure.x_l[j]
                                && xj >= structure.x_l[j] - 1e-10
                            {
                                xj = structure.x_l[j];
                            }
                            if structure.x_u[j].is_finite()
                                && xj > structure.x_u[j]
                                && xj <= structure.x_u[j] + 1e-10
                            {
                                xj = structure.x_u[j];
                            }
                        }
                        x_trial[j] = xj;
                    }
                    if let Some(f_bt) = evaluator.eval_f(&x_trial, true).filter(|v| v.is_finite())
                        && evaluator.eval_g(&x_trial, false, &mut g_trial)
                    {
                        let (vb_inf, vb_l1) = structure.violations(&x_trial, &g_trial);
                        if vb_inf <= tol && f_bt < best_feasible_f {
                            best_feasible_x = Some(x_trial.clone());
                            best_feasible_f = f_bt;
                        }
                        let bt_ok =
                            if termination == Termination::Feasibility || proximal_steps_left > 0 {
                                vb_inf <= tol || vb_l1 < (1.0 - 1e-4) * v_l1
                            } else {
                                filter.acceptable(vb_l1, vb_inf, f_bt)
                                    && (vb_l1 < (1.0 - 1e-4) * v_l1
                                        || (vb_l1 <= (1e-4_f64).max(v_l1)
                                            && f - f_bt >= 1e-4 * alpha * pred_red))
                            };
                        if bt_ok {
                            if vb_l1 > 0.0 && v_l1 > 0.0 {
                                filter.add(v_l1, f);
                            }
                            x.copy_from_slice(&x_trial);
                            g_val.copy_from_slice(&g_trial);
                            f = f_bt;
                            v_inf = vb_inf;
                            v_l1 = vb_l1;
                            lambda = expanded.lambda.clone();
                            have_multipliers = true;
                            prev_step_inf = alpha * d_inf;
                            trust_radius = (alpha * s_inf).max(1e-8).min(trust_radius);
                            iterations += 1;
                            step_accepted = true;
                            bt_accepted = true;
                            if let Some(check) = physical_feasibility.as_deref_mut()
                                && (v_inf <= tol
                                    || (termination == Termination::Feasibility
                                        && v_inf <= 10.0 * tol))
                                && check(&x)
                                && termination == Termination::Feasibility
                            {
                                final_status = 0;
                            } else if termination == Termination::Feasibility && v_inf <= tol {
                                final_status = 0;
                            }
                            break;
                        }
                    }
                    alpha *= 0.5;
                }
                if bt_accepted {
                    break;
                }
            }

            // Contract trust region and retry the unified subproblem at the same linearization.
            let next_tr = if s_inf > 0.1 * trust_radius {
                0.25 * s_inf
            } else {
                0.25 * trust_radius
            };
            trust_radius = next_tr.max(1e-12);
            if v_inf <= tol && trust_radius <= 1e-6 {
                break;
            }
            reg_diag = (reg_diag * 4.0).min(1e2);
        }

        if matches!(final_status, 0 | 1 | -4 | -2) {
            break;
        }
        if !step_accepted {
            final_status = if v_inf <= tol { 1 } else { -2 };
            break;
        }
        last_iter_s = iter_started.elapsed().as_secs_f64();
    }

    // Prefer the best feasible iterate ever seen if the final point is infeasible,
    // or if we stopped without KKT convergence and an earlier feasible point was strictly better.
    if let Some(best_x) = best_feasible_x
        && (v_inf > tol || (final_status != 0 && best_feasible_f + tol * (1.0 + f.abs()) < f))
    {
        x = best_x;
    }

    Ok(NlpSolution {
        x,
        status: final_status,
        iterations,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::optimization::nlp::{prepare, solve as solve_nlp};
    use oximo::prelude::*;

    #[test]
    fn scaled_gershgorin_makes_ill_scaled_indefinite_matrix_spd_without_overdamping_spd_block() {
        let p = CscMatrix::from_triplets(
            4,
            4,
            [
                (0, 0, 100.0),
                (0, 1, 5.0),
                (1, 1, 1.0),
                (2, 2, 2.0),
                (2, 3, 10.0),
                (3, 3, -4.0),
            ],
        );
        let p_spd = convexify_scaled_gershgorin(&p, 1e-4);

        let mut diag = [0.0; 4];
        for (col, d_col) in diag.iter_mut().enumerate() {
            for idx in p_spd.col_ptr[col] as usize..p_spd.col_ptr[col + 1] as usize {
                if p_spd.row_idx[idx] as usize == col {
                    *d_col = p_spd.values[idx];
                }
            }
        }
        assert!((diag[0] - 100.0).abs() < 1e-12);
        assert!((diag[1] - 1.0).abs() < 1e-12);
        for s in [
            [1.0, -10.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, -1.0],
            [0.0, 0.0, 0.0, 1.0],
            [0.3, -0.7, -0.5, 0.9],
        ] {
            assert!(
                quad_form_upper(&p_spd, &s) > 0.0,
                "expected strictly positive quadratic form for {s:?}"
            );
        }
    }

    #[test]
    fn sqp_converges_on_curved_nonlinear_equality_and_inequality() {
        // Minimize f(x, y) = (1 - x)^2 + 10 (y - x^2)^2 subject to x^2 + y^2 == 1 and x + y <= 1.2.
        let m = Model::new("curved equality and inequality");
        variable!(m, -2.0 <= x <= 2.0, initial = -0.5);
        variable!(m, -2.0 <= y <= 2.0, initial = 0.8);
        constraint!(m, x.square() + y.square() == 1.0);
        constraint!(m, x + y <= 1.2);
        objective!(
            m,
            Min,
            (1.0 - x).square() + 10.0 * (y - x.square()).square()
        );
        let ix = x.var_id().unwrap().index();
        let iy = y.var_id().unwrap().index();
        let opts = SolveOptions {
            time_limit: 5.0,
            tolerance: 1e-8,
            ..Default::default()
        };
        let sol = solve_nlp(
            prepare(&m, vec![]).unwrap(),
            &opts,
            Termination::Optimality,
            None,
        )
        .unwrap();

        assert_eq!(sol.status, 0);
        let (xs, ys) = (sol.x[ix], sol.x[iy]);
        assert!((xs * xs + ys * ys - 1.0).abs() < 1e-8);
        assert!(xs + ys <= 1.2 + 1e-8);

        // Verify analytical KKT stationarity at the optimum:
        // grad f = [2(x-1) - 40 x (y - x^2), 20(y - x^2)],
        // grad c_eq = [2x, 2y], grad c_ineq = [1, 1].
        let gx = 2.0 * (xs - 1.0) - 40.0 * xs * (ys - xs * xs);
        let gy = 20.0 * (ys - xs * xs);
        if (xs + ys - 1.2).abs() < 1e-5 {
            // Solve [2x 1; 2y 1] [lam_eq; lam_ineq] = -[gx; gy] and check lam_ineq >= 0.
            let det = 2.0 * (xs - ys);
            assert!(det.abs() > 1e-6);
            let lam_ineq = -(2.0 * xs * gy - 2.0 * ys * gx) / det;
            assert!(lam_ineq >= -1e-6, "dual feasibility violated: {lam_ineq}");
        } else {
            // Inactive inequality: grad f must be parallel to [2x, 2y].
            let cross = gx * ys - gy * xs;
            assert!(
                cross.abs() < 1e-6 * (1.0 + gx.hypot(gy)),
                "KKT tangent residual {cross}"
            );
        }
    }
}
