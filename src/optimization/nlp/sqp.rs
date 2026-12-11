//! Structure-exploiting trust-region SQP solver backed by sparse equality elimination and PIQP.
//!
//! At each iterate `x`, the solver evaluates exact first and second derivatives from the `TNLP`
//! evaluator, reduces the local quadratic subproblem via sparse local equality elimination and
//! exact presolve (`reduce.rs`), convexifies the reduced Hessian only when indefinite, solves
//! the reduced convex QP with sparse PIQP (reusing symbolic factorizations across unchanged
//! sparsity patterns), expands the step and recovers full KKT multipliers, and globalizes via
//! a filter + second-order correction (SOC) + trust region.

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
        // Normalize Ipopt-style large bounds (>= 1e19) to true infinities.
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
            let v = if !xj.is_finite() {
                f64::INFINITY
            } else {
                (self.x_l[j] - xj).max(xj - self.x_u[j]).max(0.0)
            };
            v_inf = v_inf.max(v);
            v_l1 += v;
        }
        for (i, &gi) in g.iter().enumerate().take(self.m) {
            let v = if !gi.is_finite() {
                f64::INFINITY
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

/// Ensure every diagonal entry of upper-triangular CSC `p` is at least `min_diag` while
/// preserving exact positive curvature and off-diagonal entries.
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
    // Positive scaling weights `w_i = sqrt(diag_i)` on positive diagonals give
    // `S_ij = P_ij / (w_i w_j)`, so `P_ii + delta_i > sum_{j != i} |P_ij| (w_i / w_j)`
    // adds zero shift to well-scaled SPD blocks while guaranteeing `P + Delta > 0`.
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
            sum += if row == col {
                0.5 * val * sc * sc
            } else {
                val * s[row] * sc
            };
        }
    }
    sum
}

/// Elastic augmentation of a reduced QP: adds nonnegative slack pairs `(e_minus, e_plus)`
/// on every remaining equality and every finite-bounded inequality so the subproblem is always
/// feasible.
struct ElasticAugmented {
    n_base: usize,
    p_aug: CscMatrix,
    c_aug: Vec<f64>,
    a_aug: CscMatrix,
    g_aug: CscMatrix,
    x_l_aug: Vec<f64>,
    x_u_aug: Vec<f64>,
}

fn augment_elastic(reduced: &ReducedQp, p_psd: &CscMatrix, penalty: f64) -> ElasticAugmented {
    let n_base = reduced.n_red;
    let p_rows = reduced.b_red.len();
    let m_rows = reduced.h_l.len();

    // Slacks for equalities: 2 per equality row (`A s + e^- - e^+ = b`).
    // Slacks for inequalities: only on violated or near-active sides (`s = 0` remains
    // guaranteed feasible without inflating the QP with thousands of inactive slacks).
    let mut ineq_lower_slack: Vec<Option<usize>> = vec![None; m_rows];
    let mut ineq_upper_slack: Vec<Option<usize>> = vec![None; m_rows];
    let mut n_total = n_base + 2 * p_rows;
    for i in 0..m_rows {
        if reduced.h_l[i].is_finite() && reduced.h_l[i] > -1e-3 {
            ineq_lower_slack[i] = Some(n_total);
            n_total += 1;
        }
        if reduced.h_u[i].is_finite() && reduced.h_u[i] < 1e-3 {
            ineq_upper_slack[i] = Some(n_total);
            n_total += 1;
        }
    }

    // Build P_aug: copy P_psd columns, add tiny `1e-8` diagonal on each slack variable.
    let mut p_cols: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n_total];
    for (col, dest) in p_cols.iter_mut().enumerate().take(n_base) {
        let start = p_psd.col_ptr[col] as usize;
        let end = p_psd.col_ptr[col + 1] as usize;
        for idx in start..end {
            dest.push((p_psd.row_idx[idx] as usize, p_psd.values[idx]));
        }
    }
    for (col, dest) in p_cols.iter_mut().enumerate().skip(n_base) {
        dest.push((col, 1e-3));
    }
    let p_aug = CscMatrix::from_columns_keep_pattern(n_total, p_cols);

    let mut c_aug = Vec::with_capacity(n_total);
    c_aug.extend_from_slice(&reduced.g_red);
    for &scale in &reduced.eq_row_scales {
        let eq_pen = penalty * scale.clamp(0.1, 10.0);
        c_aug.push(eq_pen);
        c_aug.push(eq_pen);
    }
    for row in 0..m_rows {
        let row_pen = penalty * reduced.ineq_scales[row].clamp(0.1, 10.0);
        if ineq_lower_slack[row].is_some() {
            c_aug.push(row_pen);
        }
        if ineq_upper_slack[row].is_some() {
            c_aug.push(row_pen);
        }
    }

    let mut a_cols: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n_total];
    for (col, dest) in a_cols.iter_mut().enumerate().take(n_base) {
        let start = reduced.a_mat.col_ptr[col] as usize;
        let end = reduced.a_mat.col_ptr[col + 1] as usize;
        for idx in start..end {
            dest.push((
                reduced.a_mat.row_idx[idx] as usize,
                reduced.a_mat.values[idx],
            ));
        }
    }
    for row in 0..p_rows {
        let em = n_base + 2 * row;
        let ep = em + 1;
        a_cols[em].push((row, 1.0));
        a_cols[ep].push((row, -1.0));
    }
    let a_aug = CscMatrix::from_columns(p_rows, a_cols);

    let mut g_cols: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n_total];
    for (col, dest) in g_cols.iter_mut().enumerate().take(n_base) {
        let start = reduced.g_mat.col_ptr[col] as usize;
        let end = reduced.g_mat.col_ptr[col + 1] as usize;
        for idx in start..end {
            dest.push((
                reduced.g_mat.row_idx[idx] as usize,
                reduced.g_mat.values[idx],
            ));
        }
    }
    for row in 0..m_rows {
        if let Some(col) = ineq_lower_slack[row] {
            g_cols[col].push((row, 1.0));
        }
        if let Some(col) = ineq_upper_slack[row] {
            g_cols[col].push((row, -1.0));
        }
    }
    let g_aug = CscMatrix::from_columns(m_rows, g_cols);

    let mut x_l_aug = Vec::with_capacity(n_total);
    x_l_aug.extend_from_slice(&reduced.s_l);
    x_l_aug.resize(n_total, 0.0);

    let mut x_u_aug = Vec::with_capacity(n_total);
    x_u_aug.extend_from_slice(&reduced.s_u);
    x_u_aug.resize(n_total, f64::INFINITY);

    ElasticAugmented {
        n_base,
        p_aug,
        c_aug,
        a_aug,
        g_aug,
        x_l_aug,
        x_u_aug,
    }
}

/// Pure quadratic (L2) feasibility restoration QP: minimizes squared constraint & bound
/// violations plus tiny proximal damping on `s`, so zero-violation active constraints
/// (e.g. across a piecewise-linear curve kink) cannot outvote a violated constraint.
fn augment_l2_restoration(
    reduced: &ReducedQp,
    trust_radius: f64,
) -> (ElasticAugmented, Vec<f64>, Vec<f64>) {
    let n_base = reduced.n_red;
    let p_rows = reduced.b_red.len();
    let m_rows = reduced.h_l.len();

    let mut ineq_lower_slack: Vec<Option<usize>> = vec![None; m_rows];
    let mut ineq_upper_slack: Vec<Option<usize>> = vec![None; m_rows];
    struct BoxSlackRow {
        col: usize,
        lo: f64,
        hi: f64,
        ls: Option<usize>,
        us: Option<usize>,
    }
    let mut box_rows: Vec<BoxSlackRow> = Vec::new();

    let mut n_total = n_base + 2 * p_rows;
    for i in 0..m_rows {
        if reduced.h_l[i].is_finite() {
            ineq_lower_slack[i] = Some(n_total);
            n_total += 1;
        }
        if reduced.h_u[i].is_finite() {
            ineq_upper_slack[i] = Some(n_total);
            n_total += 1;
        }
    }
    for k in 0..n_base {
        let lo = reduced.s_l[k];
        let hi = reduced.s_u[k];
        if lo.is_finite() || hi.is_finite() {
            let ls = lo.is_finite().then(|| {
                let idx = n_total;
                n_total += 1;
                idx
            });
            let us = hi.is_finite().then(|| {
                let idx = n_total;
                n_total += 1;
                idx
            });
            box_rows.push(BoxSlackRow {
                col: k,
                lo,
                hi,
                ls,
                us,
            });
        }
    }

    let mut p_cols: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n_total];
    for (col, dest) in p_cols.iter_mut().enumerate().take(n_base) {
        dest.push((col, 1e-6));
    }
    for (col, dest) in p_cols.iter_mut().enumerate().skip(n_base).take(2 * p_rows) {
        dest.push((col, 1.0));
    }
    for row in 0..m_rows {
        let w2 = reduced.ineq_scales[row].max(1e-6).powi(2);
        if let Some(col) = ineq_lower_slack[row] {
            p_cols[col].push((col, w2));
        }
        if let Some(col) = ineq_upper_slack[row] {
            p_cols[col].push((col, w2));
        }
    }
    for b in &box_rows {
        if let Some(col) = b.ls {
            p_cols[col].push((col, 1.0));
        }
        if let Some(col) = b.us {
            p_cols[col].push((col, 1.0));
        }
    }
    let p_aug = CscMatrix::from_columns_keep_pattern(n_total, p_cols);
    let c_aug = vec![0.0; n_total];

    let mut a_cols: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n_total];
    for (col, dest) in a_cols.iter_mut().enumerate().take(n_base) {
        let start = reduced.a_mat.col_ptr[col] as usize;
        let end = reduced.a_mat.col_ptr[col + 1] as usize;
        for idx in start..end {
            dest.push((
                reduced.a_mat.row_idx[idx] as usize,
                reduced.a_mat.values[idx],
            ));
        }
    }
    for row in 0..p_rows {
        let em = n_base + 2 * row;
        let ep = em + 1;
        a_cols[em].push((row, 1.0));
        a_cols[ep].push((row, -1.0));
    }
    let a_aug = CscMatrix::from_columns(p_rows, a_cols);

    let m_aug = m_rows + box_rows.len();
    let mut g_cols: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n_total];
    for (col, dest) in g_cols.iter_mut().enumerate().take(n_base) {
        let start = reduced.g_mat.col_ptr[col] as usize;
        let end = reduced.g_mat.col_ptr[col + 1] as usize;
        for idx in start..end {
            dest.push((
                reduced.g_mat.row_idx[idx] as usize,
                reduced.g_mat.values[idx],
            ));
        }
    }
    for row in 0..m_rows {
        if let Some(col) = ineq_lower_slack[row] {
            g_cols[col].push((row, 1.0));
        }
        if let Some(col) = ineq_upper_slack[row] {
            g_cols[col].push((row, -1.0));
        }
    }
    let mut h_l_aug = reduced.h_l.clone();
    let mut h_u_aug = reduced.h_u.clone();
    for (offset, b) in box_rows.iter().enumerate() {
        let row = m_rows + offset;
        g_cols[b.col].push((row, 1.0));
        if let Some(col) = b.ls {
            g_cols[col].push((row, 1.0));
        }
        if let Some(col) = b.us {
            g_cols[col].push((row, -1.0));
        }
        h_l_aug.push(b.lo);
        h_u_aug.push(b.hi);
    }
    let g_aug = CscMatrix::from_columns(m_aug, g_cols);

    let mut x_l_aug = vec![-trust_radius; n_base];
    x_l_aug.resize(n_total, 0.0);
    let mut x_u_aug = vec![trust_radius; n_base];
    x_u_aug.resize(n_total, f64::INFINITY);

    (
        ElasticAugmented {
            n_base,
            p_aug,
            c_aug,
            a_aug,
            g_aug,
            x_l_aug,
            x_u_aug,
        },
        h_l_aug,
        h_u_aug,
    )
}

/// Solve the hard reduced convex QP to exact KKT optimality, using an exact working-set
/// (lazy inequality) filter when `g_mat` has many rows (e.g., dense intra-cell storage bounds).
///
/// Any omitted inequality row is verified against `G * s` after solving; if every omitted row
/// is satisfied within `cfg.eps_abs`, setting its multiplier to zero yields a KKT point of the
/// full convex QP and is therefore globally optimal for the full QP.
fn solve_hard_qp_exact(
    solver: &mut PiqpSolver,
    solver_dirty: &mut bool,
    p_psd: &CscMatrix,
    reduced: &ReducedQp,
    trust_radius: f64,
    cfg: PiqpConfig,
) -> Result<PiqpSolution, Error> {
    let m_g = reduced.h_l.len();
    const WS_ROW_THRESHOLD: usize = 1500;
    if m_g > WS_ROW_THRESHOLD {
        let margin = (0.15 * trust_radius).max(1e-2);
        let mut active = vec![false; m_g];
        let mut n_active = 0usize;
        for (r, is_active) in active.iter_mut().enumerate() {
            if (reduced.h_l[r].is_finite() && reduced.h_l[r] > -margin)
                || (reduced.h_u[r].is_finite() && reduced.h_u[r] < margin)
            {
                *is_active = true;
                n_active += 1;
            }
        }
        if n_active < (3 * m_g) / 4 {
            let ws_tol = cfg.eps_abs.min(1e-7);
            let mut row_map = vec![usize::MAX; m_g];
            let mut ws_rows = Vec::with_capacity(n_active);
            let mut g_s = vec![0.0; m_g];
            for _round in 0..4 {
                ws_rows.clear();
                row_map.fill(usize::MAX);
                for (r, &is_act) in active.iter().enumerate() {
                    if is_act {
                        row_map[r] = ws_rows.len();
                        ws_rows.push(r);
                    }
                }
                let n_ws = ws_rows.len();
                let mut g_cols: Vec<Vec<(usize, f64)>> = vec![Vec::new(); reduced.n_red];
                for (col, g_col) in g_cols.iter_mut().enumerate() {
                    let start = reduced.g_mat.col_ptr[col] as usize;
                    let end = reduced.g_mat.col_ptr[col + 1] as usize;
                    for idx in start..end {
                        let r = reduced.g_mat.row_idx[idx] as usize;
                        let mapped = row_map[r];
                        if mapped != usize::MAX {
                            g_col.push((mapped, reduced.g_mat.values[idx]));
                        }
                    }
                }
                let g_ws = CscMatrix::from_columns(n_ws, g_cols);
                let hl_ws: Vec<f64> = ws_rows.iter().map(|&r| reduced.h_l[r]).collect();
                let hu_ws: Vec<f64> = ws_rows.iter().map(|&r| reduced.h_u[r]).collect();

                *solver_dirty = true;
                let mut res = solver.solve_qp(
                    p_psd,
                    &reduced.g_red,
                    &reduced.a_mat,
                    &reduced.b_red,
                    &g_ws,
                    &hl_ws,
                    &hu_ws,
                    &reduced.s_l,
                    &reduced.s_u,
                    cfg,
                )?;
                if res.status != PiqpStatus::Solved {
                    // If the relaxation is primal infeasible, the full QP is also infeasible.
                    return Ok(res);
                }

                // Verify all omitted inequality rows in one O(nnz(G)) sparse matvec.
                g_s.fill(0.0);
                for col in 0..reduced.n_red {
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
                if added == 0 {
                    let mut full_zl = vec![0.0; m_g];
                    let mut full_zu = vec![0.0; m_g];
                    for (ws_i, &orig_r) in ws_rows.iter().enumerate() {
                        full_zl[orig_r] = res.z_l[ws_i];
                        full_zu[orig_r] = res.z_u[ws_i];
                    }
                    res.z_l = full_zl;
                    res.z_u = full_zu;
                    return Ok(res);
                }
                if ws_rows.len() + added >= (3 * m_g) / 4 {
                    break;
                }
            }
        }
    }

    if *solver_dirty {
        *solver_dirty = false;
        solver.solve_qp(
            p_psd,
            &reduced.g_red,
            &reduced.a_mat,
            &reduced.b_red,
            &reduced.g_mat,
            &reduced.h_l,
            &reduced.h_u,
            &reduced.s_l,
            &reduced.s_u,
            cfg,
        )
    } else {
        solver.resolve_rhs(
            Some(&reduced.g_red),
            Some(&reduced.b_red),
            Some(&reduced.h_l),
            Some(&reduced.h_u),
            Some(&reduced.s_l),
            Some(&reduced.s_u),
            cfg,
        )
    }
}

/// Attempt one reduced-coordinate L2 feasibility restoration step with backtracking line search.
#[allow(clippy::too_many_arguments)]
fn try_l2_restoration_step(
    evaluator: &mut dyn TNLP,
    structure: &NlpStructure,
    reduced: &ReducedQp,
    trust_radius: f64,
    piqp_cfg: PiqpConfig,
    tol: f64,
    x: &mut [f64],
    g_val: &mut [f64],
    x_trial: &mut [f64],
    g_trial: &mut [f64],
    f: &mut f64,
    v_inf: &mut f64,
    v_l1: &mut f64,
    best_feasible_x: &mut Option<Vec<f64>>,
    best_feasible_f: &mut f64,
) -> Option<f64> {
    let (l2_aug, l2_hl, l2_hu) = augment_l2_restoration(reduced, trust_radius);
    let mut l2_solver = PiqpSolver::new();
    let l2_sol = l2_solver
        .solve_qp(
            &l2_aug.p_aug,
            &l2_aug.c_aug,
            &l2_aug.a_aug,
            &reduced.b_red,
            &l2_aug.g_aug,
            &l2_hl,
            &l2_hu,
            &l2_aug.x_l_aug,
            &l2_aug.x_u_aug,
            piqp_cfg,
        )
        .ok()?;
    if l2_sol.status != PiqpStatus::Solved && l2_sol.status != PiqpStatus::MaxIterReached {
        return None;
    }
    let l2_d = reduced.expand_primal(&l2_sol.x[..reduced.n_red]);
    let l2_inf = l2_d.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    if l2_inf <= tol * 0.1 {
        return None;
    }
    let n = structure.n;
    let mut alpha = 1.0;
    while alpha >= 1e-4 {
        for j in 0..n {
            x_trial[j] = x[j] + alpha * l2_d[j];
            if structure.x_l[j] <= structure.x_u[j] {
                x_trial[j] = x_trial[j].clamp(structure.x_l[j], structure.x_u[j]);
            }
        }
        if let Some(f_l2) = evaluator.eval_f(x_trial, true).filter(|v| v.is_finite())
            && evaluator.eval_g(x_trial, false, g_trial)
        {
            let (vl2_inf, vl2_l1) = structure.violations(x_trial, g_trial);
            if vl2_inf < *v_inf * (1.0 - 1e-6) || vl2_l1 < *v_l1 * (1.0 - 1e-6) {
                if vl2_inf <= tol && f_l2 < *best_feasible_f {
                    *best_feasible_x = Some(x_trial.to_vec());
                    *best_feasible_f = f_l2;
                }
                x.copy_from_slice(x_trial);
                g_val.copy_from_slice(g_trial);
                *f = f_l2;
                *v_inf = vl2_inf;
                *v_l1 = vl2_l1;
                return Some(alpha * l2_inf);
            }
        }
        alpha *= 0.5;
    }
    None
}

struct PolishedIterate {
    x: Vec<f64>,
    g: Vec<f64>,
    f: f64,
    v_inf: f64,
    v_l1: f64,
}

/// Project a near-feasible iterate onto the exact physical constraint manifold using up to
/// 4 pure minimum-norm Gauss-Newton steps (`P = I, g_red = 0`) without altering any physical
/// limits or tolerances.
#[allow(clippy::too_many_arguments)]
fn polish_to_feasible(
    evaluator: &mut dyn TNLP,
    structure: &NlpStructure,
    hints: Option<&ReductionHints>,
    x_init: &[f64],
    g_init: &[f64],
    f_init: f64,
    v_inf_init: f64,
    v_l1_init: f64,
    tol: f64,
    started: Instant,
    time_limit: f64,
) -> Option<PolishedIterate> {
    let (n, m) = (structure.n, structure.m);
    let mut xp = x_init.to_vec();
    let mut gp = g_init.to_vec();
    let mut fp = f_init;
    let mut vp_inf = v_inf_init;
    let mut vp_l1 = v_l1_init;
    let mut jac_vals = vec![0.0; structure.jac_rows.len()];
    let zero_grad = vec![0.0; n];
    let mut d_l = vec![0.0; n];
    let mut d_u = vec![0.0; n];
    let mut x_trial = vec![0.0; n];
    let mut g_trial = vec![0.0; m];
    let mut solver = PiqpSolver::new();
    let cfg = PiqpConfig {
        eps_abs: (tol * 0.01).min(1e-10),
        eps_rel: (tol * 0.01).min(1e-10),
        eps_duality_gap_abs: (tol * 0.01).min(1e-10),
        eps_duality_gap_rel: (tol * 0.01).min(1e-10),
        max_iter: 200,
    };

    for _step in 0..4 {
        if vp_inf <= tol {
            return Some(PolishedIterate {
                x: xp,
                g: gp,
                f: fp,
                v_inf: vp_inf,
                v_l1: vp_l1,
            });
        }
        if started.elapsed().as_secs_f64() >= time_limit {
            break;
        }
        if !jac_vals.is_empty()
            && (!evaluator.eval_jac_g(
                Some(&xp),
                true,
                SparsityRequest::Values {
                    values: &mut jac_vals,
                },
            ) || jac_vals.iter().any(|v| !v.is_finite()))
        {
            break;
        }
        for j in 0..n {
            d_l[j] = if structure.x_l[j].is_finite() {
                structure.x_l[j] - xp[j]
            } else {
                f64::NEG_INFINITY
            };
            d_u[j] = if structure.x_u[j].is_finite() {
                structure.x_u[j] - xp[j]
            } else {
                f64::INFINITY
            };
        }
        let mut equalities = Vec::new();
        let mut inequalities = Vec::new();
        for (i, &gi) in gp.iter().enumerate().take(m) {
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
        let tr = (5.0 * vp_inf).clamp(1e-3, 0.25);
        let qp = QpProblem {
            n,
            grad: &zero_grad,
            hessian: &[],
            equalities: &equalities,
            inequalities: &inequalities,
            d_l: &d_l,
            d_u: &d_u,
            trust_radius: Some(tr),
            hints,
        };
        let mut reduced = reduce_qp(&qp, true);
        if reduced.detected_infeasible || reduced.n_red == 0 {
            break;
        }
        reduced.g_red.fill(0.0);
        let p_eye = CscMatrix::from_columns_keep_pattern(
            reduced.n_red,
            (0..reduced.n_red).map(|k| vec![(k, 1.0)]).collect(),
        );
        let mut dirty = true;
        let Ok(sol) = solve_hard_qp_exact(&mut solver, &mut dirty, &p_eye, &reduced, tr, cfg)
        else {
            break;
        };
        if sol.status != PiqpStatus::Solved {
            break;
        }
        let d = reduced.expand_primal(&sol.x);
        let mut alpha = 1.0;
        let mut improved = false;
        while alpha >= 0.0625 {
            for j in 0..n {
                let mut xj = xp[j] + alpha * d[j];
                if structure.x_l[j] <= structure.x_u[j] {
                    xj = xj.clamp(structure.x_l[j], structure.x_u[j]);
                }
                x_trial[j] = xj;
            }
            if let Some(ft) = evaluator.eval_f(&x_trial, true).filter(|v| v.is_finite())
                && evaluator.eval_g(&x_trial, false, &mut g_trial)
            {
                let (vt_inf, vt_l1) = structure.violations(&x_trial, &g_trial);
                if vt_inf <= tol || vt_inf < vp_inf * (1.0 - 1e-3) || vt_l1 < vp_l1 * (1.0 - 1e-3) {
                    xp.copy_from_slice(&x_trial);
                    gp.copy_from_slice(&g_trial);
                    fp = ft;
                    vp_inf = vt_inf;
                    vp_l1 = vt_l1;
                    improved = true;
                    break;
                }
            }
            alpha *= 0.5;
        }
        if !improved {
            break;
        }
    }
    (vp_inf <= tol).then_some(PolishedIterate {
        x: xp,
        g: gp,
        f: fp,
        v_inf: vp_inf,
        v_l1: vp_l1,
    })
}

/// Solve an NLP using structure-exploiting trust-region SQP with sparse equality elimination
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
    let mut prev_step_inf = 1.0_f64;
    let mut hard_solver = PiqpSolver::new();
    let mut elastic_solver = PiqpSolver::new();

    let max_iter = options.max_iterations.max(0) as usize;
    let tol = options.tolerance;
    let mut iterations = 0usize;
    let mut final_status = -1i32; // MaxIter default

    // Buffers for trial evaluations and diagonal secant correction for unmodeled (e.g. kink) curvature.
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
    let mut last_polish_iter = 0usize;
    let mut polish_count = 0usize;
    let mut prev_polish_best_f = f64::INFINITY;

    while iterations < max_iter {
        let elapsed_s = started.elapsed().as_secs_f64();
        let remaining_s = options.time_limit - elapsed_s;
        if termination == Termination::Optimality
            && iterations >= 2
            && v_inf > tol
            && v_inf <= 0.1
            && (best_feasible_x.is_none() || f < best_feasible_f - 1e-3 * (1.0 + f.abs()))
            && remaining_s > 0.02
            && remaining_s <= (4.0 * last_iter_s).min(0.2 * options.time_limit)
        {
            if let Some(polished) = polish_to_feasible(
                evaluator,
                &structure,
                hints,
                &x,
                &g_val,
                f,
                v_inf,
                v_l1,
                tol,
                started,
                options.time_limit,
            ) {
                if polished.f < best_feasible_f {
                    best_feasible_x = Some(polished.x.clone());
                    best_feasible_f = polished.f;
                }
                x = polished.x;
                f = polished.f;
                v_inf = polished.v_inf;
            }
            final_status = -4;
            break;
        }
        if elapsed_s >= options.time_limit
            || (termination == Termination::Optimality
                && iterations >= 2
                && elapsed_s + 0.5 * last_iter_s >= options.time_limit)
        {
            final_status = -4;
            break;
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
            let lam_arg = if have_multipliers {
                Some(lambda.as_slice())
            } else {
                None
            };
            // On iteration 0 (no multipliers yet), pass zero multipliers to get objective Hessian.
            let zeros;
            let lam_slice = match lam_arg {
                Some(l) => l,
                None => {
                    zeros = vec![0.0; m];
                    &zeros
                }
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
                        // Concave slope jump (e.g. piecewise-linear storage-head curve kink):
                        // add proximal damping on this coordinate to prevent ping-ponging.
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

        // Check KKT optimality residual when we already have multipliers and a feasible iterate.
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

        // Adaptive QP accuracy forcing sequence (Issue #101 §5): coarse away from solution,
        // tight near feasibility or convergence so PIQP never stalls just above `tol`.
        let mut qp_tol = (0.01 * prev_step_inf.powi(2).max(v_inf))
            .min(1e-3)
            .max(1e-10_f64.min(tol * 0.01));
        if v_inf <= 1e-4 || prev_step_inf <= 1e-3 {
            qp_tol = qp_tol.min(1e-9_f64.min(tol * 0.05));
        }
        let mut piqp_cfg = PiqpConfig {
            eps_abs: qp_tol,
            eps_rel: qp_tol,
            eps_duality_gap_abs: qp_tol,
            eps_duality_gap_rel: qp_tol,
            max_iter: 250,
        };

        // 3. Reduce the QP once at `x`. Start with the hard QP (zero elastic slack variables)
        // whenever possible; fall back to elastic mode only if the hard QP is primal infeasible.
        let mut absorbed = true;
        let mut reduced = reduce_qp(&qp, absorbed);
        if reduced.n_red == 0 {
            // Every variable is fixed or uniquely determined by linearized equalities:
            // take a Newton step and continue iterating until nonlinear residuals converge.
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
        // - In `Termination::Feasibility` (Phase I), use pure minimum-norm Gauss-Newton (`P = I`,
        //   `c = 0`) so every variable moves minimally with condition number 1.
        // - In `Termination::Optimality`, try `clamp_min_diagonal` first to preserve exact
        //   curvature on null-space-PD equalities, switching to guaranteed-SPD congruence-scaled
        //   Gershgorin on any PIQP rejection or failed trial step.
        let (base_reg, mut p_psd, mut used_gershgorin) = if termination == Termination::Feasibility
        {
            reduced.g_red.fill(0.0);
            let p_eye = CscMatrix::from_columns_keep_pattern(
                reduced.n_red,
                (0..reduced.n_red).map(|k| vec![(k, 1.0)]).collect(),
            );
            (1.0, p_eye, true)
        } else {
            let reg = if have_multipliers {
                reg_diag.min(1e-6)
            } else if reduced.p_upper.nnz() == 0 {
                (1e-4 * (1.0 + grad_norm)).clamp(reg_diag.max(1e-4), 1.0)
            } else {
                reg_diag.max(1e-4)
            };
            if !have_multipliers {
                (
                    reg,
                    convexify_scaled_gershgorin(&reduced.p_upper, reg),
                    true,
                )
            } else {
                (reg, clamp_min_diagonal(&reduced.p_upper, reg), false)
            }
        };
        let penalty = if termination == Termination::Feasibility {
            1e3_f64
        } else {
            (1e2_f64).max(5.0 * (1.0 + grad_norm))
        };

        // 4. Inner trust-region step loop at iterate `x`.
        let mut step_accepted = false;
        let mut use_elastic = reduced.detected_infeasible;
        let mut inner_tries = 0usize;
        let mut elastic_built: Option<ElasticAugmented> = None;
        let mut hard_solver_dirty = true;

        while inner_tries < 12 && trust_radius >= 1e-11 {
            if started.elapsed().as_secs_f64() >= options.time_limit {
                final_status = -4;
                break;
            }
            inner_tries += 1;

            // Update reduced box bounds for current `trust_radius` on contractions.
            if inner_tries > 1 {
                for (k, &orig_var) in reduced.retained_vars.iter().enumerate() {
                    reduced.s_l[k] = reduced.s_l[k].max(d_l[orig_var].max(-trust_radius));
                    reduced.s_u[k] = reduced.s_u[k].min(d_u[orig_var].min(trust_radius));
                    if reduced.s_l[k] > reduced.s_u[k] {
                        let mid = 0.5 * (reduced.s_l[k] + reduced.s_u[k]);
                        reduced.s_l[k] = mid;
                        reduced.s_u[k] = mid;
                    }
                }
            }

            // Solve either hard or elastic reduced QP.
            let sol = if !use_elastic {
                let res = solve_hard_qp_exact(
                    &mut hard_solver,
                    &mut hard_solver_dirty,
                    &p_psd,
                    &reduced,
                    trust_radius,
                    piqp_cfg,
                )?;
                match res.status {
                    PiqpStatus::Solved => Some((res, false)),
                    PiqpStatus::PrimalInfeasible => {
                        use_elastic = true;
                        None
                    }
                    _ => {
                        // Indefinite P or numerical difficulty: retry hard QP once with
                        // guaranteed-PD Gershgorin Hessian before resorting to elastic slacks.
                        p_psd = convexify_scaled_gershgorin(&reduced.p_upper, reg_diag.max(1e-4));
                        used_gershgorin = true;
                        hard_solver_dirty = true;
                        let retry = solve_hard_qp_exact(
                            &mut hard_solver,
                            &mut hard_solver_dirty,
                            &p_psd,
                            &reduced,
                            trust_radius,
                            piqp_cfg,
                        )?;
                        if retry.status == PiqpStatus::Solved {
                            Some((retry, false))
                        } else {
                            use_elastic = true;
                            None
                        }
                    }
                }
            } else {
                None
            };

            let (qp_sol, was_elastic) = match sol {
                Some(pair) => pair,
                None => {
                    // When switching to elastic mode, re-reduce without singleton absorption
                    // so active nonlinear inequalities stay in `g_mat` and can relax if needed.
                    if absorbed {
                        absorbed = false;
                        let tr_qp = QpProblem {
                            trust_radius: Some(trust_radius),
                            ..qp
                        };
                        reduced = reduce_qp(&tr_qp, false);
                        if termination == Termination::Feasibility {
                            reduced.g_red.fill(0.0);
                        }
                        p_psd = convexify_scaled_gershgorin(&reduced.p_upper, base_reg.max(1e-4));
                        elastic_built = None;
                    }
                    let aug = match &mut elastic_built {
                        Some(existing) => {
                            for k in 0..existing.n_base {
                                existing.x_l_aug[k] = reduced.s_l[k];
                                existing.x_u_aug[k] = reduced.s_u[k];
                            }
                            existing
                        }
                        None => {
                            let built = augment_elastic(&reduced, &p_psd, penalty);
                            elastic_built.insert(built)
                        }
                    };
                    let res = elastic_solver.solve_qp(
                        &aug.p_aug,
                        &aug.c_aug,
                        &aug.a_aug,
                        &reduced.b_red,
                        &aug.g_aug,
                        &reduced.h_l,
                        &reduced.h_u,
                        &aug.x_l_aug,
                        &aug.x_u_aug,
                        piqp_cfg,
                    )?;
                    if res.status != PiqpStatus::Solved && res.status != PiqpStatus::MaxIterReached
                    {
                        // Selective elastic can be primal infeasible when currently-satisfied
                        // bounds must move in concert with violated constraints.
                        // Fall back to reduced-coordinate L2 restoration relaxing all finite bounds.
                        if v_inf > tol
                            && let Some(step_len) = try_l2_restoration_step(
                                evaluator,
                                &structure,
                                &reduced,
                                trust_radius,
                                piqp_cfg,
                                tol,
                                &mut x,
                                &mut g_val,
                                &mut x_trial,
                                &mut g_trial,
                                &mut f,
                                &mut v_inf,
                                &mut v_l1,
                                &mut best_feasible_x,
                                &mut best_feasible_f,
                            )
                        {
                            prev_step_inf = step_len;
                            iterations += 1;
                            step_accepted = true;
                            break;
                        }
                        p_psd = convexify_scaled_gershgorin(&reduced.p_upper, reg_diag.max(1e-3));
                        elastic_built = None;
                        trust_radius *= 0.5;
                        continue;
                    }
                    (res, true)
                }
            };

            let s = &qp_sol.x[..reduced.n_red];
            let s_inf = s.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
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

            // Model predicted objective decrease in the quadratic model.
            let lin_term: f64 = reduced.g_red.iter().zip(s).map(|(g, v)| g * v).sum();
            let quad_term = quad_form_upper(&p_psd, s);
            let pred_red = -(lin_term + quad_term);

            // Early optimal termination when already feasible and an interior hard QP step
            // offers negligible further decrease (prevents spinning at floating-point noise).
            if !was_elastic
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

            // Check tiny step convergence (retry with tight QP accuracy, or L2 restoration
            // if L1 elastic stalled at a kink with locally incompatible linearizations).
            // When infeasible, scale `d_inf` by `jac_max` so a tiny step that corrects a
            // high-scale constraint is still applied instead of aborting early.
            let tiny_step = if v_inf <= tol {
                d_inf <= tol * 0.1
            } else {
                d_inf <= 1e-14
                    || d_inf * jac_max <= tol * 0.1
                    || (was_elastic && s_inf <= (10.0 * qp_tol).min(0.1 * trust_radius))
            };
            if tiny_step {
                if v_inf > tol && qp_tol > 1e-11 && !was_elastic {
                    qp_tol = 1e-11;
                    piqp_cfg.eps_abs = qp_tol;
                    piqp_cfg.eps_rel = qp_tol;
                    piqp_cfg.eps_duality_gap_abs = qp_tol;
                    piqp_cfg.eps_duality_gap_rel = qp_tol;
                    continue;
                }
                if v_inf > tol
                    && let Some(step_len) = try_l2_restoration_step(
                        evaluator,
                        &structure,
                        &reduced,
                        trust_radius,
                        piqp_cfg,
                        tol,
                        &mut x,
                        &mut g_val,
                        &mut x_trial,
                        &mut g_trial,
                        &mut f,
                        &mut v_inf,
                        &mut v_l1,
                        &mut best_feasible_x,
                        &mut best_feasible_f,
                    )
                {
                    prev_step_inf = step_len;
                    iterations += 1;
                    step_accepted = true;
                    break;
                }
                lambda = expanded.lambda;
                have_multipliers = true;
                if v_inf <= tol {
                    final_status = 0;
                    step_accepted = true;
                    break;
                }
                // Stalled at an infeasible point.
                final_status = -2;
                break;
            }

            // Evaluate actual nonlinear objective and constraints at `x_trial = x + d`.
            for j in 0..n {
                let mut xj = x[j] + d[j];
                // Clamp tiny floating-point roundoff to finite variable bounds.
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

            // Record best feasible point immediately.
            if vt_inf <= tol && f_new < best_feasible_f {
                best_feasible_x = Some(x_trial.clone());
                best_feasible_f = f_new;
            }

            // Evaluate acceptance via Fletcher-Leyffer filter + f-type switching condition.
            // Every step must satisfy `filter.acceptable` so kink ping-ponging cannot bypass
            // the filter; only feasible f-type steps skip filter insertion.
            let act_red = f - f_new;
            let filter_ok = filter.acceptable(vt_l1, vt_inf, f_new);
            let f_type = filter_ok
                && v_inf <= tol
                && vt_inf <= tol
                && pred_red > 0.0
                && act_red >= 1e-4 * pred_red;
            let accepted = if termination == Termination::Feasibility {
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

                // Track kink-induced linear feasibility decay when objective has stabilized.
                if termination == Termination::Optimality
                    && v_inf > tol
                    && v_inf <= 5e-3
                    && (f - prev_f).abs() <= 1e-4 * (1.0 + f.abs())
                    && v_inf > 0.25 * prev_v_inf
                {
                    kink_stall_count += 1;
                } else {
                    kink_stall_count = 0;
                }
                if kink_stall_count >= 3 && iterations >= 6 && iterations >= last_polish_iter + 5 {
                    last_polish_iter = iterations;
                    kink_stall_count = 0;
                    if let Some(polished) = polish_to_feasible(
                        evaluator,
                        &structure,
                        hints,
                        &x,
                        &g_val,
                        f,
                        v_inf,
                        v_l1,
                        tol,
                        started,
                        options.time_limit,
                    ) {
                        if polished.f < best_feasible_f {
                            best_feasible_x = Some(polished.x.clone());
                            best_feasible_f = polished.f;
                        }
                        if polished.f <= f + 1e-3 * (1.0 + f.abs()) {
                            x = polished.x;
                            g_val = polished.g;
                            f = polished.f;
                            v_inf = polished.v_inf;
                            v_l1 = polished.v_l1;
                            trust_radius = (trust_radius * 4.0).clamp(1e-3, 0.25);
                        }
                        polish_count += 1;
                        if polish_count >= 2
                            && best_feasible_f
                                >= prev_polish_best_f - 1e-4 * (1.0 + best_feasible_f.abs())
                        {
                            final_status = 1;
                            step_accepted = true;
                            break;
                        }
                        prev_polish_best_f = best_feasible_f;
                    }
                }

                // Update trust region radius: do not shrink on steps accepted for strongly
                // reducing constraint violation, and never expand when violation increased.
                let restoring_feas = prev_v_l1 > 0.0 && vt_l1 < 0.5 * prev_v_l1;
                let viol_worsened = vt_inf > tol && vt_l1 > prev_v_l1;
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
                } else if !was_elastic && !viol_worsened {
                    trust_radius = (trust_radius * 1.25).min(1e3);
                }
                reg_diag = (reg_diag * 0.5).max(1e-8);
                step_accepted = true;

                // Physical feasibility callback check.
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

            // Try one Second-Order Correction (SOC) step when rejected due to increased violation
            // on curved constraints near feasibility while decreasing objective (Maratos effect).
            if !was_elastic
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
                let soc_red = reduce_qp(&soc_qp, true);
                if !soc_red.detected_infeasible && soc_red.n_red == reduced.n_red {
                    let soc_p = if soc_red.p_upper.same_pattern(&p_psd) {
                        p_psd.clone()
                    } else {
                        convexify_scaled_gershgorin(&soc_red.p_upper, base_reg)
                    };
                    hard_solver_dirty = true;
                    if let Ok(soc_sol) = hard_solver.solve_qp(
                        &soc_p,
                        &soc_red.g_red,
                        &soc_red.a_mat,
                        &soc_red.b_red,
                        &soc_red.g_mat,
                        &soc_red.h_l,
                        &soc_red.h_u,
                        &soc_red.s_l,
                        &soc_red.s_u,
                        piqp_cfg,
                    ) && soc_sol.status == PiqpStatus::Solved
                    {
                        let soc_exp = soc_red.expand_and_recover_duals(
                            &soc_qp,
                            m,
                            &soc_sol.x,
                            &soc_sol.y,
                            &soc_sol.z_l,
                            &soc_sol.z_u,
                            &soc_sol.z_bl,
                            &soc_sol.z_bu,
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

            // Backtrack along `d` (which damps both `expand_c` and `T s`) before contracting
            // the trust region on `s`, so a full Newton step on eliminated equalities can damp.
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
                        let bt_ok = if termination == Termination::Feasibility {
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

            // If the trial step used unconvexified off-diagonals and was rejected, switch to
            // guaranteed-SPD congruence-scaled Gershgorin before shrinking the trust region.
            if !used_gershgorin {
                p_psd = convexify_scaled_gershgorin(&reduced.p_upper, reg_diag.max(1e-4));
                used_gershgorin = true;
                hard_solver_dirty = true;
                elastic_built = None;
                continue;
            }

            // Contract trust region and retry QP at the same linearization.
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
    use crate::optimization::nlp::{Backend, prepare, solve as solve_nlp};
    use oximo::prelude::*;

    #[test]
    fn scaled_gershgorin_makes_ill_scaled_indefinite_matrix_spd_without_overdamping_spd_block() {
        // Block (0, 1): well-scaled SPD `[[100, 5], [5, 1]]` (`det = 75 > 0`, `|5|*sqrt(100)/sqrt(1) = 50 < 100`).
        // Block (2, 3): indefinite saddle `[[2, 10], [10, -4]]`.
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

        // Extract diagonal of `p_spd`.
        let mut diag = [0.0; 4];
        for (col, d_col) in diag.iter_mut().enumerate() {
            for idx in p_spd.col_ptr[col] as usize..p_spd.col_ptr[col + 1] as usize {
                if p_spd.row_idx[idx] as usize == col {
                    *d_col = p_spd.values[idx];
                }
            }
        }
        // Well-scaled SPD block (0, 1) receives zero diagonal inflation.
        assert!((diag[0] - 100.0).abs() < 1e-12);
        assert!((diag[1] - 1.0).abs() < 1e-12);
        // Every nonzero test vector must have strictly positive quadratic form.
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
        // Minimize (1 - x)^2 + 10 (y - x^2)^2 subject to x^2 + y^2 == 1 and x + y <= 1.2.
        let build = || {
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
            (m, ix, iy)
        };
        let opts = SolveOptions {
            time_limit: 5.0,
            ..Default::default()
        };
        let (m_sqp, ix, iy) = build();
        let sqp_sol = solve_nlp(
            prepare(&m_sqp, vec![], Backend::Sqp).unwrap(),
            &opts,
            Backend::Sqp,
            Termination::Optimality,
            None,
        )
        .unwrap();
        let (m_ipopt, _, _) = build();
        let ipopt_sol = solve_nlp(
            prepare(&m_ipopt, vec![], Backend::Ipopt).unwrap(),
            &opts,
            Backend::Ipopt,
            Termination::Optimality,
            None,
        )
        .unwrap();

        assert_eq!(sqp_sol.status, 0);
        let (xs, ys) = (sqp_sol.x[ix], sqp_sol.x[iy]);
        let (xi, yi) = (ipopt_sol.x[ix], ipopt_sol.x[iy]);
        assert!((xs * xs + ys * ys - 1.0).abs() < 1e-7);
        assert!(xs + ys <= 1.2 + 1e-7);
        assert!(
            (xs - xi).abs() < 1e-5 && (ys - yi).abs() < 1e-5,
            "SQP ({xs}, {ys}) disagreed with Ipopt ({xi}, {yi})"
        );
    }
}
