//! Structure-exploiting trust-region SQP solver backed by sparse equality elimination and PIQP.
//!
//! For `min f(x)` subject to `l ≤ c(x) ≤ u` and `x_l ≤ x ≤ x_u`, each
//! iteration at `xₖ` with multipliers `λₖ`:
//!
//! ```text
//! 1. derivatives   ∇f, ∇c and ∇²L(xₖ, λₖ), plus damped diagonal secant
//!                  curvature where tables have kinks; stop at a KKT point
//! 2. linearize     min ∇fᵀd + ½ dᵀHd   s.t.  l − c ≤ ∇c d ≤ u − c,  box on d
//! 3. reduce        eliminate fixed variables and well-conditioned local
//!                  equalities, d = c + T s (`reduce.rs`)
//! 4. convexify     scaled-Gershgorin diagonal so the reduced P ≻ 0
//! 5. step          elastic QP in s with ‖s‖∞ ≤ Δ: exact L1 + L2 penalty μ, γ
//!                  on constraint slacks, so it is always feasible and equals
//!                  the hard QP when the linearization is consistent
//! 6. correct       Fletcher–Leyffer second-order correction reusing the
//!                  factored elastic QP with shifted right-hand sides so
//!                  water balances, bounds, and inequalities stay consistent
//! 7. globalize     Fletcher–Leyffer filter on (‖viol‖₁, f); on rejection,
//!                  backtrack along d, then shrink Δ and resolve
//! ```
//!
//! Near the time limit, or when a table kink stalls the violation, a few
//! strongly regularized proximal steps pull the iterate onto the feasible
//! set. The best feasible iterate is returned if the last one is worse.

pub(crate) mod tangent;

use crate::{
    Error, SolveOptions,
    optimization::nlp::{
        NlpSolution, PhysicalFeasibility, SolverStatus, Termination,
        piqp::{CscMatrix, PiqpConfig, PiqpSolution, PiqpSolver, PiqpStatus},
        reduce::{EqualityRow, InequalityRow, QpProblem, ReducedQp, ReductionHints, reduce_qp},
    },
};
use pounce_nlp::tnlp::{BoundsInfo, SparsityRequest, StartingPoint, TNLP};
use std::{collections::BTreeMap, time::Instant};

const INF_BOUND: f64 = 1e19;

/// One nearby interior concave discharge knot of a piecewise-linear turbine table.
///
/// For flow variable `x[flow]` at its current value, the knot sits at `target = x[flow] + delta`:
/// - `delta <= 0`: local Jacobian uses the right slope; crossing left adds
///   `coeff * min(d[flow] - delta, 0)` to constraint `row`.
/// - `delta > 0`: local Jacobian uses the left slope; crossing right adds
///   `coeff * min(delta - d[flow], 0)` to constraint `row`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct DischargeKink {
    pub(crate) row: usize,
    pub(crate) flow: usize,
    pub(crate) delta: f64,
    pub(crate) target: f64,
    pub(crate) coeff: f64,
}

pub(crate) trait SqpProblem: TNLP {
    fn nearby_discharge_kinks(
        &self,
        _x: &[f64],
        _radius: f64,
    ) -> Result<Vec<DischargeKink>, Error> {
        Ok(Vec::new())
    }
}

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

    /// Compute the Lagrangian gradient `grad + J^T * lambda`.
    fn lagrangian_gradient(&self, grad: &[f64], jac_vals: &[f64], lambda: &[f64]) -> Vec<f64> {
        let mut grad_lag = grad.to_vec();
        for (k, &val) in jac_vals.iter().enumerate() {
            let r = self.jac_rows[k] as usize;
            let c = self.jac_cols[k] as usize;
            grad_lag[c] += val * lambda[r];
        }
        grad_lag
    }

    /// Compute unscaled L1 `(dual_l1, comp_l1)` KKT residuals at `(x, g_val, lambda)`,
    /// matching `InflowValues::prices`. Returns `None` if any value is non-finite or
    /// an active inequality multiplier corresponds to an infinite bound.
    #[allow(clippy::too_many_arguments)]
    fn kkt_residuals(
        &self,
        x: &[f64],
        g_val: &[f64],
        lambda: &[f64],
        grad: &[f64],
        jac_vals: &[f64],
        kink_slacks: &[f64],
        tol: f64,
    ) -> Option<(f64, f64)> {
        let mut comp_l1 = 0.0_f64;
        for (i, &multiplier) in lambda.iter().enumerate() {
            if !multiplier.is_finite() {
                return None;
            }
            if !self.is_eq[i] {
                comp_l1 += complementary_gap(g_val[i], self.g_l[i], self.g_u[i], multiplier)?;
            }
        }
        let grad_lag = self.lagrangian_gradient(grad, jac_vals, lambda);
        let mut dual_l1 = 0.0_f64;
        for j in 0..self.n {
            if (self.x_u[j] - self.x_l[j]).abs() <= 1e-14 {
                continue;
            }
            let gl = grad_lag[j];
            if !gl.is_finite() {
                return None;
            }
            let slack = kink_slacks.get(j).copied().unwrap_or(0.0);
            if gl > 0.0 && self.x_l[j].is_finite() && (x[j] - self.x_l[j]).abs() <= tol {
                comp_l1 += (gl * (x[j] - self.x_l[j])).abs();
            } else if gl < 0.0 && self.x_u[j].is_finite() && (self.x_u[j] - x[j]).abs() <= tol {
                comp_l1 += (gl * (self.x_u[j] - x[j])).abs();
            } else if slack > 0.0 && gl > 0.0 {
                dual_l1 += (gl - slack).max(0.0);
            } else {
                dual_l1 += gl.abs();
            }
        }
        Some((dual_l1, comp_l1))
    }

    /// Test the original nonlinear rows even when the regularized QP step is tiny.
    /// Uses L1 stationarity and complementarity norms against `tol`, matching
    /// `InflowValues::prices`.
    #[allow(clippy::too_many_arguments)]
    fn stationary_and_complementary(
        &self,
        x: &[f64],
        g_val: &[f64],
        lambda: &[f64],
        grad: &[f64],
        jac_vals: &[f64],
        kink_slacks: &[f64],
        tol: f64,
    ) -> bool {
        self.kkt_residuals(x, g_val, lambda, grad, jac_vals, kink_slacks, tol)
            .is_some_and(|(dual_l1, comp_l1)| dual_l1 <= tol && comp_l1 <= tol)
    }

    /// Snap bound roundoff and exact concave discharge-knot landings.
    /// Larger violations belong in the filter.
    fn trial_step(
        &self,
        x: &[f64],
        d: &[f64],
        alpha: f64,
        kink_targets: &[(usize, f64)],
        trial: &mut [f64],
    ) {
        for (j, value) in trial.iter_mut().enumerate() {
            *value = x[j] + alpha * d[j];
            let (lo, hi) = (self.x_l[j], self.x_u[j]);
            if lo <= hi && *value >= lo - 1e-10 && *value <= hi + 1e-10 {
                *value = value.clamp(lo, hi);
            }
        }
        for &(flow, target) in kink_targets {
            let (lo, hi) = (self.x_l[flow], self.x_u[flow]);
            if (trial[flow] - target).abs() <= 1e-11 && target >= lo && target <= hi {
                trial[flow] = target;
            }
        }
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

/// PIQP uses upper minus lower multipliers. A nonzero multiplier must
/// correspond to a finite bound; returns the complementarity product
/// `|multiplier * (value - bound)|`, or `None` if the active bound is infinite.
fn complementary_gap(value: f64, lower: f64, upper: f64, multiplier: f64) -> Option<f64> {
    if multiplier == 0.0 {
        return Some(0.0);
    }
    let bound = if multiplier > 0.0 { upper } else { lower };
    bound
        .is_finite()
        .then(|| (multiplier * (value - bound)).abs())
}

#[cfg(test)]
fn complementary(value: f64, lower: f64, upper: f64, multiplier: f64, tolerance: f64) -> bool {
    complementary_gap(value, lower, upper, multiplier).is_some_and(|gap| gap <= tolerance)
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

/// Reusable elastic reduced-QP workspace for one linearization.
///
/// Solves the exact L1 + L2 elastic reduced QP:
///
/// `min  0.5 s^T P s + c^T s + sum_i (mu w_i r_i + 0.5 gamma w_i r_i^2)`
/// `s.t. A s + r_a^+ - r_a^- = b`,
/// `     h_l <= G s + r_{gl} - r_{gu} <= h_u`,
/// `     s_l <= s <= s_u`, `r >= 0`.
///
/// Reuses PIQP's sparse factorization across trust-region retries and
/// Fletcher–Leyffer second-order corrections whenever the active working set
/// and penalty matrices are unchanged.
struct ElasticQp {
    active: Vec<bool>,
    ws_rows: Vec<usize>,
    row_map: Vec<usize>,
    slack_c: Vec<f64>,
    g_s: Vec<f64>,
    factored: bool,
}

impl ElasticQp {
    fn new(reduced: &ReducedQp, trust_radius: f64) -> Self {
        let m_g = reduced.h_l.len();
        let mut active = vec![false; m_g];
        let margin = (0.01 * trust_radius).clamp(1e-3, 5e-3);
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
        Self {
            active,
            ws_rows: Vec::with_capacity(n_active.min(m_g)),
            row_map: vec![usize::MAX; m_g],
            slack_c: Vec::new(),
            g_s: vec![0.0; m_g],
            factored: false,
        }
    }

    fn invalidate(&mut self) {
        self.factored = false;
    }

    #[allow(clippy::too_many_arguments)]
    fn solve(
        &mut self,
        solver: &mut PiqpSolver,
        p_psd: &CscMatrix,
        reduced: &ReducedQp,
        g_red: &[f64],
        b_red: &[f64],
        h_l: &[f64],
        h_u: &[f64],
        mu: f64,
        gamma: f64,
        cfg: PiqpConfig,
        update_bounds: bool,
    ) -> Result<UnifiedQpSolution, Error> {
        let n_base = reduced.n_red;
        let m_a = b_red.len();
        let m_g = h_l.len();
        let ws_tol = cfg.eps_abs.min(1e-7);

        for round in 0..5 {
            if round == 4 && self.active.iter().any(|&a| !a) {
                self.active.fill(true);
                self.factored = false;
            }

            let mut res = if self.factored {
                let n_ws = self.ws_rows.len();
                let n_total = n_base + self.slack_c.len();
                let mut c_aug = Vec::with_capacity(n_total);
                c_aug.extend_from_slice(g_red);
                c_aug.extend_from_slice(&self.slack_c);
                let mut hl_ws = Vec::with_capacity(n_ws);
                let mut hu_ws = Vec::with_capacity(n_ws);
                for &original in &self.ws_rows {
                    hl_ws.push(h_l[original]);
                    hu_ws.push(h_u[original]);
                }
                let (xl_buf, xu_buf);
                let (x_l_opt, x_u_opt) = if update_bounds {
                    let mut xl = Vec::with_capacity(n_total);
                    xl.extend_from_slice(&reduced.s_l);
                    xl.resize(n_total, 0.0);
                    let mut xu = Vec::with_capacity(n_total);
                    xu.extend_from_slice(&reduced.s_u);
                    xu.resize(n_total, f64::INFINITY);
                    xl_buf = xl;
                    xu_buf = xu;
                    (Some(xl_buf.as_slice()), Some(xu_buf.as_slice()))
                } else {
                    (None, None)
                };
                solver.solve_updated_rhs(&c_aug, b_red, &hl_ws, &hu_ws, x_l_opt, x_u_opt, cfg)?
            } else {
                self.ws_rows.clear();
                self.row_map.fill(usize::MAX);
                for (r, &is_act) in self.active.iter().enumerate() {
                    if is_act {
                        self.row_map[r] = self.ws_rows.len();
                        self.ws_rows.push(r);
                    }
                }
                let n_ws = self.ws_rows.len();
                self.slack_c.clear();

                let mut hl_ws = Vec::with_capacity(n_ws);
                let mut hu_ws = Vec::with_capacity(n_ws);
                for &original in &self.ws_rows {
                    hl_ws.push(h_l[original]);
                    hu_ws.push(h_u[original]);
                }

                let mut p_aug = p_psd.clone();
                let mut a_aug = reduced.a_mat.clone();
                let mut g_aug = reduced.g_mat.select_rows(&self.row_map, n_ws);
                let mut c_aug = g_red.to_vec();
                let mut add_slack = |scale: f64, equality, inequality| {
                    let w = scale.clamp(1.0, 100.0);
                    let col = c_aug.len();
                    let lin = mu * w;
                    c_aug.push(lin);
                    self.slack_c.push(lin);
                    p_aug.nrows += 1;
                    p_aug.append_column(Some((col, (gamma * w).min(1e7))));
                    a_aug.append_column(equality);
                    g_aug.append_column(inequality);
                };
                for row in 0..m_a {
                    for sign in [1., -1.] {
                        add_slack(reduced.eq_row_scales[row], Some((row, sign)), None);
                    }
                }
                for (row, &original) in self.ws_rows.iter().enumerate() {
                    let scale = reduced.ineq_scales[original];
                    if reduced.h_l[original].is_finite() {
                        add_slack(scale, None, Some((row, 1.)));
                    }
                    if reduced.h_u[original].is_finite() {
                        add_slack(scale, None, Some((row, -1.)));
                    }
                }
                let n_total = c_aug.len();

                let mut x_l_aug = Vec::with_capacity(n_total);
                x_l_aug.extend_from_slice(&reduced.s_l);
                x_l_aug.resize(n_total, 0.0);
                let mut x_u_aug = Vec::with_capacity(n_total);
                x_u_aug.extend_from_slice(&reduced.s_u);
                x_u_aug.resize(n_total, f64::INFINITY);

                let sol = solver.solve_qp(
                    &p_aug, &c_aug, &a_aug, b_red, &g_aug, &hl_ws, &hu_ws, &x_l_aug, &x_u_aug, cfg,
                )?;
                self.factored = true;
                sol
            };

            let r_inf = res.x[n_base..]
                .iter()
                .copied()
                .fold(0.0_f64, |acc, v| acc.max(v.abs()));
            let n_ws = self.ws_rows.len();

            if n_ws < m_g && res.status == PiqpStatus::Solved {
                self.g_s.fill(0.0);
                for col in 0..n_base {
                    let sc = res.x[col];
                    if sc == 0.0 {
                        continue;
                    }
                    let start = reduced.g_mat.col_ptr[col] as usize;
                    let end = reduced.g_mat.col_ptr[col + 1] as usize;
                    for idx in start..end {
                        let r = reduced.g_mat.row_idx[idx] as usize;
                        self.g_s[r] += reduced.g_mat.values[idx] * sc;
                    }
                }
                let mut added = 0usize;
                for r in 0..m_g {
                    if !self.active[r] {
                        let lo_viol = if h_l[r].is_finite() {
                            h_l[r] - self.g_s[r]
                        } else {
                            0.0
                        };
                        let hi_viol = if h_u[r].is_finite() {
                            self.g_s[r] - h_u[r]
                        } else {
                            0.0
                        };
                        if lo_viol > ws_tol || hi_viol > ws_tol {
                            self.active[r] = true;
                            added += 1;
                        }
                    }
                }
                if added > 0 {
                    if n_ws + added >= (3 * m_g) / 4 {
                        self.active.fill(true);
                    }
                    self.factored = false;
                    continue;
                }
            }

            if n_ws < m_g {
                let mut full_zl = vec![0.0; m_g];
                let mut full_zu = vec![0.0; m_g];
                for (ws_i, &orig_r) in self.ws_rows.iter().enumerate() {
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
}

// ---------------------------------------------------------------------------
// Algorithm parameters. Trust radii and steps are ∞-norms in scaled
// coordinates; violations are absolute constraint residuals.
// ---------------------------------------------------------------------------

/// Initial trust radius Δ₀.
const INITIAL_TRUST_RADIUS: f64 = 0.5;
/// Largest trust radius after expansion.
const MAX_TRUST_RADIUS: f64 = 1e3;
/// Trust attempts per linearization before giving up on the iterate.
const MAX_TRUST_ATTEMPTS: usize = 12;
/// Initial proximal diagonal added to the Hessian model.
const INITIAL_REGULARIZATION: f64 = 1e-4;
/// Initial exact-penalty weight μ on elastic constraint slacks.
const INITIAL_PENALTY: f64 = 1e2;
/// Largest exact-penalty weight.
const MAX_PENALTY: f64 = 1e6;
/// Slack size above which the elastic subproblem is treated as inconsistent.
const SLACK_TOLERANCE: f64 = 1e-8;
/// Sufficient-decrease fraction (Armijo constant) of the model reduction.
const ARMIJO: f64 = 1e-4;
/// Smallest backtracking fraction α along a rejected step.
const MIN_BACKTRACK: f64 = 0.015625;
/// Largest Hessian entry relative to `100 (1 + ‖∇f‖∞)`, and its floor.
const HESSIAN_ENTRY_CAP: f64 = 2e5;
/// Largest secant curvature added on a coordinate.
const MAX_SECANT_CURVATURE: f64 = 1e5;
/// PIQP iteration limit per subproblem.
const QP_MAX_ITERATIONS: i32 = 250;
/// Strongly regularized steps per proximal centering phase.
const CENTERING_STEPS: usize = 3;
/// Proximal diagonal and penalty weight during centering.
const CENTERING_REGULARIZATION: f64 = 1e4;
/// Violation below which a stalled iterate counts as caught on a table kink.
const KINK_VIOLATION: f64 = 5e-3;

/// Current point `x` with objective `f`, constraint values `g = c(x)`, the
/// ∞- and 1-norms of the bound and constraint violation, and the constraint
/// multipliers `λ` of the last accepted step.
#[derive(Clone)]
struct Iterate {
    x: Vec<f64>,
    f: f64,
    g: Vec<f64>,
    v_inf: f64,
    v_l1: f64,
    lambda: Option<Vec<f64>>,
}

impl Iterate {
    fn feasible(&self, tolerance: f64) -> bool {
        self.v_inf <= tolerance
    }
}

/// A revenue step can leave the nonlinear feasible set. Compare the
/// restored objective with the last feasible point before allowing another
/// revenue step. The radius is the one used for the accepted trial.
struct Restoration {
    origin: Iterate,
    radius: f64,
    trial_gain: f64,
    economic_lambda: Option<Vec<f64>>,
}

/// Exact derivatives at `x`: `∇f`, nonzeros of `∇c` and of `∇²L`.
struct Derivatives {
    grad: Vec<f64>,
    jac: Vec<f64>,
    hess: Vec<f64>,
}

/// Diagonal secant curvature for coordinates whose exact second derivative
/// misses curvature, such as kinks of piecewise-linear tables.
struct Secant {
    x: Vec<f64>,
    grad: Vec<f64>,
    jac: Vec<f64>,
    diagonal: Vec<f64>,
    ready: bool,
}

/// Proximal centering: a few strongly regularized steps that pull a
/// near-feasible iterate onto the feasible set. Started near the time limit
/// and when a table kink stalls the violation.
#[derive(Default)]
struct Centering {
    steps_left: usize,
    stall_count: usize,
    feasible_hits: usize,
    previous_best: f64,
}

/// Trial points evaluated during one trust-region step.
struct Trial {
    x: Vec<f64>,
    g: Vec<f64>,
    corrected: Vec<f64>,
    correction: Vec<f64>,
    g_corrected: Vec<f64>,
}

/// Local quadratic model at `x`: convexified reduced Hessian `P`, PIQP
/// accuracy and quantities that scale the step tests.
struct LocalModel {
    restoring: bool,
    hessian: CscMatrix,
    qp: PiqpConfig,
    jac_max: f64,
}

/// Outcome of one trust-region step.
enum Step {
    /// Radius of the accepted trial, after any retries or backtracking.
    Accepted {
        radius: f64,
    },
    /// No acceptable step at this linearization.
    Rejected,
    Stop(SolverStatus),
}

struct Sqp<'a, 'f> {
    structure: NlpStructure,
    evaluator: &'a mut dyn SqpProblem,
    physical_feasibility: Option<&'a mut PhysicalFeasibility<'f>>,
    termination: Termination,
    tolerance: f64,
    time_limit: f64,
    started: Instant,
    iterate: Iterate,
    /// Best feasible point seen and its objective.
    best: Option<Vec<f64>>,
    best_f: f64,
    filter: Filter,
    trust_radius: f64,
    regularization: f64,
    penalty: f64,
    secant: Secant,
    centering: Centering,
    trial: Trial,
    qp_solver: PiqpSolver,
    /// Active `(flow_var, exact_knot_coord)` pairs for snapping trial landings.
    kink_targets: Vec<(usize, f64)>,
    iterations: usize,
    unverified_feasible: usize,
    previous_step: f64,
    last_iteration_seconds: f64,
}

/// Solve an NLP using unified proximal-elastic trust-region SQP with sparse equality elimination
/// and PIQP.
pub(crate) fn solve<'a, 'f>(
    evaluator: &'a mut dyn SqpProblem,
    options: &SolveOptions,
    termination: Termination,
    physical_feasibility: Option<&'a mut PhysicalFeasibility<'f>>,
    hints: Option<&ReductionHints>,
) -> Result<NlpSolution, Error> {
    let started = Instant::now();
    let mut sqp = Sqp::new(
        evaluator,
        options,
        termination,
        physical_feasibility,
        started,
    )?;
    if let Some(status) = sqp.feasible_start() {
        return Ok(sqp.solution(status));
    }
    let (n, m) = (sqp.structure.n, sqp.structure.m);
    let mut derivatives = Derivatives {
        grad: vec![0.0; n],
        jac: vec![0.0; sqp.structure.jac_rows.len()],
        hess: vec![0.0; sqp.structure.hess_rows.len()],
    };
    let (mut d_l, mut d_u) = (vec![0.0; n], vec![0.0; n]);
    let max_iterations = options.max_iterations.max(0) as usize;
    let mut restoration: Option<Restoration> = None;
    let status = loop {
        if sqp.iterations >= max_iterations {
            break SolverStatus::IterationLimit;
        }
        if sqp.out_of_time() {
            break SolverStatus::TimeLimit;
        }
        if restoration.is_none() {
            sqp.start_centering_near_time_limit();
        }
        let iteration_started = Instant::now();

        // 1. Exact derivatives at x, with secant curvature on table kinks.
        let restoring =
            restoration.is_some() || (sqp.optimality() && !sqp.iterate.feasible(sqp.tolerance));
        let Some(mut hessian) = sqp.evaluate_derivatives(&mut derivatives, !restoring) else {
            break SolverStatus::EvaluationError;
        };
        if !restoring {
            sqp.add_secant_curvature(&derivatives, &mut hessian);
        }
        if sqp.is_kkt_point(&derivatives) {
            break SolverStatus::Optimal;
        }

        // 2. Linearize: min ∇fᵀd + ½dᵀHd  s.t.  l ≤ c + ∇c d ≤ u,  x_l ≤ x + d ≤ x_u,
        //    plus exact concave epigraph variables for nearby turbine discharge knots.
        d_l.resize(n, 0.0);
        d_u.resize(n, 0.0);
        sqp.step_bounds(&mut d_l, &mut d_u);
        let (mut equalities, mut inequalities) = sqp.linearized_rows(&derivatives.jac);
        let mut grad_qp = derivatives.grad.clone();
        sqp.kink_targets.clear();
        let num_kinks = if !restoring && sqp.optimality() {
            sqp.augment_concave_kinks(
                &mut grad_qp,
                &mut d_l,
                &mut d_u,
                &mut equalities,
                &mut inequalities,
            )?
        } else {
            0
        };
        let n_qp = n + num_kinks;
        let m_qp = m + num_kinks;
        let qp = QpProblem {
            n: n_qp,
            grad: &grad_qp,
            hessian: &hessian,
            equalities: &equalities,
            inequalities: &inequalities,
            d_l: &d_l,
            d_u: &d_u,
            trust_radius: Some(sqp.trust_radius),
            hints,
            n_aux: num_kinks,
        };

        // 3. Eliminate fixed variables and local equalities. Keeping
        // inequalities out of hard box bounds guarantees `0 ∈ [s_l, s_u]`,
        // so the elastic subproblem is always primal feasible.
        let mut reduced = reduce_qp(&qp);
        if reduced.detected_infeasible && !sqp.iterate.feasible(sqp.tolerance) {
            if let Some(step) = restoration.take() {
                sqp.reject_trial(step);
                continue;
            }
            // Contradictory constant constraint after eliminating fixed variables.
            break SolverStatus::LocalInfeasibility;
        }
        if reduced.n_red == 0 {
            match sqp.determined_step(&reduced) {
                Some(status) => break status,
                None => continue,
            }
        }

        // 4. Convexify the reduced Hessian and take a trust-region step.
        let mut model = sqp.local_model(&mut reduced, &derivatives, restoring);
        let origin =
            (sqp.optimality() && sqp.iterate.feasible(sqp.tolerance)).then(|| sqp.iterate.clone());
        match sqp.trust_region_step(&qp, m_qp, &derivatives, &mut reduced, &mut model)? {
            Step::Accepted { radius } => {
                if let Some(origin) = origin
                    && !sqp.iterate.feasible(sqp.tolerance)
                {
                    restoration = Some(Restoration {
                        trial_gain: origin.f - sqp.iterate.f,
                        economic_lambda: sqp.iterate.lambda.clone(),
                        origin,
                        radius,
                    });
                } else if let Some(step) = restoration.take() {
                    restoration = sqp.restore_or_reject(step);
                }
            }
            Step::Rejected | Step::Stop(SolverStatus::LocalInfeasibility)
                if restoration.is_some() =>
            {
                sqp.reject_trial(restoration.take().unwrap());
            }
            Step::Stop(status) => break status,
            Step::Rejected if sqp.iterate.feasible(sqp.tolerance) => {
                break SolverStatus::Stalled;
            }
            Step::Rejected => break SolverStatus::LocalInfeasibility,
        }
        sqp.last_iteration_seconds = iteration_started.elapsed().as_secs_f64();
    };
    Ok(sqp.solution(status))
}

impl<'a, 'f> Sqp<'a, 'f> {
    fn new(
        evaluator: &'a mut dyn SqpProblem,
        options: &SolveOptions,
        termination: Termination,
        physical_feasibility: Option<&'a mut PhysicalFeasibility<'f>>,
        started: Instant,
    ) -> Result<Self, Error> {
        let (structure, mut x) = NlpStructure::from_evaluator(evaluator)?;
        // Only the optimizer needs a projected starting point. Sensitivity
        // analysis checks the supplied trajectory in its original coordinates.
        for ((value, &lo), &hi) in x.iter_mut().zip(&structure.x_l).zip(&structure.x_u) {
            if lo <= hi {
                *value = value.clamp(lo, hi);
            }
        }
        let (n, m) = (structure.n, structure.m);
        let mut g = vec![0.0; m];
        let f = evaluator
            .eval_f(&x, true)
            .filter(|v| v.is_finite())
            .ok_or_else(|| Error::Numerical("initial objective evaluation failed".into()))?;
        if !evaluator.eval_g(&x, false, &mut g) {
            return Err(Error::Numerical(
                "initial constraint evaluation failed".into(),
            ));
        }
        let (v_inf, v_l1) = structure.violations(&x, &g);
        let jac_len = structure.jac_rows.len();
        Ok(Self {
            evaluator,
            physical_feasibility,
            termination,
            tolerance: options.tolerance,
            time_limit: options.time_limit,
            started,
            best: None,
            best_f: f64::INFINITY,
            filter: Filter::new(v_l1, v_inf),
            trust_radius: INITIAL_TRUST_RADIUS,
            regularization: INITIAL_REGULARIZATION,
            penalty: INITIAL_PENALTY,
            kink_targets: Vec::new(),
            secant: Secant {
                x: vec![0.0; n],
                grad: vec![0.0; n],
                jac: vec![0.0; jac_len],
                diagonal: vec![0.0; n],
                ready: false,
            },
            centering: Centering {
                previous_best: f64::INFINITY,
                ..Default::default()
            },
            trial: Trial {
                x: vec![0.0; n],
                g: vec![0.0; m],
                corrected: vec![0.; n],
                correction: vec![0.; n],
                g_corrected: vec![0.; m],
            },
            qp_solver: PiqpSolver::new(),
            iterations: 0,
            unverified_feasible: 0,
            previous_step: 1.0,
            last_iteration_seconds: 0.0,
            iterate: Iterate {
                x,
                f,
                g,
                v_inf,
                v_l1,
                lambda: None,
            },
            structure,
        })
    }

    // The failed trial supplies no evidence against the feasible origin.
    // Contract the radius of the economic step, not the correction radius.
    fn reject_trial(&mut self, step: Restoration) {
        self.iterate = step.origin;
        self.filter = Filter::new(self.iterate.v_l1, self.iterate.v_inf);
        self.secant.ready = false;
        self.trust_radius = 0.25 * step.radius;
    }

    /// Normal steps minimize displacement, so their duals and secants do
    /// not describe the revenue Lagrangian. Keep correcting while there
    /// is still a gain to restore. Otherwise return to the feasible origin.
    fn restore_or_reject(&mut self, step: Restoration) -> Option<Restoration> {
        self.iterate.lambda = None;
        self.secant.ready = false;
        let gain = step.origin.f - self.iterate.f;
        if !self.iterate.feasible(self.tolerance) && gain > 0. {
            return Some(step);
        }
        let ratio = if step.trial_gain > 0. {
            gain / step.trial_gain
        } else {
            0.
        };
        if ratio < ARMIJO || !self.iterate.feasible(self.tolerance) {
            self.reject_trial(step);
            return None;
        }
        self.iterate.lambda = step.economic_lambda;
        self.trust_radius = if ratio < 0.25 {
            0.25 * step.radius
        } else if ratio > 0.75 {
            (2. * step.radius).min(MAX_TRUST_RADIUS)
        } else {
            step.radius
        };
        None
    }

    fn optimality(&self) -> bool {
        self.termination == Termination::Optimality
    }

    /// Record a feasible starting point. A feasibility solve ends there.
    fn feasible_start(&mut self) -> Option<SolverStatus> {
        if !self.iterate.feasible(self.tolerance) {
            return None;
        }
        self.best = Some(self.iterate.x.clone());
        self.best_f = self.iterate.f;
        if let Some(check) = self.physical_feasibility.as_deref_mut()
            && check(&self.iterate.x)
            && self.termination == Termination::Feasibility
        {
            return Some(SolverStatus::Optimal);
        }
        (self.termination == Termination::Feasibility).then_some(SolverStatus::Optimal)
    }

    /// Stop at the time limit, or one half iteration before it when another
    /// iteration would not finish.
    fn out_of_time(&self) -> bool {
        let elapsed = self.started.elapsed().as_secs_f64();
        elapsed >= self.time_limit
            || (self.optimality()
                && self.iterations >= 2
                && self.centering.steps_left == 0
                && elapsed + 0.5 * self.last_iteration_seconds >= self.time_limit)
    }

    /// Reserve the final iterations before the time limit for proximal
    /// centering when a near-feasible iterate improves on every feasible one.
    fn start_centering_near_time_limit(&mut self) {
        let remaining = self.time_limit - self.started.elapsed().as_secs_f64();
        let (tol, it) = (self.tolerance, &self.iterate);
        if self.optimality()
            && self.iterations >= 2
            && self.centering.steps_left == 0
            && it.v_inf > tol
            && it.v_inf <= 0.1
            && (self.best.is_none() || it.f < self.best_f - 1e-3 * (1.0 + it.f.abs()))
            && remaining > 0.02
            && remaining <= (4.0 * self.last_iteration_seconds).min(0.2 * self.time_limit)
        {
            self.start_centering();
        }
    }

    fn start_centering(&mut self) {
        self.centering.steps_left = CENTERING_STEPS;
        self.regularization = self.regularization.max(CENTERING_REGULARIZATION);
        self.penalty = self.penalty.max(MAX_PENALTY);
    }

    /// Evaluate `∇f`, `∇c` and, when optimizing, `∇²L(x, λ)`. Returns the
    /// capped Hessian triplets, or `None` when a derivative is not finite.
    fn evaluate_derivatives(
        &mut self,
        derivatives: &mut Derivatives,
        compute_hessian: bool,
    ) -> Option<Vec<(usize, usize, f64)>> {
        let x = &self.iterate.x;
        let Derivatives { grad, jac, hess } = derivatives;
        if !self.evaluator.eval_grad_f(x, true, grad) || grad.iter().any(|v| !v.is_finite()) {
            return None;
        }
        if !jac.is_empty()
            && (!self
                .evaluator
                .eval_jac_g(Some(x), false, SparsityRequest::Values { values: jac })
                || jac.iter().any(|v| !v.is_finite()))
        {
            return None;
        }
        let mut triplets: Vec<(usize, usize, f64)> = Vec::new();
        if compute_hessian && self.optimality() && !hess.is_empty() {
            let zeros;
            let lambda = match &self.iterate.lambda {
                Some(lambda) => lambda.as_slice(),
                None => {
                    zeros = vec![0.0; self.structure.m];
                    &zeros
                }
            };
            if self.evaluator.eval_h(
                Some(x),
                false,
                1.0,
                Some(lambda),
                true,
                SparsityRequest::Values { values: hess },
            ) && hess.iter().all(|v| v.is_finite())
            {
                let g_inf = grad.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
                let cap = HESSIAN_ENTRY_CAP.max(100.0 * (1.0 + g_inf));
                triplets.reserve(hess.len());
                for (k, &val) in hess.iter().enumerate() {
                    if val != 0.0 {
                        triplets.push((
                            self.structure.hess_rows[k] as usize,
                            self.structure.hess_cols[k] as usize,
                            val.clamp(-cap, cap),
                        ));
                    }
                }
            }
        }
        Some(triplets)
    }

    /// Damped diagonal secant update `B_jj ≈ (yⱼ − (H s)ⱼ) / sⱼ` with
    /// `y = ∇L(x) − ∇L(x₋)` and `s = x − x₋`, added where the exact Hessian
    /// underestimates the change in the Lagrangian gradient.
    fn add_secant_curvature(
        &mut self,
        derivatives: &Derivatives,
        hessian: &mut Vec<(usize, usize, f64)>,
    ) {
        let (n, x) = (self.structure.n, &self.iterate.x);
        let Derivatives { grad, jac, .. } = derivatives;
        let secant = &mut self.secant;
        if self.termination == Termination::Optimality
            && secant.ready
            && let Some(lambda) = &self.iterate.lambda
        {
            let mut y_diff = vec![0.0; n];
            for j in 0..n {
                y_diff[j] = grad[j] - secant.grad[j];
            }
            for (k, (&jv, &pjv)) in jac.iter().zip(&secant.jac).enumerate() {
                let djv = jv - pjv;
                if djv != 0.0 {
                    let r = self.structure.jac_rows[k] as usize;
                    let lam = lambda[r];
                    if lam != 0.0 {
                        let c = self.structure.jac_cols[k] as usize;
                        y_diff[c] += djv * lam;
                    }
                }
            }
            let mut hd = vec![0.0; n];
            for &(i, j, val) in hessian.iter() {
                let di = x[i] - secant.x[i];
                let dj = x[j] - secant.x[j];
                if i == j {
                    hd[i] += val * di;
                } else {
                    hd[i] += val * dj;
                    hd[j] += val * di;
                }
            }
            for j in 0..n {
                let dj = x[j] - secant.x[j];
                let diagonal = &mut secant.diagonal[j];
                if dj.abs() > 1e-8 {
                    let rj = y_diff[j] - hd[j];
                    if rj * dj > 1e-12 {
                        let cur = (rj / dj).min(MAX_SECANT_CURVATURE);
                        *diagonal = (0.5 * *diagonal + 0.5 * cur).min(MAX_SECANT_CURVATURE);
                    } else if rj * dj < -1e-12 {
                        let cur = (0.5 * (rj / dj).abs()).min(MAX_SECANT_CURVATURE);
                        *diagonal = (0.5 * *diagonal + 0.5 * cur).min(MAX_SECANT_CURVATURE);
                    } else {
                        *diagonal *= 0.5;
                    }
                } else {
                    *diagonal *= 0.8;
                }
                if *diagonal > 1e-6 {
                    hessian.push((j, j, *diagonal));
                }
            }
        }
        secant.x.copy_from_slice(x);
        secant.grad.copy_from_slice(grad);
        secant.jac.copy_from_slice(jac);
        secant.ready = true;
    }

    /// First-order KKT conditions at `(x, λ)` for a feasible iterate.
    fn is_kkt_point(&self, derivatives: &Derivatives) -> bool {
        let it = &self.iterate;
        it.lambda.as_ref().is_some_and(|lambda| {
            it.feasible(self.tolerance)
                && self.optimality()
                && self.stationary(&it.x, &it.g, lambda, derivatives)
        })
    }

    fn exact_kink_slacks(&self, x: &[f64], lambda: &[f64]) -> Vec<f64> {
        let Ok(kinks) = self.evaluator.nearby_discharge_kinks(x, 0.0) else {
            return Vec::new();
        };
        if kinks.is_empty() {
            return Vec::new();
        }
        let mut by_flow_row = BTreeMap::<(usize, usize), f64>::new();
        for k in kinks {
            if k.delta == 0.0 && k.row < lambda.len() {
                *by_flow_row.entry((k.flow, k.row)).or_default() += k.coeff;
            }
        }
        let mut slacks = vec![0.0; self.structure.n];
        for ((flow, row), coeff) in by_flow_row {
            let s = -lambda[row] * coeff;
            if s > 0.0 && s.is_finite() {
                slacks[flow] += s;
            }
        }
        slacks
    }

    fn stationary(&self, x: &[f64], g: &[f64], lambda: &[f64], derivatives: &Derivatives) -> bool {
        let kink_slacks = self.exact_kink_slacks(x, lambda);
        self.structure.stationary_and_complementary(
            x,
            g,
            lambda,
            &derivatives.grad,
            &derivatives.jac,
            &kink_slacks,
            self.tolerance,
        )
    }

    /// Append auxiliary epigraph variables `w <= 0` and inequalities for nearby
    /// concave turbine discharge knots when the current multipliers push `w`
    /// tight against the concave upper envelope.
    fn augment_concave_kinks(
        &mut self,
        grad_qp: &mut Vec<f64>,
        d_l: &mut Vec<f64>,
        d_u: &mut Vec<f64>,
        equalities: &mut [EqualityRow],
        inequalities: &mut Vec<InequalityRow>,
    ) -> Result<usize, Error> {
        let Some(lambda) = self.iterate.lambda.as_deref() else {
            return Ok(0);
        };
        let kinks = self
            .evaluator
            .nearby_discharge_kinks(&self.iterate.x, self.trust_radius)?;
        if kinks.is_empty() {
            return Ok(0);
        }
        let mut eq_pos = BTreeMap::<usize, usize>::new();
        for (idx, (orig_row, _, _)) in equalities.iter().enumerate() {
            eq_pos.insert(*orig_row, idx);
        }
        // Group kinks by `(flow, is_right, target_bits)` so multiple cells or
        // equations sharing one discharge knot share a single auxiliary `w`.
        let mut groups = BTreeMap::<(usize, bool, u64), (f64, f64, BTreeMap<usize, f64>)>::new();
        for k in kinks {
            if !eq_pos.contains_key(&k.row) {
                continue;
            }
            let key = (k.flow, k.delta > 0.0, k.target.to_bits());
            let entry = groups
                .entry(key)
                .or_insert_with(|| (k.delta, k.target, BTreeMap::new()));
            *entry.2.entry(k.row).or_default() += k.coeff;
        }
        let n = self.structure.n;
        let m = self.structure.m;
        let mut added = 0usize;
        for ((flow, is_right, _), (delta, target, row_coeffs)) in groups {
            let sigma: f64 = row_coeffs
                .iter()
                .map(|(&row, &coeff)| lambda[row] * coeff)
                .sum();
            if !(sigma < -1e-12 && sigma.is_finite()) {
                continue;
            }
            let var = n + added;
            let ineq_id = m + added;
            grad_qp.push(0.0);
            d_l.push(-2.0 * self.trust_radius);
            d_u.push(0.0);
            for (row, coeff) in row_coeffs {
                if coeff != 0.0 {
                    equalities[eq_pos[&row]].1.push((var, coeff));
                }
            }
            let (entries, upper) = if is_right {
                (vec![(var, 1.0), (flow, 1.0)], delta)
            } else {
                (vec![(var, 1.0), (flow, -1.0)], -delta)
            };
            inequalities.push((ineq_id, entries, f64::NEG_INFINITY, upper));
            self.kink_targets.push((flow, target));
            added += 1;
        }
        Ok(added)
    }

    /// Box bounds on the step: `x_l − x ≤ d ≤ x_u − x`.
    fn step_bounds(&self, d_l: &mut [f64], d_u: &mut [f64]) {
        let (s, x) = (&self.structure, &self.iterate.x);
        for j in 0..s.n {
            d_l[j] = if s.x_l[j].is_finite() {
                s.x_l[j] - x[j]
            } else {
                f64::NEG_INFINITY
            };
            d_u[j] = if s.x_u[j].is_finite() {
                s.x_u[j] - x[j]
            } else {
                f64::INFINITY
            };
        }
    }

    /// Linearized constraint rows `l − c(x) ≤ ∇cᵢ d ≤ u − c(x)`.
    fn linearized_rows(&self, jac: &[f64]) -> (Vec<EqualityRow>, Vec<InequalityRow>) {
        let s = &self.structure;
        let mut equalities = Vec::new();
        let mut inequalities = Vec::new();
        for (i, &gi) in self.iterate.g.iter().enumerate().take(s.m) {
            let row_entries: Vec<(usize, f64)> = s.row_jac_map[i]
                .iter()
                .filter_map(|&(k, col)| {
                    let v = jac[k];
                    (v != 0.0).then_some((col, v))
                })
                .collect();
            if s.is_eq[i] {
                equalities.push((i, row_entries, s.g_l[i] - gi));
            } else {
                let lo = if s.g_l[i].is_finite() {
                    s.g_l[i] - gi
                } else {
                    f64::NEG_INFINITY
                };
                let hi = if s.g_u[i].is_finite() {
                    s.g_u[i] - gi
                } else {
                    f64::INFINITY
                };
                inequalities.push((i, row_entries, lo, hi));
            }
        }
        (equalities, inequalities)
    }

    /// The reduction fixed every coordinate, so the step is determined. Take
    /// it if it reduces the violation. Returns `None` to iterate again.
    fn determined_step(&mut self, reduced: &ReducedQp) -> Option<SolverStatus> {
        let tol = self.tolerance;
        let d = reduced.expand_primal(&[]);
        let it = &mut self.iterate;
        let trial = &mut self.trial;
        // Halve the Newton step of the determined system until it reduces
        // the violation; the full step is tried first. Below 2⁻¹² of the
        // Newton step the system is treated as locally infeasible.
        let mut alpha = 1.;
        for _ in 0..12 {
            for ((value, &xj), &dj) in trial.x.iter_mut().zip(&it.x).zip(&d) {
                *value = xj + alpha * dj;
            }
            let reduces = self
                .evaluator
                .eval_f(&trial.x, true)
                .filter(|v| v.is_finite())
                .is_some_and(|f_new| {
                    self.evaluator.eval_g(&trial.x, false, &mut trial.g) && {
                        let (vt_inf, _) = self.structure.violations(&trial.x, &trial.g);
                        vt_inf < it.v_inf || (vt_inf <= tol && f_new < it.f)
                    }
                });
            if reduces {
                break;
            }
            alpha *= 0.5;
        }
        // The last trial point is `alpha` times the step unless every halving failed.
        let alpha = if alpha < 2f64.powi(-11) {
            2. * alpha
        } else {
            alpha
        };
        let d_inf = alpha * d.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        if let Some(f_new) = self
            .evaluator
            .eval_f(&trial.x, true)
            .filter(|v| v.is_finite())
            && self.evaluator.eval_g(&trial.x, false, &mut trial.g)
        {
            let (vt_inf, vt_l1) = self.structure.violations(&trial.x, &trial.g);
            if vt_inf < it.v_inf || (vt_inf <= tol && f_new < it.f) {
                it.x.copy_from_slice(&trial.x);
                it.g.copy_from_slice(&trial.g);
                it.f = f_new;
                it.v_inf = vt_inf;
                it.v_l1 = vt_l1;
                self.iterations += 1;
                if it.v_inf <= tol && it.f < self.best_f {
                    self.best = Some(it.x.clone());
                    self.best_f = it.f;
                }
                if it.v_inf > tol && d_inf > tol * 0.1 {
                    return None;
                }
            }
        }
        Some(if it.v_inf <= tol {
            SolverStatus::Optimal
        } else {
            SolverStatus::LocalInfeasibility
        })
    }

    /// Convexified reduced Hessian and PIQP accuracy. A feasibility solve
    /// takes the minimum-norm step (`P = I`, `g = 0`). Optimization keeps the
    /// exact curvature with a diagonal floor, raised after rejected steps.
    /// The subproblem accuracy tightens near feasibility and convergence.
    fn local_model(
        &mut self,
        reduced: &mut ReducedQp,
        derivatives: &Derivatives,
        restoring: bool,
    ) -> LocalModel {
        let tol = self.tolerance;
        let grad_norm = derivatives
            .grad
            .iter()
            .chain(&reduced.g_red)
            .map(|v| v.abs())
            .fold(0.0_f64, f64::max);
        let jac_max = derivatives
            .jac
            .iter()
            .map(|v| v.abs())
            .fold(1.0_f64, f64::max);
        let hessian = if self.termination == Termination::Feasibility {
            reduced.g_red.fill(0.0);
            CscMatrix::from_columns_keep_pattern(
                reduced.n_red,
                (0..reduced.n_red).map(|k| vec![(k, 1.0)]).collect(),
            )
        } else if restoring {
            let cols = reduced
                .g_red
                .iter()
                .enumerate()
                .map(|(k, &g)| vec![(k, (1.0 + g.abs()).min(1e6))])
                .collect();
            reduced.g_red.fill(0.0);
            CscMatrix::from_columns_keep_pattern(reduced.n_red, cols)
        } else {
            let floor = if self.centering.steps_left > 0 {
                self.regularization.max(1e3 * (1.0 + grad_norm))
            } else if self.iterate.lambda.is_some() {
                self.regularization.max(1e-6)
            } else if reduced.p_upper.nnz() == 0 {
                self.regularization.max((1e-4 * (1.0 + grad_norm)).min(1.0))
            } else {
                self.regularization.max(1e-4)
            };
            convexify_scaled_gershgorin(&reduced.p_upper, floor)
        };
        let min_penalty = if self.termination == Termination::Feasibility {
            1e3_f64
        } else {
            INITIAL_PENALTY.max(10.0 * (1.0 + grad_norm))
        };
        self.penalty = self.penalty.max(min_penalty);

        let mut qp_tol = (0.01 * self.previous_step.powi(2).max(self.iterate.v_inf))
            .min(1e-3)
            .max(1e-10_f64.min(tol * 0.01));
        if self.iterate.v_inf <= 1e-4 || self.previous_step <= 1e-3 || self.centering.steps_left > 0
        {
            qp_tol = qp_tol.min(1e-9_f64.min(tol * 0.05));
        }
        if self.iterate.v_inf <= tol && self.previous_step <= 1e-5 {
            qp_tol = qp_tol.min(1e-11);
        }
        let gap_tol = if restoring
            || self.termination == Termination::Feasibility
            || self.centering.steps_left > 0
        {
            qp_tol
        } else {
            (0.01 * self.previous_step.powi(2)).min(1e-5).max(qp_tol)
        };
        LocalModel {
            restoring,
            hessian,
            qp: PiqpConfig {
                eps_abs: qp_tol,
                eps_rel: qp_tol,
                eps_duality_gap_abs: gap_tol,
                eps_duality_gap_rel: gap_tol,
                max_iter: QP_MAX_ITERATIONS,
            },
            jac_max,
        }
    }

    /// Solve the elastic QP within the trust radius and accept the step by
    /// the filter, backtrack along it, or shrink the radius and retry.
    fn trust_region_step(
        &mut self,
        qp: &QpProblem,
        m: usize,
        derivatives: &Derivatives,
        reduced: &mut ReducedQp,
        model: &mut LocalModel,
    ) -> Result<Step, Error> {
        let tol = self.tolerance;
        let mut attempts = 0usize;
        let mut penalty_raised = false;
        let mut elastic = ElasticQp::new(reduced, self.trust_radius);
        while attempts < MAX_TRUST_ATTEMPTS && self.trust_radius >= 1e-11 {
            if self.started.elapsed().as_secs_f64() >= self.time_limit {
                return Ok(Step::Stop(SolverStatus::TimeLimit));
            }
            attempts += 1;
            if attempts > 1 {
                for (k, &orig_var) in reduced.retained_vars.iter().enumerate() {
                    let (lo_tr, hi_tr) = if orig_var >= self.structure.n {
                        (-2.0 * self.trust_radius, 0.0)
                    } else {
                        (-self.trust_radius, self.trust_radius)
                    };
                    reduced.s_l[k] = qp.d_l[orig_var].max(lo_tr);
                    reduced.s_u[k] = qp.d_u[orig_var].min(hi_tr);
                    if reduced.s_l[k] > reduced.s_u[k] {
                        let mid = 0.5 * (reduced.s_l[k] + reduced.s_u[k]);
                        reduced.s_l[k] = mid;
                        reduced.s_u[k] = mid;
                    }
                }
            }

            let gamma = (2.0 * self.penalty).min(MAX_PENALTY);
            let unified = elastic.solve(
                &mut self.qp_solver,
                &model.hessian,
                reduced,
                &reduced.g_red,
                &reduced.b_red,
                &reduced.h_l,
                &reduced.h_u,
                self.penalty,
                gamma,
                model.qp,
                attempts > 1,
            )?;
            let qp_sol = unified.sol;
            let r_inf = unified.r_inf;
            if qp_sol.status != PiqpStatus::Solved {
                if model.restoring {
                    return Ok(Step::Rejected);
                }
                if self.optimality() {
                    self.regularization = (self.regularization * 10.0).clamp(1e-2, 1e4);
                    model.hessian =
                        convexify_scaled_gershgorin(&reduced.p_upper, self.regularization);
                    elastic.invalidate();
                }
                self.trust_radius *= 0.5;
                continue;
            }
            let s = &qp_sol.x[..reduced.n_red];
            let s_inf = s.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
            let it = &self.iterate;

            // If elastic slacks are nonzero while `x` is already feasible (or the objective
            // gradient exceeds the penalty scale), increase `mu` so exactness `r = 0` holds
            // whenever the linearized constraints are consistent.
            if r_inf > SLACK_TOLERANCE
                && !penalty_raised
                && self.penalty < MAX_PENALTY
                && (it.v_inf <= tol || (s_inf > 1e-4 && s_inf < 0.99 * self.trust_radius))
            {
                self.penalty = (self.penalty * 10.0).min(MAX_PENALTY);
                penalty_raised = true;
                elastic.invalidate();
                continue;
            }

            let mut expanded = reduced.expand_and_recover_duals(
                qp,
                m,
                s,
                &qp_sol.y,
                &qp_sol.z_l,
                &qp_sol.z_u,
                &qp_sol.z_bl[..reduced.n_red],
                &qp_sol.z_bu[..reduced.n_red],
            );
            expanded.lambda.truncate(self.structure.m);
            let d_full = &expanded.d;
            let d = &expanded.d[..self.structure.n];
            let d_inf = d.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);

            let lin_term: f64 = reduced.g_red.iter().zip(s).map(|(g, v)| g * v).sum();
            let quad_term = quad_form_upper(&model.hessian, s);
            let mut pred_red = if self.optimality() && !model.restoring {
                -(reduced.offset + lin_term + quad_term)
            } else {
                -quad_term
            };

            // A small predicted improvement alone does not establish optimality.
            if r_inf <= SLACK_TOLERANCE
                && it.v_inf <= tol
                && s_inf < 0.5 * self.trust_radius
                && d_inf <= 10.0 * tol
                && pred_red <= 1e-8 * (1.0 + it.f.abs())
                && (self.termination == Termination::Feasibility
                    || self.stationary(&it.x, &it.g, &expanded.lambda, derivatives))
            {
                return Ok(Step::Stop(SolverStatus::Optimal));
            }

            let tiny_step = if it.v_inf <= tol {
                d_inf <= tol * 1e-3
            } else {
                d_inf <= 1e-14 || d_inf * model.jac_max <= tol * 0.1
            };
            if tiny_step {
                if it.v_inf > tol && model.qp.eps_abs > 1e-11 {
                    let qp_tol = 1e-11;
                    model.qp.eps_abs = qp_tol;
                    model.qp.eps_rel = qp_tol;
                    model.qp.eps_duality_gap_abs = qp_tol;
                    model.qp.eps_duality_gap_rel = qp_tol;
                    continue;
                }
                if it.v_inf <= tol {
                    let stationary = self.termination == Termination::Feasibility
                        || self.stationary(&it.x, &it.g, &expanded.lambda, derivatives);
                    return Ok(Step::Stop(if stationary {
                        SolverStatus::Optimal
                    } else {
                        SolverStatus::Acceptable
                    }));
                }
                return Ok(Step::Stop(SolverStatus::LocalInfeasibility));
            }

            // When Gershgorin diagonal modification over-damps a feasible step
            // whose exact reduced curvature `s^T P s` is strictly positive,
            // extend along the feasible ray `alpha * s` to the 1D exact Newton
            // step length within bounds, inequalities, and the trust radius.
            let s_step: Vec<f64>;
            let mut d_step: Vec<f64>;
            let mut s_use = s;
            let mut d_full_use = d_full;
            let mut d_use = d;
            let mut d_inf_use = d_inf;
            let mut s_inf_use = s_inf;
            if self.optimality()
                && !model.restoring
                && self.centering.steps_left == 0
                && it.v_inf <= 0.1 * tol
                && r_inf <= SLACK_TOLERANCE
                && lin_term < 0.0
                && s_inf < 0.9 * self.trust_radius
            {
                let q_exact = quad_form_upper(&reduced.p_upper, s);
                if q_exact > 0.0 && -lin_term > 2.1 * q_exact {
                    let mut alpha_max = (0.1 * tol / it.v_inf.max(1e-16)).min(32.0);
                    for (k, &sk) in s.iter().enumerate().take(reduced.n_red) {
                        if sk > 1e-14 && reduced.s_u[k].is_finite() {
                            alpha_max = alpha_max.min(reduced.s_u[k] / sk);
                        } else if sk < -1e-14 && reduced.s_l[k].is_finite() {
                            alpha_max = alpha_max.min(reduced.s_l[k] / sk);
                        }
                    }
                    if alpha_max > 1.05 {
                        let m_g = reduced.h_l.len();
                        let mut g_s = vec![0.0; m_g];
                        for (col, &sc) in s.iter().enumerate() {
                            if sc == 0.0 {
                                continue;
                            }
                            let start = reduced.g_mat.col_ptr[col] as usize;
                            let end = reduced.g_mat.col_ptr[col + 1] as usize;
                            for idx in start..end {
                                g_s[reduced.g_mat.row_idx[idx] as usize] +=
                                    reduced.g_mat.values[idx] * sc;
                            }
                        }
                        for (r, &gr) in g_s.iter().enumerate() {
                            if gr > 1e-14 && reduced.h_u[r].is_finite() {
                                alpha_max = alpha_max.min(reduced.h_u[r] / gr);
                            } else if gr < -1e-14 && reduced.h_l[r].is_finite() {
                                alpha_max = alpha_max.min(reduced.h_l[r] / gr);
                            }
                        }
                    }
                    let alpha = ((-lin_term) / (2.0 * q_exact)).min(alpha_max);
                    if alpha > 1.05 {
                        s_step = s.iter().map(|&v| alpha * v).collect();
                        d_step = vec![0.0; qp.n];
                        reduced.expand_with_particular(&reduced.expand_c, &s_step, &mut d_step);
                        s_use = &s_step;
                        d_full_use = &d_step;
                        d_use = &d_step[..self.structure.n];
                        d_inf_use = d_use.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
                        s_inf_use = alpha * s_inf;
                        pred_red = -(reduced.offset + alpha * lin_term + alpha * alpha * q_exact);
                    }
                }
            }

            // Evaluate the nonlinear objective and constraints at `x + d`.
            self.structure
                .trial_step(&it.x, d_use, 1., &self.kink_targets, &mut self.trial.x);
            let Some((f_new, vt_inf, vt_l1)) = self.corrected_trial(
                reduced,
                qp,
                model,
                &mut elastic,
                s_use,
                d_full_use,
                d_inf_use,
            )?
            else {
                self.trust_radius = (0.25 * s_inf_use).max(1e-12);
                continue;
            };
            if vt_inf <= tol && f_new < self.best_f {
                self.best = Some(self.trial.x.clone());
                self.best_f = f_new;
            }

            let it = &self.iterate;
            let act_red = it.f - f_new;
            let filter_ok = self.filter.acceptable(vt_l1, vt_inf, f_new);
            // An f-type step strictly reduces the objective by a fraction of the
            // model reduction between feasible iterates and does not enter the filter.
            let f_type =
                it.v_inf <= tol && vt_inf <= tol && pred_red > 0.0 && act_red >= ARMIJO * pred_red;
            let feasible_roundoff = it.v_inf <= tol
                && vt_inf <= tol
                && pred_red > 0.0
                && s_inf < 0.5 * self.trust_radius
                && pred_red <= 1e-13 * (1.0 + it.f.abs())
                && act_red >= -8.0 * f64::EPSILON * (1.0 + it.f.abs());
            let mut kkt_descent = false;
            if !f_type
                && !feasible_roundoff
                && self.optimality()
                && !model.restoring
                && self.centering.steps_left == 0
                && it.v_inf <= tol
                && vt_inf <= tol
                && (s_inf < 0.5 * self.trust_radius || d_inf <= 1e-4)
                && act_red >= -1e-13 * (1.0 + it.f.abs())
                && act_red <= 1e-12 * (1.0 + it.f.abs())
            {
                let cur_slacks = self.exact_kink_slacks(&it.x, &expanded.lambda);
                if let Some((cur_dual, cur_comp)) = self.structure.kkt_residuals(
                    &it.x,
                    &it.g,
                    &expanded.lambda,
                    &derivatives.grad,
                    &derivatives.jac,
                    &cur_slacks,
                    tol,
                ) {
                    let mut t_grad = vec![0.0; self.structure.n];
                    let mut t_jac = vec![0.0; self.structure.jac_rows.len()];
                    if self.evaluator.eval_grad_f(&self.trial.x, true, &mut t_grad)
                        && (t_jac.is_empty()
                            || self.evaluator.eval_jac_g(
                                Some(&self.trial.x),
                                false,
                                SparsityRequest::Values { values: &mut t_jac },
                            ))
                    {
                        let new_slacks = self.exact_kink_slacks(&self.trial.x, &expanded.lambda);
                        if let Some((new_dual, new_comp)) = self.structure.kkt_residuals(
                            &self.trial.x,
                            &self.trial.g,
                            &expanded.lambda,
                            &t_grad,
                            &t_jac,
                            &new_slacks,
                            tol,
                        ) && new_dual + new_comp < cur_dual + cur_comp
                            && new_comp <= cur_comp.max(tol)
                        {
                            kkt_descent = true;
                        }
                    }
                }
            }
            let accepted = if model.restoring || self.centering.steps_left > 0 {
                vt_inf <= tol
                    || vt_l1 < (1.0 - ARMIJO) * it.v_l1
                    || (vt_l1 <= it.v_l1 + tol && f_new < it.f)
            } else if f_type || feasible_roundoff || kkt_descent {
                true
            } else {
                filter_ok
                    && (vt_l1 < (1.0 - 1e-5) * it.v_l1
                        || f_new < it.f - 1e-5 * vt_l1
                        || (it.v_inf <= tol && vt_inf <= tol && act_red > 0.0)
                        || (act_red >= -1e-11 * (1.0 + it.f.abs()) && vt_inf < it.v_inf))
            };
            if accepted {
                return Ok(self.accept(
                    f_new,
                    (vt_inf, vt_l1),
                    expanded.lambda,
                    (d_inf_use, s_inf_use, r_inf),
                    (pred_red, act_red, f_type),
                    model.restoring,
                ));
            }

            // Backtrack along `d_use` (damping both `expand_c` and `T s`) before
            // contracting the trust radius.
            if attempts <= 2
                && d_inf_use > 1e-10
                && let Some(step) = self.backtrack(
                    d_use,
                    &expanded.lambda,
                    d_inf_use,
                    s_inf_use,
                    pred_red,
                    model.restoring,
                )
            {
                return Ok(step);
            }

            // Contract the trust radius and retry at the same linearization.
            let next_tr = if s_inf > 0.1 * self.trust_radius {
                0.25 * s_inf
            } else {
                0.25 * self.trust_radius
            };
            self.trust_radius = next_tr.max(1e-12);
            if self.iterate.v_inf <= tol && self.trust_radius <= 1e-10 {
                break;
            }
            self.regularization = (self.regularization * 4.0).min(1e2);
        }
        Ok(Step::Rejected)
    }

    /// Evaluate the trial `x + d`, then retract it onto the curved constraints
    /// using the frozen Jacobian and the already-factored reduced elastic QP
    /// (Fletcher–Leyffer second-order correction). Conserves water across every
    /// equality and respects bounds and inequalities.
    #[allow(clippy::too_many_arguments)]
    fn corrected_trial(
        &mut self,
        reduced: &ReducedQp,
        qp: &QpProblem<'_>,
        model: &LocalModel,
        elastic: &mut ElasticQp,
        s_init: &[f64],
        d_init: &[f64],
        d_inf: f64,
    ) -> Result<Option<(f64, f64, f64)>, Error> {
        let tol = self.tolerance;
        let Some(mut f_new) = self
            .evaluator
            .eval_f(&self.trial.x, true)
            .filter(|v| v.is_finite())
            .and_then(|f_new| {
                self.evaluator
                    .eval_g(&self.trial.x, false, &mut self.trial.g)
                    .then_some(f_new)
            })
        else {
            return Ok(None);
        };
        let (mut vt_inf, mut vt_l1) = self.structure.violations(&self.trial.x, &self.trial.g);
        if vt_inf <= tol {
            return Ok(Some((f_new, vt_inf, vt_l1)));
        }

        const MAX_QP_SOC_STEPS: usize = 4;
        let n_qp = qp.n;
        let mut s_cur = s_init.to_vec();
        let mut c_cur = reduced.expand_c.clone();
        let mut d_cur = d_init.to_vec();
        let mut dc = vec![0.0; n_qp];
        let mut c_next = vec![0.0; n_qp];
        let mut d_next = vec![0.0; n_qp];
        let mut s_next = vec![0.0; reduced.n_red];
        let gamma = (2.0 * self.penalty).min(MAX_PENALTY);
        let soc_tol = model.qp.eps_abs.min(1e-10);
        let mut remaining = d_inf;

        let mut qp_soc_steps = 0usize;
        while vt_inf > tol {
            if self.started.elapsed().as_secs_f64() >= self.time_limit {
                break;
            }
            reduced.particular_correction(&self.trial.g, &self.structure.g_l, &mut dc);

            // Fast path: when the pivot-only step satisfies every equality,
            // bound, and linearized inequality, no QP re-solve is needed.
            let dot = |row: &[(usize, f64)], v: &[f64]| -> f64 {
                row.iter().map(|&(j, a)| a * v[j]).sum()
            };
            let eq_ok = qp.equalities.iter().all(|(i, row, _)| {
                ((self.structure.g_l[*i] - self.trial.g[*i]) - dot(row, &dc)).abs() <= tol
            });
            let bounds_ok = (0..self.structure.n).all(|j| {
                let v = self.trial.x[j] + dc[j];
                v >= self.structure.x_l[j] - tol && v <= self.structure.x_u[j] + tol
            });
            let ineq_ok = qp.inequalities.iter().all(|(i, row, lo, hi)| {
                if *i >= self.structure.m {
                    let v: f64 = row.iter().map(|&(j, a)| a * (d_cur[j] + dc[j])).sum();
                    (!lo.is_finite() || v >= *lo - tol) && (!hi.is_finite() || v <= *hi + tol)
                } else {
                    let v = self.trial.g[*i] + dot(row, &dc);
                    (!self.structure.g_l[*i].is_finite() || v >= self.structure.g_l[*i] - tol)
                        && (!self.structure.g_u[*i].is_finite()
                            || v <= self.structure.g_u[*i] + tol)
                }
            });

            if eq_ok && bounds_ok && ineq_ok {
                for j in 0..n_qp {
                    c_next[j] = c_cur[j] + dc[j];
                    d_next[j] = d_cur[j] + dc[j];
                }
                self.trial
                    .correction
                    .copy_from_slice(&dc[..self.structure.n]);
                s_next.copy_from_slice(&s_cur);
            } else {
                if reduced.n_red == 0 || qp_soc_steps >= MAX_QP_SOC_STEPS {
                    break;
                }
                qp_soc_steps += 1;
                for j in 0..n_qp {
                    c_next[j] = c_cur[j] + dc[j];
                }
                let (b_soc, hl_soc, hu_soc) = reduced.shifted_rhs(
                    qp,
                    &self.trial.g,
                    &self.structure.g_l,
                    &self.structure.g_u,
                    &s_cur,
                    &c_next,
                    &dc,
                );
                let g_soc = if self.optimality() && !model.restoring {
                    reduced.shifted_grad(qp, &c_next)
                } else {
                    reduced.g_red.clone()
                };
                let soc_tol_step = (1e-3 * vt_inf).clamp(soc_tol, 1e-5);
                let soc_gap = if model.restoring || self.termination == Termination::Feasibility {
                    soc_tol_step
                } else {
                    (1e-2 * vt_inf).min(1e-4).max(soc_tol_step)
                };
                let soc_cfg = PiqpConfig {
                    eps_abs: soc_tol_step,
                    eps_rel: soc_tol_step,
                    eps_duality_gap_abs: soc_gap,
                    eps_duality_gap_rel: soc_gap,
                    max_iter: 120,
                };
                let soc_unified = elastic.solve(
                    &mut self.qp_solver,
                    &model.hessian,
                    reduced,
                    &g_soc,
                    &b_soc,
                    &hl_soc,
                    &hu_soc,
                    self.penalty,
                    gamma,
                    soc_cfg,
                    false,
                )?;
                if soc_unified.sol.status != PiqpStatus::Solved {
                    break;
                }
                s_next.copy_from_slice(&soc_unified.sol.x[..reduced.n_red]);
                reduced.expand_with_particular(&c_next, &s_next, &mut d_next);
                for j in 0..self.structure.n {
                    self.trial.correction[j] = d_next[j] - d_cur[j];
                }
            }

            if !self.trial.correction.iter().all(|v| v.is_finite()) {
                break;
            }
            for ((y, x), d) in self
                .trial
                .corrected
                .iter_mut()
                .zip(&self.trial.x)
                .zip(&self.trial.correction)
            {
                *y = x + d;
            }
            for &(flow, target) in &self.kink_targets {
                let (lo, hi) = (self.structure.x_l[flow], self.structure.x_u[flow]);
                if (self.trial.corrected[flow] - target).abs() <= 1e-11
                    && target >= lo
                    && target <= hi
                {
                    self.trial.corrected[flow] = target;
                }
            }
            // Bound the entire path by the tangent step. Continue
            // only while the frozen Jacobian gives geometric progress.
            let norm = self
                .trial
                .correction
                .iter()
                .map(|v| v.abs())
                .fold(0., f64::max);
            if norm > remaining {
                break;
            }
            let Some(fc) = self
                .evaluator
                .eval_f(&self.trial.corrected, true)
                .filter(|f| f.is_finite())
            else {
                break;
            };
            if !self
                .evaluator
                .eval_g(&self.trial.corrected, false, &mut self.trial.g_corrected)
            {
                break;
            }
            let (peak, sum) = self
                .structure
                .violations(&self.trial.corrected, &self.trial.g_corrected);
            if peak > tol && (peak > vt_inf || sum >= vt_l1) {
                break;
            }
            std::mem::swap(&mut self.trial.x, &mut self.trial.corrected);
            std::mem::swap(&mut self.trial.g, &mut self.trial.g_corrected);
            s_cur.copy_from_slice(&s_next);
            c_cur.copy_from_slice(&c_next);
            d_cur.copy_from_slice(&d_next);
            let contracting = peak <= tol || peak <= 0.5 * vt_inf;
            (vt_inf, vt_l1, f_new) = (peak, sum, fc);
            if !contracting {
                break;
            }
            remaining -= norm;
        }
        Ok(Some((f_new, vt_inf, vt_l1)))
    }

    /// Move to the trial point. Update the filter, the proximal centering
    /// phase, the trust radius and the regularization.
    fn accept(
        &mut self,
        f_new: f64,
        (vt_inf, vt_l1): (f64, f64),
        lambda: Vec<f64>,
        (d_inf, s_inf, r_inf): (f64, f64, f64),
        (pred_red, act_red, f_type): (f64, f64, bool),
        restoring: bool,
    ) -> Step {
        let tol = self.tolerance;
        let radius = self.trust_radius;
        let it = &mut self.iterate;
        let (prev_v_l1, prev_v_inf, prev_f) = (it.v_l1, it.v_inf, it.f);
        if !f_type && it.v_inf > self.tolerance {
            self.filter.add(it.v_l1, it.f);
        }
        it.x.copy_from_slice(&self.trial.x);
        it.g.copy_from_slice(&self.trial.g);
        it.f = f_new;
        it.v_inf = vt_inf;
        it.v_l1 = vt_l1;
        it.lambda = Some(lambda);
        if !restoring {
            self.previous_step = d_inf;
        }
        self.iterations += 1;

        let centering = &mut self.centering;
        if centering.steps_left > 0 {
            centering.steps_left -= 1;
            if it.v_inf <= tol {
                centering.steps_left = 0;
                centering.feasible_hits += 1;
                if centering.feasible_hits >= 2
                    && self.best_f >= centering.previous_best - 1e-4 * (1.0 + self.best_f.abs())
                {
                    return Step::Stop(SolverStatus::Acceptable);
                }
                centering.previous_best = self.best_f;
                self.regularization = INITIAL_REGULARIZATION;
                self.trust_radius = (self.trust_radius * 4.0).clamp(1e-3, 0.25);
            }
        } else if self.termination == Termination::Optimality
            && it.v_inf > tol
            && it.v_inf <= KINK_VIOLATION
            && (it.f - prev_f).abs() <= 1e-4 * (1.0 + it.f.abs())
            && it.v_inf > 0.25 * prev_v_inf
        {
            centering.stall_count += 1;
            if centering.stall_count >= 3 && self.iterations >= 6 {
                // Drive proximal centering inside the same unified subproblem so a
                // nonsmooth table kink snaps cleanly onto the feasible manifold.
                centering.stall_count = 0;
                self.start_centering();
            }
        } else {
            centering.stall_count = 0;
        }

        // Expand the radius when the step restores feasibility or the
        // actual-to-predicted reduction ratio is good; shrink it when poor.
        let restoring = prev_v_l1 > 0.0 && vt_l1 < 0.5 * prev_v_l1;
        let worsened = vt_inf > tol && vt_l1 > prev_v_l1;
        if self.centering.steps_left == 0 {
            let radius = &mut self.trust_radius;
            if restoring {
                if vt_l1 < 0.2 * prev_v_l1 && s_inf >= 0.8 * *radius {
                    *radius = (*radius * 1.5).min(MAX_TRUST_RADIUS);
                }
            } else if pred_red > 1e-12 {
                let ratio = act_red / pred_red;
                if !worsened && ratio >= 0.75 && s_inf >= 0.8 * *radius {
                    *radius = (*radius * 2.0).min(MAX_TRUST_RADIUS);
                } else if !worsened && ratio >= 0.25 {
                    *radius = (*radius * 1.25).min(MAX_TRUST_RADIUS);
                } else if ratio < 0.05 && vt_l1 > 1e-6 {
                    *radius = (*radius * 0.5).max(1e-8);
                }
            } else if r_inf <= SLACK_TOLERANCE && !worsened {
                *radius = (*radius * 1.25).min(MAX_TRUST_RADIUS);
            }
            self.regularization = (self.regularization * 0.5).max(1e-8);
        }

        let feasibility = self.termination == Termination::Feasibility;
        let has_check = self.physical_feasibility.is_some();
        let verified = (self.iterate.v_inf <= tol || feasibility)
            && self
                .physical_feasibility
                .as_deref_mut()
                .is_some_and(|check| check(&self.iterate.x));
        if verified || self.iterate.v_inf > tol {
            self.unverified_feasible = 0;
        } else if has_check && !feasibility && !restoring {
            self.unverified_feasible += 1;
        }
        if feasibility && (verified || self.iterate.v_inf <= tol) {
            Step::Stop(SolverStatus::Optimal)
        } else if self.unverified_feasible >= 20 {
            // The NLP is feasible on the current observation set, but repeated
            // iterates fail independent physical replay; return so the caller
            // can add the missing observations and warm-start.
            Step::Stop(SolverStatus::Acceptable)
        } else if verified
            && prev_v_inf <= tol
            && f_type
            && d_inf <= 0.01 * tol
            && pred_red.max(act_red) <= tol * (1. + self.iterate.f.abs())
            && s_inf < 0.5 * self.trust_radius
        {
            // Both model and realized revenue changes are negligible.
            // This is a feasible checkpoint, not a stationarity claim.
            Step::Stop(SolverStatus::Acceptable)
        } else {
            Step::Accepted { radius }
        }
    }

    /// Halve `α` along `d` until `x + α d` passes the filter with sufficient
    /// decrease, down to `MIN_BACKTRACK`.
    fn backtrack(
        &mut self,
        d: &[f64],
        lambda: &[f64],
        d_inf: f64,
        s_inf: f64,
        pred_red: f64,
        restoring: bool,
    ) -> Option<Step> {
        let tol = self.tolerance;
        let feasibility = self.termination == Termination::Feasibility;
        let mut alpha = 0.5;
        while alpha >= MIN_BACKTRACK {
            let it = &mut self.iterate;
            let trial = &mut self.trial;
            self.structure
                .trial_step(&it.x, d, alpha, &self.kink_targets, &mut trial.x);
            if let Some(f_bt) = self
                .evaluator
                .eval_f(&trial.x, true)
                .filter(|v| v.is_finite())
                && self.evaluator.eval_g(&trial.x, false, &mut trial.g)
            {
                let (vb_inf, vb_l1) = self.structure.violations(&trial.x, &trial.g);
                if vb_inf <= tol && f_bt < self.best_f {
                    self.best = Some(trial.x.clone());
                    self.best_f = f_bt;
                }
                let sufficient = if self.centering.steps_left > 0 {
                    vb_inf <= tol || vb_l1 < (1.0 - ARMIJO) * it.v_l1
                } else {
                    self.filter.acceptable(vb_l1, vb_inf, f_bt)
                        && (vb_l1 < (1.0 - ARMIJO) * it.v_l1
                            || (vb_l1 <= ARMIJO.max(it.v_l1)
                                && it.f - f_bt >= ARMIJO * alpha * pred_red))
                };
                if sufficient {
                    if vb_inf > tol && it.v_inf > tol {
                        self.filter.add(it.v_l1, it.f);
                    }
                    it.x.copy_from_slice(&trial.x);
                    it.g.copy_from_slice(&trial.g);
                    it.f = f_bt;
                    it.v_inf = vb_inf;
                    it.v_l1 = vb_l1;
                    it.lambda = Some(lambda.to_vec());
                    if !restoring {
                        self.previous_step = alpha * d_inf;
                    }
                    self.trust_radius = (alpha * s_inf).max(1e-8).min(self.trust_radius);
                    self.iterations += 1;
                    let stop = if let Some(check) = self.physical_feasibility.as_deref_mut()
                        && (it.v_inf <= tol || (feasibility && it.v_inf <= 10.0 * tol))
                        && check(&it.x)
                        && feasibility
                    {
                        true
                    } else {
                        feasibility && it.v_inf <= tol
                    };
                    return Some(if stop {
                        Step::Stop(SolverStatus::Optimal)
                    } else {
                        Step::Accepted {
                            radius: self.trust_radius,
                        }
                    });
                }
            }
            alpha *= 0.5;
        }
        None
    }

    /// Return the final iterate, or the best feasible iterate if the final
    /// one is infeasible or an unconverged run passed a better feasible one.
    fn solution(self, status: SolverStatus) -> NlpSolution {
        let (tol, it) = (self.tolerance, self.iterate);
        let x = match self.best {
            Some(best)
                if it.v_inf > tol
                    || (status != SolverStatus::Optimal
                        && self.best_f + tol * (1.0 + it.f.abs()) < it.f) =>
            {
                best
            }
            _ => it.x,
        };
        // A feasibility subproblem has no economic optimality target.
        let status = match (self.termination, status) {
            (Termination::Feasibility, SolverStatus::Optimal | SolverStatus::Acceptable) => {
                SolverStatus::Feasible
            }
            _ => status,
        };
        NlpSolution {
            x,
            status,
            iterations: self.iterations,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::optimization::nlp::{prepare, solve as solve_nlp};
    use oximo::prelude::*;

    #[test]
    fn signed_multipliers_require_the_corresponding_active_bound() {
        let tol = 1e-6;
        assert!(complementary(1., 1., 3., -2., tol));
        assert!(complementary(3., 1., 3., 2., tol));
        assert!(!complementary(1., 1., 3., 2., tol));
        assert!(!complementary(2., 1., 3., -2., tol));
        assert!(!complementary(1., 1., f64::INFINITY, 2., tol));
        assert!(complementary(2., 1., f64::INFINITY, 0., tol));
    }

    #[test]
    fn positive_diagonal_does_not_imply_positive_curvature() {
        let p = CscMatrix::from_triplets(2, 2, [(0, 0, 1.), (0, 1, 2.), (1, 1, 1.)]);
        let direction = [1., -1.];
        assert!(quad_form_upper(&p, &direction) < 0.);
        assert!(quad_form_upper(&convexify_scaled_gershgorin(&p, 1e-6), &direction) > 0.);
    }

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
    fn a_singular_trial_does_not_rule_out_shorter_feasible_steps() {
        // The constraint is flat at the origin and at x=1/2. The first
        // tangent allows x=1/2, where no linearized correction exists.
        // On [0, 1/2] the feasible interval is exactly [0, 1/4].
        let m = Model::new("singular restoration");
        variable!(m, 0.0 <= x <= 0.5, initial = 0.0);
        let margin = 1.0 - 4.0 * x.square();
        constraint!(m, margin.square().square() >= 0.75_f64.powi(4));
        objective!(m, Max, x);
        let point = solve_nlp(
            prepare(&m, vec![]).unwrap(),
            &SolveOptions::default(),
            Termination::Optimality,
            None,
        )
        .unwrap();
        let flow = point.x[x.var_id().unwrap().index()];
        assert!((flow - 0.25).abs() < 1e-7, "{flow} {:?}", point.status);
    }

    #[test]
    fn rejected_trials_do_not_establish_convergence_at_a_feasible_point() {
        // At zero the quadratic model predicts a unit marginal gain. The
        // actual gain is negative for every positive trial above 1e-9.
        let m = Model::new("narrow profitable interval");
        variable!(m, 0.0 <= x <= 1.0, initial = 0.0);
        objective!(m, Max, x - 1e27 * x.square().square());
        let point = solve_nlp(
            prepare(&m, vec![]).unwrap(),
            &SolveOptions::default(),
            Termination::Optimality,
            None,
        )
        .unwrap();
        assert_eq!(point.x[x.var_id().unwrap().index()], 0.);
        assert_eq!(point.status, SolverStatus::Stalled);
        assert!(!point.status.converged());
    }

    #[test]
    fn restoration_contracts_from_the_backtracked_economic_trial() {
        // At the origin the model proposes x = 1/2. The quartic makes
        // this unprofitable, so backtracking takes x = 1/4. Restoring
        // y >= x² consumes that gain. A quarter of the accepted radius
        // gives x = 1/16, close to the optimum. Reusing 1/2 would send
        // the next trial to 1/8, where even y = x² costs all the gain.
        let m = Model::new("backtracked revenue step");
        variable!(m, 0.0 <= x <= 1.0, initial = 0.0);
        variable!(m, 0.0 <= y <= 1.0, initial = 0.0);
        constraint!(m, 0.001 * x.square() <= 0.001 * y);
        objective!(m, Max, x - 16.0 * x.square().square() - 8.0 * y);
        let point = solve_nlp(
            prepare(&m, vec![]).unwrap(),
            &SolveOptions {
                max_iterations: 5,
                tolerance: 1e-11,
                ..Default::default()
            },
            Termination::Optimality,
            None,
        )
        .unwrap();
        let u = point.x[x.var_id().unwrap().index()];
        let v = point.x[y.var_id().unwrap().index()];
        assert!(u * u <= v + 1e-8);
        assert!(
            u - 16.0 * u.powi(4) - 8.0 * v > 0.03,
            "{u} {v} {:?}",
            point.status
        );
    }

    #[test]
    fn restore_a_curved_active_limit_before_pricing_the_next_step() {
        // At the origin the tangent allows x=0.5 at y=0. Restoring y=x²
        // consumes the entire apparent gain at that step length. The
        // profitable feasible maximum is x=1/4, y=1/16.
        let m = Model::new("curved operating limit");
        variable!(m, 0.0 <= x <= 1.0, initial = 0.0);
        variable!(m, 0.0 <= y <= 1.0, initial = 0.0);
        constraint!(m, x.square() <= y);
        objective!(m, Max, x - 2.0 * y);
        let point = solve_nlp(
            prepare(&m, vec![]).unwrap(),
            &SolveOptions::default(),
            Termination::Optimality,
            None,
        )
        .unwrap();
        let u = point.x[x.var_id().unwrap().index()];
        let cost = point.x[y.var_id().unwrap().index()];
        assert!(u * u <= cost + 1e-8);
        assert!(
            (u - 2. * cost - 0.125).abs() < 1e-6,
            "{u} {cost} {:?}",
            point.status
        );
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

        assert_eq!(sol.status, SolverStatus::Optimal);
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

    #[test]
    fn sqp_conserves_coupled_balance_with_linear_objective() {
        // Linear objective (revenue = p + 0.5 * s_end) with a nonlinear
        // production relation p == q * (1.0 + 0.2 * s_end) - 0.5 * q^2 coupled
        // to a reservoir balance s_end == 1.0 - q and operating limit q + 0.2 * s_end <= 0.95.
        let m = Model::new("coupled nonlinear production and balance");
        variable!(m, 0.0 <= q <= 1.0, initial = 0.1);
        variable!(m, 0.0 <= s_end <= 1.0, initial = 0.9);
        variable!(m, 0.0 <= p <= 2.0, initial = 0.1 * (1.0 + 0.2 * 0.9) - 0.005);
        constraint!(m, s_end + q == 1.0);
        constraint!(m, p == q * (1.0 + 0.2 * s_end) - 0.5 * q.square());
        constraint!(m, q + 0.2 * s_end <= 0.95);
        objective!(m, Max, p + 0.5 * s_end);

        let iq = q.var_id().unwrap().index();
        let is = s_end.var_id().unwrap().index();
        let ip = p.var_id().unwrap().index();
        let sol = solve_nlp(
            prepare(&m, vec![]).unwrap(),
            &SolveOptions {
                time_limit: 5.0,
                tolerance: 1e-8,
                ..Default::default()
            },
            Termination::Optimality,
            None,
        )
        .unwrap();

        assert_eq!(sol.status, SolverStatus::Optimal);
        let (qv, sv, pv) = (sol.x[iq], sol.x[is], sol.x[ip]);
        assert!((sv + qv - 1.0).abs() < 1e-8, "water balance violated");
        assert!(
            (pv - (qv * (1.0 + 0.2 * sv) - 0.5 * qv * qv)).abs() < 1e-8,
            "production equation violated"
        );
        assert!(qv + 0.2 * sv <= 0.95 + 1e-8, "operating limit violated");
        // Analytical optimum: f(q) = q*(1.2 - 0.2 q) - 0.5 q^2 + 0.5*(1 - q)
        // = 0.5 + 0.7 q - 0.7 q^2 => q* = 0.5, s* = 0.5, p* = 0.425, f* = 0.675.
        assert!((qv - 0.5).abs() < 1e-6, "q={qv}");
        assert!((sv - 0.5).abs() < 1e-6, "s_end={sv}");
        assert!((pv - 0.425).abs() < 1e-6, "p={pv}");
    }
}
