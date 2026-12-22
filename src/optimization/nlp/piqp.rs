//! Safe ownership boundary for the sparse PIQP C interface (`libpiqpc`).
//!
//! Solves convex quadratic programs of the form
//! `min 0.5 x^T P x + c^T x` subject to `A x = b`, `h_l <= G x <= h_u`, `x_l <= x <= x_u`,
//! where `P` stores only its upper triangular entries (`row <= col`) in compressed sparse column
//! (CSC) format. No native pointer outlives the owning `PiqpSolver` workspace.

use crate::Error;
use std::ffi::c_int;

const PIQP_INF: f64 = 1e30;

/// Compressed sparse column (CSC) matrix with sorted row indices per column.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct CscMatrix {
    pub nrows: usize,
    pub ncols: usize,
    pub col_ptr: Vec<i32>,
    pub row_idx: Vec<i32>,
    pub values: Vec<f64>,
}

impl CscMatrix {
    /// Build an empty `nrows x ncols` matrix.
    pub(crate) fn zeros(nrows: usize, ncols: usize) -> Self {
        Self {
            nrows,
            ncols,
            col_ptr: vec![0; ncols + 1],
            row_idx: Vec::new(),
            values: Vec::new(),
        }
    }

    /// Append an empty or singleton column without rebuilding existing columns.
    pub(crate) fn append_column(&mut self, entry: Option<(usize, f64)>) {
        if let Some((row, value)) = entry {
            debug_assert!(row < self.nrows);
            self.row_idx.push(row as i32);
            self.values.push(value);
        }
        self.col_ptr.push(self.values.len() as i32);
        self.ncols += 1;
    }

    /// Restrict a matrix to a sorted subset of rows. The monotone map
    /// preserves the sorted, unique entries in each column.
    pub(crate) fn select_rows(&self, row_map: &[usize], count: usize) -> Self {
        let mut out = Self::zeros(count, self.ncols);
        for col in 0..self.ncols {
            for k in self.col_ptr[col] as usize..self.col_ptr[col + 1] as usize {
                let row = row_map[self.row_idx[k] as usize];
                if row != usize::MAX {
                    out.row_idx.push(row as i32);
                    out.values.push(self.values[k]);
                }
            }
            out.col_ptr[col + 1] = out.values.len() as i32;
        }
        out
    }

    /// Assemble a CSC matrix from `(row, col, value)` triplets, summing duplicate entries
    /// and sorting rows within each column.
    #[cfg(test)]
    pub(crate) fn from_triplets(
        nrows: usize,
        ncols: usize,
        triplets: impl IntoIterator<Item = (usize, usize, f64)>,
    ) -> Self {
        let mut columns: Vec<Vec<(usize, f64)>> = vec![Vec::new(); ncols];
        for (r, c, v) in triplets {
            debug_assert!(r < nrows && c < ncols);
            if v != 0.0 {
                columns[c].push((r, v));
            }
        }
        Self::from_columns(nrows, columns)
    }

    /// Assemble a CSC matrix from per-column `(row, value)` lists, summing duplicate rows.
    pub(crate) fn from_columns(nrows: usize, mut columns: Vec<Vec<(usize, f64)>>) -> Self {
        let ncols = columns.len();
        let mut col_ptr = Vec::with_capacity(ncols + 1);
        let mut row_idx = Vec::new();
        let mut values = Vec::new();
        col_ptr.push(0);
        for col in &mut columns {
            col.sort_unstable_by_key(|&(r, _)| r);
            let mut i = 0;
            while i < col.len() {
                let r = col[i].0;
                let mut sum = col[i].1;
                i += 1;
                while i < col.len() && col[i].0 == r {
                    sum += col[i].1;
                    i += 1;
                }
                if sum != 0.0 {
                    row_idx.push(r as i32);
                    values.push(sum);
                }
            }
            col_ptr.push(row_idx.len() as i32);
        }
        Self {
            nrows,
            ncols,
            col_ptr,
            row_idx,
            values,
        }
    }

    /// Assemble a CSC matrix keeping explicit structural zeros (for fixed sparsity patterns).
    pub(crate) fn from_columns_keep_pattern(
        nrows: usize,
        mut columns: Vec<Vec<(usize, f64)>>,
    ) -> Self {
        let ncols = columns.len();
        let mut col_ptr = Vec::with_capacity(ncols + 1);
        let mut row_idx = Vec::new();
        let mut values = Vec::new();
        col_ptr.push(0);
        for col in &mut columns {
            col.sort_unstable_by_key(|&(r, _)| r);
            let mut i = 0;
            while i < col.len() {
                let r = col[i].0;
                let mut sum = col[i].1;
                i += 1;
                while i < col.len() && col[i].0 == r {
                    sum += col[i].1;
                    i += 1;
                }
                row_idx.push(r as i32);
                values.push(sum);
            }
            col_ptr.push(row_idx.len() as i32);
        }
        Self {
            nrows,
            ncols,
            col_ptr,
            row_idx,
            values,
        }
    }

    pub(crate) fn nnz(&self) -> usize {
        self.values.len()
    }

    /// Refill PIQP's original column pattern. An entry can disappear when
    /// a derivative vanishes. A new location requires a fresh factorization.
    /// On failure the caller replaces all three matrices before calling PIQP.
    fn refill(&mut self, next: &Self) -> bool {
        if self.nrows != next.nrows || self.ncols != next.ncols || self.nnz() < next.nnz() {
            return false;
        }
        if self.nnz() == next.nnz() {
            if self.col_ptr != next.col_ptr || self.row_idx != next.row_idx {
                return false;
            }
            self.values.copy_from_slice(&next.values);
            return true;
        }
        self.values.fill(0.);
        for j in 0..self.ncols {
            let mut k = self.col_ptr[j] as usize;
            let end = self.col_ptr[j + 1] as usize;
            for i in next.col_ptr[j] as usize..next.col_ptr[j + 1] as usize {
                while k < end && self.row_idx[k] < next.row_idx[i] {
                    k += 1;
                }
                if k == end || self.row_idx[k] != next.row_idx[i] {
                    return false;
                }
                self.values[k] = next.values[i];
                k += 1;
            }
        }
        true
    }

    fn as_raw_mut(&mut self) -> ffi::PiqpCsc {
        ffi::PiqpCsc {
            m: self.nrows as c_int,
            n: self.ncols as c_int,
            nnz: self.values.len() as c_int,
            p: self.col_ptr.as_mut_ptr(),
            i: self.row_idx.as_mut_ptr(),
            x: self.values.as_mut_ptr(),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum PiqpStatus {
    Solved,
    MaxIterReached,
    PrimalInfeasible,
    DualInfeasible,
    Numerics,
    Unsolved,
    InvalidSettings,
    Unknown(i32),
}

impl PiqpStatus {
    fn from_raw(code: c_int) -> Self {
        match code {
            1 => Self::Solved,
            -1 => Self::MaxIterReached,
            -2 => Self::PrimalInfeasible,
            -3 => Self::DualInfeasible,
            -8 => Self::Numerics,
            -9 => Self::Unsolved,
            -10 => Self::InvalidSettings,
            other => Self::Unknown(other),
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct PiqpConfig {
    pub eps_abs: f64,
    pub eps_rel: f64,
    pub eps_duality_gap_abs: f64,
    pub eps_duality_gap_rel: f64,
    pub max_iter: i32,
}

impl Default for PiqpConfig {
    fn default() -> Self {
        Self {
            eps_abs: 1e-8,
            eps_rel: 1e-9,
            eps_duality_gap_abs: 1e-8,
            eps_duality_gap_rel: 1e-9,
            max_iter: 250,
        }
    }
}

#[derive(Clone, Debug)]
pub(crate) struct PiqpSolution {
    pub status: PiqpStatus,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    pub z_l: Vec<f64>,
    pub z_u: Vec<f64>,
    pub z_bl: Vec<f64>,
    pub z_bu: Vec<f64>,
}

/// Owned PIQP sparse QP workspace supporting fast numeric updates when the
/// CSC sparsity patterns of `P`, `A`, and `G` remain unchanged.
pub(crate) struct PiqpSolver {
    workspace: *mut ffi::PiqpWorkspace,
    n: usize,
    p: usize,
    m: usize,
    p_pattern: CscMatrix,
    a_pattern: CscMatrix,
    g_pattern: CscMatrix,
}

impl Drop for PiqpSolver {
    fn drop(&mut self) {
        if !self.workspace.is_null() {
            // SAFETY: `self.workspace` was allocated by `piqp_setup_sparse` and has not been freed.
            unsafe {
                ffi::piqp_cleanup(self.workspace);
            }
            self.workspace = std::ptr::null_mut();
        }
    }
}

fn clamp_bounds(values: &[f64]) -> Vec<f64> {
    values
        .iter()
        .map(|&v| {
            if v.is_nan() {
                0.0
            } else {
                v.clamp(-PIQP_INF, PIQP_INF)
            }
        })
        .collect()
}

fn build_settings(config: PiqpConfig) -> ffi::PiqpSettings {
    let mut settings = std::mem::MaybeUninit::<ffi::PiqpSettings>::zeroed();
    // SAFETY: `piqp_set_default_settings_sparse` initializes every field of `piqp_settings`.
    unsafe {
        ffi::piqp_set_default_settings_sparse(settings.as_mut_ptr());
        let mut s = settings.assume_init();
        s.eps_abs = config.eps_abs;
        s.eps_rel = config.eps_rel;
        s.eps_duality_gap_abs = config.eps_duality_gap_abs;
        s.eps_duality_gap_rel = config.eps_duality_gap_rel;
        s.max_iter = config.max_iter;
        s.preconditioner_scale_cost = 0;
        s.num_threads = 1;
        s.verbose = 0;
        s.compute_timings = 0;
        s
    }
}

impl PiqpSolver {
    pub(crate) fn new() -> Self {
        Self {
            workspace: std::ptr::null_mut(),
            n: 0,
            p: 0,
            m: 0,
            p_pattern: CscMatrix::zeros(0, 0),
            a_pattern: CscMatrix::zeros(0, 0),
            g_pattern: CscMatrix::zeros(0, 0),
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn solve_qp(
        &mut self,
        p_mat: &CscMatrix,
        c: &[f64],
        a_mat: &CscMatrix,
        b: &[f64],
        g_mat: &CscMatrix,
        h_l: &[f64],
        h_u: &[f64],
        x_l: &[f64],
        x_u: &[f64],
        config: PiqpConfig,
    ) -> Result<PiqpSolution, Error> {
        let n = c.len();
        let p = b.len();
        let m = h_l.len();
        if p_mat.nrows != n
            || p_mat.ncols != n
            || a_mat.nrows != p
            || a_mat.ncols != n
            || g_mat.nrows != m
            || g_mat.ncols != n
            || h_u.len() != m
            || x_l.len() != n
            || x_u.len() != n
        {
            return Err(Error::Model("inconsistent PIQP matrix dimensions".into()));
        }
        if n == 0 {
            return Ok(PiqpSolution {
                status: PiqpStatus::Solved,
                x: Vec::new(),
                y: vec![0.0; p],
                z_l: vec![0.0; m],
                z_u: vec![0.0; m],
                z_bl: Vec::new(),
                z_bu: Vec::new(),
            });
        }

        let mut c_copy = c.to_vec();
        let mut b_copy = b.to_vec();
        let mut hl_copy = clamp_bounds(h_l);
        let mut hu_copy = clamp_bounds(h_u);
        let mut xl_copy = clamp_bounds(x_l);
        let mut xu_copy = clamp_bounds(x_u);

        let mut settings = build_settings(config);
        if p_mat.nnz() == 0 {
            // The tangent LP has no quadratic curvature. Condense the
            // equality multipliers in PIQP's regularized Newton system,
            // retaining the inequality rows and the original tolerances.
            settings.kkt_solver = ffi::PIQP_SPARSE_LDLT_EQ_COND;
        }
        let can_update = !self.workspace.is_null()
            && self.n == n
            && self.p == p
            && self.m == m
            && self.p_pattern.refill(p_mat)
            && self.a_pattern.refill(a_mat)
            && self.g_pattern.refill(g_mat);

        if !can_update {
            self.p_pattern.clone_from(p_mat);
            self.a_pattern.clone_from(a_mat);
            self.g_pattern.clone_from(g_mat);
        }
        let mut raw_p = self.p_pattern.as_raw_mut();
        let mut raw_a = self.a_pattern.as_raw_mut();
        let mut raw_g = self.g_pattern.as_raw_mut();
        if can_update {
            // SAFETY: `self.workspace` is live and every matrix has the exact CSC sparsity
            // pattern passed to `piqp_setup_sparse`. All slices outlive the call.
            unsafe {
                ffi::piqp_update_settings(self.workspace, &settings);
                ffi::piqp_update_sparse(
                    self.workspace,
                    &mut raw_p,
                    c_copy.as_mut_ptr(),
                    if p > 0 {
                        &mut raw_a
                    } else {
                        std::ptr::null_mut()
                    },
                    if p > 0 {
                        b_copy.as_mut_ptr()
                    } else {
                        std::ptr::null_mut()
                    },
                    if m > 0 {
                        &mut raw_g
                    } else {
                        std::ptr::null_mut()
                    },
                    if m > 0 {
                        hl_copy.as_mut_ptr()
                    } else {
                        std::ptr::null_mut()
                    },
                    if m > 0 {
                        hu_copy.as_mut_ptr()
                    } else {
                        std::ptr::null_mut()
                    },
                    xl_copy.as_mut_ptr(),
                    xu_copy.as_mut_ptr(),
                );
            }
        } else {
            if !self.workspace.is_null() {
                // SAFETY: Free previous workspace before allocating a new one.
                unsafe {
                    ffi::piqp_cleanup(self.workspace);
                }
                self.workspace = std::ptr::null_mut();
            }
            let data = ffi::PiqpDataSparse {
                n: n as c_int,
                p: p as c_int,
                m: m as c_int,
                p_mat: &mut raw_p,
                c: c_copy.as_mut_ptr(),
                a_mat: if p > 0 {
                    &mut raw_a
                } else {
                    std::ptr::null_mut()
                },
                b: if p > 0 {
                    b_copy.as_mut_ptr()
                } else {
                    std::ptr::null_mut()
                },
                g_mat: if m > 0 {
                    &mut raw_g
                } else {
                    std::ptr::null_mut()
                },
                h_l: if m > 0 {
                    hl_copy.as_mut_ptr()
                } else {
                    std::ptr::null_mut()
                },
                h_u: if m > 0 {
                    hu_copy.as_mut_ptr()
                } else {
                    std::ptr::null_mut()
                },
                x_l: xl_copy.as_mut_ptr(),
                x_u: xu_copy.as_mut_ptr(),
            };
            // SAFETY: All matrix and vector pointers in `data` are valid for the declared
            // dimensions and live for the duration of `piqp_setup_sparse` (which copies them).
            unsafe {
                ffi::piqp_setup_sparse(&mut self.workspace, &data, &settings);
            }
            if self.workspace.is_null() {
                return Err(Error::Solver("PIQP failed to allocate workspace".into()));
            }
            self.n = n;
            self.p = p;
            self.m = m;
        }

        // SAFETY: `self.workspace` is initialized and exclusively owned by `self`.
        let status_raw = unsafe { ffi::piqp_solve(self.workspace) };
        let status = PiqpStatus::from_raw(status_raw);

        // SAFETY: `piqp_setup_sparse` populates `workspace->result` and PIQP updates its
        // internal vector pointers on every solve; slices are copied out immediately.
        let solution = unsafe {
            let res = &*(*self.workspace).result;
            let read_slice = |ptr: *const f64, len: usize| -> Vec<f64> {
                if len == 0 || ptr.is_null() {
                    vec![0.0; len]
                } else {
                    std::slice::from_raw_parts(ptr, len).to_vec()
                }
            };
            PiqpSolution {
                status,
                x: read_slice(res.x, n),
                y: read_slice(res.y, p),
                z_l: read_slice(res.z_l, m),
                z_u: read_slice(res.z_u, m),
                z_bl: read_slice(res.z_bl, n),
                z_bu: read_slice(res.z_bu, n),
            }
        };
        Ok(solution)
    }

    /// Re-solve the already-factored QP in `self.workspace` with updated linear
    /// objective and right-hand-side / bound vectors, leaving `P`, `A`, and `G`
    /// untouched so PIQP reuses its symbolic factorization and scaling.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn solve_updated_rhs(
        &mut self,
        c: &[f64],
        b: &[f64],
        h_l: &[f64],
        h_u: &[f64],
        x_l: Option<&[f64]>,
        x_u: Option<&[f64]>,
        config: PiqpConfig,
    ) -> Result<PiqpSolution, Error> {
        let (n, p, m) = (self.n, self.p, self.m);
        if self.workspace.is_null()
            || c.len() != n
            || b.len() != p
            || h_l.len() != m
            || h_u.len() != m
            || x_l.is_some_and(|v| v.len() != n)
            || x_u.is_some_and(|v| v.len() != n)
        {
            return Err(Error::Model(
                "inconsistent PIQP RHS update dimensions".into(),
            ));
        }
        if n == 0 {
            return Ok(PiqpSolution {
                status: PiqpStatus::Solved,
                x: Vec::new(),
                y: vec![0.0; p],
                z_l: vec![0.0; m],
                z_u: vec![0.0; m],
                z_bl: Vec::new(),
                z_bu: Vec::new(),
            });
        }
        let mut c_copy = c.to_vec();
        let mut b_copy = b.to_vec();
        let mut hl_copy = clamp_bounds(h_l);
        let mut hu_copy = clamp_bounds(h_u);
        let mut xl_copy = x_l.map(clamp_bounds);
        let mut xu_copy = x_u.map(clamp_bounds);

        let mut settings = build_settings(config);
        if self.p_pattern.nnz() == 0 {
            settings.kkt_solver = ffi::PIQP_SPARSE_LDLT_EQ_COND;
        }
        // SAFETY: `self.workspace` is live with dimensions `(n, p, m)` and all
        // slices outlive `piqp_update_sparse`. Null matrix pointers keep `P`, `A`, `G`.
        let status_raw = unsafe {
            ffi::piqp_update_settings(self.workspace, &settings);
            ffi::piqp_update_sparse(
                self.workspace,
                std::ptr::null_mut(),
                c_copy.as_mut_ptr(),
                std::ptr::null_mut(),
                if p > 0 {
                    b_copy.as_mut_ptr()
                } else {
                    std::ptr::null_mut()
                },
                std::ptr::null_mut(),
                if m > 0 {
                    hl_copy.as_mut_ptr()
                } else {
                    std::ptr::null_mut()
                },
                if m > 0 {
                    hu_copy.as_mut_ptr()
                } else {
                    std::ptr::null_mut()
                },
                xl_copy
                    .as_mut()
                    .map_or(std::ptr::null_mut(), Vec::as_mut_ptr),
                xu_copy
                    .as_mut()
                    .map_or(std::ptr::null_mut(), Vec::as_mut_ptr),
            );
            ffi::piqp_solve(self.workspace)
        };
        let status = PiqpStatus::from_raw(status_raw);
        // SAFETY: `self.workspace` is live and `piqp_solve` populates `result`
        // buffers of lengths `n`, `p`, and `m` matching the active workspace.
        let solution = unsafe {
            let res = &*(*self.workspace).result;
            let read_slice = |ptr: *const f64, len: usize| -> Vec<f64> {
                if len == 0 || ptr.is_null() {
                    vec![0.0; len]
                } else {
                    std::slice::from_raw_parts(ptr, len).to_vec()
                }
            };
            PiqpSolution {
                status,
                x: read_slice(res.x, n),
                y: read_slice(res.y, p),
                z_l: read_slice(res.z_l, m),
                z_u: read_slice(res.z_u, m),
                z_bl: read_slice(res.z_bl, n),
                z_bu: read_slice(res.z_bu, n),
            }
        };
        Ok(solution)
    }
}

mod ffi {
    // piqp_c/piqp_typedef.h, piqp_kkt_solver
    pub(super) const PIQP_SPARSE_LDLT_EQ_COND: c_int = 2;

    use std::ffi::{c_int, c_void};

    #[repr(C)]
    pub(super) struct PiqpCsc {
        pub m: c_int,
        pub n: c_int,
        pub nnz: c_int,
        pub p: *mut c_int,
        pub i: *mut c_int,
        pub x: *mut f64,
    }

    #[repr(C)]
    pub(super) struct PiqpDataSparse {
        pub n: c_int,
        pub p: c_int,
        pub m: c_int,
        pub p_mat: *mut PiqpCsc,
        pub c: *mut f64,
        pub a_mat: *mut PiqpCsc,
        pub b: *mut f64,
        pub g_mat: *mut PiqpCsc,
        pub h_l: *mut f64,
        pub h_u: *mut f64,
        pub x_l: *mut f64,
        pub x_u: *mut f64,
    }

    #[repr(C)]
    pub(super) struct PiqpSettings {
        pub rho_init: f64,
        pub delta_init: f64,
        pub eps_abs: f64,
        pub eps_rel: f64,
        pub check_duality_gap: c_int,
        pub eps_duality_gap_abs: f64,
        pub eps_duality_gap_rel: f64,
        pub infeasibility_threshold: f64,
        pub eps_primal_inf: f64,
        pub eps_dual_inf: f64,
        pub reg_lower_limit: f64,
        pub reg_finetune_lower_limit: f64,
        pub reg_finetune_primal_update_threshold: c_int,
        pub reg_finetune_dual_update_threshold: c_int,
        pub max_iter: c_int,
        pub max_factor_retires: c_int,
        pub preconditioner_scale_cost: c_int,
        pub preconditioner_reuse_on_update: c_int,
        pub preconditioner_iter: c_int,
        pub tau: f64,
        pub kkt_solver: c_int,
        pub num_threads: c_int,
        pub iterative_refinement_always_enabled: c_int,
        pub iterative_refinement_eps_abs: f64,
        pub iterative_refinement_eps_rel: f64,
        pub iterative_refinement_max_iter: c_int,
        pub iterative_refinement_min_improvement_rate: f64,
        pub iterative_refinement_static_regularization_eps: f64,
        pub iterative_refinement_static_regularization_rel: f64,
        pub enable_derivatives: c_int,
        pub derivative_smoothing: c_int,
        pub derivative_smoothing_mu: f64,
        pub derivative_smoothing_max_iter: c_int,
        pub verbose: c_int,
        pub compute_timings: c_int,
    }

    #[repr(C)]
    pub(super) struct PiqpInfo {
        pub status: c_int,
        pub iter: c_int,
        pub rho: f64,
        pub delta: f64,
        pub mu: f64,
        pub sigma: f64,
        pub primal_step: f64,
        pub dual_step: f64,
        pub primal_res: f64,
        pub primal_res_rel: f64,
        pub dual_res: f64,
        pub dual_res_rel: f64,
        pub primal_res_reg: f64,
        pub primal_res_reg_rel: f64,
        pub dual_res_reg: f64,
        pub dual_res_reg_rel: f64,
        pub primal_prox_inf: f64,
        pub dual_prox_inf: f64,
        pub prev_primal_res: f64,
        pub prev_dual_res: f64,
        pub primal_obj: f64,
        pub dual_obj: f64,
        pub duality_gap: f64,
        pub duality_gap_rel: f64,
        pub factor_retires: c_int,
        pub reg_limit: f64,
        pub no_primal_update: c_int,
        pub no_dual_update: c_int,
        pub setup_time: f64,
        pub update_time: f64,
        pub solve_time: f64,
        pub kkt_factor_time: f64,
        pub kkt_solve_time: f64,
        pub run_time: f64,
    }

    #[repr(C)]
    pub(super) struct PiqpResult {
        pub x: *const f64,
        pub y: *const f64,
        pub z_l: *const f64,
        pub z_u: *const f64,
        pub z_bl: *const f64,
        pub z_bu: *const f64,
        pub s_l: *const f64,
        pub s_u: *const f64,
        pub s_bl: *const f64,
        pub s_bu: *const f64,
        pub info: PiqpInfo,
    }

    #[repr(C)]
    pub(super) struct PiqpSolverInfo {
        pub is_dense: c_int,
        pub n: c_int,
        pub p: c_int,
        pub m: c_int,
    }

    #[repr(C)]
    pub(super) struct PiqpWorkspace {
        pub solver_handle: *mut c_void,
        pub solver_info: PiqpSolverInfo,
        pub result: *mut PiqpResult,
        pub vjp_result: *mut c_void,
        pub jvp_result: *mut c_void,
    }

    unsafe extern "C" {
        pub(super) fn piqp_set_default_settings_sparse(settings: *mut PiqpSettings);
        pub(super) fn piqp_setup_sparse(
            workspace: *mut *mut PiqpWorkspace,
            data: *const PiqpDataSparse,
            settings: *const PiqpSettings,
        );
        pub(super) fn piqp_update_settings(
            workspace: *mut PiqpWorkspace,
            settings: *const PiqpSettings,
        );
        pub(super) fn piqp_update_sparse(
            workspace: *mut PiqpWorkspace,
            p_mat: *mut PiqpCsc,
            c: *mut f64,
            a_mat: *mut PiqpCsc,
            b: *mut f64,
            g_mat: *mut PiqpCsc,
            h_l: *mut f64,
            h_u: *mut f64,
            x_l: *mut f64,
            x_u: *mut f64,
        );
        pub(super) fn piqp_solve(workspace: *mut PiqpWorkspace) -> c_int;
        pub(super) fn piqp_cleanup(workspace: *mut PiqpWorkspace);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reused_workspace_tracks_vanishing_and_returning_derivatives() {
        // Project the origin onto x + a*y = 1. The y coefficient
        // disappears at a = 0, then returns with opposite sign.
        let p = CscMatrix::from_triplets(2, 2, [(0, 0, 1.), (1, 1, 1.)]);
        let mut solver = PiqpSolver::new();
        for a in [2., 0., -1.] {
            let row = CscMatrix::from_triplets(1, 2, [(0, 0, 1.), (0, 1, a)]);
            let sol = solver
                .solve_qp(
                    &p,
                    &[0.; 2],
                    &row,
                    &[1.],
                    &CscMatrix::zeros(0, 2),
                    &[],
                    &[],
                    &[-10.; 2],
                    &[10.; 2],
                    PiqpConfig::default(),
                )
                .unwrap();
            assert_eq!(sol.status, PiqpStatus::Solved);
            let x = 1. / (1. + a * a);
            assert!((sol.x[0] - x).abs() < 1e-7);
            assert!((sol.x[1] - a * x).abs() < 1e-7);
        }
    }

    #[test]
    fn sparse_piqp_solves_qp_and_satisfies_kkt_stationarity_and_updates() {
        // min 0.5 (6 x0^2 + 4 x1^2) - x0 - 4 x1
        // s.t. x0 - 2 x1 = 1
        //      -inf <= x0 - x1 <= 0.2
        //      -inf <= 2 x0 <= -1 (wait: make feasible: -inf <= x0 + x1 <= 2.0)
        //      -1 <= x0 <= 1, -inf <= x1 <= inf
        let p = CscMatrix::from_triplets(2, 2, [(0, 0, 6.0), (1, 1, 4.0)]);
        let c = [-1.0, -4.0];
        let a = CscMatrix::from_triplets(1, 2, [(0, 0, 1.0), (0, 1, -2.0)]);
        let b = [1.0];
        let g =
            CscMatrix::from_triplets(2, 2, [(0, 0, 1.0), (0, 1, -1.0), (1, 0, 1.0), (1, 1, 1.0)]);
        let h_l = [f64::NEG_INFINITY, -10.0];
        let h_u = [0.2, 2.0];
        let x_l = [-1.0, f64::NEG_INFINITY];
        let x_u = [1.0, f64::INFINITY];

        let mut solver = PiqpSolver::new();
        let sol = solver
            .solve_qp(
                &p,
                &c,
                &a,
                &b,
                &g,
                &h_l,
                &h_u,
                &x_l,
                &x_u,
                PiqpConfig::default(),
            )
            .unwrap();
        assert_eq!(sol.status, PiqpStatus::Solved);
        // Check equality x0 - 2 x1 = 1 and inequality x0 - x1 <= 0.2
        assert!((sol.x[0] - 2.0 * sol.x[1] - 1.0).abs() < 1e-7);
        assert!(sol.x[0] - sol.x[1] <= 0.2 + 1e-7);
        // Verify exact KKT stationarity: P x + c + A^T y + G^T (z_u - z_l) + (z_bu - z_bl) = 0
        let r0 = 6.0 * sol.x[0]
            + c[0]
            + sol.y[0]
            + (sol.z_u[0] - sol.z_l[0])
            + (sol.z_u[1] - sol.z_l[1])
            + (sol.z_bu[0] - sol.z_bl[0]);
        let r1 = 4.0 * sol.x[1] + c[1] - 2.0 * sol.y[0] - (sol.z_u[0] - sol.z_l[0])
            + (sol.z_u[1] - sol.z_l[1])
            + (sol.z_bu[1] - sol.z_bl[1]);
        assert!(
            r0.abs() < 1e-7 && r1.abs() < 1e-7,
            "KKT residual: ({r0}, {r1})"
        );

        // Now test same-pattern update fast path (tighten upper bound x0 <= 0.5)
        let sol2 = solver
            .solve_qp(
                &p,
                &c,
                &a,
                &b,
                &g,
                &h_l,
                &h_u,
                &x_l,
                &[0.5, f64::INFINITY],
                PiqpConfig::default(),
            )
            .unwrap();
        assert_eq!(sol2.status, PiqpStatus::Solved);
        assert!(sol2.x[0] <= 0.5 + 1e-7);
        assert!((sol2.x[0] - 2.0 * sol2.x[1] - 1.0).abs() < 1e-7);

        // Verify RHS-only update matches a fresh solve with shifted c, b, h_l, h_u, and bounds.
        let c_new = [-1.5, -3.5];
        let b_new = [0.6];
        let hl_new = [f64::NEG_INFINITY, -10.0];
        let hu_new = [0.4, 1.8];
        let xu_new = [0.8, f64::INFINITY];
        let sol_rhs = solver
            .solve_updated_rhs(
                &c_new,
                &b_new,
                &hl_new,
                &hu_new,
                Some(&x_l),
                Some(&xu_new),
                PiqpConfig::default(),
            )
            .unwrap();
        let mut fresh = PiqpSolver::new();
        let sol_fresh = fresh
            .solve_qp(
                &p,
                &c_new,
                &a,
                &b_new,
                &g,
                &hl_new,
                &hu_new,
                &x_l,
                &xu_new,
                PiqpConfig::default(),
            )
            .unwrap();
        assert_eq!(sol_rhs.status, PiqpStatus::Solved);
        assert_eq!(sol_fresh.status, PiqpStatus::Solved);
        for (a, b) in sol_rhs.x.iter().zip(&sol_fresh.x) {
            assert!(
                (a - b).abs() < 1e-7,
                "solve_updated_rhs mismatch: {a} vs {b}"
            );
        }
    }
}
