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

    pub(crate) fn same_pattern(&self, other: &Self) -> bool {
        self.nrows == other.nrows
            && self.ncols == other.ncols
            && self.col_ptr == other.col_ptr
            && self.row_idx == other.row_idx
    }

    /// Copy `other.values` into `self.values` if `other`'s sparsity pattern is identical to or a
    /// subset of `self`'s pattern (filling omitted positions with `0.0`). Returns `false` if
    /// dimensions differ or `other` contains a structural entry absent from `self`.
    fn scatter_from_subset(&mut self, other: &Self) -> bool {
        if self.nrows != other.nrows || self.ncols != other.ncols {
            return false;
        }
        if self.col_ptr == other.col_ptr && self.row_idx == other.row_idx {
            self.values.copy_from_slice(&other.values);
            return true;
        }
        // First pass: verify subset membership without mutating `self.values` on failure.
        for col in 0..self.ncols {
            let ps = self.col_ptr[col] as usize;
            let pe = self.col_ptr[col + 1] as usize;
            let ms = other.col_ptr[col] as usize;
            let me = other.col_ptr[col + 1] as usize;
            if me - ms > pe - ps {
                return false;
            }
            let mut p_idx = ps;
            for m_idx in ms..me {
                let m_row = other.row_idx[m_idx];
                while p_idx < pe && self.row_idx[p_idx] < m_row {
                    p_idx += 1;
                }
                if p_idx == pe || self.row_idx[p_idx] != m_row {
                    return false;
                }
                p_idx += 1;
            }
        }
        // Second pass: scatter values in place.
        for col in 0..self.ncols {
            let ps = self.col_ptr[col] as usize;
            let pe = self.col_ptr[col + 1] as usize;
            let ms = other.col_ptr[col] as usize;
            let me = other.col_ptr[col + 1] as usize;
            let mut p_idx = ps;
            for m_idx in ms..me {
                let m_row = other.row_idx[m_idx];
                while self.row_idx[p_idx] < m_row {
                    self.values[p_idx] = 0.0;
                    p_idx += 1;
                }
                self.values[p_idx] = other.values[m_idx];
                p_idx += 1;
            }
            while p_idx < pe {
                self.values[p_idx] = 0.0;
                p_idx += 1;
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
/// CSC sparsity patterns of `P`, `A`, and `G` match or are subsets of the
/// workspace's factorized sparsity patterns.
pub(crate) struct PiqpSolver {
    workspace: *mut ffi::PiqpWorkspace,
    n: usize,
    p: usize,
    m: usize,
    p_pattern: CscMatrix,
    a_pattern: CscMatrix,
    g_pattern: CscMatrix,
    c_buf: Vec<f64>,
    b_buf: Vec<f64>,
    hl_buf: Vec<f64>,
    hu_buf: Vec<f64>,
    xl_buf: Vec<f64>,
    xu_buf: Vec<f64>,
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

fn copy_clamped_bounds(values: &[f64], dst: &mut Vec<f64>) {
    dst.clear();
    dst.extend(values.iter().map(|&v| {
        if v.is_nan() {
            0.0
        } else {
            v.clamp(-PIQP_INF, PIQP_INF)
        }
    }));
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
            c_buf: Vec::new(),
            b_buf: Vec::new(),
            hl_buf: Vec::new(),
            hu_buf: Vec::new(),
            xl_buf: Vec::new(),
            xu_buf: Vec::new(),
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
            return Err(Error::Solver("inconsistent PIQP matrix dimensions".into()));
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

        self.c_buf.clear();
        self.c_buf.extend_from_slice(c);
        self.b_buf.clear();
        self.b_buf.extend_from_slice(b);
        copy_clamped_bounds(h_l, &mut self.hl_buf);
        copy_clamped_bounds(h_u, &mut self.hu_buf);
        copy_clamped_bounds(x_l, &mut self.xl_buf);
        copy_clamped_bounds(x_u, &mut self.xu_buf);

        let settings = build_settings(config);
        let can_update = !self.workspace.is_null()
            && self.n == n
            && self.p == p
            && self.m == m
            && self.p_pattern.scatter_from_subset(p_mat)
            && self.a_pattern.scatter_from_subset(a_mat)
            && self.g_pattern.scatter_from_subset(g_mat);

        if can_update {
            let mut raw_p = self.p_pattern.as_raw_mut();
            let mut raw_a = self.a_pattern.as_raw_mut();
            let mut raw_g = self.g_pattern.as_raw_mut();
            // SAFETY: `self.workspace` is live and `self.{p,a,g}_pattern` retain the exact CSC
            // sparsity patterns passed to `piqp_setup_sparse`. All buffers outlive the call.
            unsafe {
                ffi::piqp_update_settings(self.workspace, &settings);
                ffi::piqp_update_sparse(
                    self.workspace,
                    &mut raw_p,
                    self.c_buf.as_mut_ptr(),
                    if p > 0 {
                        &mut raw_a
                    } else {
                        std::ptr::null_mut()
                    },
                    if p > 0 {
                        self.b_buf.as_mut_ptr()
                    } else {
                        std::ptr::null_mut()
                    },
                    if m > 0 {
                        &mut raw_g
                    } else {
                        std::ptr::null_mut()
                    },
                    if m > 0 {
                        self.hl_buf.as_mut_ptr()
                    } else {
                        std::ptr::null_mut()
                    },
                    if m > 0 {
                        self.hu_buf.as_mut_ptr()
                    } else {
                        std::ptr::null_mut()
                    },
                    self.xl_buf.as_mut_ptr(),
                    self.xu_buf.as_mut_ptr(),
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
            self.p_pattern = p_mat.clone();
            self.a_pattern = a_mat.clone();
            self.g_pattern = g_mat.clone();
            let mut raw_p = self.p_pattern.as_raw_mut();
            let mut raw_a = self.a_pattern.as_raw_mut();
            let mut raw_g = self.g_pattern.as_raw_mut();
            let data = ffi::PiqpDataSparse {
                n: n as c_int,
                p: p as c_int,
                m: m as c_int,
                p_mat: &mut raw_p,
                c: self.c_buf.as_mut_ptr(),
                a_mat: if p > 0 {
                    &mut raw_a
                } else {
                    std::ptr::null_mut()
                },
                b: if p > 0 {
                    self.b_buf.as_mut_ptr()
                } else {
                    std::ptr::null_mut()
                },
                g_mat: if m > 0 {
                    &mut raw_g
                } else {
                    std::ptr::null_mut()
                },
                h_l: if m > 0 {
                    self.hl_buf.as_mut_ptr()
                } else {
                    std::ptr::null_mut()
                },
                h_u: if m > 0 {
                    self.hu_buf.as_mut_ptr()
                } else {
                    std::ptr::null_mut()
                },
                x_l: self.xl_buf.as_mut_ptr(),
                x_u: self.xu_buf.as_mut_ptr(),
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
}

mod ffi {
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

        // Test subset-pattern update (an off-diagonal entry in P becomes structurally absent).
        let p_full = CscMatrix::from_triplets(2, 2, [(0, 0, 6.0), (0, 1, 0.5), (1, 1, 4.0)]);
        let sol3 = solver
            .solve_qp(
                &p_full,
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
        assert_eq!(sol3.status, PiqpStatus::Solved);
        let sol4 = solver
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
        assert_eq!(sol4.status, PiqpStatus::Solved);
        assert!((sol4.x[0] - sol.x[0]).abs() < 1e-7 && (sol4.x[1] - sol.x[1]).abs() < 1e-7);
    }
}
