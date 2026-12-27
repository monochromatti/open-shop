//! Sparse convex quadratic programs
//!
//! ```text
//! min ½ xᵀP x + cᵀx   subject to   A x = b,   h_l ≤ G x ≤ h_u,   x_l ≤ x ≤ x_u
//! ```
//!
//! solved by the interior-point method of Clarabel. It takes one matrix and
//! one-sided limits, so each finite limit becomes a row:
//!
//! ```text
//! A x = b,   G x + s = h_u,   −G x + s = −h_l,   x + s = x_u,   −x + s = −x_l,   s ≥ 0
//! ```
//!
//! **Fewer rows.** A limit of a column that follows from a row of `A` or `G`
//! and the other columns' limits is left out (`drop_implied`).
//!
//! **Units.** The solver starts with every slack `s` and multiplier at one or
//! more, and needs an iteration for each factor of about ten between that and
//! the solution. Steps can be a thousand times shorter. With a unit `ℓ` of `x`
//! and a unit `π` of its price `c`, the same program is
//!
//! ```text
//! min ½ x'ᵀ(P/π) x' + (c/(π ℓ))ᵀx'   subject to   A x' = b/ℓ,   h_l/ℓ ≤ G x' ≤ h_u/ℓ,   …
//! x = ℓ x',   multipliers = π ℓ (multipliers'),   objective = π ℓ² (objective')
//! ```
//!
//! A residual `ε` of the rows is then `ε/ℓ`, and one of `π ε` in the gradient is
//! `ε/ℓ` as well. Clarabel limits both by one number, so `π` sets how exact the
//! gradient has to be.

use crate::Error;
use crate::numerics::accuracy::{EQUATION, LINEAR};
use clarabel::{
    algebra,
    solver::{DefaultSettings, DefaultSolver, IPSolver, SolverStatus, SupportedConeT},
};

/// Compressed sparse column (CSC) matrix with sorted row indices per column.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct CscMatrix {
    pub nrows: usize,
    pub ncols: usize,
    pub col_ptr: Vec<usize>,
    pub row_idx: Vec<usize>,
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
            self.row_idx.push(row);
            self.values.push(value);
        }
        self.col_ptr.push(self.values.len());
        self.ncols += 1;
    }

    /// Restrict a matrix to a sorted subset of rows. The monotone map
    /// preserves the sorted, unique entries in each column.
    pub(crate) fn select_rows(&self, row_map: &[usize], count: usize) -> Self {
        let mut out = Self::zeros(count, self.ncols);
        for col in 0..self.ncols {
            for k in self.col_ptr[col]..self.col_ptr[col + 1] {
                let row = row_map[self.row_idx[k]];
                if row != usize::MAX {
                    out.row_idx.push(row);
                    out.values.push(self.values[k]);
                }
            }
            out.col_ptr[col + 1] = out.values.len();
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
                    row_idx.push(r);
                    values.push(sum);
                }
            }
            col_ptr.push(row_idx.len());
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
                row_idx.push(r);
                values.push(sum);
            }
            col_ptr.push(row_idx.len());
        }
        Self {
            nrows,
            ncols,
            col_ptr,
            row_idx,
            values,
        }
    }

    /// Assemble a CSC matrix from rows of `(column, value)`.
    pub(crate) fn from_rows<'a>(
        ncols: usize,
        rows: impl ExactSizeIterator<Item = &'a [(usize, f64)]>,
    ) -> Self {
        let mut columns = vec![vec![]; ncols];
        let nrows = rows.len();
        for (i, row) in rows.enumerate() {
            for &(j, value) in row {
                columns[j].push((i, value));
            }
        }
        Self::from_columns(nrows, columns)
    }

    /// Rows and nonzero values of a column.
    fn column(&self, j: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        (self.col_ptr[j]..self.col_ptr[j + 1])
            .map(|k| (self.row_idx[k], self.values[k]))
            .filter(|&(_, a)| a != 0.)
    }

    pub(crate) fn nnz(&self) -> usize {
        self.values.len()
    }

    /// Refill the column pattern of the last factorization. An entry can disappear when
    /// a derivative vanishes. A new location requires a fresh factorization.
    /// On failure the caller replaces all three matrices before the next solve.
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
            let mut k = self.col_ptr[j];
            let end = self.col_ptr[j + 1];
            for i in next.col_ptr[j]..next.col_ptr[j + 1] {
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
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum QpStatus {
    Solved,
    MaxIterReached,
    PrimalInfeasible,
    DualInfeasible,
    /// Rounding stopped the solver short of the requested accuracy.
    Numerics,
}

impl QpStatus {
    fn new(status: SolverStatus) -> Self {
        match status {
            SolverStatus::Solved => Self::Solved,
            SolverStatus::MaxIterations => Self::MaxIterReached,
            SolverStatus::PrimalInfeasible => Self::PrimalInfeasible,
            SolverStatus::DualInfeasible => Self::DualInfeasible,
            _ => Self::Numerics,
        }
    }
}

/// Error at which multipliers by default count as a proof that no point
/// exists.
pub(crate) const QUICK_PROOF: f64 = 1e-4;

#[derive(Clone, Copy, Debug)]
pub(crate) struct QpConfig {
    /// Residual of the rows, relative to their largest term if that exceeds
    /// `length`, and of stationarity as a multiple of `price`.
    pub residual: f64,
    pub gap_abs: f64,
    pub gap_rel: f64,
    /// Error allowed in a proof that no point exists.
    pub infeasible: f64,
    pub max_iter: u32,
    /// Unit of `x`: about the size of the solution and of its distance to the
    /// limits.
    pub length: f64,
    /// Unit of the gradient of the objective.
    pub price: f64,
}

impl Default for QpConfig {
    fn default() -> Self {
        Self {
            residual: LINEAR,
            gap_abs: EQUATION,
            gap_rel: LINEAR,
            infeasible: QUICK_PROOF,
            max_iter: 250,
            length: 1.,
            price: 1.,
        }
    }
}

impl QpConfig {
    fn settings(self) -> DefaultSettings<f64> {
        let objective = self.price * self.length * self.length;
        DefaultSettings {
            verbose: false,
            max_threads: 1,
            max_iter: self.max_iter,
            tol_feas: self.residual / self.length,
            // Clarabel relates the gap to the objective or to one, whichever
            // is larger. The one belongs to the units of the caller.
            tol_gap_abs: self.gap_abs.max(self.gap_rel) / objective,
            tol_gap_rel: self.gap_rel / objective.max(1.),
            tol_infeas_rel: self.infeasible,
            // Presolve would forbid new data in an existing factorization.
            presolve_enable: false,
            // Refinement removes the error that the regularization leaves in a
            // Newton step. The next Newton step removes it as well.
            iterative_refinement_enable: false,
            ..Default::default()
        }
    }
}

#[derive(Clone, Debug)]
pub(crate) struct QpSolution {
    pub status: QpStatus,
    pub x: Vec<f64>,
    /// Multipliers of `A x = b`, of the limits of `G x` and of those of `x`.
    pub y: Vec<f64>,
    pub z_l: Vec<f64>,
    pub z_u: Vec<f64>,
    pub z_bl: Vec<f64>,
    pub z_bu: Vec<f64>,
}

/// The finite limits of some quantities `v`, each as `sign · v ≤ sign · limit`.
#[derive(Default, PartialEq)]
struct Limits(Vec<(usize, f64)>);

impl Limits {
    fn finite(lower: &[f64], upper: &[f64]) -> Self {
        let side = |limits: &[f64], sign| {
            let finite = limits.iter().enumerate().filter(|(_, v)| v.is_finite());
            finite.map(|(i, _)| (i, sign)).collect::<Vec<_>>()
        };
        Self([side(upper, 1.), side(lower, -1.)].concat())
    }

    fn right_sides(&self, lower: &[f64], upper: &[f64]) -> impl Iterator<Item = f64> {
        let limit = |&(i, sign): &(usize, f64)| if sign > 0. { upper[i] } else { -lower[i] };
        self.0.iter().map(limit)
    }

    /// The row and sign of the limits of each quantity, from row `first`.
    fn places(&self, count: usize, first: usize) -> Vec<Vec<(usize, f64)>> {
        let mut places = vec![vec![]; count];
        for (row, &(i, sign)) in (first..).zip(&self.0) {
            places[i].push((row, sign));
        }
        places
    }

    /// Multipliers by quantity of its lower and its upper limit.
    fn multipliers(&self, count: usize, z: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let (mut lower, mut upper) = (vec![0.; count], vec![0.; count]);
        for (&(i, sign), &z) in self.0.iter().zip(z) {
            let side = if sign > 0. { &mut upper } else { &mut lower };
            side[i] = z;
        }
        (lower, upper)
    }
}

/// Sum of the bounded terms of a row at one end of their ranges, and the
/// number of unbounded ones.
#[derive(Clone, Copy, Default)]
struct End {
    sum: f64,
    unbounded: i32,
}

impl End {
    fn replace(&mut self, old: f64, new: f64) {
        for (value, count) in [(old, -1), (new, 1)] {
            if value.is_finite() {
                self.sum += f64::from(count) * value;
            } else {
                self.unbounded += count;
            }
        }
    }
}

/// Least coefficient by which a row may stand in for a limit. The limit then
/// has the error of the row divided by this.
const SMALLEST: f64 = 0.1;

/// Remove limits of the columns that follow, within `error`, from one row and
/// the limits that remain on its other columns:
///
/// ```text
/// Σ_k a_k x_k ≤ h   gives   x_j ≤ (h − Σ_{k≠j} min(a_k x_k)) / a_j   for a_j > 0
/// ```
///
/// and likewise for the other signs. Limits go one after another, so no two
/// rely on each other. `systems` are matrices with the limits of their rows,
/// scaled to a largest coefficient near one.
fn drop_implied(
    systems: [(&CscMatrix, &[f64], &[f64]); 2],
    lower: &mut [f64],
    upper: &mut [f64],
    error: f64,
) {
    let ends = |a: f64, l: f64, u: f64| [(a * l).min(a * u), (a * l).max(a * u)];
    // Least and greatest value of each row.
    let mut ranges = systems.map(|(matrix, ..)| {
        let mut rows = vec![[End::default(); 2]; matrix.nrows];
        for j in 0..matrix.ncols {
            for (i, a) in matrix.column(j) {
                for (end, value) in rows[i].iter_mut().zip(ends(a, lower[j], upper[j])) {
                    end.replace(0., value);
                }
            }
        }
        rows
    });
    for j in 0..lower.len() {
        for above in [true, false] {
            let (l, u) = (lower[j], upper[j]);
            let limit = if above { u } else { l };
            let implies = |i: usize, a: f64, rows: &[[End; 2]], limits: (&[f64], &[f64])| {
                let (side, end) = if (a > 0.) == above {
                    (limits.1[i], 0)
                } else {
                    (limits.0[i], 1)
                };
                let mut others = rows[i][end];
                others.replace(ends(a, l, u)[end], 0.);
                let bound = (side - others.sum) / a;
                let beyond = if above { bound - limit } else { limit - bound };
                a.abs() >= SMALLEST && others.unbounded == 0 && beyond <= error
            };
            let implied = limit.is_finite()
                && systems
                    .iter()
                    .zip(&ranges)
                    .any(|(&(matrix, low, high), rows)| {
                        let mut entries = matrix.column(j);
                        entries.any(|(i, a)| implies(i, a, rows, (low, high)))
                    });
            if !implied {
                continue;
            }
            if above {
                upper[j] = f64::INFINITY;
            } else {
                lower[j] = f64::NEG_INFINITY;
            }
            for ((matrix, ..), rows) in systems.iter().zip(&mut ranges) {
                for (i, a) in matrix.column(j) {
                    let (old, new) = (ends(a, l, u), ends(a, lower[j], upper[j]));
                    for (end, (old, new)) in rows[i].iter_mut().zip(old.into_iter().zip(new)) {
                        end.replace(old, new);
                    }
                }
            }
        }
    }
}

/// A solver that keeps its symbolic factorization while the sparsity patterns
/// of `P`, `A` and `G` and the set of limits it receives stay the same.
pub(crate) struct QpSolver {
    solver: Option<DefaultSolver<f64>>,
    p_mat: CscMatrix,
    a_mat: CscMatrix,
    g_mat: CscMatrix,
    rows: Limits,
    columns: Limits,
}

impl QpSolver {
    pub(crate) fn new() -> Self {
        Self {
            solver: None,
            p_mat: CscMatrix::zeros(0, 0),
            a_mat: CscMatrix::zeros(0, 0),
            g_mat: CscMatrix::zeros(0, 0),
            rows: Limits::default(),
            columns: Limits::default(),
        }
    }

    /// `p_mat` holds only its upper triangle.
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
        config: QpConfig,
    ) -> Result<QpSolution, Error> {
        let same = self.p_mat.refill(p_mat) && self.a_mat.refill(a_mat) && self.g_mat.refill(g_mat);
        if !same {
            self.solver = None;
            self.p_mat.clone_from(p_mat);
            self.a_mat.clone_from(a_mat);
            self.g_mat.clone_from(g_mat);
        }
        self.solve(true, c, b, h_l, h_u, x_l, x_u, config)
    }

    /// Solve again with the matrices of the last call and other vectors.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn solve_updated_rhs(
        &mut self,
        c: &[f64],
        b: &[f64],
        h_l: &[f64],
        h_u: &[f64],
        x_l: &[f64],
        x_u: &[f64],
        config: QpConfig,
    ) -> Result<QpSolution, Error> {
        self.solve(false, c, b, h_l, h_u, x_l, x_u, config)
    }

    #[allow(clippy::too_many_arguments)]
    fn solve(
        &mut self,
        new_matrices: bool,
        c: &[f64],
        b: &[f64],
        h_l: &[f64],
        h_u: &[f64],
        x_l: &[f64],
        x_u: &[f64],
        config: QpConfig,
    ) -> Result<QpSolution, Error> {
        let (n, p, m) = (c.len(), b.len(), h_l.len());
        if (self.p_mat.nrows, self.p_mat.ncols) != (n, n)
            || (self.a_mat.nrows, self.a_mat.ncols) != (p, n)
            || (self.g_mat.nrows, self.g_mat.ncols) != (m, n)
            || h_u.len() != m
            || x_l.len() != n
            || x_u.len() != n
        {
            return Err(Error::Model(
                "inconsistent quadratic program dimensions".into(),
            ));
        }
        if n == 0 {
            return Ok(QpSolution {
                status: QpStatus::Solved,
                x: vec![],
                y: vec![0.; p],
                z_l: vec![0.; m],
                z_u: vec![0.; m],
                z_bl: vec![],
                z_bu: vec![],
            });
        }
        let (mut lower, mut upper) = (x_l.to_vec(), x_u.to_vec());
        let systems = [(&self.a_mat, b, b), (&self.g_mat, h_l, h_u)];
        drop_implied(systems, &mut lower, &mut upper, config.residual);
        let (rows, columns) = (Limits::finite(h_l, h_u), Limits::finite(&lower, &upper));
        if (&rows, &columns) != (&self.rows, &self.columns) {
            self.solver = None;
            (self.rows, self.columns) = (rows, columns);
        }
        let mut right = b.to_vec();
        right.extend(self.rows.right_sides(h_l, h_u));
        right.extend(self.columns.right_sides(x_l, x_u));
        let QpConfig { length, price, .. } = config;
        right.iter_mut().for_each(|v| *v /= length);
        let cost: Vec<f64> = c.iter().map(|v| v / (price * length)).collect();
        let curvature: Vec<f64> = self.p_mat.values.iter().map(|v| v / price).collect();

        let failed = |e: &dyn std::fmt::Display| Error::Solver(format!("Clarabel: {e}"));
        let settings = config.settings();
        let solver = if let Some(solver) = &mut self.solver {
            solver.update_settings(settings).map_err(|e| failed(&e))?;
            if new_matrices {
                let rows = stacked(&self.a_mat, &self.g_mat, &self.rows, &self.columns);
                solver
                    .update_P(&curvature)
                    .and_then(|()| solver.update_A(&rows.nzval))
                    .map_err(|e| failed(&e))?;
            }
            solver
                .update_q(&cost)
                .and_then(|()| solver.update_b(&right))
                .map_err(|e| failed(&e))?;
            solver
        } else {
            let CscMatrix {
                col_ptr, row_idx, ..
            } = self.p_mat.clone();
            let quadratic = algebra::CscMatrix::new(n, n, col_ptr, row_idx, curvature);
            let rows = stacked(&self.a_mat, &self.g_mat, &self.rows, &self.columns);
            let cones = [
                SupportedConeT::ZeroConeT(p),
                SupportedConeT::NonnegativeConeT(right.len() - p),
            ];
            let solver = DefaultSolver::new(&quadratic, &cost, &rows, &right, &cones, settings);
            self.solver.insert(solver.map_err(|e| failed(&e))?)
        };
        solver.solve();

        let solution = &solver.solution;
        let prices: Vec<f64> = solution.z.iter().map(|z| z * price * length).collect();
        let (y, z) = prices.split_at(p);
        let (z_rows, z_columns) = z.split_at(self.rows.0.len());
        let (z_l, z_u) = self.rows.multipliers(m, z_rows);
        let (z_bl, z_bu) = self.columns.multipliers(n, z_columns);
        Ok(QpSolution {
            status: QpStatus::new(solution.status),
            x: solution.x.iter().map(|x| x * length).collect(),
            y: y.to_vec(),
            z_l,
            z_u,
            z_bl,
            z_bu,
        })
    }
}

/// `A`, then a row for each finite limit of `G x` and of `x`.
fn stacked(
    a: &CscMatrix,
    g: &CscMatrix,
    rows: &Limits,
    columns: &Limits,
) -> algebra::CscMatrix<f64> {
    let count = a.nrows + rows.0.len() + columns.0.len();
    let of_row = rows.places(g.nrows, a.nrows);
    let of_column = columns.places(a.ncols, a.nrows + rows.0.len());
    let (mut col_ptr, mut row_idx, mut values) = (vec![0], vec![], vec![]);
    let mut limits = Vec::new();
    for (j, own) in of_column.iter().enumerate() {
        let entries = a.col_ptr[j]..a.col_ptr[j + 1];
        row_idx.extend_from_slice(&a.row_idx[entries.clone()]);
        values.extend_from_slice(&a.values[entries]);
        limits.clear();
        for k in g.col_ptr[j]..g.col_ptr[j + 1] {
            let places = of_row[g.row_idx[k]].iter();
            limits.extend(places.map(|&(row, sign)| (row, sign * g.values[k])));
        }
        limits.extend_from_slice(own);
        limits.sort_unstable_by_key(|&(row, _)| row);
        row_idx.extend(limits.iter().map(|&(row, _)| row));
        values.extend(limits.iter().map(|&(_, value)| value));
        col_ptr.push(row_idx.len());
    }
    algebra::CscMatrix::new(count, a.ncols, col_ptr, row_idx, values)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reused_workspace_tracks_vanishing_and_returning_derivatives() {
        // Project the origin onto x + a*y = 1. The y coefficient
        // disappears at a = 0, then returns with opposite sign.
        let p = CscMatrix::from_triplets(2, 2, [(0, 0, 1.), (1, 1, 1.)]);
        let mut solver = QpSolver::new();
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
                    QpConfig::default(),
                )
                .unwrap();
            assert_eq!(sol.status, QpStatus::Solved);
            let x = 1. / (1. + a * a);
            assert!((sol.x[0] - x).abs() < 1e-7);
            assert!((sol.x[1] - a * x).abs() < 1e-7);
        }
    }

    #[test]
    fn neither_units_nor_implied_limits_change_the_solution_or_its_multipliers() {
        // A step of a thousandth in every direction. The balance x + y + z = 0
        // implies some of the limits, and the row that pushes z down is worth
        // a price.
        let p = CscMatrix::from_triplets(3, 3, [(0, 0, 2.), (1, 1, 1.), (2, 2, 3.)]);
        let a = CscMatrix::from_triplets(1, 3, [(0, 0, 1.), (0, 1, 1.), (0, 2, 1.)]);
        let g = CscMatrix::from_triplets(1, 3, [(0, 0, 0.5), (0, 2, 1.)]);
        let cost = [-40., 10., 3.];
        let (lower, upper) = ([-1e-3, -1e-3, -2e-3], [1e-3, 1e-3, 2e-3]);
        for (length, price) in [(1., 1.), (1e-3, 1.), (1e-3, 400.)] {
            let config = QpConfig {
                length,
                price,
                residual: 1e-10,
                gap_abs: 1e-12,
                gap_rel: 1e-12,
                ..QpConfig::default()
            };
            let mut solver = QpSolver::new();
            let sol = solver
                .solve_qp(
                    &p,
                    &cost,
                    &a,
                    &[0.],
                    &g,
                    &[f64::NEG_INFINITY],
                    &[2e-4],
                    &lower,
                    &upper,
                    config,
                )
                .unwrap();
            assert_eq!(sol.status, QpStatus::Solved);
            assert!(solver.columns.0.len() < 6);
            // x at its upper limit, z = 2e-4 − x/2, y = −x − z.
            for (value, expected) in sol.x.iter().zip([1e-3, -7e-4, -3e-4]) {
                assert!((value - expected).abs() < 1e-9, "{value} {expected}");
            }
            let row = sol.z_u[0] - sol.z_l[0];
            for (j, coefficient) in [0.5, 0., 1.].into_iter().enumerate() {
                let curvature = [2., 1., 3.][j] * sol.x[j];
                let limits = sol.z_bu[j] - sol.z_bl[j];
                let gradient = cost[j] + curvature + sol.y[0] + coefficient * row + limits;
                assert!(gradient.abs() < 1e-6, "{gradient}");
            }
        }
    }

    #[test]
    fn sparse_solver_solves_qp_and_satisfies_kkt_stationarity_and_updates() {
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

        let mut solver = QpSolver::new();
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
                QpConfig::default(),
            )
            .unwrap();
        assert_eq!(sol.status, QpStatus::Solved);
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
                QpConfig::default(),
            )
            .unwrap();
        assert_eq!(sol2.status, QpStatus::Solved);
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
                &x_l,
                &xu_new,
                QpConfig::default(),
            )
            .unwrap();
        let mut fresh = QpSolver::new();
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
                QpConfig::default(),
            )
            .unwrap();
        assert_eq!(sol_rhs.status, QpStatus::Solved);
        assert_eq!(sol_fresh.status, QpStatus::Solved);
        for (a, b) in sol_rhs.x.iter().zip(&sol_fresh.x) {
            assert!(
                (a - b).abs() < 1e-7,
                "solve_updated_rhs mismatch: {a} vs {b}"
            );
        }
    }
}
