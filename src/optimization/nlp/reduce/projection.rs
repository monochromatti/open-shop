//! Conservative correction of a nonlinear trial with the frozen equality Jacobian.
//!
//! Elimination gives d = c + T s. A triangular solve gives c, which satisfies
//! only the pivot equations. If c leaves an open balance, solve for s by
//! minimizing ‖c + T s‖² in the original scaled coordinates.

use super::{CscMatrix, EqualityRow, ReducedQp};
use crate::{
    Error,
    optimization::nlp::piqp::{PiqpConfig, PiqpSolver, PiqpStatus},
};

pub(crate) struct Projection<'a> {
    reduced: &'a ReducedQp,
    equations: &'a [EqualityRow],
    gram: Option<CscMatrix>,
    gradient: Vec<f64>,
    rhs: Vec<f64>,
    lower: Vec<f64>,
    upper: Vec<f64>,
    empty: CscMatrix,
    solver: PiqpSolver,
}

impl<'a> Projection<'a> {
    pub(crate) fn new(reduced: &'a ReducedQp, equations: &'a [EqualityRow]) -> Self {
        let n = reduced.n_red;
        Self {
            reduced,
            equations,
            gram: None,
            gradient: vec![0.; n],
            rhs: vec![0.; reduced.remaining_rows.len()],
            lower: vec![f64::NEG_INFINITY; n],
            upper: vec![f64::INFINITY; n],
            empty: CscMatrix::zeros(0, n),
            solver: PiqpSolver::new(),
        }
    }

    /// Return a correction only if every original linearized equation holds,
    /// including constant and dependent rows omitted during presolve.
    pub(crate) fn solve(
        &mut self,
        values: &[f64],
        targets: &[f64],
        d: &mut [f64],
        tol: f64,
    ) -> Result<bool, Error> {
        let reduced = self.reduced;
        let residual = |i: usize| targets[i] - values[i];
        if !self
            .equations
            .iter()
            .any(|&(i, _, _)| residual(i).abs() > tol)
        {
            return Ok(false);
        }
        reduced.particular_correction(values, targets, d);
        let consistent = |step: &[f64]| {
            self.equations
                .iter()
                .all(|(i, row, _)| (residual(*i) - dot(row, step)).abs() <= tol)
        };
        if consistent(d) {
            return Ok(true);
        }
        if self.rhs.is_empty() {
            return Ok(false);
        }
        self.gradient.fill(0.);
        for (&c, row) in d.iter().zip(&reduced.expand_t) {
            for &(j, a) in row {
                self.gradient[j] += c * a;
            }
        }
        for ((&row, &scale), rhs) in reduced
            .remaining_rows
            .iter()
            .zip(&reduced.eq_row_scales)
            .zip(&mut self.rhs)
        {
            let (i, entries, _) = &self.equations[row];
            *rhs = (residual(*i) - dot(entries, d)) / scale;
        }

        // Normalize s = unit * z so absolute solver tolerances resolve
        // corrections even as the nonlinear residual approaches zero.
        let unit = self
            .rhs
            .iter()
            .chain(&self.gradient)
            .map(|x| x.abs())
            .fold(tol, f64::max);
        for x in self.rhs.iter_mut().chain(&mut self.gradient) {
            *x /= unit;
        }
        let accuracy = tol.min(1e-11);
        let gram = self.gram.get_or_insert_with(|| {
            let n = self.reduced.n_red;
            let mut columns = vec![Vec::new(); n];
            // Each sparse row of T contributes one symmetric outer product.
            for row in &self.reduced.expand_t {
                for (k, &(i, a)) in row.iter().enumerate() {
                    for &(j, b) in &row[k..] {
                        columns[j].push((i, a * b));
                    }
                }
            }
            CscMatrix::from_columns(n, columns)
        });
        let sol = self.solver.solve_qp(
            gram,
            &self.gradient,
            &reduced.a_mat,
            &self.rhs,
            &self.empty,
            &[],
            &[],
            &self.lower,
            &self.upper,
            PiqpConfig {
                eps_abs: accuracy,
                eps_rel: accuracy,
                ..Default::default()
            },
        )?;
        if sol.status != PiqpStatus::Solved {
            return Ok(false);
        }
        for (x, row) in d.iter_mut().zip(&reduced.expand_t) {
            *x += unit * dot(row, &sol.x);
        }
        Ok(d.iter().all(|v| v.is_finite()) && consistent(d))
    }
}

fn dot(row: &[(usize, f64)], x: &[f64]) -> f64 {
    row.iter().map(|&(j, v)| v * x[j]).sum()
}
