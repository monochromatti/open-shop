//! Dimensionless form of a nonlinear program.
//!
//! The equations are written in physical units, where one variable can range
//! over 100 m³/s and another over 0.5 m. The solver sees each variable as a
//! share of its own range, and each row as a share of its largest term:
//!
//! ```text
//!   x_j = w_j y_j,            w_j = u_j − l_j
//!   s_i c_i(x) ∈ s_i [L, U],  1 / s_i = max_j |∂c_i/∂x_j| w_j  at the start
//!   minimize s_0 f(x),        1 / s_0 = value of a machine's energy in one
//!                             interval, or else max_j |∂f/∂x_j| w_j
//! ```
//!
//! A step of length δ in `y` then moves every quantity by at most the share δ
//! of what it can do, which is what a trust radius should mean. A variable
//! without bounds, or with equal ones, keeps the unit of the model.
//!
//! In a passage with a film of water all slopes almost vanish. In units of
//! them, the solver would ask for more than the 1e-9 m to which a simulation
//! resolves the pressure law. The unit of that row is therefore at least 1 m.

use super::sqp::{DischargeKink, SqpProblem};
use crate::{Error, numerics::accuracy::LINEAR};
use pounce_nlp::tnlp::{
    BoundsInfo, IpoptCq, IpoptData, NlpInfo, Solution, SparsityRequest, StartingPoint, TNLP,
};
use std::collections::BTreeMap;

pub(super) struct Dimensionless<'a, P: SqpProblem> {
    problem: &'a mut P,
    /// `w`, one per variable.
    units: Vec<f64>,
    /// `s`, one per row.
    rows: Vec<f64>,
    /// `s₀`, for the objective.
    objective: f64,
    jacobian: Vec<(usize, usize)>,
    x: Vec<f64>,
}

impl<'a, P: SqpProblem> Dimensionless<'a, P> {
    pub fn new(problem: &'a mut P, income_unit: Option<f64>) -> Result<Self, Error> {
        let undefined = || Error::Model("the nonlinear program is undefined at its start".into());
        let info = problem.get_nlp_info().ok_or_else(undefined)?;
        let (n, m, nnz) = (info.n as usize, info.m as usize, info.nnz_jac_g as usize);
        let (mut x_l, mut x_u) = (vec![0.; n], vec![0.; n]);
        let (mut g_l, mut g_u) = (vec![0.; m], vec![0.; m]);
        let bounds = BoundsInfo {
            x_l: &mut x_l,
            x_u: &mut x_u,
            g_l: &mut g_l,
            g_u: &mut g_u,
        };
        if !problem.get_bounds_info(bounds) {
            return Err(undefined());
        }
        let units: Vec<f64> = x_l
            .iter()
            .zip(&x_u)
            .map(|(l, u)| u - l)
            .map(|w| if w > LINEAR && w.is_finite() { w } else { 1. })
            .collect();
        let (mut x, mut zl, mut zu, mut lambda) =
            (vec![0.; n], vec![0.; n], vec![0.; n], vec![0.; m]);
        let started = problem.get_starting_point(StartingPoint {
            init_x: true,
            x: &mut x,
            init_z: false,
            z_l: &mut zl,
            z_u: &mut zu,
            init_lambda: false,
            lambda: &mut lambda,
        });
        let (mut irow, mut jcol, mut values) = (vec![0; nnz], vec![0; nnz], vec![0.; nnz]);
        let sparse = problem.eval_jac_g(
            None,
            false,
            SparsityRequest::Structure {
                irow: &mut irow,
                jcol: &mut jcol,
            },
        );
        let jacobian: Vec<_> = irow
            .iter()
            .zip(&jcol)
            .map(|(&i, &j)| (i as usize, j as usize))
            .collect();
        let defined = problem.eval_jac_g(
            Some(&x),
            true,
            SparsityRequest::Values {
                values: &mut values,
            },
        );
        let mut gradient = vec![0.; n];
        let sloped = problem.eval_grad_f(&x, false, &mut gradient);
        if !(started && sparse && defined && sloped) {
            return Err(undefined());
        }
        let mut largest = vec![0_f64; m];
        for (&(i, j), a) in jacobian.iter().zip(&values) {
            largest[i] = largest[i].max((a * units[j]).abs());
        }
        for i in problem.metre_rows() {
            largest[i] = largest[i].max(1.);
        }
        let steepest = gradient
            .iter()
            .zip(&units)
            .map(|(g, w)| (g * w).abs())
            .fold(0., f64::max);
        let share = |a: f64| if a > 0. && a.is_finite() { 1. / a } else { 1. };
        let rows = largest.into_iter().map(share).collect();
        Ok(Self {
            problem,
            units,
            rows,
            objective: share(income_unit.unwrap_or(steepest)),
            jacobian,
            x,
        })
    }

    /// `w`: a solver point `y` stands for `x = w y`.
    pub fn units(&self) -> Vec<f64> {
        self.units.clone()
    }

    pub fn point(&self, y: &[f64]) -> Vec<f64> {
        y.iter().zip(&self.units).map(|(y, w)| y * w).collect()
    }

    /// `1 / s₀`, in currency.
    pub fn income_unit(&self) -> f64 {
        1. / self.objective
    }

    fn physical(&mut self, y: &[f64]) {
        for ((x, y), w) in self.x.iter_mut().zip(y).zip(&self.units) {
            *x = y * w;
        }
    }
}

impl<P: SqpProblem> TNLP for Dimensionless<'_, P> {
    fn get_nlp_info(&mut self) -> Option<NlpInfo> {
        self.problem.get_nlp_info()
    }
    fn get_bounds_info(&mut self, b: BoundsInfo<'_>) -> bool {
        let BoundsInfo { x_l, x_u, g_l, g_u } = b;
        let ok = self.problem.get_bounds_info(BoundsInfo {
            x_l: &mut *x_l,
            x_u: &mut *x_u,
            g_l: &mut *g_l,
            g_u: &mut *g_u,
        });
        for (j, w) in self.units.iter().enumerate() {
            x_l[j] /= w;
            x_u[j] /= w;
        }
        for (i, s) in self.rows.iter().enumerate() {
            g_l[i] *= s;
            g_u[i] *= s;
        }
        ok
    }
    fn get_starting_point(&mut self, s: StartingPoint<'_>) -> bool {
        for ((y, x), w) in s.x.iter_mut().zip(&self.x).zip(&self.units) {
            *y = x / w;
        }
        true
    }
    fn eval_f(&mut self, y: &[f64], new_x: bool) -> Option<f64> {
        self.physical(y);
        Some(self.objective * self.problem.eval_f(&self.x, new_x)?)
    }
    fn eval_grad_f(&mut self, y: &[f64], new_x: bool, gradient: &mut [f64]) -> bool {
        self.physical(y);
        let ok = self.problem.eval_grad_f(&self.x, new_x, gradient);
        for (g, w) in gradient.iter_mut().zip(&self.units) {
            *g *= w * self.objective;
        }
        ok
    }
    fn eval_g(&mut self, y: &[f64], new_x: bool, g: &mut [f64]) -> bool {
        self.physical(y);
        let ok = self.problem.eval_g(&self.x, new_x, g);
        for (g, s) in g.iter_mut().zip(&self.rows) {
            *g *= s;
        }
        ok
    }
    fn eval_jac_g(&mut self, y: Option<&[f64]>, new_x: bool, mode: SparsityRequest<'_>) -> bool {
        let SparsityRequest::Values { values } = mode else {
            return self.problem.eval_jac_g(None, new_x, mode);
        };
        let Some(y) = y else { return false };
        self.physical(y);
        let ok = self.problem.eval_jac_g(
            Some(&self.x),
            new_x,
            SparsityRequest::Values {
                values: &mut *values,
            },
        );
        for (a, &(i, j)) in values.iter_mut().zip(&self.jacobian) {
            *a *= self.rows[i] * self.units[j];
        }
        ok
    }
    fn finalize_solution(&mut self, _: Solution<'_>, _: &IpoptData, _: &IpoptCq) {}
}

impl<P: SqpProblem> SqpProblem for Dimensionless<'_, P> {
    fn convex_hessian(&mut self, y: &[f64], lambda: &[f64]) -> Vec<(usize, usize, f64)> {
        self.physical(y);
        // s₀ ∇²f + Σ λᵢ sᵢ ∇²cᵢ = s₀ (∇²f + Σ (λᵢ sᵢ / s₀) ∇²cᵢ)
        let s0 = self.objective;
        let lambda: Vec<_> = lambda
            .iter()
            .zip(&self.rows)
            .map(|(l, s)| l * s / s0)
            .collect();
        let mut entries = self.problem.convex_hessian(&self.x, &lambda);
        for (i, j, h) in &mut entries {
            *h *= s0 * self.units[*i] * self.units[*j];
        }
        entries
    }
    fn eval_rows(&mut self, y: &[f64], rows: &[usize], g: &mut [f64]) -> bool {
        self.physical(y);
        let ok = self.problem.eval_rows(&self.x, rows, g);
        rows.iter().for_each(|&i| g[i] *= self.rows[i]);
        ok
    }
    fn position_gates(&self, y: &mut [f64], lower: &[f64], upper: &[f64]) {
        let mut x = self.point(y);
        let planned = x.clone();
        self.problem
            .position_gates(&mut x, &self.point(lower), &self.point(upper));
        for (j, y) in y.iter_mut().enumerate() {
            if x[j] != planned[j] {
                *y = x[j] / self.units[j];
            }
        }
    }
    fn nearby_discharge_kinks(&self, y: &[f64], radius: f64) -> Result<Vec<DischargeKink>, Error> {
        let x = self.point(y);
        let largest = self.units.iter().copied().fold(1., f64::max);
        let mut kinks = self.problem.nearby_discharge_kinks(&x, radius * largest)?;
        kinks.retain_mut(|k| {
            let w = self.units[k.flow];
            k.delta /= w;
            k.target /= w;
            k.coeff *= w * self.rows[k.row];
            k.delta.abs() <= radius
        });
        Ok(kinks)
    }
}

impl Dimensionless<'_, crate::optimization::constitutive::Nlp> {
    /// Changes of slope at `y` by row and flow.
    pub fn discharge_kinks(
        &self,
        y: &[f64],
    ) -> Result<BTreeMap<usize, BTreeMap<usize, f64>>, Error> {
        let mut kinks = self.problem.discharge_kinks(&self.point(y))?;
        for (&row, changes) in &mut kinks {
            for (&flow, change) in changes {
                *change *= self.rows[row] * self.units[flow];
            }
        }
        Ok(kinks)
    }
}
