//! Direct sparse NLP interface, shared linear-equation builder trait, and SQP entry point.

pub(crate) mod piqp;
pub(crate) mod reduce;
pub(crate) mod sqp;

use crate::{
    Error, SolveOptions,
    numerics::{Affine, LinearForm},
    optimization::constitutive::{Nlp, NlpBuilder},
};

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Termination {
    Optimality,
    Feasibility,
}

pub(crate) struct NlpSolution {
    pub x: Vec<f64>,
    pub status: i32,
    pub iterations: usize,
}

/// Dimensions and sparse derivative nonzero counts of a continuous NLP.
#[derive(Clone, Copy, Debug)]
pub(crate) struct NlpDimensions {
    pub n: usize,
    pub m: usize,
    pub nnz_jac: usize,
    pub nnz_hess: usize,
}

/// Evaluation interface consumed by the trust-region SQP solver.
pub(crate) trait NlpEvaluator {
    fn dimensions(&self) -> NlpDimensions;
    fn bounds(&self, x_l: &mut [f64], x_u: &mut [f64], g_l: &mut [f64], g_u: &mut [f64]);
    fn starting_point(&self, x0: &mut [f64]);
    fn jac_structure(&self, rows: &mut [i32], cols: &mut [i32]);
    fn hess_structure(&self, rows: &mut [i32], cols: &mut [i32]);
    fn eval_f(&mut self, x: &[f64]) -> Option<f64>;
    fn eval_grad_f(&mut self, x: &[f64], grad: &mut [f64]) -> bool;
    fn eval_g(&mut self, x: &[f64], g: &mut [f64]) -> bool;
    fn eval_jac_g(&mut self, x: &[f64], values: &mut [f64]) -> bool;
    fn eval_h(&mut self, x: &[f64], obj_factor: f64, lambda: &[f64], values: &mut [f64]) -> bool;
}

/// Common linear-model sink shared by SCIP MILP models (`oximo::Model`) and
/// direct continuous dispatch models (`NlpBuilder`).
pub(crate) trait LinearModel {
    type Expr: Clone;
    type VarId: Copy;

    fn zero(&self) -> Self::Expr;

    fn constant(&self, c: f64) -> Self::Expr {
        let mut expr = self.zero();
        self.add_const(&mut expr, c);
        expr
    }

    fn add_var(
        &mut self,
        lb: f64,
        ub: f64,
        initial: Option<f64>,
    ) -> Result<(Self::VarId, Self::Expr), Error>;

    fn add_scaled(&self, acc: &mut Self::Expr, term: &Self::Expr, scale: f64);

    fn add_const(&self, acc: &mut Self::Expr, c: f64);

    fn scale(&self, expr: Self::Expr, scale: f64) -> Self::Expr;

    fn linear_expr(&self, form: &LinearForm, columns: &[Self::Expr]) -> Self::Expr {
        let mut out = self.constant(form.constant);
        for (&i, &a) in &form.coefficients {
            self.add_scaled(&mut out, &columns[i], a);
        }
        out
    }

    fn constrain_eq(&mut self, lhs: Self::Expr, rhs: f64);
    fn constrain_ge(&mut self, lhs: Self::Expr, rhs: f64);
    fn constrain_le(&mut self, lhs: Self::Expr, rhs: f64);
}

/// Adapter letting shared linear operating modules write into an `oximo::Model`.
pub(crate) struct OximoLinear<'a> {
    model: &'a oximo::Model,
    zero: oximo::expr::Expr<'a>,
}

impl<'a> OximoLinear<'a> {
    pub fn new(model: &'a oximo::Model, zero: oximo::expr::Expr<'a>) -> Self {
        Self { model, zero }
    }
}

impl<'a> LinearModel for OximoLinear<'a> {
    type Expr = oximo::expr::Expr<'a>;
    type VarId = oximo::expr::VarId;

    fn zero(&self) -> Self::Expr {
        self.zero
    }

    fn add_var(
        &mut self,
        lb: f64,
        ub: f64,
        initial: Option<f64>,
    ) -> Result<(Self::VarId, Self::Expr), Error> {
        let name = format!("_aux_{}", self.model.num_variables());
        let mut builder = self.model.__var(name).bounds(lb, ub);
        if let Some(init) = initial {
            builder = builder.initial(init);
        }
        let expr = builder.build();
        let id = expr
            .var_id()
            .ok_or_else(|| Error::Model("missing variable identifier".into()))?;
        Ok((id, expr.into()))
    }

    fn add_scaled(&self, acc: &mut Self::Expr, term: &Self::Expr, scale: f64) {
        if scale != 0. {
            *acc = *acc + *term * scale;
        }
    }

    fn add_const(&self, acc: &mut Self::Expr, c: f64) {
        if c != 0. {
            *acc = *acc + c;
        }
    }

    fn scale(&self, expr: Self::Expr, scale: f64) -> Self::Expr {
        (expr * scale).into()
    }

    fn constrain_eq(&mut self, lhs: Self::Expr, rhs: f64) {
        oximo::prelude::constraint!(self.model, lhs == rhs);
    }

    fn constrain_ge(&mut self, lhs: Self::Expr, rhs: f64) {
        oximo::prelude::constraint!(self.model, lhs >= rhs);
    }

    fn constrain_le(&mut self, lhs: Self::Expr, rhs: f64) {
        oximo::prelude::constraint!(self.model, lhs <= rhs);
    }
}

impl LinearModel for NlpBuilder {
    type Expr = Affine;
    type VarId = usize;

    fn zero(&self) -> Self::Expr {
        Affine::zero()
    }

    fn add_var(
        &mut self,
        lb: f64,
        ub: f64,
        initial: Option<f64>,
    ) -> Result<(Self::VarId, Self::Expr), Error> {
        let id = NlpBuilder::add_var(self, lb, ub);
        self.set_bounds(id, lb, ub)?;
        if let Some(init) = initial {
            self.set_initial(id, init)?;
        }
        Ok((id, Affine::var(id, 1.)))
    }

    fn add_scaled(&self, acc: &mut Self::Expr, term: &Self::Expr, scale: f64) {
        acc.add_scaled(term, scale);
    }

    fn add_const(&self, acc: &mut Self::Expr, c: f64) {
        acc.add_const(c);
    }

    fn scale(&self, expr: Self::Expr, scale: f64) -> Self::Expr {
        expr.scaled(scale)
    }

    fn constrain_eq(&mut self, lhs: Self::Expr, rhs: f64) {
        self.add_eq(lhs, rhs);
    }

    fn constrain_ge(&mut self, lhs: Self::Expr, rhs: f64) {
        self.add_ge(lhs, rhs);
    }

    fn constrain_le(&mut self, lhs: Self::Expr, rhs: f64) {
        self.add_le(lhs, rhs);
    }
}

/// Convert a prepared sparse linear form for `oximo` MILP models.
pub(crate) fn linear_expression<'a>(
    form: &LinearForm,
    columns: &[oximo::expr::Expr<'a>],
    zero: oximo::expr::Expr<'a>,
) -> oximo::expr::Expr<'a> {
    form.coefficients
        .iter()
        .fold(zero + form.constant, |sum, (&i, &a)| sum + columns[i] * a)
}

/// A physical feasibility check on an iterate in the original variable order.
pub(crate) type PhysicalFeasibility<'a> = dyn FnMut(&[f64]) -> bool + 'a;

pub(crate) fn solve(
    mut problem: Nlp,
    options: &SolveOptions,
    termination: Termination,
    physical_feasibility: Option<&mut PhysicalFeasibility<'_>>,
) -> Result<NlpSolution, Error> {
    options.validate()?;
    let hints = problem.take_reduction_hints();
    sqp::solve(
        &mut problem,
        options,
        termination,
        physical_feasibility,
        hints.as_ref(),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        Bounds,
        deadline::Deadline,
        optimization::constitutive::{Equation, PhysicalFunction, Term},
    };

    #[test]
    fn intersected_affine_limits_preserve_both_boundaries() {
        for sense in [-1., 1.] {
            let mut b = NlpBuilder::new();
            let upstream = b.add_var(0., 5.);
            let downstream = b.add_var(0., 5.);
            b.set_initial(upstream, 1.).unwrap();
            b.set_initial(downstream, 1.).unwrap();
            let sum = Affine::var(upstream, 1.) + Affine::var(downstream, 1.);
            b.add_ge(sum.clone(), 2.);
            b.add_le(sum.clone() + 1., 4.);
            b.add_le(sum.clone(), 4.);
            b.set_linear_objective(true, sum.scaled(sense));
            let point = solve(
                b.build(Deadline::default()).unwrap(),
                &SolveOptions::default(),
                Termination::Optimality,
                None,
            )
            .unwrap();
            let release = point.x[upstream] + point.x[downstream];
            let expected = if sense > 0. { 2. } else { 3. };
            assert!((release - expected).abs() < 1e-5);
        }
    }

    #[test]
    fn mixed_affine_and_nonlinear_equations_return_original_physical_coordinates() {
        for fixed in [None, Some((0, 1.)), Some((1, 0.))] {
            let mut b = NlpBuilder::new();
            let flow = b.add_var(0., 4.);
            let head = b.add_var(0., 4.);
            b.set_initial(flow, 0.5).unwrap();
            b.set_initial(head, 0.5).unwrap();
            if let Some((coordinate, value)) = fixed {
                b.fix(if coordinate == 0 { flow } else { head }, value)
                    .unwrap();
            }
            b.add_equation(Equation {
                linear: LinearForm::variable(head, 1.),
                terms: vec![Term {
                    function: PhysicalFunction::Square,
                    inputs: [
                        LinearForm::variable(flow, 1.),
                        Default::default(),
                        Default::default(),
                    ],
                    weight: 1.,
                }],
                bounds: Bounds::new(f64::NEG_INFINITY, 4.),
            });
            b.set_linear_objective(false, Affine::var(head, 1.) + Affine::var(flow, 3.) + 7.);
            let point = solve(
                b.build(Deadline::default()).unwrap(),
                &SolveOptions {
                    time_limit: 3.,
                    ..Default::default()
                },
                Termination::Optimality,
                None,
            )
            .unwrap();
            let (q, h) = match fixed {
                None => (1.5, 1.75),
                Some((0, _)) => (1., 3.),
                _ => (2., 0.),
            };
            assert!(matches!(point.status, 0 | 1));
            assert!((point.x[flow] - q).abs() < 1e-5);
            assert!((point.x[head] - h).abs() < 1e-5);
        }
    }

    #[test]
    fn interrupted_iterations_do_not_discard_a_better_feasible_initial_point() {
        let mut b = NlpBuilder::new();
        let x = b.add_var(0.1, 10.);
        let y = b.add_var(0.1, 10.);
        b.set_initial(x, 1.).unwrap();
        b.set_initial(y, 1.).unwrap();
        b.add_equation(Equation {
            linear: LinearForm::default(),
            terms: vec![Term {
                function: PhysicalFunction::Product,
                inputs: [
                    LinearForm::variable(x, 1.),
                    LinearForm::variable(y, 1.),
                    Default::default(),
                ],
                weight: 1.,
            }],
            bounds: Bounds::new(1., f64::INFINITY),
        });
        b.set_linear_objective(true, Affine::var(x, 1.) + Affine::var(y, 1.));
        let point = solve(
            b.build(Deadline::default()).unwrap(),
            &SolveOptions {
                max_iterations: 1,
                ..Default::default()
            },
            Termination::Optimality,
            None,
        )
        .unwrap();
        let a = point.x[x];
        let bv = point.x[y];
        assert!(a * bv >= 1. - 1e-8);
        assert!(a + bv <= 2. + 1e-8);
    }

    #[test]
    fn feasibility_termination_returns_a_point_satisfying_original_nonlinear_rows() {
        let mut b = NlpBuilder::new();
        let x = b.add_var(0.1, 10.);
        let y = b.add_var(0.1, 10.);
        b.set_initial(x, 0.2).unwrap();
        b.set_initial(y, 0.2).unwrap();
        b.add_equation(Equation {
            linear: LinearForm::default(),
            terms: vec![Term {
                function: PhysicalFunction::Product,
                inputs: [
                    LinearForm::variable(x, 1.),
                    LinearForm::variable(y, 1.),
                    Default::default(),
                ],
                weight: 1.,
            }],
            bounds: Bounds::new(1., f64::INFINITY),
        });
        let dx = Affine::var(x, 1.) - 0.2;
        let dy = Affine::var(y, 1.) - 0.2;
        b.add_quadratic_objective_term(1., dx.clone(), dx);
        b.add_quadratic_objective_term(1., dy.clone(), dy);
        let result = solve(
            b.build(Deadline::default()).unwrap(),
            &SolveOptions {
                time_limit: 3.,
                ..Default::default()
            },
            Termination::Feasibility,
            None,
        )
        .unwrap();
        let a = result.x[x];
        let bv = result.x[y];
        assert!(a * bv >= 1. - 1e-8);
        assert!((0.1..=10.).contains(&a) && (0.1..=10.).contains(&bv));
    }

    #[test]
    fn exact_derivatives_include_curvature_of_constraint_rows() {
        let mut b = NlpBuilder::new();
        let q = b.add_var(-2.0, 2.0);
        let h = b.add_var(0.5, 3.0);
        b.set_initial(q, 0.0).unwrap();
        b.set_initial(h, 1.0).unwrap();
        // Row 0 (linear): 2 q - h + 3 == 0
        b.add_eq(Affine::var(q, 2.) - Affine::var(h, 1.) + 3., 0.);
        // Row 1 (nonlinear): q * |q| + h^2 <= 5
        b.add_equation(Equation {
            linear: LinearForm::default(),
            terms: vec![
                Term {
                    function: PhysicalFunction::SignedSquare,
                    inputs: [
                        LinearForm::variable(q, 1.),
                        Default::default(),
                        Default::default(),
                    ],
                    weight: 1.,
                },
                Term {
                    function: PhysicalFunction::Square,
                    inputs: [
                        LinearForm::variable(h, 1.),
                        Default::default(),
                        Default::default(),
                    ],
                    weight: 1.,
                },
            ],
            bounds: Bounds::new(f64::NEG_INFINITY, 5.0),
        });
        // Min q^2 + q * h
        b.add_quadratic_objective_term(1., Affine::var(q, 1.), Affine::var(q, 1.));
        b.add_quadratic_objective_term(1., Affine::var(q, 1.), Affine::var(h, 1.));
        let mut evaluator = b.build(Deadline::default()).unwrap();
        let dim = evaluator.dimensions();
        let mut rows = vec![0; dim.nnz_jac];
        let mut cols = vec![0; dim.nnz_jac];
        evaluator.jac_structure(&mut rows, &mut cols);
        let mut hr = vec![0; dim.nnz_hess];
        let mut hc = vec![0; dim.nnz_hess];
        evaluator.hess_structure(&mut hr, &mut hc);
        // Structure was prepared at zero flow; both flow directions must work.
        for flow in [-0.7, 0.6] {
            let point = [flow, 1.4];
            let mut gradient = [0.; 2];
            assert!(evaluator.eval_grad_f(&point, &mut gradient));
            assert!((gradient[0] - (2. * flow + 1.4)).abs() < 1e-10);
            assert!((gradient[1] - flow).abs() < 1e-10);
            let mut jac = vec![0.; dim.nnz_jac];
            assert!(evaluator.eval_jac_g(&point, &mut jac));
            let mut dense = vec![vec![0.; 2]; 2];
            for (k, &value) in jac.iter().enumerate() {
                dense[rows[k] as usize][cols[k] as usize] = value;
            }
            assert!((dense[0][0] - 2.).abs() < 1e-10);
            assert!((dense[0][1] + 1.).abs() < 1e-10);
            assert!((dense[1][0] - 2. * flow.abs()).abs() < 1e-10);
            assert!((dense[1][1] - 2.8).abs() < 1e-10);
            let mut hessian = vec![0.; dim.nnz_hess];
            let multipliers = [-0.4, 0.7];
            assert!(evaluator.eval_h(&point, 1., &multipliers, &mut hessian));
            let mut dense = vec![vec![0.; 2]; 2];
            for (k, &value) in hessian.iter().enumerate() {
                let (i, j) = (hr[k] as usize, hc[k] as usize);
                dense[i][j] = value;
                dense[j][i] = value;
            }
            assert!((dense[0][0] - (2. + 1.4 * flow.signum())).abs() < 1e-10);
            assert!((dense[0][1] - 1.).abs() < 1e-10);
            assert!((dense[1][1] - 1.4).abs() < 1e-10);
        }
    }

    #[test]
    fn curve_segments_are_evaluated_again_when_the_operating_point_moves() {
        let mut b = NlpBuilder::new();
        let x = b.add_var(0., 3.);
        b.set_initial(x, 0.5).unwrap();
        b.add_equation(Equation {
            linear: LinearForm::default(),
            terms: vec![Term {
                function: PhysicalFunction::PositivePart,
                inputs: [
                    LinearForm {
                        constant: -1.,
                        coefficients: std::collections::BTreeMap::from([(x, 1.)]),
                    },
                    Default::default(),
                    Default::default(),
                ],
                weight: 1.,
            }],
            bounds: Bounds::new(0., f64::INFINITY),
        });
        let mut evaluator = b.build(Deadline::default()).unwrap();
        for (xv, expected_value, expected_grad) in [(0.5, 0., 0.), (2., 1., 1.), (0.25, 0., 0.)] {
            let mut g = [0.];
            assert!(evaluator.eval_g(&[xv], &mut g));
            assert!((g[0] - expected_value).abs() < 1e-12);
            let mut j = [0.];
            assert!(evaluator.eval_jac_g(&[xv], &mut j));
            assert!((j[0] - expected_grad).abs() < 1e-12);
        }
    }

    #[test]
    fn fixed_equipment_constraints_preserve_optima_and_reject_contradictions() {
        for consistent in [true, false] {
            let mut b = NlpBuilder::new();
            let x = b.add_var(0., 10.);
            let fixed = b.add_var(f64::NEG_INFINITY, f64::INFINITY);
            b.set_initial(x, 1.).unwrap();
            b.fix(fixed, 3.).unwrap();
            b.add_ge(Affine::var(fixed, 1.), 3.);
            b.add_le(Affine::var(fixed, 1.), if consistent { 3. } else { 2. });
            b.add_le(Affine::var(x, 1.) + Affine::var(fixed, 1.), 5.);
            b.set_linear_objective(false, Affine::var(x, 1.));
            let result = solve(
                b.build(Deadline::default()).unwrap(),
                &SolveOptions {
                    time_limit: 3.,
                    ..Default::default()
                },
                Termination::Optimality,
                None,
            )
            .unwrap();
            let solved = matches!(result.status, 0 | 1);
            if consistent {
                assert!(solved, "solver status {}", result.status);
                assert!((result.x[x] - 2.).abs() < 1e-6);
            } else {
                assert!(!solved, "contradictory fixed constraint was accepted");
            }
        }
    }
}
