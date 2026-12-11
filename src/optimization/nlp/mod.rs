//! Translate the algebraic model once, then reuse exact sparse derivatives.
//!
//! The public expression interfaces avoid a text/file round trip and preserve
//! variable ordering. Linear conservation rows bypass automatic differentiation.

#[cfg(test)]
mod native;
pub(crate) mod piqp;
pub(crate) mod reduce;
pub(crate) mod sqp;

use std::sync::Arc;
#[cfg(test)]
use std::{cell::RefCell, rc::Rc};

use crate::optimization::constitutive::{Equation, Nlp};
use oximo::{
    Model,
    core::{Domain, ObjectiveSense},
    expr::{ExprArena, ExprId, ExprNode, UnaryOp as OximoUnary, extract_linear, split_linear},
};
use pounce_nl::nl_reader::{BinOp, Expr, NlProblem, NlProblemParts, NlTnlp, UnaryOp};
#[cfg(test)]
use pounce_nlp::tnlp::TNLP;

use crate::{Error, SolveOptions, deadline::Deadline};

#[derive(Clone, Copy, Debug)]
pub(crate) enum Backend {
    #[cfg(test)]
    Ipopt,
    Sqp,
    #[cfg(test)]
    Pounce,
}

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

/// Extract affine physical inputs for a local constitutive equation.
pub(crate) fn linear_form(
    model: &Model,
    expression: oximo::expr::Expr<'_>,
) -> Result<crate::numerics::LinearForm, Error> {
    let arena = model.arena();
    let linear = extract_linear(&arena, expression.id())
        .ok_or_else(|| Error::Model("local physical input must be affine".into()))?;
    Ok(crate::numerics::LinearForm {
        constant: linear.constant,
        coefficients: linear.coeffs.iter().map(|(i, c)| (i.index(), *c)).collect(),
    })
}

/// Convert a prepared sparse linear form at the equation-assembly boundary.
pub(crate) fn linear_expression<'a>(
    form: &crate::numerics::LinearForm,
    columns: &[oximo::expr::Expr<'a>],
    zero: oximo::expr::Expr<'a>,
) -> oximo::expr::Expr<'a> {
    form.coefficients
        .iter()
        .fold(zero + form.constant, |sum, (&i, &a)| sum + columns[i] * a)
}

#[cfg(test)]
pub(crate) fn prepare(model: &Model, laws: Vec<Equation>, backend: Backend) -> Result<Nlp, Error> {
    prepare_before(model, laws, backend, Deadline::default())
}

pub(crate) fn prepare_before(
    model: &Model,
    laws: Vec<Equation>,
    backend: Backend,
    deadline: Deadline,
) -> Result<Nlp, Error> {
    deadline.check()?;
    // Native Ipopt uses limited-memory curvature. For an affine input
    // with k nonzero coefficients, exact Hessian assembly can cost O(k²).
    let exact_hessian = match backend {
        #[cfg(test)]
        Backend::Ipopt => false,
        Backend::Sqp => true,
        #[cfg(test)]
        Backend::Pounce => true,
    };
    let variables = model.resolved_variables();
    if variables.iter().any(|v| v.domain != Domain::Real) {
        return Err(Error::Model(
            "nonlinear dispatch requires fixed integer decisions".into(),
        ));
    }
    let arena = model.arena();
    let mut expressions = vec![None; arena.len()];
    let objective = model
        .try_objective()
        .map_err(|e| Error::Model(e.to_string()))?;
    let rows = model.constraints();
    let mut constraints = Vec::new();
    let mut con_linear = Vec::new();
    let mut con_names = Vec::new();
    let mut g_l: Vec<f64> = Vec::new();
    let mut g_u: Vec<f64> = Vec::new();
    let mut affine_rows = std::collections::HashMap::<_, usize>::new();
    for row in rows.algebraic().iter().filter(|row| row.active) {
        deadline.check()?;
        let (linear, residual) = split_linear(&arena, row.lhs);
        // A redundant fixed row may otherwise introduce an inequality slack
        // with no strict interior. Contradictory fixed rows still reach Ipopt.
        if residual.is_empty()
            && linear
                .coeffs
                .iter()
                .try_fold(linear.constant, |sum, (v, c)| {
                    let variable = &variables[v.index()];
                    if *c == 0. {
                        Some(sum)
                    } else if variable.lb == variable.ub {
                        Some(sum + c * variable.lb)
                    } else {
                        None
                    }
                })
                .is_some_and(|value| value.is_finite() && row.lower <= value && value <= row.upper)
        {
            continue;
        }
        let lo = row.lower - linear.constant;
        let hi = row.upper - linear.constant;
        if residual.is_empty() {
            // Equal coefficient vectors constrain the same quantity. Their
            // intersection has the same feasible set and needs one solver row.
            let key: Vec<_> = linear
                .coeffs
                .iter()
                .map(|(v, c)| (v.index(), c.to_bits()))
                .collect();
            if let Some(&previous) = affine_rows.get(&key) {
                let intersection = (lo.max(g_l[previous]), hi.min(g_u[previous]));
                if intersection.0 <= intersection.1 {
                    g_l[previous] = intersection.0;
                    g_u[previous] = intersection.1;
                    continue;
                }
            } else {
                affine_rows.insert(key, constraints.len());
            }
        }
        constraints.push(lower_residual(&arena, residual, &mut expressions)?);
        con_linear.push(linear.coeffs.iter().map(|(v, c)| (v.index(), *c)).collect());
        con_names.push(row.name.to_string());
        g_l.push(lo);
        g_u.push(hi);
    }
    let (linear, residual) = split_linear(&arena, objective.expr);
    let mut problem = NlProblem::from_expressions(NlProblemParts {
        minimize: objective.sense == ObjectiveSense::Minimize,
        objective: lower_residual(&arena, residual, &mut expressions)?,
        obj_constant: linear.constant,
        constraints,
        x_l: variables.iter().map(|v| v.lb).collect(),
        x_u: variables.iter().map(|v| v.ub).collect(),
        x0: variables
            .iter()
            .map(|v| {
                v.initial.unwrap_or_else(|| {
                    if v.lb.is_finite() && v.ub.is_finite() {
                        0.5 * v.lb + 0.5 * v.ub
                    } else {
                        0.0_f64.max(v.lb).min(v.ub)
                    }
                })
            })
            .collect(),
        g_l,
        g_u,
        var_names: variables.iter().map(|v| v.name.to_string()).collect(),
        con_names,
    })
    .map_err(Error::Model)?;
    problem.con_linear = con_linear;
    problem.obj_linear = linear.coeffs.iter().map(|(v, c)| (v.index(), *c)).collect();
    deadline.check()?;
    let base = NlTnlp::try_new(problem).map_err(Error::Model)?;
    deadline.check()?;
    Nlp::new(base, laws, exact_hessian)
}

fn lower_residual(
    arena: &ExprArena,
    residual: Vec<oximo::expr::SignedExpr>,
    memo: &mut [Option<Arc<Expr>>],
) -> Result<Expr, Error> {
    Ok(Expr::Sum(
        residual
            .into_iter()
            .map(|term| {
                let value = lower(arena, term.id, memo)?;
                Ok(if term.neg {
                    Expr::Unary(UnaryOp::Neg, Box::new(value))
                } else {
                    value
                })
            })
            .collect::<Result<_, Error>>()?,
    ))
}

fn lower(arena: &ExprArena, id: ExprId, memo: &mut [Option<Arc<Expr>>]) -> Result<Expr, Error> {
    if let Some(expr) = &memo[id.index()] {
        return Ok(Expr::Cse(expr.clone()));
    }
    let binary = |op, a, b| Expr::Binary(op, Box::new(a), Box::new(b));
    let result = match arena.get(id) {
        ExprNode::Const(c) => Expr::Const(*c),
        ExprNode::Var(v) => Expr::Var(v.index()),
        ExprNode::Param(p) => Expr::Const(
            arena
                .try_param_value(*p)
                .ok_or_else(|| Error::Model("missing parameter".into()))?,
        ),
        ExprNode::Add(children) => Expr::Sum(
            children
                .iter()
                .map(|&c| lower(arena, c, memo))
                .collect::<Result<_, _>>()?,
        ),
        ExprNode::Mul(children) => {
            let mut terms = children.iter().map(|&c| lower(arena, c, memo));
            let mut product = terms.next().transpose()?.unwrap_or(Expr::Const(1.0));
            for term in terms {
                product = binary(BinOp::Mul, product, term?);
            }
            product
        }
        ExprNode::Div(a, b) => binary(BinOp::Div, lower(arena, *a, memo)?, lower(arena, *b, memo)?),
        ExprNode::Pow(a, b) => binary(BinOp::Pow, lower(arena, *a, memo)?, lower(arena, *b, memo)?),
        ExprNode::Atan2(a, b) => binary(
            BinOp::Atan2,
            lower(arena, *a, memo)?,
            lower(arena, *b, memo)?,
        ),
        ExprNode::Min(children) => Expr::MinList(
            children
                .iter()
                .map(|&c| lower(arena, c, memo))
                .collect::<Result<_, _>>()?,
        ),
        ExprNode::Max(children) => Expr::MaxList(
            children
                .iter()
                .map(|&c| lower(arena, c, memo))
                .collect::<Result<_, _>>()?,
        ),
        ExprNode::Linear { coeffs, constant } => Expr::Sum(
            std::iter::once(Expr::Const(*constant))
                .chain(
                    coeffs
                        .iter()
                        .map(|(v, c)| binary(BinOp::Mul, Expr::Const(*c), Expr::Var(v.index()))),
                )
                .collect(),
        ),
        ExprNode::Unary(op, x) => {
            let op = match op {
                OximoUnary::Neg => UnaryOp::Neg,
                OximoUnary::Abs => UnaryOp::Abs,
                OximoUnary::Sqrt => UnaryOp::Sqrt,
                OximoUnary::Exp => UnaryOp::Exp,
                OximoUnary::Log => UnaryOp::Log,
                OximoUnary::Log10 => UnaryOp::Log10,
                OximoUnary::Sin => UnaryOp::Sin,
                OximoUnary::Cos => UnaryOp::Cos,
                OximoUnary::Tan => UnaryOp::Tan,
                OximoUnary::Asin => UnaryOp::Asin,
                OximoUnary::Acos => UnaryOp::Acos,
                OximoUnary::Atan => UnaryOp::Atan,
                OximoUnary::Sinh => UnaryOp::Sinh,
                OximoUnary::Cosh => UnaryOp::Cosh,
                OximoUnary::Tanh => UnaryOp::Tanh,
                OximoUnary::Asinh => UnaryOp::Asinh,
                OximoUnary::Acosh => UnaryOp::Acosh,
                OximoUnary::Atanh => UnaryOp::Atanh,
                other => {
                    return Err(Error::Model(format!(
                        "unsupported derivative operation: {other:?}"
                    )));
                }
            };
            Expr::Unary(op, Box::new(lower(arena, *x, memo)?))
        }
    };
    let result = Arc::new(result);
    memo[id.index()] = Some(result.clone());
    Ok(Expr::Cse(result))
}

/// A physical feasibility check on an iterate in the original variable order.
pub(crate) type PhysicalFeasibility<'a> = dyn FnMut(&[f64]) -> bool + 'a;

pub(crate) fn solve(
    mut problem: Nlp,
    options: &SolveOptions,
    backend: Backend,
    termination: Termination,
    physical_feasibility: Option<&mut PhysicalFeasibility<'_>>,
) -> Result<NlpSolution, Error> {
    options.validate()?;
    match backend {
        #[cfg(test)]
        Backend::Ipopt => native::solve(&mut problem, options, termination, physical_feasibility),
        Backend::Sqp => {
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
        Backend::Pounce => {
            let mut app = pounce_rs::IpoptApplication::new();
            let opts = app.options_mut();
            for (name, value) in [
                ("tol", options.tolerance),
                ("constr_viol_tol", options.tolerance),
                ("bound_relax_factor", 0.0),
                ("max_wall_time", options.time_limit),
            ] {
                opts.set_numeric_value(name, value, true, true)
                    .map_err(|e| Error::Solver(e.to_string()))?;
            }
            for (name, value) in [("print_level", 0), ("max_iter", options.max_iterations)] {
                opts.set_integer_value(name, value, true, true)
                    .map_err(|e| Error::Solver(e.to_string()))?;
            }
            // Match native Ipopt's algorithm and avoid implicit NLP reformulations.
            opts.set_string_value("mu_strategy", "monotone", true, true)
                .map_err(|e| Error::Solver(e.to_string()))?;
            app.initialize().map_err(|e| Error::Solver(e.to_string()))?;
            let problem = Rc::new(RefCell::new(problem));
            let status =
                app.optimize_tnlp_without_presolve(Rc::clone(&problem) as Rc<RefCell<dyn TNLP>>);
            let x = problem
                .borrow()
                .final_x()
                .ok_or_else(|| Error::Solver(format!("POUNCE returned no point: {status:?}")))?
                .to_vec();
            Ok(NlpSolution {
                x,
                status: status as i32,
                iterations: app.statistics().iteration_count.max(0) as usize,
            })
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use oximo::prelude::*;
    use pounce_nlp::tnlp::SparsityRequest;

    #[test]
    fn intersected_affine_limits_preserve_both_boundaries() {
        for sense in [-1., 1.] {
            let m = Model::new("interval release limits");
            variable!(m, 0. <= upstream <= 5., initial = 1.);
            variable!(m, 0. <= downstream <= 5., initial = 1.);
            constraint!(m, upstream + downstream >= 2.);
            constraint!(m, upstream + downstream + 1. <= 4.);
            constraint!(m, upstream + downstream <= 4.);
            objective!(m, Min, sense * (upstream + downstream));
            let point = solve(
                prepare(&m, vec![], Backend::Ipopt).unwrap(),
                &SolveOptions::default(),
                Backend::Ipopt,
                Termination::Optimality,
                None,
            )
            .unwrap();
            let release = point.x[upstream.var_id().unwrap().index()]
                + point.x[downstream.var_id().unwrap().index()];
            let expected = if sense > 0. { 2. } else { 3. };
            assert!((release - expected).abs() < 1e-5);
        }
    }

    #[test]
    fn mixed_affine_and_nonlinear_equations_return_original_physical_coordinates() {
        for fixed in [None, Some((0, 1.)), Some((1, 0.))] {
            let m = Model::new("mixed pressure and flow coordinates");
            // Nonlinear flow precedes the affine head coordinate in model order.
            variable!(m, 0. <= flow <= 4., initial = 0.5);
            variable!(m, 0. <= head <= 4., initial = 0.5);
            if let Some((coordinate, value)) = fixed {
                m.fix(if coordinate == 0 { flow } else { head }, value)
                    .unwrap();
            }
            constraint!(m, head + flow.square() <= 4.);
            objective!(m, Max, head + 3. * flow + 7.);
            let point = solve(
                prepare(&m, vec![], Backend::Ipopt).unwrap(),
                &SolveOptions {
                    time_limit: 3.,
                    ..Default::default()
                },
                Backend::Ipopt,
                Termination::Optimality,
                None,
            )
            .unwrap();
            let (q, h) = match fixed {
                None => (1.5, 1.75),
                Some((0, _)) => (1., 3.),
                _ => (2., 0.),
            };
            assert!((point.x[flow.var_id().unwrap().index()] - q).abs() < 1e-5);
            assert!((point.x[head.var_id().unwrap().index()] - h).abs() < 1e-5);
        }
    }

    #[test]
    fn interrupted_barrier_iterations_do_not_discard_a_better_feasible_initial_point() {
        let m = Model::new("feasible nonlinear start");
        variable!(m,0.1<=x<=10.,initial=1.);
        variable!(m,0.1<=y<=10.,initial=1.);
        constraint!(m, x * y >= 1.);
        objective!(m, Min, x + y);
        let point = solve(
            prepare(&m, vec![], Backend::Ipopt).unwrap(),
            &SolveOptions {
                max_iterations: 1,
                ..Default::default()
            },
            Backend::Ipopt,
            Termination::Optimality,
            None,
        )
        .unwrap();
        let a = point.x[x.var_id().unwrap().index()];
        let b = point.x[y.var_id().unwrap().index()];
        assert!(a * b >= 1. - 1e-8);
        assert!(a + b <= 2. + 1e-8);
    }

    #[test]
    fn feasibility_termination_returns_a_point_satisfying_original_nonlinear_rows() {
        let m = Model::new("nearest feasible controls");
        variable!(m, 0.1 <= x <= 10., initial = 0.2);
        variable!(m, 0.1 <= y <= 10., initial = 0.2);
        constraint!(m, x * y >= 1.);
        objective!(m, Min, (x - 0.2).square() + (y - 0.2).square());
        let result = solve(
            prepare(&m, vec![], Backend::Ipopt).unwrap(),
            &SolveOptions {
                time_limit: 3.,
                ..Default::default()
            },
            Backend::Ipopt,
            Termination::Feasibility,
            None,
        )
        .unwrap();
        let a = result.x[x.var_id().unwrap().index()];
        let b = result.x[y.var_id().unwrap().index()];
        assert!(a * b >= 1. - 1e-8);
        assert!((0.1..=10.).contains(&a) && (0.1..=10.).contains(&b));
    }

    #[test]
    fn exact_derivatives_include_curvature_of_constraint_rows() {
        let m = Model::new("pressure and energy derivatives");
        variable!(m,-2.0<=q<=2.0,initial=0.0);
        variable!(m,0.5<=h<=3.0,initial=1.0);
        constraint!(m, pressure, q * q.abs() + h.square() <= 5.0);
        constraint!(m, conservation, 2.0 * q - h + 3.0 == 0.0);
        objective!(m, Min, q.square() * h + q.exp());
        let mut evaluator = prepare(&m, Vec::new(), Backend::Pounce).unwrap();
        let info = evaluator.get_nlp_info().unwrap();
        let mut rows = vec![0; info.nnz_jac_g as usize];
        let mut cols = rows.clone();
        assert!(evaluator.eval_jac_g(
            None,
            false,
            SparsityRequest::Structure {
                irow: &mut rows,
                jcol: &mut cols
            }
        ));
        let mut hr = vec![0; info.nnz_h_lag as usize];
        let mut hc = hr.clone();
        assert!(evaluator.eval_h(
            None,
            false,
            1.,
            None,
            false,
            SparsityRequest::Structure {
                irow: &mut hr,
                jcol: &mut hc
            }
        ));
        // Structure was prepared at zero flow; both flow directions must work.
        for flow in [-0.7, 0.6] {
            let point = [flow, 1.4];
            let mut gradient = [0.; 2];
            assert!(evaluator.eval_grad_f(&point, true, &mut gradient));
            assert!((gradient[0] - (2. * flow * 1.4 + flow.exp())).abs() < 1e-10);
            assert!((gradient[1] - flow * flow).abs() < 1e-10);
            let mut jac = vec![0.; rows.len()];
            assert!(evaluator.eval_jac_g(
                Some(&point),
                true,
                SparsityRequest::Values { values: &mut jac }
            ));
            let mut dense = vec![vec![0.; 2]; 2];
            for (k, &value) in jac.iter().enumerate() {
                dense[rows[k] as usize][cols[k] as usize] = value;
            }
            assert!((dense[0][0] - 2. * flow.abs()).abs() < 1e-10);
            assert!((dense[0][1] - 2.8).abs() < 1e-10);
            assert!((dense[1][0] - 2.).abs() < 1e-10);
            assert!((dense[1][1] + 1.).abs() < 1e-10);
            let mut hessian = vec![0.; hr.len()];
            let multipliers = [0.7, -0.4];
            assert!(evaluator.eval_h(
                Some(&point),
                true,
                1.,
                Some(&multipliers),
                true,
                SparsityRequest::Values {
                    values: &mut hessian
                }
            ));
            let mut dense = vec![vec![0.; 2]; 2];
            for (k, &value) in hessian.iter().enumerate() {
                let (i, j) = (hr[k] as usize, hc[k] as usize);
                dense[i][j] = value;
                dense[j][i] = value;
            }
            assert!((dense[0][0] - (2.8 + flow.exp() + 1.4 * flow.signum())).abs() < 1e-10);
            assert!((dense[0][1] - 2. * flow).abs() < 1e-10);
            assert!((dense[1][1] - 1.4).abs() < 1e-10);
        }
    }

    #[test]
    fn curve_segments_are_evaluated_again_when_the_operating_point_moves() {
        let m = Model::new("piecewise quadratic curve");
        variable!(m,0.0<=x<=3.0,initial=0.5);
        objective!(
            m,
            Min,
            (x - 1.)
                .max(oximo::expr::Expr::constant(x.arena(), 0.))
                .square()
        );
        let mut evaluator = prepare(&m, Vec::new(), Backend::Pounce).unwrap();
        for (x, expected_value, expected_gradient) in [(0.5, 0., 0.), (2., 1., 2.), (0.25, 0., 0.)]
        {
            assert!((evaluator.eval_f(&[x], true).unwrap() - expected_value).abs() < 1e-12);
            let mut gradient = [0.];
            assert!(evaluator.eval_grad_f(&[x], true, &mut gradient));
            assert!((gradient[0] - expected_gradient).abs() < 1e-12);
        }
    }

    #[test]
    fn fixed_equipment_constraints_preserve_optima_and_reject_contradictions() {
        for consistent in [true, false] {
            let m = Model::new("fixed equipment and free dispatch");
            variable!(m, 0. <= x <= 10., initial = 1.);
            variable!(m, fixed);
            m.fix(fixed, 3.).unwrap();
            constraint!(m, fixed >= 3.);
            constraint!(m, fixed <= if consistent { 3. } else { 2. });
            constraint!(m, x + fixed <= 5.);
            objective!(m, Max, x);
            let result = solve(
                prepare(&m, vec![], Backend::Ipopt).unwrap(),
                &SolveOptions {
                    time_limit: 3.,
                    ..Default::default()
                },
                Backend::Ipopt,
                Termination::Optimality,
                None,
            )
            .unwrap();
            let solved = matches!(result.status, 0 | 1 | 6);
            if consistent {
                assert!(solved, "solver status {}", result.status);
                assert!((result.x[x.var_id().unwrap().index()] - 2.).abs() < 1e-6);
            } else {
                assert!(!solved, "contradictory fixed constraint was accepted");
            }
        }
    }

    #[test]
    fn sqp_solves_curved_active_limit_feasibility_and_contradiction_cases() {
        // 1. Curved active limit: max head + 3 flow + 7 s.t. head + flow^2 <= 4
        for fixed in [None, Some((0, 1.)), Some((1, 0.))] {
            let m = Model::new("sqp curved active limit");
            variable!(m, 0. <= flow <= 4., initial = 0.5);
            variable!(m, 0. <= head <= 4., initial = 0.5);
            if let Some((coordinate, value)) = fixed {
                m.fix(if coordinate == 0 { flow } else { head }, value)
                    .unwrap();
            }
            constraint!(m, head + flow.square() <= 4.);
            objective!(m, Max, head + 3. * flow + 7.);
            let point = solve(
                prepare(&m, vec![], Backend::Sqp).unwrap(),
                &SolveOptions {
                    time_limit: 3.,
                    ..Default::default()
                },
                Backend::Sqp,
                Termination::Optimality,
                None,
            )
            .unwrap();
            let (q, h) = match fixed {
                None => (1.5, 1.75),
                Some((0, _)) => (1., 3.),
                _ => (2., 0.),
            };
            assert!(
                matches!(point.status, 0 | 1),
                "sqp status {} for fixed={fixed:?}",
                point.status
            );
            assert!(
                (point.x[flow.var_id().unwrap().index()] - q).abs() < 1e-5,
                "flow {} vs {q}",
                point.x[flow.var_id().unwrap().index()]
            );
            assert!(
                (point.x[head.var_id().unwrap().index()] - h).abs() < 1e-5,
                "head {} vs {h}",
                point.x[head.var_id().unwrap().index()]
            );
        }

        // 2. Feasibility restoration from infeasible start.
        let m = Model::new("sqp nearest feasible");
        variable!(m, 0.1 <= x <= 10., initial = 0.2);
        variable!(m, 0.1 <= y <= 10., initial = 0.2);
        constraint!(m, x * y >= 1.);
        objective!(m, Min, (x - 0.2).square() + (y - 0.2).square());
        let result = solve(
            prepare(&m, vec![], Backend::Sqp).unwrap(),
            &SolveOptions {
                time_limit: 3.,
                ..Default::default()
            },
            Backend::Sqp,
            Termination::Feasibility,
            None,
        )
        .unwrap();
        let a = result.x[x.var_id().unwrap().index()];
        let b = result.x[y.var_id().unwrap().index()];
        assert!(a * b >= 1. - 1e-8, "infeasible: {a} * {b} = {}", a * b);

        // 3. Contradictory fixed equipment rejected.
        let m = Model::new("sqp contradictory fixed");
        variable!(m, 0. <= x <= 10., initial = 1.);
        variable!(m, fixed);
        m.fix(fixed, 3.).unwrap();
        constraint!(m, fixed >= 3.);
        constraint!(m, fixed <= 2.);
        constraint!(m, x + fixed <= 5.);
        objective!(m, Max, x);
        let result = solve(
            prepare(&m, vec![], Backend::Sqp).unwrap(),
            &SolveOptions {
                time_limit: 3.,
                ..Default::default()
            },
            Backend::Sqp,
            Termination::Optimality,
            None,
        )
        .unwrap();
        assert!(!matches!(result.status, 0 | 1 | 6));
    }
}
