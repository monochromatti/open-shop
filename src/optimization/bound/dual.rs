//! An upper bound before branch and bound. PIQP proposes row multipliers
//! for the continuous master. Only the support-function calculation below
//! determines their value, independently of LP feasibility or convergence.

use crate::{
    Bounds,
    optimization::nlp::piqp::{CscMatrix, PiqpConfig, PiqpSolver},
};
use oximo::{Model, core::ObjectiveSense, expr::extract_linear};

/// Evaluate sup_x c'x + c0 - y'(Ax + a) + sup_b y'b for x in its
/// variable box and b in the row intervals. Integrality can only reduce it.
fn certificate(
    model: &Model,
    lb: &[f64],
    ub: &[f64],
    multipliers: impl Iterator<Item = f64>,
) -> Option<f64> {
    let arena = model.arena();
    let objective = model.try_objective().ok()?;
    if objective.sense != ObjectiveSense::Maximize {
        return None;
    }
    let cost = extract_linear(&arena, objective.expr)?;
    let mut residual = vec![Bounds::new(0., 0.); model.num_variables()];
    let mut upper = cost.constant;
    for &(v, c) in cost.coeffs.iter() {
        residual[v.index()] = residual[v.index()].add_scaled(1., Bounds::new(c, c));
    }
    let mut prices = multipliers;
    for row in model.constraints().algebraic().iter().filter(|r| r.active) {
        let y = prices.next()?;
        if !y.is_finite() {
            return None;
        }
        if y == 0. {
            continue;
        }
        let linear = extract_linear(&arena, row.lhs)?;
        let rhs = if y > 0. {
            (row.upper - linear.constant).next_up()
        } else {
            (row.lower - linear.constant).next_down()
        };
        upper = (upper + (y * rhs).next_up()).next_up();
        for &(v, a) in linear.coeffs.iter() {
            let r = &mut residual[v.index()];
            *r = r.add_scaled(-y, Bounds::new(a, a));
        }
    }
    for (j, r) in residual.iter().enumerate() {
        if !r.min.is_finite() || !r.max.is_finite() || !lb[j].is_finite() || !ub[j].is_finite() {
            return None;
        }
        let domain = Bounds::new(lb[j], ub[j]);
        let sum = Bounds::new(upper, upper);
        upper = sum
            .add_scaled(r.min, domain)
            .max
            .max(sum.add_scaled(r.max, domain).max);
    }
    upper.is_finite().then_some(upper)
}

/// The continuous optimum and a bound that holds whatever its accuracy.
pub(super) struct Continuous {
    pub upper: f64,
    pub point: Vec<f64>,
}

pub(super) fn solve(model: &Model, implied_upper: &[(usize, f64)]) -> Option<Continuous> {
    let vars = model.resolved_variables();
    let n = vars.len();
    let (lb, mut ub): (Vec<_>, Vec<_>) = vars.iter().map(|v| (v.lb, v.ub)).unzip();
    for &(j, max) in implied_upper {
        ub[j] = ub[j].min(max);
    }
    if lb.iter().chain(&ub).any(|b| !b.is_finite()) {
        return None;
    }
    let arena = model.arena();
    let mut cost = vec![0.; n];
    for &(v, c) in extract_linear(&arena, model.try_objective().ok()?.expr)?
        .coeffs
        .iter()
    {
        cost[v.index()] -= c;
    }
    let mut equalities = vec![vec![]; n];
    let mut inequalities = vec![vec![]; n];
    let (mut rhs, mut lower, mut upper) = (vec![], vec![], vec![]);
    let constraints = model.constraints();
    let rows = constraints.algebraic().iter().filter(|r| r.active);
    for row in rows.clone() {
        let linear = extract_linear(&arena, row.lhs)?;
        let (columns, i) = if row.lower == row.upper {
            rhs.push(row.lower - linear.constant);
            (&mut equalities, rhs.len() - 1)
        } else {
            lower.push(row.lower - linear.constant);
            upper.push(row.upper - linear.constant);
            (&mut inequalities, lower.len() - 1)
        };
        for &(v, a) in linear.coeffs.iter() {
            columns[v.index()].push((i, a));
        }
    }
    let solution = PiqpSolver::new()
        .solve_qp(
            &CscMatrix::zeros(n, n),
            &cost,
            &CscMatrix::from_columns(rhs.len(), equalities),
            &rhs,
            &CscMatrix::from_columns(lower.len(), inequalities),
            &lower,
            &upper,
            &lb,
            &ub,
            PiqpConfig {
                // The bound holds for any multipliers. Stop once it agrees
                // with the value of the point to well below a planning gap.
                eps_abs: 1e-9,
                eps_rel: 1e-9,
                eps_duality_gap_abs: 1e-6,
                eps_duality_gap_rel: 1e-7,
                max_iter: std::env::var("ITER").map_or(90, |v| v.parse().unwrap()),
            },
        )
        .ok()?;
    if std::env::var("TRACE").is_ok() {
        eprintln!("   {:?} {} equalities", solution.status, rhs.len());
    }
    let point = solution.x;
    let mut equality = solution.y.into_iter();
    let mut inequality = solution.z_u.into_iter().zip(solution.z_l);
    let prices = rows.map(|row| {
        if row.lower == row.upper {
            equality.next().unwrap()
        } else {
            let (hi, lo) = inequality.next().unwrap();
            hi - lo
        }
    });
    let upper = certificate(model, &lb, &ub, prices)?;
    Some(Continuous { upper, point })
}

#[cfg(test)]
mod tests {
    use super::*;
    use oximo::prelude::*;

    #[test]
    fn arbitrary_prices_cover_negative_domains_offsets_and_stationarity_error() {
        let model = Model::new("support");
        variable!(model, -3. <= x <= -1.);
        variable!(model, y, Bin);
        constraint!(model, 2. * x + y + 4. <= 3.);
        constraint!(model, x - y >= -3.);
        objective!(model, Max, 7. - x + 2. * y);
        // x=-2, y=1 attains 11. Neither price vector is stationary.
        for prices in [[0., 0.], [0.25, -0.5], [3., -4.]] {
            let bound = certificate(&model, &[-3., 0.], &[-1., 1.], prices.into_iter()).unwrap();
            assert!(bound >= 11.);
        }
        assert!(certificate(&model, &[-3., 0.], &[-1., 1.], [-1., 0.].into_iter()).is_none());
        assert!(certificate(&model, &[-3., 0.], &[-1., 1.], [0., f64::NAN].into_iter()).is_none());
    }

    #[test]
    fn continuous_bound_prices_equalities_and_both_inequality_sides() {
        let model = Model::new("fractional optimum");
        variable!(model, x, Bin);
        variable!(model, 0. <= y <= 2.);
        variable!(model, -2. <= z <= 2.);
        constraint!(model, y <= 1.5);
        constraint!(model, 2. * x == y);
        constraint!(model, z >= -1.);
        objective!(model, Max, 2. * x - z + 5.);
        let bound = solve(&model, &[]).unwrap().upper;
        assert!((7.5..7.50001).contains(&bound), "{bound}");
    }

    #[test]
    fn missing_domain_cannot_hide_even_a_small_residual() {
        let model = Model::new("unbounded box");
        variable!(model, x >= 0.);
        constraint!(model, x <= 1.);
        objective!(model, Max, x);
        assert!(
            certificate(
                &model,
                &[0.],
                &[f64::INFINITY],
                [1_f64.next_down()].into_iter()
            )
            .is_none()
        );
        assert!(solve(&model, &[]).is_none());
    }
}
