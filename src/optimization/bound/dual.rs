//! An upper bound before branch and bound. Clarabel proposes row multipliers
//! for the continuous master. Only the support-function calculation below
//! determines their value, independently of LP feasibility or convergence.

use crate::Bounds;
use oximo::{Model, core::ObjectiveSense, expr::extract_linear};

/// The end of a column's range that the row prices favour, the other end,
/// and the income lost per unit away from the first.
pub(super) struct Priced {
    pub best: f64,
    pub worst: f64,
    pub loss: f64,
}

/// Evaluate sup_x c'x + c0 - y'(Ax + a) + sup_b y'b for x in its
/// variable box and b in the row intervals. Integrality can only reduce it.
/// The columns say how much less a point away from the supremum earns.
fn certificate(
    model: &Model,
    lb: &[f64],
    ub: &[f64],
    multipliers: impl Iterator<Item = f64>,
) -> Option<(f64, Vec<Priced>)> {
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
    let mut columns = Vec::with_capacity(residual.len());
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
        let (best, worst) = if r.min > 0. {
            (ub[j], lb[j])
        } else {
            (lb[j], ub[j])
        };
        columns.push(Priced {
            best,
            worst,
            loss: r.min.max(-r.max).max(0.),
        });
    }
    upper.is_finite().then_some((upper, columns))
}

/// A point and the multiplier of every row.
pub(super) struct Solution {
    pub point: Vec<f64>,
    pub prices: Vec<f64>,
}

impl Solution {
    /// An upper bound on `model` within the column ranges, valid whatever the
    /// accuracy of the solution.
    pub fn bound(&self, model: &Model, ranges: &(Vec<f64>, Vec<f64>)) -> Option<f64> {
        self.priced(model, ranges).map(|(upper, _)| upper)
    }

    /// The same bound with the income each column loses away from its best end.
    pub fn priced(
        &self,
        model: &Model,
        (lb, ub): &(Vec<f64>, Vec<f64>),
    ) -> Option<(f64, Vec<Priced>)> {
        certificate(model, lb, ub, self.prices.iter().copied())
    }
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
            assert!(bound.0 >= 11.);
        }
        assert!(certificate(&model, &[-3., 0.], &[-1., 1.], [-1., 0.].into_iter()).is_none());
        assert!(certificate(&model, &[-3., 0.], &[-1., 1.], [0., f64::NAN].into_iter()).is_none());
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
    }
}
