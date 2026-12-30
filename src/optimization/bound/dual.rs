//! An upper bound before branch and bound. PIQP proposes row multipliers
//! for the continuous master. Only the support-function calculation below
//! determines their value, independently of LP feasibility or convergence.
//!
//! The same prices limit the reservoir volumes that a better schedule can reach.
//!
//! River capacities let a lake fill or empty within hours, and the products
//! of flow and head are only as close as the range of levels. Most of that
//! range costs more water than any better schedule can afford. Row prices
//! give an upper bound `U` on income and, for every column, its best end `f`
//! and the income `d ≥ 0` lost per unit away from it. For each schedule `x`:
//!
//! ```text
//!   income(x) ≤ U − Σ_j d_j |x_j − f_j|              (weak duality)
//! ```
//!
//! A schedule that earns at least the verified income `L` therefore has
//!
//! ```text
//!   Σ_j d_j |x_j − f_j| ≤ U − L,       V_t = V_0 + Σ_{s<t} (inflow − outflow)
//! ```
//!
//! The volume is linear in the flows, so its largest value under this one
//! budget moves the flows with the most water per unit of income first.

use crate::{
    Bounds, PreparedProblem, model::PreparedTunnel, numerics::LinearForm,
    optimization::master::Master,
};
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

/// `max Σ a_j x_j` within the ranges and `Σ_j d_j |x_j − f_j| ≤ budget`.
fn largest(terms: &[(usize, f64)], columns: &[Priced], mut budget: f64) -> f64 {
    let mut value = 0.;
    let mut moves = Vec::new();
    for &(j, a) in terms {
        let column = &columns[j];
        value += a * column.best;
        let gain = a * (column.worst - column.best);
        if gain > 0. {
            moves.push((gain, column.loss * (column.worst - column.best).abs()));
        }
    }
    moves.sort_by(|a, b| (b.0 / b.1).total_cmp(&(a.0 / a.1)));
    for (gain, cost) in moves {
        if cost > budget {
            return value + gain * budget / cost;
        }
        value += gain;
        budget -= cost;
    }
    value
}

impl Master<'_> {
    /// Volumes by reservoir and hydraulic vertex of the schedules that lose
    /// at most `budget` against the bound of the priced columns.
    pub(super) fn affordable_volumes(
        &self,
        problem: &PreparedProblem<'_>,
        model: &Model,
        columns: &[Priced],
        budget: f64,
    ) -> Vec<Vec<Bounds>> {
        let (mesh, topology) = (&problem.mesh, &problem.data.topology);
        let system = &problem.case().system;
        let discharges = &problem.routing.columns;
        let nt = mesh.dt.len();
        let arena = model.arena();
        let flows: Vec<_> = self
            .columns
            .iter()
            .map(|&flow| extract_linear(&arena, flow.id).expect("flows are linear"))
            .collect();
        let group_bounds = |members: &[usize]| {
            let mut constant: f64 = members
                .iter()
                .map(|&r| system.reservoirs[r].initial_storage)
                .sum();
            let mut terms: Vec<(usize, f64)> = Vec::new();
            let mut row = vec![Bounds::new(constant, constant)];
            for t in 0..nt {
                let seconds = 3600. * mesh.dt[t];
                for &r in members {
                    let inflow = problem.data.operating.reservoirs[r].inflow[mesh.interval[t]];
                    let mut net = problem.routing.reservoir_net[r][t].clone();
                    net.constant += inflow;
                    for &(g, sign) in &topology.unit_incidence[r] {
                        net.add_scaled(&LinearForm::variable(discharges.unit(g, t), sign), 1.);
                    }
                    for &(e, sign) in &topology.tunnel_incidence[r] {
                        net.add_scaled(&LinearForm::variable(discharges.tunnel(e, t), sign), 1.);
                    }
                    constant += seconds * net.constant;
                    for (&k, &a) in &net.coefficients {
                        constant += seconds * a * flows[k].constant;
                        let columns = flows[k].coeffs.iter();
                        terms.extend(columns.map(|&(v, c)| (v.index(), seconds * a * c)));
                    }
                }
                // Delayed releases and internal tunnels between members cancel here.
                terms.sort_unstable_by_key(|&(j, _)| j);
                terms.dedup_by(|next, first| {
                    let same = next.0 == first.0;
                    first.1 += if same { next.1 } else { 0. };
                    same
                });
                terms.retain(|&(_, a)| a.abs() > 0.);
                let opposite: Vec<_> = terms.iter().map(|&(j, a)| (j, -a)).collect();
                row.push(Bounds::new(
                    constant - largest(&opposite, columns, budget),
                    constant + largest(&terms, columns, budget),
                ));
            }
            row
        };
        let nr = system.reservoirs.len();
        let mut rows: Vec<Vec<Bounds>> = (0..nr)
            .map(|r| {
                let mut row = group_bounds(&[r]);
                let limits = &problem.data.operating.reservoirs[r];
                for (t, range) in row.iter_mut().enumerate().skip(1) {
                    let allowed = match mesh.vertices.binary_search(&t) {
                        Ok(j) => limits.storage[j],
                        Err(_) => limits.interval_storage[mesh.interval[t]],
                    };
                    range.min = range.min.max(allowed.min);
                    range.max = range.max.min(allowed.max);
                }
                row
            })
            .collect();

        // Groups of reservoirs directly linked by tunnels: summing their water
        // balances cancels internal tunnel flows whose reduced cost is zero.
        for members in direct_tunnel_groups(&topology.tunnels, nr) {
            let total = group_bounds(&members);
            for t in 1..=nt {
                let sum_min: f64 = members.iter().map(|&r| rows[r][t].min).sum();
                let sum_max: f64 = members.iter().map(|&r| rows[r][t].max).sum();
                for &r in &members {
                    let other_min = sum_min - rows[r][t].min;
                    let other_max = sum_max - rows[r][t].max;
                    rows[r][t].max = rows[r][t].max.min(total[t].max - other_min);
                    rows[r][t].min = rows[r][t].min.max(total[t].min - other_max);
                }
            }
        }
        rows
    }
}

/// Connected components of reservoirs of size >= 2 linked directly by tunnels.
fn direct_tunnel_groups(tunnels: &[PreparedTunnel], reservoirs: usize) -> Vec<Vec<usize>> {
    let mut parent: Vec<usize> = (0..reservoirs).collect();
    let find = |parent: &mut [usize], mut x: usize| {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    };
    for tunnel in tunnels {
        let Some(link) = tunnel.link() else { continue };
        let [a, b] = link.ends;
        if a < reservoirs && b < reservoirs {
            let (ra, rb) = (find(&mut parent, a), find(&mut parent, b));
            parent[rb] = ra;
        }
    }
    let mut groups: std::collections::BTreeMap<usize, Vec<usize>> =
        std::collections::BTreeMap::new();
    for r in 0..reservoirs {
        groups.entry(find(&mut parent, r)).or_default().push(r);
    }
    groups.into_values().filter(|g| g.len() > 1).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{hydraulics::passage::LossLaw, model::Link};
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

    #[test]
    fn the_budget_buys_the_cheapest_water_first() {
        // Turbine flow is free up to 10, bypass costs 2 per unit, and a gate
        // that should stay at its upper end costs 1 per unit.
        let column = |best, worst, loss| Priced { best, worst, loss };
        let columns = [
            column(0., 10., 0.),
            column(0., 100., 2.),
            column(5., 0., 1.),
        ];
        let out = [(0, 1.), (1, 1.), (2, -1.)];
        assert_eq!(largest(&out, &columns, 0.), 5.);
        assert_eq!(largest(&out, &columns, 3.), 8.);
        assert_eq!(largest(&out, &columns, 9.), 12.);
        assert_eq!(largest(&out, &columns, 1e9), 110.);
    }

    #[test]
    fn direct_tunnel_groups_merges_only_directly_linked_reservoirs() {
        // Reservoirs 0, 1, 2, 3; junction 4; boundary (Sea) 5.
        // 0--1 directly linked; 2 and 3 both spill to Sea (5) and connect via junction 4.
        let tunnels = [(0, 1), (2, 5), (3, 5), (2, 4), (3, 4)].map(|(a, b)| {
            PreparedTunnel::Link(Link {
                ends: [a, b],
                river: None,
                loss: LossLaw::Pressurized(0.),
            })
        });
        assert_eq!(direct_tunnel_groups(&tunnels, 4), vec![vec![0, 1]]);
    }
}
