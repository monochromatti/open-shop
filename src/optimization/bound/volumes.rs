//! Reservoir volumes that a better schedule can reach.
//!
//! River capacities let a lake fill or empty within hours, and the products
//! of flow and head are only as close as the range of levels. Most of that
//! range costs more water than any better schedule can afford. Row prices
//! give an upper bound `U` on income and, for every column, its best end `f`
//! and the income `d ≥ 0` lost per unit away from it. For each schedule `x`:
//!
//! ```text
//!   income(x) ≤ U − Σ_j d_j |x_j − f_j|              (weak duality, dual.rs)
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

use super::dual::Priced;
use crate::{Bounds, PreparedProblem, numerics::LinearForm, optimization::master::Master};
use oximo::{Model, expr::extract_linear};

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
        let (nt, nu) = (mesh.dt.len(), system.units.len());
        let arena = model.arena();
        let flows: Vec<_> = self
            .columns
            .iter()
            .map(|&flow| extract_linear(&arena, flow.id).expect("flows are linear"))
            .collect();
        let volumes = |(r, lake): (usize, &crate::Reservoir)| {
            let mut constant = lake.initial_storage;
            let mut terms = Vec::new();
            let mut row = vec![Bounds::new(constant, constant)];
            for t in 0..nt {
                let inflow = problem.data.operating.reservoirs[r].inflow[mesh.interval[t]];
                let mut net = problem.routing.reservoir_net[r][t].clone();
                net.constant += inflow;
                for &(g, sign) in &topology.incidence[r] {
                    net.add_scaled(&LinearForm::variable(g * nt + t, sign), 1.);
                }
                for &(e, sign) in &topology.tunnel_incidence[r] {
                    net.add_scaled(&LinearForm::variable((nu + e) * nt + t, sign), 1.);
                }
                let seconds = 3600. * mesh.dt[t];
                constant += seconds * net.constant;
                for (&k, &a) in &net.coefficients {
                    constant += seconds * a * flows[k].constant;
                    let columns = flows[k].coeffs.iter();
                    terms.extend(columns.map(|&(v, c)| (v.index(), seconds * a * c)));
                }
                // A delayed release arrives over several steps.
                terms.sort_unstable_by_key(|&(j, _)| j);
                terms.dedup_by(|next, first| {
                    let same = next.0 == first.0;
                    first.1 += if same { next.1 } else { 0. };
                    same
                });
                let opposite: Vec<_> = terms.iter().map(|&(j, a)| (j, -a)).collect();
                row.push(Bounds::new(
                    constant - largest(&opposite, columns, budget),
                    constant + largest(&terms, columns, budget),
                ));
            }
            row
        };
        system.reservoirs.iter().enumerate().map(volumes).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
}
