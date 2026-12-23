//! Tunnel laws near a simulated trajectory, for the completion of a plan.
//!
//! The rows of the master must hold for every schedule, so they allow a range
//! of tunnel flows at given levels. A plan chosen in that range can count on
//! water that never arrives, or fill a lake that then spills. The simulation
//! of a plan's controls gives flows `Q°` and heads `h°` that satisfy the law
//! `R Q|Q| = h_a − h_b`. For the changes from it,
//!
//! ```text
//!   tunnel    S (Q − Q°) = (h_a − h_a°) − (h_b − h_b°)
//!             S = R [ q|q| ] from Q° − ρ to Q° + ρ, over 2ρ
//!   lake      h − h° = L′(V°) (V̄ − V°),    L(V°) = h°
//!   junction  h − h° is a column of its own
//!   outside   h − h° = 0
//! ```
//!
//! `S` is the mean slope of the loss over the flows within `ρ` of `Q°`. The
//! slope at `Q°` alone is zero in a tunnel at rest and would not limit its
//! flow. The equations are approximate. They guide the choice of a plan and
//! never enter the bound.

use super::{
    dual::Equation,
    energy::joined,
    gates::{Branch, Gates},
    hydraulics::Network,
};
use crate::{
    Bounds, Error, PreparedProblem, Schedule, StorageCurve,
    numerics::{accuracy::SHARE, time_grid::TimeDiscretization},
};
use oximo::{
    expr::{LinearTerms, extract_linear},
    prelude::*,
};

/// Linear equations for the changes from a trajectory.
pub(super) struct Linearization {
    /// Ranges of the columns that the equations add to the master's.
    pub columns: Vec<Bounds>,
    pub equations: Vec<Equation>,
}

/// Tunnels whose flow follows from the heads at their ends, with the columns
/// of the master in their laws.
pub(super) struct TunnelLaws<'p> {
    problem: &'p PreparedProblem<'p>,
    /// Reachable heads by hydraulic step and node.
    heads: &'p [Vec<Bounds>],
    /// Mean volume by reservoir and hydraulic step.
    volume: Vec<Vec<LinearTerms<'static>>>,
    links: Vec<Link>,
    /// Number of columns in the master.
    columns: usize,
}

/// One tunnel at one gate position over one hydraulic step.
struct Link {
    tunnel: usize,
    t: usize,
    flow: LinearTerms<'static>,
    resistance: f64,
    /// Distance `ρ` over which the slope of the loss is averaged.
    reach: f64,
}

/// `S`, the mean slope of `R q|q|` over flows within `reach` of `q`.
fn mean_slope(resistance: f64, q: f64, reach: f64) -> f64 {
    let loss = |q: f64| resistance * q * q.abs();
    (loss(q + reach) - loss(q - reach)) / (2. * reach)
}

/// The volume at which a lake has level `h`, and `L′` there.
fn tangent(level: &StorageCurve, h: f64, range: Bounds) -> (f64, f64) {
    let v = level.volume_at(h, range);
    (v, level.mean_data(v, v).gradient.iter().sum())
}

impl<'p> TunnelLaws<'p> {
    pub fn new(
        problem: &'p PreparedProblem<'p>,
        model: &Model,
        network: &Network<'_, '_>,
        gates: &Gates<'_>,
        heads: &'p [Vec<Bounds>],
    ) -> Option<Self> {
        let terms = |x: Expr<'_>| extract_linear(&model.arena(), x.id).map(LinearTerms::into_owned);
        let mean = |r: usize| move |t: usize| terms(network.mean_volume(problem, r, t));
        let volume = (0..problem.case().system.reservoirs.len())
            .map(|r| (0..problem.mesh.dt.len()).map(mean(r)).collect())
            .collect::<Option<_>>()?;
        let link = |tunnel: usize, t: usize, branch: &Branch<'_>| {
            Some(Link {
                tunnel,
                t,
                flow: terms(branch.flow * branch.flow_scale)?,
                resistance: branch.resistance,
                reach: SHARE * branch.range.min.abs().max(branch.range.max.abs()),
            })
        };
        let mut links = Vec::new();
        for (e, row) in gates.branches.iter().enumerate() {
            for (t, branches) in row.iter().enumerate() {
                // An adjustable or closed gate leaves the heads independent.
                if let [branch] = branches.as_slice()
                    && joined(problem, e)
                    && branch.chosen.is_none()
                    && branch.resistance == branch.resistance_max
                    && branch.resistance > 0.
                    && branch.range.max > branch.range.min
                {
                    links.push(link(e, t, branch)?);
                }
            }
        }
        Some(Self {
            problem,
            heads,
            volume,
            links,
            columns: model.resolved_variables().len(),
        })
    }

    /// The laws near a simulated trajectory.
    pub fn near(&self, trajectory: &Schedule) -> Result<Linearization, Error> {
        let time = &trajectory.time;
        let head = self.step_means(&trajectory.head, |n| time.node(n))?;
        let flow = self.step_means(&trajectory.tunnel_flow, |e| time.tunnel(e))?;
        let equation = |link: &Link| {
            let (e, t) = (link.tunnel, link.t);
            let (a, b) = self.problem.data.topology.tunnel_nodes[e];
            let slope = mean_slope(link.resistance, flow[e][t], link.reach);
            // S (Q − Q°) − (h_a − h_a°) + (h_b − h_b°) = 0
            let mut law = Equation::default();
            law.add_change(slope, &link.flow, flow[e][t]);
            self.add_head_change(&mut law, -1., a, t, head[a][t]);
            self.add_head_change(&mut law, 1., b, t, head[b][t]);
            law
        };
        Ok(Linearization {
            columns: self.junction_changes(&head),
            equations: self.links.iter().map(equation).collect(),
        })
    }

    /// Means over the hydraulic steps of rows on their own partitions.
    fn step_means<'t>(
        &self,
        rows: &[Vec<f64>],
        grid: impl Fn(usize) -> &'t [f64],
    ) -> Result<Vec<Vec<f64>>, Error> {
        let operating = &self.problem.case().grid;
        rows.iter()
            .enumerate()
            .map(|(i, row)| {
                TimeDiscretization::new(operating, grid(i))?.project_rates(row, &self.problem.mesh)
            })
            .collect()
    }

    /// Add `factor (h − h°)` for node `n` in step `t`.
    fn add_head_change(&self, law: &mut Equation, factor: f64, n: usize, t: usize, h: f64) {
        let system = &self.problem.case().system;
        let (lakes, junctions) = (system.reservoirs.len(), system.junctions.len());
        if let Some(lake) = system.reservoirs.get(n) {
            let (volume, slope) = tangent(&lake.level, h, lake.storage);
            law.add_change(factor * slope, &self.volume[n][t], volume);
        } else if n < lakes + junctions {
            let column = self.columns + t * junctions + (n - lakes);
            law.terms.push((column, factor));
        }
    }

    /// Ranges of the junctions' head changes, by step and junction.
    fn junction_changes(&self, head: &[Vec<f64>]) -> Vec<Bounds> {
        let system = &self.problem.case().system;
        let lakes = system.reservoirs.len();
        let junctions = lakes..lakes + system.junctions.len();
        let steps = self.heads.iter().enumerate();
        steps
            .flat_map(|(t, reachable)| {
                junctions.clone().map(move |n| {
                    let (h, range) = (head[n][t], reachable[n]);
                    Bounds::new((range.min - h).min(0.), (range.max - h).max(0.))
                })
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_slope_is_the_tangent_away_from_rest_and_positive_at_rest() {
        let (resistance, reach) = (0.002, 3.);
        for q in [-40., -5., 5., 40.] {
            let tangent = 2. * resistance * f64::abs(q);
            assert!((mean_slope(resistance, q, reach) - tangent).abs() < 1e-12);
        }
        let at_rest = mean_slope(resistance, 0., reach);
        assert!((at_rest - resistance * reach).abs() < 1e-12);
    }

    #[test]
    fn the_tangent_touches_the_level_curve() {
        let level = StorageCurve::Polynomial {
            reference_volume: 0.,
            elevation: 100.,
            slope: 1e-5,
            curvature: -2e-12,
        };
        let range = Bounds::new(0., 1e6);
        let (volume, slope) = tangent(&level, level.trial_level(4e5), range);
        assert!((volume - 4e5).abs() < 1e-3);
        let change = level.trial_level(4e5 + 10.) - level.trial_level(4e5 - 10.);
        assert!((slope - change / 20.).abs() < 1e-3 * slope);
    }
}
