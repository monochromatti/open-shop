//! Unit commitment rows of the linear master.
//!
//! With on state `z ∈ {0, 1}`, start `y ∈ [0, 1]` and the previous state
//! `z₋`, the startup logic is the convex hull of the transition table:
//!
//! ```text
//!   y ≥ z − z₋,   y ≤ z,   y ≤ 1 − z₋,   shutdown = y − z + z₋
//!   z q_min ≤ q ≤ z q_max,   z P_min ≤ P ≤ z P_max
//! ```

use crate::{Bounds, HydroSystem, PreparedProblem};
use oximo::prelude::*;

/// Common discharge scale, m³/s: the largest unit, tunnel or river capacity.
pub(crate) fn flow_scale(system: &HydroSystem) -> f64 {
    system
        .units
        .iter()
        .map(|u| u.flow.max)
        .chain(system.tunnels.iter().map(|e| e.capacity))
        .chain(system.rivers.iter().map(|r| r.capacity))
        .fold(1., f64::max)
}

/// Greatest value of one machine's energy in one interval, in currency:
/// `max |price| P_max Δt`. Money matters only relative to the value of energy.
/// The water in a large lake is worth far more than any decision about it.
pub(crate) fn income_unit(problem: &PreparedProblem<'_>) -> f64 {
    let case = problem.case();
    let units = case.system.units.iter();
    let power = units.map(|u| u.power.max.abs()).fold(0., f64::max);
    let steps = problem
        .data
        .operating
        .prices
        .iter()
        .zip(case.grid.windows(2));
    power
        * steps
            .map(|(c, h)| c.abs() * (h[1] - h[0]))
            .fold(0., f64::max)
}

/// Drop between the highest and the lowest free surface of the watercourse,
/// in metres: the most head that gravity can supply.
pub(crate) fn head_unit(problem: &PreparedProblem<'_>) -> f64 {
    let system = &problem.case().system;
    let first = system.reservoirs.len() + problem.data.topology.junctions.len();
    let lakes = (0..system.reservoirs.len()).map(|n| problem.node_head_bounds(n, 0));
    let boundaries = (first..first + system.boundaries.len())
        .flat_map(|n| (0..problem.case().intervals()).map(move |j| problem.node_head_bounds(n, j)));
    let range = lakes
        .chain(boundaries)
        .fold(Bounds::new(f64::INFINITY, f64::NEG_INFINITY), |a, b| {
            Bounds::new(a.min.min(b.min), a.max.max(b.max))
        });
    let drop = range.max - range.min;
    if drop > 0. { drop } else { 1. }
}

/// Startup rows for on state `on`, previous state `previous` and start `start`.
/// Returns the shutdown indicator.
pub(crate) fn transition<'m>(
    model: &'m Model,
    on: Expr<'m, Affine>,
    previous: Expr<'m>,
    start: Expr<'m, Affine>,
) -> Expr<'m> {
    constraint!(model, start >= on - previous);
    constraint!(model, start <= on);
    constraint!(model, start <= 1. - previous);
    start - on + previous
}

/// Discharge and power vanish while off and lie within their limits while on.
/// `q` and `p` are scaled by `flow_scale` and `power_scale`.
pub(crate) fn capacity<'m>(
    model: &'m Model,
    on: Expr<'m, Affine>,
    [q, p]: [Expr<'m, Affine>; 2],
    discharge: Bounds,
    power: Bounds,
    [flow_scale, power_scale]: [f64; 2],
) {
    constraint!(model, q >= on * (discharge.min / flow_scale));
    constraint!(model, q <= on * (discharge.max / flow_scale));
    constraint!(model, p >= on * (power.min / power_scale));
    constraint!(model, p <= on * (power.max / power_scale));
}
