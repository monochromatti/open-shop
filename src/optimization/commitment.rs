//! Unit commitment rows shared by the proposal model and the bounding master.
//!
//! With on state `z ∈ {0, 1}`, start `y ∈ [0, 1]` and the previous state
//! `z₋`, the startup logic is the convex hull of the transition table:
//!
//! ```text
//!   y ≥ z − z₋,   y ≤ z,   y ≤ 1 − z₋,   shutdown = y − z + z₋
//!   z q_min ≤ q ≤ z q_max,   z P_min ≤ P ≤ z P_max
//! ```

use crate::{Bounds, HydroSystem};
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
