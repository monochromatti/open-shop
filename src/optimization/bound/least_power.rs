//! The power that a machine at least takes or gives.
//!
//! Pumping costs the more the less a bound knows of it, and so does generation at
//! negative prices or below a limit on power. The discharge `q` and the head `z` between
//! the levels on both sides of the machine give its power `P(q, z)`. A plane below it
//! (surface.rs) and the greatest `b z` over all heads give, for a machine that may be off,
//!
//! ```text
//!   P ≥ a q + b z + c · on − (1 − on) max b z
//! ```
//!
//! For a product `q z` the closest planes are parallel to the edges that meet at its
//! least and at its greatest corner (McCormick). Here we take the same two pairs of edges.

use super::{
    cuts::Inequality,
    local::{Argument, Law, column_id},
    surface::{PowerSurface, Reach},
};
use crate::Bounds;
use crate::numerics::accuracy::{PHYSICAL, ROUNDING};
use oximo::expr::VarId;
use std::sync::Arc;

/// Power of one machine in one step: `P ≥ P(q, z)` while it runs.
pub(super) struct LeastPower {
    pub surface: Arc<PowerSurface>,
    pub power: VarId,
    pub on: VarId,
    /// Discharge, m³/s, with its range while the machine runs.
    pub flow: Argument,
    /// Head between the levels on both sides, positive in the direction of the machine.
    pub gross: Argument,
    /// Unit of the power column, MW.
    pub power_scale: f64,
    /// Most income from an error of one unit of the power column, in currency.
    pub worth: f64,
}

impl Law for LeastPower {
    fn excess(&self, point: &[f64]) -> f64 {
        let on = point[self.on.index()];
        if on < PHYSICAL {
            return 0.;
        }
        let (flow, gross) = (self.flow.range, self.gross.range);
        let q = (self.flow.form.value(point) / on).clamp(flow.min, flow.max);
        let z = self.gross.form.value(point).clamp(gross.min, gross.max);
        let least = on * self.surface.power(q, z, f64::INFINITY);
        least / self.power_scale - point[self.power.index()]
    }

    fn worth_at(&self, _: &[f64]) -> f64 {
        self.worth
    }

    /// None, as the power envelopes of the master hold from the start.
    fn initial(&self, _: f64) -> Vec<Inequality> {
        vec![]
    }

    fn rows(&self, _: &[f64], node: Option<&[Bounds]>, _: f64) -> Vec<Inequality> {
        let (q, z) = (self.flow.within(node), self.gross.within(node));
        let reach = Reach {
            flow: q,
            head: z,
            supply: z.max,
            resistance: 0.,
        };
        let power = |q: f64, z: f64| self.surface.power(q, z, f64::INFINITY);
        let slope = |range: Bounds, at: &dyn Fn(f64) -> f64| {
            let width = range.max - range.min;
            let slope = (at(range.max) - at(range.min)) / width;
            if slope.is_finite() { slope } else { 0. }
        };
        let corners = [(q.min, z.min), (q.max, z.max)];
        let planes = corners.into_iter().filter_map(|(flow, head)| {
            let per_flow = slope(q, &|q| power(q, head));
            let per_head = slope(z, &|z| power(flow, z));
            let on = self.surface.below(&reach, [per_flow, per_head])?;
            let idle = (per_head * z.min).max(per_head * z.max);
            let mut plane = self.flow.form.clone().scaled(per_flow);
            plane.add_scaled(&self.gross.form, per_head);
            let terms = plane.coefficients.iter();
            let terms = terms.map(|(&i, &a)| (column_id(i), a / self.power_scale));
            let choice = [(self.on, (on + idle) / self.power_scale), (self.power, -1.)];
            let size = idle.abs() + plane.constant.abs();
            Some(Inequality {
                terms: terms.chain(choice).collect(),
                upper: (idle - plane.constant + ROUNDING * size) / self.power_scale,
            })
        });
        planes.collect()
    }

    fn columns(&self) -> Vec<usize> {
        let forms = [&self.flow.form, &self.gross.form].into_iter();
        let columns = forms.flat_map(|form| form.coefficients.keys().copied());
        columns.collect()
    }
}
