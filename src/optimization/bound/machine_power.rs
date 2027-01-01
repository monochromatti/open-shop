//! The power of a machine, held on one side by planes in its discharge and head.
//!
//! Pumping costs the more the less a bound knows of it, and so does generation at
//! negative prices or below a limit on power. Reserves need the power that a unit could
//! give, or still has to give, at another discharge. The discharge `q` and the head `z`
//! between the levels on both sides of the machine give its power `P(q, z)`. A plane below
//! it (surface.rs) and the greatest `b z` over all heads give, for a machine that may be off,
//!
//! ```text
//!   P ≥ a q + b z + c · on − (1 − on) max b z
//! ```
//!
//! For a product `q z` the closest planes are parallel to the edges that meet at its
//! least and at its greatest corner (McCormick). Here we take the same two pairs of edges.
//!
//! Above, surface.rs gives the lowest `P ≤ α q z + a q + c` at a point, with `α ≥ 0`. The
//! product lies below the planes through the edges that meet at the two other corners
//! `(q₀, z₀)`,
//!
//! ```text
//!   q z ≤ z₀ q + q₀ z − q₀ z₀
//! ```
//!
//! which gives planes of the same form, with `≤` and the least `b z`.

use super::{
    cuts::Inequality,
    local::{Argument, Law, Side, column_id},
    surface::{PowerSurface, Reach},
};
use crate::Bounds;
use crate::numerics::{
    VariableForm,
    accuracy::{PHYSICAL, ROUNDING},
};
use oximo::expr::VarId;
use std::sync::Arc;

/// Power of one machine in one step, on one side of `P(q, z)` while it runs.
pub(super) struct MachinePower {
    pub surface: Arc<PowerSurface>,
    /// Power, MW, zero while the machine is off.
    pub power: VariableForm,
    pub on: VarId,
    /// Discharge, m³/s, with its range while the machine runs.
    pub flow: Argument,
    /// Head between the levels on both sides, positive in the direction of the machine.
    pub gross: Argument,
    /// Unit of the rows, MW, which is at least the most power of the unit.
    pub power_scale: f64,
    /// Most income from an error of one unit of the rows, in currency.
    pub worth: f64,
}

impl Law for MachinePower {
    fn excess(&self, point: &[f64]) -> f64 {
        let on = point[self.on.index()];
        if on < PHYSICAL {
            return 0.;
        }
        let (flow, gross) = (self.flow.range, self.gross.range);
        let q = (self.flow.form.value(point) / on).clamp(flow.min, flow.max);
        let z = self.gross.form.value(point).clamp(gross.min, gross.max);
        let power = on * self.surface.power(q, z, self.limit());
        self.surface.side().sign() * (power - self.power.value(point)) / self.power_scale
    }

    fn worth_at(&self, _: &[f64]) -> f64 {
        self.worth
    }

    /// None, as the power envelopes of the master hold from the start.
    fn initial(&self, _: f64) -> Vec<Inequality> {
        vec![]
    }

    fn rows(&self, point: &[f64], node: Option<&[Bounds]>, tolerance: f64) -> Vec<Inequality> {
        let (q, z) = (self.flow.within(node), self.gross.within(node));
        let reach = Reach {
            flow: q,
            head: z,
            supply: z.max,
            resistance: 0.,
        };
        let planes = match self.surface.side() {
            Side::Above => self.planes_below(&reach),
            Side::Below => {
                let on = point[self.on.index()].max(PHYSICAL);
                let flow = (self.flow.form.value(point) / on).clamp(q.min, q.max);
                let head = self.gross.form.value(point).clamp(z.min, z.max);
                self.planes_above(&reach, [flow, head], tolerance * self.power_scale)
            }
        };
        // Both sides times the sign of the side: `plane − power ≤ 0`.
        let (sign, scale) = (self.surface.side().sign(), self.power_scale);
        let rows = planes.into_iter().map(|[per_flow, per_head, on]| {
            let idle = (sign * per_head * z.min).max(sign * per_head * z.max);
            let mut row = self.flow.form.clone().scaled(sign * per_flow);
            row.add_scaled(&self.gross.form, sign * per_head);
            row.add_scaled(&self.power, -sign);
            let terms = row.coefficients.iter();
            let terms = terms.map(|(&i, &a)| (column_id(i), a / scale));
            let choice = (self.on, (sign * on + idle) / scale);
            let size = idle.abs() + row.constant.abs();
            Inequality {
                terms: terms.chain([choice]).collect(),
                upper: (idle - row.constant + ROUNDING * size) / scale,
            }
        });
        rows.collect()
    }

    fn columns(&self) -> Vec<usize> {
        let forms = [&self.flow.form, &self.gross.form].into_iter();
        let columns = forms.flat_map(|form| form.coefficients.keys().copied());
        columns.collect()
    }
}

/// The slopes `a`, `b` and the constant `c` of planes `a q + b z + c`.
type Planes = Vec<[f64; 3]>;

impl MachinePower {
    fn planes_below(&self, reach: &Reach) -> Planes {
        let (q, z) = (reach.flow, reach.head);
        let power = |q: f64, z: f64| self.surface.power(q, z, f64::INFINITY);
        let slope = |range: Bounds, at: &dyn Fn(f64) -> f64| {
            let width = range.max - range.min;
            let slope = (at(range.max) - at(range.min)) / width;
            if slope.is_finite() { slope } else { 0. }
        };
        let corners = [(q.min, z.min), (q.max, z.max)].into_iter();
        let planes = corners.filter_map(|(flow, head)| {
            let per_flow = slope(q, &|q| power(q, head));
            let per_head = slope(z, &|z| power(flow, z));
            let on = self.surface.below(reach, [per_flow, per_head])?;
            Some([per_flow, per_head, on])
        });
        planes.collect()
    }

    fn planes_above(&self, reach: &Reach, point: [f64; 2], tolerance: f64) -> Planes {
        let (q, z) = (reach.flow, reach.head);
        let touching = (self.surface).touching(reach, self.limit(), point, tolerance);
        let planes = touching.into_iter().flat_map(|plane| {
            [(q.min, z.max), (q.max, z.min)].map(|(q, z)| {
                let per_head = plane.energy * q;
                [
                    plane.flow + plane.energy * z,
                    per_head,
                    plane.on - per_head * z,
                ]
            })
        });
        planes.collect()
    }

    /// Most power that counts, MW.
    fn limit(&self) -> f64 {
        match self.surface.side() {
            Side::Above => f64::INFINITY,
            Side::Below => self.power_scale,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Unit;

    /// Columns: discharge, head, power and state. The planes hold for a machine that is off
    /// and at every discharge and head within the ranges, and meet the power as these shrink.
    #[test]
    fn planes_enclose_the_power_and_meet_it() {
        let unit: Unit = serde_json::from_value(serde_json::json!({
            "name": "G", "plant": "P", "flow": {"min": 8., "max": 30.},
            "power": {"min": 0., "max": 40.}, "head": {"min": 60., "max": 130.},
            "loss_factor": 0.004,
            "efficiency": {"kind": "quadratic", "peak": 0.92, "best_flow": 20.,
                "flow_curvature": 0.0006, "best_head": 95., "head_curvature": 0.00002}
        }))
        .unwrap();
        let heads = Bounds::new(60., 130.);
        let column = |i: usize, range: Bounds| Argument {
            form: VariableForm::variable(i, 1.),
            range,
        };
        for side in [Side::Below, Side::Above] {
            let surface = Arc::new(PowerSurface::new(&unit, unit.flow, heads, side));
            let law = MachinePower {
                surface: Arc::clone(&surface),
                power: VariableForm::variable(2, 1.),
                on: column_id(3),
                flow: column(0, unit.flow),
                gross: column(1, Bounds::new(70., 128.)),
                power_scale: 40.,
                worth: 1.,
            };
            let at = |q: f64, z: f64| vec![q, z, surface.power(q, z, 40.), 1.];
            for (q, z) in [(9.3, 85.), (15.1, 101.7), (22., 100.), (28.4, 115.)] {
                let mut gaps = vec![];
                for width in [1., 0.1, 0.01] {
                    let around = |x: f64| Bounds::new(x - width, x + width);
                    let ranges = [around(q), around(z)];
                    let rows = law.rows(&at(q, z), Some(&ranges), 0.);
                    let excess = |x: &[f64]| {
                        let rows = rows.iter().map(|row| row.excess(|v| x[v.index()]));
                        rows.fold(f64::NEG_INFINITY, f64::max)
                    };
                    for (i, k) in (0..=6).flat_map(|i| (0..=6).map(move |k| (i, k))) {
                        let within = |range: Bounds, i: i32| {
                            range.min + (range.max - range.min) * f64::from(i) / 6.
                        };
                        let [flow, head] = [within(ranges[0], i), within(ranges[1], k)];
                        assert!(excess(&at(flow, head)) <= 1e-9, "{side:?} {flow} {head}");
                        assert!(excess(&[0., head, 0., 0.]) <= 1e-9, "{side:?} off {head}");
                    }
                    gaps.push(-excess(&at(q, z)));
                }
                // As the square of the width, down to the tolerance of the planes.
                assert!(gaps[1] < gaps[0] / 20. + 1e-6, "{side:?} {q} {z}: {gaps:?}");
                assert!(gaps[2] < 1e-5, "{side:?} {q} {z}: {gaps:?}");
            }
        }
    }
}
