//! A quantity of a running machine, held on one side of a surface over discharge and head.
//!
//! The discharge `q` and the head `z` between the levels on both sides of a machine give
//! its power and, for some, the limits on `q` itself. With a plane on one side of such a
//! surface and the greatest `b z` over all heads, a machine that may be off obeys
//!
//! ```text
//!   y ≥ a q + b z + c · on − (1 − on) max b z
//! ```
//!
//! and with a plane on the other side the same with `≤` and `min`. The surfaces are the
//! power (surface.rs) and the limits on discharge (discharge.rs).

use super::{
    cuts::Inequality,
    local::{Argument, Law, Side, column_id},
};
use crate::Bounds;
use crate::numerics::{
    VariableForm,
    accuracy::{PHYSICAL, ROUNDING},
};
use oximo::expr::VarId;
use std::sync::Arc;

/// A plane `a q + b z + c`.
pub(super) type Plane = [f64; 3];

/// A function of discharge and head, with planes on one side of it.
pub(super) trait Surface: Send + Sync {
    /// The side of the surface on which the quantity is held and the planes lie.
    fn side(&self) -> Side;

    fn value(&self, flow: f64, head: f64) -> f64;

    /// Planes over ranges of discharge and head, close to the surface at a point to within
    /// `tolerance`.
    fn planes(&self, ranges: [Bounds; 2], point: [f64; 2], tolerance: f64) -> Vec<Plane>;
}

/// A quantity of one machine in one step, on one side of a surface while it runs.
pub(super) struct Running {
    pub surface: Arc<dyn Surface>,
    /// Zero while the machine is off.
    pub quantity: VariableForm,
    pub on: VarId,
    /// Discharge, m³/s, with its range while the machine runs.
    pub flow: Argument,
    /// Head between the levels on both sides, positive in the direction of the machine.
    pub gross: Argument,
    /// Unit of the quantity in the rows.
    pub scale: f64,
    /// Most income from an error of one unit of the rows, in currency.
    pub worth: f64,
}

impl Law for Running {
    fn excess(&self, point: &[f64]) -> f64 {
        let on = point[self.on.index()];
        if on < PHYSICAL {
            return 0.;
        }
        let (flow, gross) = (self.flow.range, self.gross.range);
        let q = (self.flow.form.value(point) / on).clamp(flow.min, flow.max);
        let z = self.gross.form.value(point).clamp(gross.min, gross.max);
        let held = on * self.surface.value(q, z);
        self.surface.side().sign() * (held - self.quantity.value(point)) / self.scale
    }

    fn worth_at(&self, _: &[f64]) -> f64 {
        self.worth
    }

    /// None, as the envelopes of the master hold from the start.
    fn initial(&self, _: f64) -> Vec<Inequality> {
        vec![]
    }

    fn rows(&self, point: &[f64], node: Option<&[Bounds]>, tolerance: f64) -> Vec<Inequality> {
        let (q, z) = (self.flow.within(node), self.gross.within(node));
        let on = point[self.on.index()].max(PHYSICAL);
        let flow = (self.flow.form.value(point) / on).clamp(q.min, q.max);
        let head = self.gross.form.value(point).clamp(z.min, z.max);
        let tolerance = tolerance.max(PHYSICAL) * self.scale;
        let planes = self.surface.planes([q, z], [flow, head], tolerance);
        // Both sides times the sign of the side: `plane − quantity ≤ 0`.
        let (sign, scale) = (self.surface.side().sign(), self.scale);
        let rows = planes.into_iter().map(|[per_flow, per_head, on]| {
            let idle = (sign * per_head * z.min).max(sign * per_head * z.max);
            let mut row = self.flow.form.clone().scaled(sign * per_flow);
            row.add_scaled(&self.gross.form, sign * per_head);
            row.add_scaled(&self.quantity, -sign);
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

#[cfg(test)]
mod tests {
    use super::super::{discharge::DischargeLimit, surface::PowerSurface};
    use super::*;
    use crate::{TableCurve, Unit, UnitMode};

    /// Columns: discharge, head, power and state. The planes hold for a machine that is off
    /// and at every discharge and head within the ranges, and meet the surface as these shrink.
    #[test]
    fn planes_enclose_a_surface_and_meet_it() {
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
        let motor = TableCurve::new(vec![0., 10., 60.], vec![0.93, 0.97, 0.98]).unwrap();
        let mut pump = unit.clone();
        pump.mode = UnitMode::Pump;
        pump.electrical_efficiency = motor.into();
        pump.power.max = 60.;
        // A limit that bends at two heads, for a turbine and for a pump.
        let bent = vec![(60., 22.), (80., 27.), (105., 30.), (130., 26.)];
        let surfaces = [Side::Below, Side::Above].into_iter().flat_map(|side| {
            let limit = |loss: f64| DischargeLimit {
                limit: bent.clone(),
                loss,
                side,
            };
            let power = |unit: &Unit| PowerSurface::new(unit, unit.flow, heads, side);
            let surfaces: [Arc<dyn Surface>; 4] = [
                Arc::new(power(&unit)),
                Arc::new(power(&pump)),
                Arc::new(limit(0.004)),
                Arc::new(limit(-0.004)),
            ];
            surfaces
        });
        for surface in surfaces {
            let side = surface.side();
            let law = Running {
                surface: Arc::clone(&surface),
                quantity: VariableForm::variable(2, 1.),
                on: column_id(3),
                flow: column(0, unit.flow),
                gross: column(1, Bounds::new(70., 128.)),
                scale: 40.,
                worth: 1.,
            };
            let at = |q: f64, z: f64| vec![q, z, surface.value(q, z), 1.];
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
