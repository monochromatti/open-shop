//! Limits on the discharge of a machine that depend on its head.
//!
//! A pump of fixed speed lifts the discharge `Q(n)` that belongs to its net head `n`, and
//! the table of a turbine can have a least and a greatest discharge for each head. These
//! are straight between given heads. With the head `z` between the levels on both sides
//! and the loss `k q²` in the waterway of the unit, `n = z − k q²` (`k < 0` for a pump).
//! For any slope `a` and the greatest `c` of `Q(n) − a n`, which lies at a given head or at
//! an end,
//!
//! ```text
//!   Q(n) ≤ a n + c = a z − a k q² + c
//! ```
//!
//! Where `−a k q²` is convex its chord lies above it, otherwise its tangent. Below `Q` the
//! same holds with both reversed.

use super::{
    local::Side,
    machine::{Plane, Surface},
};
use crate::numerics::accuracy::ROUNDING;
use crate::{Bounds, Efficiency, Unit};

/// The least or the greatest discharge at each head.
pub(super) struct DischargeLimit {
    /// Rising net heads, each with its discharge. The first and last pieces go on beyond.
    pub limit: Vec<(f64, f64)>,
    /// `k` in the net head `n = z − k q²`.
    pub loss: f64,
    pub side: Side,
}

impl DischargeLimit {
    /// The limits of a unit that depend on its head.
    pub fn of(unit: &Unit) -> Vec<Self> {
        let limits: Vec<(Side, Vec<(f64, f64)>)> =
            match (&unit.pump_characteristic, &unit.efficiency) {
                (Some(pump), _) => {
                    let heads = pump.heads().iter();
                    let limit: Vec<_> = heads.map(|&n| (n, pump.trial_discharge(n))).collect();
                    vec![(Side::Below, limit.clone()), (Side::Above, limit)]
                }
                (None, Efficiency::Table(table)) => {
                    let heads = table.heads().iter().zip(table.flow_envelopes());
                    let (most, least) = heads.map(|(&n, q)| ((n, q.max), (n, q.min))).unzip();
                    vec![(Side::Below, most), (Side::Above, least)]
                }
                _ => vec![],
            };
        let varies = |limit: &[(f64, f64)]| limit.windows(2).any(|w| w[0].1 != w[1].1);
        let limits = limits.into_iter().filter(|(_, limit)| varies(limit));
        let loss = unit.loss_factor * unit.mode.power_sign();
        limits
            .map(|(side, limit)| Self { limit, loss, side })
            .collect()
    }

    /// The piece at a net head: a point of it and its slope.
    fn piece(&self, n: f64) -> [f64; 3] {
        let after = self.limit.partition_point(|&(knot, _)| knot <= n);
        let i = after.saturating_sub(1).min(self.limit.len() - 2);
        let ((n0, q0), (n1, q1)) = (self.limit[i], self.limit[i + 1]);
        [n0, q0, (q1 - q0) / (n1 - n0)]
    }

    fn at(&self, n: f64) -> f64 {
        let [knot, flow, slope] = self.piece(n);
        flow + slope * (n - knot)
    }
}

impl Surface for DischargeLimit {
    fn side(&self) -> Side {
        self.side
    }

    fn value(&self, flow: f64, head: f64) -> f64 {
        self.at(head - self.loss * flow * flow)
    }

    fn planes(&self, [q, z]: [Bounds; 2], [flow, head]: [f64; 2], _: f64) -> Vec<Plane> {
        let sign = self.side.sign();
        let [a, b] = [q.min, q.max].map(|q| self.loss * q * q);
        let n = Bounds::new(z.min - a.max(b), z.max - a.min(b));
        let knots = self.limit.iter().map(|&(knot, _)| knot);
        let knots: Vec<_> = knots
            .filter(|&knot| n.min < knot && knot < n.max)
            .chain([n.min, n.max])
            .collect();
        let [_, _, piece] = self.piece(head - self.loss * flow * flow);
        let chord = (self.at(n.max) - self.at(n.min)) / (n.max - n.min);
        let slopes = [chord, piece].into_iter().filter(|a| a.is_finite());
        let planes = slopes.map(|slope| {
            let differences = knots.iter().map(|&n| sign * (self.at(n) - slope * n));
            let least = differences.fold(f64::INFINITY, f64::min);
            let size = self.at(n.min).abs() + (slope * n.max).abs();
            // The line on the same side of `square q²`.
            let square = -slope * self.loss;
            let (per_flow, constant) = if sign * square < 0. {
                (square * (q.min + q.max), -square * q.min * q.max)
            } else {
                (2. * square * flow, -square * flow * flow)
            };
            [per_flow, slope, constant + sign * (least - ROUNDING * size)]
        });
        planes.collect()
    }
}
