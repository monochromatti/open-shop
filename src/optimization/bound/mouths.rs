//! Greatest flow through a tunnel with exposed mouths, as rows of the linear
//! master.
//!
//! An end with its mouth at elevation `z` acts at `E = max(h, z)`, and a
//! supplying mouth admits at most `W(h) = C [h − z]₊^{3/2}`. In the direction
//! `a → b`, with the resistance `R` of the gate position:
//!
//! ```text
//!   Q ≤ √(D / R)                          D = E_a − E_b ≥ 0
//!   Q ≤ W(h_a)
//!   Q = −min(√(−D / R), W(h_b))           D < 0
//! ```
//!
//! Let `Ê_a ≥ E_a` be linear in `h_a`, with least value `Ê_min`, and
//! `x = Ê_a − h_b ≥ D`. At `x < 0` the supplying head is
//! `h_b = Ê_a − x ≥ Ê_min − x`. The gate can give any resistance between `R⁻`
//! and `R⁺`, and a closed gate has `R⁺ = ∞`. The flow is then at most
//!
//! ```text
//!   F(x) = √(x / R⁻)                                   x ≥ 0
//!   F(x) = −min(√(−x / R⁺), W(Ê_min − x))              x < 0
//! ```
//!
//! `F` increases with `x`. A line above it is a tangent of `√(x / R⁻)` at some
//! `d`, which is `(x + d) / (2 √(R⁻ d))`, or passes through the end of the
//! curve. The steeper the line, the more flow it returns at `x < 0`; the first
//! line is the steepest that stays above `F`.
//!
//! The same holds for `x = Ê_a − z_b`, but the mouth at `b` may then be dry, so
//! that `F(x) = 0` at `x < 0`.

use crate::{Bounds, TunnelMouth, numerics::accuracy::LINEAR};

/// Adjacent tangents overstate the flow between them by 0.5% at most.
const RATIO: f64 = 1.5;
/// Tangents start at this share of the largest drop.
const FIRST: f64 = 0.01;

/// `y = slope (x − root)`.
#[derive(Clone, Copy, Debug)]
pub(super) struct Line {
    pub slope: f64,
    pub root: f64,
}

impl Line {
    fn at(self, x: f64) -> f64 {
        self.slope * (x - self.root)
    }
}

/// What limits the reversed flow at a drop `x < 0`, besides friction.
#[derive(Clone, Copy, Debug)]
pub(super) enum Return {
    /// The far end has no mouth.
    Free,
    /// The mouth of the far end is under at least `depth − x` of water.
    Weir { depth: f64, coefficient: f64 },
    /// The far mouth can be dry.
    Dry,
}

impl Return {
    /// Whether `line`, positive at zero, is above `F` from `least` to zero,
    /// with the greatest resistance.
    fn is_below(self, line: Line, least: f64, resistance: f64) -> bool {
        // −√(−x / R) is convex, so its ends decide.
        let friction = line.at(least) >= -(-least / resistance).sqrt();
        match self {
            Self::Free => friction,
            Self::Dry => line.at(least) >= 0.,
            Self::Weir { depth, coefficient } => {
                // −C u^{3/2} − line(depth − u) is concave in the depth `u` and
                // greatest where 1.5 C √u equals the slope.
                let most = depth - least;
                let u = (line.slope / (1.5 * coefficient)).powi(2);
                let u = u.max(depth).min(most).max(0.);
                let x = (depth - u).max(least);
                friction && line.at(x) >= -coefficient * u.powf(1.5)
            }
        }
    }
}

/// Lines above the greatest flow `F` on the range `drop` with a positive end.
pub(super) fn friction_lines(drop: Bounds, resistance: Bounds, back: Return) -> Vec<Line> {
    let Bounds {
        min: resistance,
        max: greatest,
    } = resistance;
    let tangent = |touch: f64| Line {
        slope: 0.5 / (resistance * touch).sqrt(),
        root: -touch,
    };
    let last = tangent(drop.max);
    // A line less steep than the last tangent passes through the end instead.
    let line = |slope: f64| {
        if slope >= last.slope {
            tangent(0.25 / (resistance * slope * slope))
        } else {
            Line {
                slope,
                root: drop.max - (drop.max / resistance).sqrt() / slope,
            }
        }
    };
    let mut slope = tangent(FIRST * drop.max).slope;
    if drop.min < 0. {
        // A line that is zero at the least drop is above `F` in every case.
        let mut above = if -drop.min < drop.max {
            tangent(-drop.min).slope
        } else {
            (drop.max / resistance).sqrt() / (drop.max - drop.min)
        };
        if above < slope {
            while slope - above > LINEAR * slope {
                let middle = 0.5 * (above + slope);
                if back.is_below(line(middle), drop.min, greatest) {
                    above = middle;
                } else {
                    slope = middle;
                }
            }
            slope = above;
        }
    }
    let mut lines = vec![line(slope)];
    let mut touch = 0.25 / (resistance * slope * slope);
    while touch < drop.max {
        touch = (RATIO * touch).min(drop.max);
        lines.push(tangent(touch));
    }
    lines
}

/// The line `value + slope (h − h_min)` through the ends of a convex function
/// on a range of heads, and so above it.
pub(super) struct Chord {
    pub value: f64,
    pub slope: f64,
}

fn chord(range: Bounds, f: impl Fn(f64) -> f64) -> Chord {
    let (value, last) = (f(range.min), f(range.max));
    let width = range.max - range.min;
    Chord {
        value,
        slope: if width > 0. {
            (last - value) / width
        } else {
            0.
        },
    }
}

/// Line above the acting head `max(h, z)`.
pub(super) fn acting_head(range: Bounds, mouth: Option<TunnelMouth>) -> Chord {
    chord(range, |h| mouth.map_or(h, |m| h.max(m.elevation)))
}

/// Line above the flow that an inlet weir admits.
pub(super) fn weir_flow(range: Bounds, mouth: TunnelMouth) -> Chord {
    chord(range, |h| {
        mouth.weir_coefficient * (h - mouth.elevation).max(0.).powf(1.5)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Tunnel, hydraulics::physics::mouth_drive};

    #[test]
    fn no_flow_through_a_tunnel_with_mouths_exceeds_its_lines() {
        let mouth = |elevation, weir_coefficient| {
            Some(TunnelMouth {
                elevation,
                weir_coefficient,
            })
        };
        let (least, greatest) = (0.02, 0.08);
        let gates = [
            Bounds::new(least, least),
            Bounds::new(least, greatest),
            Bounds::new(least, f64::INFINITY),
        ];
        for (source_mouth, target_mouth) in [
            (None, mouth(4., 3.)),
            (mouth(5., 3.), None),
            (mouth(3., 8.), mouth(6., 0.5)),
        ] {
            let mut tunnel = Tunnel::new("Link", "A", "B", 100., least);
            (tunnel.source_mouth, tunnel.target_mouth) = (source_mouth, target_mouth);
            for (a, b) in [
                (Bounds::new(0., 10.), Bounds::new(0., 9.)),
                (Bounds::new(6.5, 7.), Bounds::new(1., 3.)),
                (Bounds::new(4., 6.), Bounds::new(5.9, 9.)),
            ] {
                let acting = acting_head(a, source_mouth);
                let highest = acting.value + acting.slope * (a.max - a.min);
                let back = target_mouth.map_or(Return::Free, |m| Return::Weir {
                    depth: acting.value - m.elevation,
                    coefficient: m.weir_coefficient,
                });
                let dry = |m: TunnelMouth| (Bounds::new(m.elevation, m.elevation), Return::Dry);
                let ends = [Some((b, back)), target_mouth.map(dry)];
                for (i, k) in (0..=20).flat_map(|i| (0..=20).map(move |k| (i, k))) {
                    let ha = a.min + (a.max - a.min) * f64::from(i) / 20.;
                    let hb = b.min + (b.max - b.min) * f64::from(k) / 20.;
                    let flow = |resistance: f64| {
                        if resistance.is_infinite() {
                            return 0.;
                        }
                        let drive: f64 = mouth_drive(&tunnel, resistance, ha, hb);
                        drive.signum() * (drive.abs() / resistance).sqrt()
                    };
                    let ea = acting.value + acting.slope * (ha - a.min);
                    let lows = [hb, target_mouth.map_or(0., |m| m.elevation)];
                    for (end, low) in ends.iter().zip(lows) {
                        let Some((end, back)) = end else { continue };
                        let drop = Bounds::new(acting.value - end.max, highest - end.min);
                        for gate in gates {
                            let flow = flow(gate.min).max(flow(gate.max));
                            if drop.max <= 0. {
                                assert!(flow <= 1e-9);
                                continue;
                            }
                            for line in friction_lines(drop, gate, *back) {
                                let most = line.at(ea - low);
                                assert!(flow <= most + 1e-9, "{flow} {most} {ha} {hb}");
                            }
                        }
                    }
                    if let Some(m) = source_mouth {
                        let weir = weir_flow(a, m);
                        assert!(flow(least) <= weir.value + weir.slope * (ha - a.min) + 1e-9);
                    }
                }
            }
        }
    }

    #[test]
    fn tangents_stay_close_to_the_friction_law() {
        let lines = friction_lines(Bounds::new(0.02, 1.), Bounds::new(0.1, 0.1), Return::Free);
        for i in 2..=100 {
            let drop = f64::from(i) / 100.;
            let least = lines.iter().map(|l| l.slope * (drop - l.root));
            let flow = (drop / 0.1_f64).sqrt();
            let least = least.fold(f64::INFINITY, f64::min);
            assert!((flow - 1e-12..=1.0052 * flow).contains(&least));
        }
    }

    #[test]
    fn water_must_run_back_to_a_much_lower_lake() {
        // Friction alone returns √(4 / 0.01) = 20 m³/s, the weir 0.5 · 6^1.5.
        let drop = Bounds::new(-4., 1.);
        let weir = |coefficient| Return::Weir {
            depth: 2.,
            coefficient,
        };
        for (greatest, back, flow) in [
            (0.01, Return::Free, -20.),
            (0.04, Return::Free, -10.),
            (f64::INFINITY, Return::Free, 0.),
            (0.01, weir(100.), -20.),
            (0.01, weir(0.5), -0.5 * 6_f64.powf(1.5)),
            (0.01, Return::Dry, 0.),
        ] {
            let lines = friction_lines(drop, Bounds::new(0.01, greatest), back);
            let least = lines.iter().map(|l| l.at(-4.));
            let least = least.fold(f64::INFINITY, f64::min);
            assert!((least - flow).abs() < 1e-6, "{back:?} {least}");
        }
    }
}
