//! Greatest flow through a tunnel with exposed mouths, as rows of the linear
//! master.
//!
//! An end with its mouth at elevation `z` acts at `E = max(h, z)`, and a
//! supplying mouth admits at most `W(h) = C [h − z]₊^{3/2}`. In the direction
//! `a → b`, through the widest opening:
//!
//! ```text
//!   Q ≤ √([D]₊ / R),    D = E_a − E_b ≤ Ê_a − h_b   and   D ≤ Ê_a − z_b
//!   Q ≤ W(h_a)
//! ```
//!
//! with `Ê_a ≥ E_a` linear in `h_a`. Both hold in either flow regime: the
//! right sides are nonnegative, and `Q ≤ 0` when water runs from `b` to `a`.
//! The tangent of `√(D / R)` at `d` is zero at `D = −d`:
//!
//! ```text
//!   √([D]₊ / R) ≤ (D + d) / (2 √(R d))          for D ≥ −d
//! ```
//!
//! so it bounds the flow on a range of `D` whose least value is at least `−d`.

use crate::{Bounds, TunnelMouth};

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

/// Lines above `√([D]₊ / R)` on the range `drop` with a positive end.
pub(super) fn friction_lines(drop: Bounds, resistance: f64) -> Vec<Line> {
    let mut touch = drop.min.abs().max(FIRST * drop.max);
    if drop.min < 0. && touch >= drop.max {
        // No tangent touches the curve on this range: take the chord.
        return vec![Line {
            slope: (drop.max / resistance).sqrt() / (drop.max - drop.min),
            root: drop.min,
        }];
    }
    let mut lines = Vec::new();
    loop {
        touch = touch.min(drop.max);
        lines.push(Line {
            slope: 0.5 / (resistance * touch).sqrt(),
            root: -touch,
        });
        if touch >= drop.max {
            return lines;
        }
        touch *= RATIO;
    }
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
        let resistance = 0.02;
        for (source_mouth, target_mouth) in [
            (None, mouth(4., 3.)),
            (mouth(5., 3.), None),
            (mouth(3., 8.), mouth(6., 0.5)),
        ] {
            let mut tunnel = Tunnel::new("Link", "A", "B", 100., resistance);
            (tunnel.source_mouth, tunnel.target_mouth) = (source_mouth, target_mouth);
            for (a, b) in [
                (Bounds::new(0., 10.), Bounds::new(0., 9.)),
                (Bounds::new(6.5, 7.), Bounds::new(1., 3.)),
                (Bounds::new(4., 6.), Bounds::new(5.9, 9.)),
            ] {
                let acting = acting_head(a, source_mouth);
                let highest = acting.value + acting.slope * (a.max - a.min);
                let ends = [
                    Some(b),
                    target_mouth.map(|m| Bounds::new(m.elevation, m.elevation)),
                ];
                for (i, k) in (0..=20).flat_map(|i| (0..=20).map(move |k| (i, k))) {
                    let ha = a.min + (a.max - a.min) * f64::from(i) / 20.;
                    let hb = b.min + (b.max - b.min) * f64::from(k) / 20.;
                    let drive: f64 = mouth_drive(&tunnel, resistance, ha, hb);
                    let flow = drive.signum() * (drive.abs() / resistance).sqrt();
                    let ea = acting.value + acting.slope * (ha - a.min);
                    for (end, low) in ends
                        .iter()
                        .zip([hb, target_mouth.map_or(0., |m| m.elevation)])
                    {
                        let Some(end) = end else { continue };
                        let drop =
                            Bounds::new(acting.value.min(highest) - end.max, highest - end.min);
                        if drop.max <= 0. {
                            assert!(flow <= 1e-9);
                            continue;
                        }
                        for line in friction_lines(drop, resistance) {
                            let most = line.slope * (ea - low - line.root);
                            assert!(flow <= most + 1e-9, "{flow} {most} {ha} {hb}");
                        }
                    }
                    if let Some(m) = source_mouth {
                        let weir = weir_flow(a, m);
                        assert!(flow <= weir.value + weir.slope * (ha - a.min) + 1e-9);
                    }
                }
            }
        }
    }

    #[test]
    fn tangents_stay_close_to_the_friction_law() {
        let lines = friction_lines(Bounds::new(0.02, 1.), 0.1);
        for i in 2..=100 {
            let drop = f64::from(i) / 100.;
            let least = lines.iter().map(|l| l.slope * (drop - l.root));
            let flow = (drop / 0.1_f64).sqrt();
            let least = least.fold(f64::INFINITY, f64::min);
            assert!((flow - 1e-12..=1.0052 * flow).contains(&least));
        }
    }
}
