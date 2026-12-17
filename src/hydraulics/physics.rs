//! Constitutive equations shared by numerical evaluation and equation assembly.
//! Scalar arithmetic permits ordinary values and automatic derivative expressions.
//! There is no solver state, graph preparation or I/O in these functions.

use std::ops::{Add, Mul, Sub};

pub(crate) trait Scalar:
    Copy
    + Add<Output = Self>
    + Mul<Output = Self>
    + Sub<f64, Output = Self>
    + Add<f64, Output = Self>
    + Mul<f64, Output = Self>
{
}
impl<T> Scalar for T where
    T: Copy
        + Add<Output = T>
        + Mul<Output = T>
        + Sub<f64, Output = T>
        + Add<f64, Output = T>
        + Mul<f64, Output = T>
{
}

pub(crate) fn polynomial_mean_level<T: Scalar>(
    reference_volume: f64,
    elevation: f64,
    slope: f64,
    curvature: f64,
    before: T,
    after: T,
) -> T {
    let a = before - reference_volume;
    let b = after - reference_volume;
    (a + b) * (slope / 2.) + (a * a + a * b + b * b) * (curvature / 3.) + elevation
}

pub(crate) fn quadratic_efficiency<T: Scalar>(
    peak: f64,
    best_flow: f64,
    flow_curvature: f64,
    best_head: f64,
    head_curvature: f64,
    flow: T,
    head: T,
) -> T {
    let dq = flow - best_flow;
    let dh = head - best_head;
    (dq * dq) * (-flow_curvature) + (dh * dh) * (-head_curvature) + peak
}

/// Invert the signed quadratic pressure loss over bounded endpoint heads.
pub(crate) fn tunnel_discharge_bounds(
    source: crate::Bounds,
    target: crate::Bounds,
    resistance: f64,
    capacity: crate::Bounds,
) -> crate::Bounds {
    // An ideal link (zero resistance) can carry any flow within capacity.
    if resistance == 0. {
        return capacity;
    }
    let flow = |drop: f64| {
        (drop.signum() * (drop.abs() / resistance).sqrt()).clamp(capacity.min, capacity.max)
    };
    crate::Bounds::new(flow(source.min - target.max), flow(source.max - target.min))
}

/// Signed driving head `D` of a tunnel with optional mouths: an open tunnel
/// satisfies `R Q|Q| = D`. Each end acts at `E = max(H, z)`; a supplying mouth
/// limits inflow through its inlet weir, so with `W = C [H − z]₊^{3/2}`
/// `D = clamp(E_a − E_b, −R W_b², R W_a²)`. Without mouths `D = H_a − H_b`.
pub(crate) fn mouth_drive<D: num_dual::DualNum<Primitive = f64> + Copy>(
    tunnel: &crate::Tunnel,
    resistance: f64,
    ha: D,
    hb: D,
) -> D {
    let (a, b) = (tunnel.source_mouth, tunnel.target_mouth);
    if a.is_none() && b.is_none() {
        return ha - hb;
    }
    let effective = |h: D, mouth: Option<crate::TunnelMouth>| match mouth {
        Some(m) if h.re() < m.elevation => D::from(m.elevation),
        _ => h,
    };
    // R W² = R C² [H − z]₊³, the head that drives the weir-limited flow.
    let weir = |h: D, m: crate::TunnelMouth| {
        let depth = h - m.elevation;
        if depth.re() > 0. {
            depth * depth * depth * (resistance * m.weir_coefficient * m.weir_coefficient)
        } else {
            D::from(0.)
        }
    };
    let mut drive = effective(ha, a) - effective(hb, b);
    if let Some(m) = a {
        let high = weir(ha, m);
        if drive.re() > high.re() {
            drive = high;
        }
    }
    if let Some(m) = b {
        let low = -weir(hb, m);
        if drive.re() < low.re() {
            drive = low;
        }
    }
    drive
}
