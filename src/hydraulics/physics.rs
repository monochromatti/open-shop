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

/// `E_a − E_b` with `E = max(H, z)`, and the weir flows `W = C [H − z]₊^{3/2}`
/// that the two mouths admit, `None` without a mouth.
fn mouths<D: num_dual::DualNum<Primitive = f64> + Copy>(
    tunnel: &crate::Tunnel,
    ha: D,
    hb: D,
) -> (D, Option<D>, Option<D>) {
    let acting = |h: D, mouth: Option<crate::TunnelMouth>| match mouth {
        Some(m) if h.re() < m.elevation => D::from(m.elevation),
        _ => h,
    };
    let weir = |h: D, m: crate::TunnelMouth| {
        let depth = h - m.elevation;
        if depth.re() > 0. {
            depth * depth.sqrt() * m.weir_coefficient
        } else {
            D::from(0.)
        }
    };
    let (a, b) = (tunnel.source_mouth, tunnel.target_mouth);
    (
        acting(ha, a) - acting(hb, b),
        a.map(|m| weir(ha, m)),
        b.map(|m| weir(hb, m)),
    )
}

/// `x` within `[low, high]`, where either limit can be absent.
fn clamp<D: num_dual::DualNum<Primitive = f64> + Copy>(x: D, low: Option<D>, high: Option<D>) -> D {
    let x = high.filter(|h| x.re() > h.re()).unwrap_or(x);
    low.filter(|l| x.re() < l.re()).unwrap_or(x)
}

/// Signed driving head `D` of a tunnel with optional mouths: an open tunnel
/// satisfies `R Q|Q| = D`. Each end acts at `E = max(H, z)`; a supplying mouth
/// limits inflow through its inlet weir `W`, so
/// `D = clamp(E_a − E_b, −R W_b², R W_a²)`. Without mouths `D = H_a − H_b`.
pub(crate) fn mouth_drive<D: num_dual::DualNum<Primitive = f64> + Copy>(
    tunnel: &crate::Tunnel,
    resistance: f64,
    ha: D,
    hb: D,
) -> D {
    let (drop, wa, wb) = mouths(tunnel, ha, hb);
    let loss = |w: D| w * w * resistance;
    clamp(drop, wb.map(|w| -loss(w)), wa.map(loss))
}

/// Residual of an open tunnel at flow `Q`, in metres:
///
/// ```text
///   r = clamp(E_a − E_b − R Q|Q|,  κ (−W_b − Q),  κ (W_a − Q)),   κ = R max(C, 1)
/// ```
///
/// with the capacity `C`. It is zero for the same flows as `D − R Q|Q|`. That
/// form is quadratic in the flow, so a small error in head lets water leak
/// through a dry mouth. Here the residual of a flow limited by a mouth is
/// proportional to the error in flow.
pub(crate) fn tunnel_residual<D: num_dual::DualNum<Primitive = f64> + Copy>(
    tunnel: &crate::Tunnel,
    resistance: f64,
    ha: D,
    hb: D,
    flow: D,
) -> D {
    let (drop, wa, wb) = mouths(tunnel, ha, hb);
    let loss = flow * flow * (resistance * flow.re().signum());
    let scale = resistance * tunnel.capacity.max(1.);
    clamp(
        drop - loss,
        wb.map(|w| (-w - flow) * scale),
        wa.map(|w| (w - flow) * scale),
    )
}
