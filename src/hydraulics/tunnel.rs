//! Tunnel that may run partly full, with a gate partway along it.
//!
//! The floor is horizontal at elevation `z`, the sill. Friction resistance `R`
//! (s²/m⁵, flowing full) splits at the gate into `R₁ = λ R` on the source side
//! and `R₂ = (1 − λ) R` on the target side. `κ(d) ∈ [0, 1]` is the conveyance
//! at water depth `d` relative to flowing full: slowly varying flow loses head
//! at the rate `−dH/dx = (R/L) Q|Q| / κ²`. Integrating along a uniform tunnel,
//! without inertia, gives a law in the conveyance potential
//!
//! ```text
//!   Ψ(H) = ∫_z^H κ(h − z)² dh,    R Q|Q| = Ψ(H_a) − Ψ(H_b).
//! ```
//!
//! `Ψ` is zero below the sill and has slope 1 above the roof, so a submerged
//! tunnel obeys `R Q|Q| = H_a − H_b`. With levels `H₁, H₂` on the source and
//! target sides of the gate and its loss `G(b, H)` at the supplying level,
//!
//! ```text
//!   Ψ(H_a) − Ψ(H₁) = R₁ Q|Q|      H₁ = Ψ⁻¹(Ψ(H_a) − R₁ Q|Q|)
//!   Ψ(H₂) − Ψ(H_b) = R₂ Q|Q|      H₂ = Ψ⁻¹(Ψ(H_b) + R₂ Q|Q|)
//!   F(H_a, H_b, Q) = H₁ − H₂ − G(b, H_up) Q|Q| = 0,
//!   H_up = H₁ if Q ≥ 0, else H₂.
//! ```
//!
//! `H₁` falls and `H₂` rises with `Q`. Hence `F` strictly decreases in `Q`
//! where `Q² ∂G/∂H ≤ 1`, and heads and opening determine one discharge.
//! Input validation requires this up to capacity. At `Q = 0`, `F` is
//! `max(H_a, z) − max(H_b, z)`: a dry end supplies nothing.

use crate::{Bounds, Error, TableCurve, Tunnel};
use num_dual::{Dual64, DualNum};
use serde::{Deserialize, Serialize};

/// Least relative conveyance of a wet section. Below it `Ψ⁻¹` would become
/// arbitrarily steep. Flow at such shallow depths is slightly overstated; a
/// level at the sill still supplies nothing.
const CONVEYANCE_FLOOR: f64 = 1e-2;

/// Free water surface in a tunnel with a horizontal floor and one section.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(try_from = "FreeSurfaceData", into = "FreeSurfaceData")]
pub struct FreeSurface {
    sill: f64,
    conveyance: TableCurve,
    /// `(depth, κ, Ψ)` at the knots of the conveyance, floored.
    knots: Vec<(f64, f64, f64)>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct FreeSurfaceData {
    sill: f64,
    conveyance: TableCurve,
}
impl From<FreeSurface> for FreeSurfaceData {
    fn from(s: FreeSurface) -> Self {
        Self {
            sill: s.sill,
            conveyance: s.conveyance,
        }
    }
}
impl TryFrom<FreeSurfaceData> for FreeSurface {
    type Error = Error;
    fn try_from(d: FreeSurfaceData) -> Result<Self, Error> {
        Self::new(d.sill, d.conveyance)
    }
}

impl FreeSurface {
    /// `sill` is the highest elevation of the tunnel floor, m. `conveyance`
    /// maps water depth, from 0 m at the floor to the tunnel height, to the
    /// conveyance relative to flowing full. It is nondecreasing and ends at 1.
    pub fn new(sill: f64, conveyance: TableCurve) -> Result<Self, Error> {
        let (depth, value) = (conveyance.coordinates(), conveyance.values());
        if !sill.is_finite()
            || depth[0] != 0.
            || value[0] < 0.
            || value[value.len() - 1] != 1.
            || value.windows(2).any(|w| w[1] < w[0])
        {
            return Err(Error::Input(
                "a free surface needs a finite sill and a nonnegative, nondecreasing conveyance from depth 0 to 1 at the roof"
                    .into(),
            ));
        }
        let mut knots = vec![(0., value[0].max(CONVEYANCE_FLOOR), 0.)];
        let mut add = |d: f64, k: f64| {
            let &(d0, k0, p0) = knots.last().unwrap();
            // ∫κ² over a segment with linear κ.
            knots.push((d, k, p0 + (d - d0) * (k * k + k * k0 + k0 * k0) / 3.));
        };
        for (d, k) in depth.windows(2).zip(value.windows(2)) {
            if k[0] < CONVEYANCE_FLOOR && CONVEYANCE_FLOOR < k[1] {
                let share = (CONVEYANCE_FLOOR - k[0]) / (k[1] - k[0]);
                add(d[0] + share * (d[1] - d[0]), CONVEYANCE_FLOOR);
            }
            add(d[1], k[1].max(CONVEYANCE_FLOOR));
        }
        Ok(Self {
            sill,
            conveyance,
            knots,
        })
    }
    pub fn sill(&self) -> f64 {
        self.sill
    }
    pub fn conveyance(&self) -> &TableCurve {
        &self.conveyance
    }

    /// `Ψ(H)`, m.
    fn potential<D: DualNum<Primitive = f64> + Copy>(&self, level: D) -> D {
        let depth = level - self.sill;
        if depth.re() <= 0. {
            return D::from(0.);
        }
        let i = self.knots.partition_point(|k| k.0 <= depth.re()) - 1;
        let (d0, k0, p0) = self.knots[i];
        let Some(&(d1, k1, _)) = self.knots.get(i + 1) else {
            return depth - d0 + p0;
        };
        let rise = depth - d0;
        let k = rise * ((k1 - k0) / (d1 - d0)) + k0;
        rise * (k * k + k * k0 + k0 * k0) / 3. + p0
    }

    /// `Ψ⁻¹(ψ)`, m, at or above the sill for `ψ ≥ 0`. Its first slope continues
    /// to `ψ < 0`, which only solver trial points reach.
    fn level<D: DualNum<Primitive = f64> + Copy>(&self, potential: D) -> D {
        let i = self
            .knots
            .partition_point(|k| k.2 <= potential.re())
            .saturating_sub(1);
        let (d0, k0, p0) = self.knots[i];
        let excess = potential - p0;
        let rise = if potential.re() < 0. {
            excess / (k0 * k0)
        } else if let Some(&(d1, k1, _)) = self.knots.get(i + 1) {
            // κ³ = κ₀³ + 3 m ΔΨ, with m the slope of κ.
            let k = (excess * (3. * (k1 - k0) / (d1 - d0)) + k0 * k0 * k0).cbrt();
            excess * 3. / (k * k + k * k0 + k0 * k0)
        } else {
            excess
        };
        rise + (self.sill + d0)
    }
}

/// Gate loss factor `G(b, H)` in s²/m⁵ at opening `b ∈ [0, 1]` and the water
/// level `H` (m) on the supplying side of the gate: the gate loses
/// `G Q|Q|` metres. Each curve maps opening to loss factor at one level.
/// The loss is linear between levels; the nearest curve applies outside them.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(try_from = "GateLossData", into = "GateLossData")]
pub struct GateLoss {
    levels: Vec<f64>,
    curves: Vec<TableCurve>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct GateLossData {
    /// Omitted for one curve that holds at every level.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    levels: Vec<f64>,
    curves: Vec<TableCurve>,
}
impl From<GateLoss> for GateLossData {
    fn from(g: GateLoss) -> Self {
        Self {
            levels: g.levels,
            curves: g.curves,
        }
    }
}
impl TryFrom<GateLossData> for GateLoss {
    type Error = Error;
    fn try_from(d: GateLossData) -> Result<Self, Error> {
        Self::new(d.levels, d.curves)
    }
}
impl GateLoss {
    /// One curve per level. A single curve may omit its level.
    pub fn new(levels: Vec<f64>, curves: Vec<TableCurve>) -> Result<Self, Error> {
        let ordered = levels.iter().all(|h| h.is_finite())
            && levels
                .windows(2)
                .all(|w| w[1] > w[0] && (w[1] - w[0]).is_finite());
        let paired = levels.len() == curves.len() || (levels.is_empty() && curves.len() == 1);
        if curves.is_empty() || !paired || !ordered {
            return Err(Error::Input(
                "a gate loss needs one curve per ordered finite level, or a single curve".into(),
            ));
        }
        if curves.iter().any(|c| {
            c.coordinates()[0] > 0.
                || c.coordinates().last().is_some_and(|&b| b < 1.)
                || c.values().iter().any(|&g| g < 0.)
        }) {
            return Err(Error::Input(
                "gate loss curves must cover openings [0,1] and be nonnegative".into(),
            ));
        }
        Ok(Self { levels, curves })
    }
    /// A loss that depends on the opening alone.
    pub fn of_opening(curve: TableCurve) -> Result<Self, Error> {
        Self::new(vec![], vec![curve])
    }
    pub fn levels(&self) -> &[f64] {
        &self.levels
    }
    pub fn curves(&self) -> &[TableCurve] {
        &self.curves
    }
    pub(crate) fn depends_on_level(&self) -> bool {
        self.curves.len() > 1
    }
    /// The curve of a loss that depends on the opening alone. The optimizer
    /// accepts no other.
    pub(crate) fn opening_curve(&self) -> &TableCurve {
        &self.curves[0]
    }
    fn value<D: DualNum<Primitive = f64> + Copy>(&self, opening: f64, level: D) -> D {
        let at = |i: usize| self.curves[i].extended_value(opening);
        let above = self.levels.partition_point(|&h| h <= level.re());
        if !self.depends_on_level() || above == 0 {
            return D::from(at(0));
        }
        if above == self.levels.len() {
            return D::from(at(above - 1));
        }
        let (h0, h1) = (self.levels[above - 1], self.levels[above]);
        let (g0, g1) = (at(above - 1), at(above));
        (level - h0) * ((g1 - g0) / (h1 - h0)) + g0
    }
    /// Openings at which the loss, linear between them at every level, can
    /// have an extreme over `range`.
    fn extreme_openings(&self, range: Bounds) -> Vec<f64> {
        self.curves
            .iter()
            .flat_map(|c| c.coordinates().iter().copied())
            .filter(|&b| range.min < b && b < range.max)
            .chain([range.min, range.max])
            .collect()
    }
    /// Smallest and largest loss over `range` and all levels.
    pub(crate) fn extremes(&self, range: Bounds) -> Bounds {
        let mut found = Bounds::new(f64::INFINITY, f64::NEG_INFINITY);
        for b in self.extreme_openings(range) {
            for curve in &self.curves {
                let g = curve.extended_value(b);
                found = Bounds::new(found.min.min(g), found.max.max(g));
            }
        }
        found
    }
    /// Largest `∂G/∂H` over `range` and all levels, at least zero.
    pub(crate) fn steepest_rise(&self, range: Bounds) -> f64 {
        let mut steepest: f64 = 0.;
        for b in self.extreme_openings(range) {
            for (h, c) in self.levels.windows(2).zip(self.curves.windows(2)) {
                let change = c[1].extended_value(b) - c[0].extended_value(b);
                steepest = steepest.max(change / (h[1] - h[0]));
            }
        }
        steepest
    }
}

/// Whether the tunnel obeys the law `F` of this module, rather than a head
/// difference with one resistance. The optimizer does not state `F` yet.
pub(crate) fn has_level_dependent_loss(tunnel: &Tunnel) -> bool {
    tunnel.free_surface.is_some()
        || tunnel
            .gate_loss
            .as_ref()
            .is_some_and(GateLoss::depends_on_level)
}

impl crate::PreparedProblem<'_> {
    /// The optimization models state one resistance per opening. Refuse a
    /// tunnel whose loss they would misrepresent.
    pub(crate) fn require_optimizable_tunnels(&self) -> Result<(), Error> {
        let tunnels = &self.case().system.tunnels;
        match tunnels.iter().find(|t| has_level_dependent_loss(t)) {
            None => Ok(()),
            Some(t) => Err(Error::Input(format!(
                "{}: optimization does not support a tunnel with a free surface or a level-dependent gate loss; use reconstruct and validate_replay with prescribed controls",
                t.name
            ))),
        }
    }
}

/// Head residual of an open tunnel in metres: `F` above, or `D − R Q|Q|` with
/// the driving head `D` of `physics::mouth_drive` where one resistance holds.
pub(crate) fn head_residual<D: DualNum<Primitive = f64> + Copy>(
    tunnel: &Tunnel,
    opening: f64,
    source: D,
    target: D,
    flow: D,
) -> D {
    let square = flow * flow.abs();
    if !has_level_dependent_loss(tunnel) {
        let resistance = crate::operation::data::gate_resistance(tunnel, opening);
        return super::physics::mouth_drive(tunnel, resistance, source, target)
            - square * resistance;
    }
    let friction = tunnel.loss_factor;
    // The level where friction has raised or lowered Ψ by `change`.
    let beside_gate = |end: D, change: D| match &tunnel.free_surface {
        Some(s) => s.level(s.potential(end) + change),
        None => end + change,
    };
    let before = beside_gate(source, square * (-friction * tunnel.gate_location));
    let after = beside_gate(target, square * (friction * (1. - tunnel.gate_location)));
    let supply = if flow.re() >= 0. { before } else { after };
    let gate = match &tunnel.gate_loss {
        Some(loss) => loss.value(opening, supply),
        // The whole tunnel then loses R/b when submerged.
        None => D::from(friction * (1. / opening - 1.)),
    };
    before - after - gate * square
}

/// The discharge that satisfies `head_residual` between known heads, m³/s.
/// Capacity and direction are not imposed. An ideal link returns zero.
pub(crate) fn discharge(tunnel: &Tunnel, opening: f64, source: f64, target: f64) -> f64 {
    if !has_level_dependent_loss(tunnel) {
        let resistance = crate::operation::data::gate_resistance(tunnel, opening);
        if resistance == 0. {
            // Conservation, not the heads, determines the flow of an ideal link.
            return 0.;
        }
        let drive = super::physics::mouth_drive(tunnel, resistance, source, target);
        return drive.signum() * (drive.abs().sqrt() / resistance.sqrt());
    }
    let drive = head_residual(tunnel, opening, source, target, 0.);
    if drive == 0. {
        return 0.;
    }
    // Free-surface friction and the gate only add to the full-tunnel loss
    // R Q², so the root lies between rest and that flow. Newton steps that
    // leave the bracket are replaced by bisection.
    let sign = drive.signum();
    let (mut low, mut high) = (0., (drive.abs() / tunnel.loss_factor).sqrt());
    let mut q = high;
    for _ in 0..200 {
        let f = head_residual(
            tunnel,
            opening,
            Dual64::from_re(source),
            Dual64::from_re(target),
            Dual64::from_re(sign * q).derivative(),
        );
        let excess = sign * f.re;
        if excess > 0. {
            low = q;
        } else {
            high = q;
        }
        // d(sign F)/d|Q| = dF/dQ, as sign² = 1.
        let next = q - excess / f.eps;
        let next = if low < next && next < high {
            next
        } else {
            (low + high) / 2.
        };
        if excess == 0. || (next - q).abs() <= 2. * f64::EPSILON * high {
            break;
        }
        q = next;
    }
    sign * q
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Height 5 m, floor at 100 m, wide-section conveyance (d/5)^(5/3).
    fn surface() -> FreeSurface {
        let depth: Vec<f64> = (0..=20).map(|i| f64::from(i) / 4.).collect();
        let conveyance = depth.iter().map(|d| (d / 5.).powf(5. / 3.)).collect();
        FreeSurface::new(100., TableCurve::new(depth, conveyance).unwrap()).unwrap()
    }

    #[test]
    fn the_level_inverts_the_potential_from_the_sill_to_above_the_roof() {
        let s = surface();
        assert_eq!(s.potential(99.), 0.);
        for i in 0..=800 {
            let level = 100. + f64::from(i) / 100.;
            assert!((s.level(s.potential(level)) - level).abs() < 1e-9);
            // dΨ/dH = κ², at least the floor and one above the roof.
            let slope = s.potential(Dual64::from_re(level + 1e-3).derivative()).eps;
            let difference = (s.potential(level + 1.01e-3) - s.potential(level + 0.99e-3)) / 2e-5;
            assert!((slope - difference).abs() < 1e-4);
            assert!((CONVEYANCE_FLOOR.powi(2) - 1e-12..=1. + 1e-12).contains(&slope));
        }
    }

    #[test]
    fn heads_determine_one_downhill_discharge_with_a_consistent_slope() {
        let capacity: f64 = 60.;
        let mut tunnel = Tunnel::new("Link", "A", "B", capacity, 2e-3);
        tunnel.free_surface = Some(surface());
        // The greatest rise that input validation admits is 1/60² per metre.
        let rise = 2. / capacity.powi(2);
        let at = |g: f64| TableCurve::new(vec![0., 0.5, 1.], vec![9e-3 + g, 1e-3 + g, g]).unwrap();
        let loss = GateLoss::new(vec![101., 103., 106.], vec![at(0.), at(rise), at(0.)]).unwrap();
        assert!(loss.steepest_rise(Bounds::new(0.1, 1.)) * capacity.powi(2) <= 1. + 1e-12);
        tunnel.gate_loss = Some(loss);
        let levels = [97., 100., 100.01, 100.7, 102., 103., 104.9, 106., 109.];
        for location in [0., 0.4, 1.] {
            tunnel.gate_location = location;
            for (a, b) in levels.iter().flat_map(|&a| levels.map(|b| (a, b))) {
                for opening in [0.2, 1.] {
                    let q = discharge(&tunnel, opening, a, b);
                    let residual = head_residual(&tunnel, opening, a, b, q);
                    assert!(residual.abs() < 1e-8, "{a} {b} {q} {residual}");
                    let (wet_a, wet_b) = (a.max(100.), b.max(100.));
                    assert_eq!(q == 0., wet_a == wet_b);
                    assert!(q * (wet_a - wet_b) >= 0.);
                    // Friction loses at least that of the full tunnel.
                    assert!((wet_a - wet_b).abs() >= tunnel.loss_factor * q * q - 1e-9);
                    let f = |q| head_residual(&tunnel, opening, a, b, q);
                    for i in -60..60 {
                        let q = f64::from(i);
                        assert!(f(q + 1.) < f(q));
                    }
                }
            }
        }
    }
}
