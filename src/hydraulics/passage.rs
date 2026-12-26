//! Passive passages: tunnels, gates, weirs, orifices and channels.
//!
//! Water flows from the higher level to the lower and loses head along the way.
//! One law describes every element of a passage. Its conductance `G(h) ≥ 0`
//! (m⁵/s²) says how easily water passes at level `h`, and
//!
//! ```text
//!   Q|Q| = ∫ G(h) dh = Φ(H_a) − Φ(H_b),    Φ' = G.
//!          H_b..H_a
//! ```
//!
//! `G` is zero below the floor and follows from the wetted area `A(h)`:
//!
//! - **Reach.** Slowly varying flow loses head by friction over a length `L`,
//!   `−dH/dx = Q|Q| / K²`, with Strickler conveyance `K = M A (A/P)^(2/3)` and
//!   wetted perimeter `P`. Integration along a uniform reach gives `G = K²/L`.
//! - **Opening.** Water contracts, and its velocity head is lost downstream:
//!   `G = 2g (μ A)²`. Critical flow over a crest gives `μ = 2/3`. An opening
//!   acts as a weir until the water touches its upper edge, then as an orifice.
//!
//! A submerged tunnel has constant `G = 1/R`, so `R Q|Q| = H_a − H_b`.
//!
//! Elements in series carry one flow. Starting from the receiving level, each
//! element in turn raises the level it needs on its supplying side:
//!
//! ```text
//!   H ← Φ⁻¹(Φ(H) + Q²).
//! ```
//!
//! Every step increases with `Q²`, so two end levels determine one discharge.
//! At rest the level needed is the higher of the receiving level and the
//! highest floor, the sill: flow starts when the supply rises above both.
//!
//! The residual compares supplied and needed levels through one increasing
//! function `T`, the integral of the series conductance `1 / Σ 1/G` with the
//! gate wide open. Levels below the sill count as the sill, which makes the
//! residual continuous where the flow reverses. `T` has slope one, in metres,
//! when the passage is full. For `Q ≥ 0`, with `N` the level needed,
//!
//! ```text
//!   F = S − D,    S = T(H_source),    D = T(N(H_target, Q, b)),
//! ```
//!
//! and with the ends exchanged otherwise. Each part depends on one end level,
//! the flow `Q` and the gate opening `b`.

use crate::numerics::accuracy::PHYSICAL;
use crate::operation::data::TunnelPosition;
use crate::{Bounds, Error, PreparedProblem, TableCurve};
use num_dual::{Dual64, DualNum, first_derivative};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

const GRAVITY: f64 = 9.81;
/// Contraction of critical flow over a crest: the depth there is 2/3 of the
/// upstream head.
const CRITICAL_CONTRACTION: f64 = 2. / 3.;
/// Below this depth, m, a wet element keeps the conductance it has here. The
/// inverse of `Φ` would otherwise be infinitely steep at the floor.
const FILM: f64 = 0.01;
/// Flow below which a loss is taken as linear where the law itself is flat, as
/// a share of the flow that loses 1 m in the full passage.
const LEAST_FLOW: f64 = 1e-3;

/// A real number, or one that carries derivatives.
pub(crate) trait Number: DualNum<Primitive = f64> + Copy {}
impl<D: DualNum<Primitive = f64> + Copy> Number for D {}

/// Cross-section, as width (m) against height above its floor (m).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Section {
    pub width: TableCurve,
    /// Without a roof the walls continue vertically above the table.
    #[serde(default)]
    pub open_top: bool,
}
impl Section {
    pub fn rectangle(width: f64, height: f64) -> Result<Self, Error> {
        Ok(Self {
            width: TableCurve::new(vec![0., height], vec![width; 2])?,
            open_top: false,
        })
    }
    /// A circle, as a polygon of 128 sides with corners on it.
    pub fn circle(diameter: f64) -> Result<Self, Error> {
        let angle = (0..=64).map(|i| PI * f64::from(i) / 64.);
        let (height, width) = angle
            .map(|a| (diameter / 2. * (1. - a.cos()), diameter * a.sin().max(0.)))
            .unzip();
        Ok(Self {
            width: TableCurve::new(height, width)?,
            open_top: false,
        })
    }
    /// A channel or crest with vertical walls and no roof.
    pub fn channel(width: f64) -> Result<Self, Error> {
        Ok(Self {
            width: TableCurve::new(vec![0., 1.], vec![width; 2])?,
            open_top: true,
        })
    }
    fn height(&self) -> f64 {
        self.width.coordinates()[self.width.coordinates().len() - 1]
    }
    fn validate(&self) -> Result<(), &'static str> {
        let (height, width) = (self.width.coordinates(), self.width.values());
        let top = width[width.len() - 1];
        if height[0] != 0.
            || width.iter().any(|&w| w < 0.)
            || !width.iter().any(|&w| w > 0.)
            || (self.open_top && top == 0.)
        {
            return Err("a section needs nonnegative widths from height 0, and a positive one");
        }
        Ok(())
    }
    /// Wetted area in m² at `depth`.
    fn area<K: Number>(&self, depth: K) -> K {
        let (height, width) = (self.width.coordinates(), self.width.values());
        let mut area = K::from(0.);
        for (h, w) in height.windows(2).zip(width.windows(2)) {
            let top = if depth.re() <= h[1] {
                depth
            } else {
                K::from(h[1])
            };
            let rise = top - h[0];
            if rise.re() <= 0. {
                break;
            }
            area += rise * (rise * ((w[1] - w[0]) / (h[1] - h[0]) / 2.) + w[0]);
        }
        if self.open_top && depth.re() > self.height() {
            area += (depth - self.height()) * width[width.len() - 1];
        }
        area
    }
    /// Wetted perimeter in m at `depth`, without the roof.
    fn perimeter(&self, depth: f64) -> f64 {
        let (height, width) = (self.width.coordinates(), self.width.values());
        let mut perimeter = width[0];
        for (h, w) in height.windows(2).zip(width.windows(2)) {
            let rise = (depth.min(h[1]) - h[0]).max(0.);
            perimeter += 2. * rise.hypot(rise * (w[1] - w[0]) / (h[1] - h[0]) / 2.);
        }
        if self.open_top {
            perimeter += 2. * (depth - self.height()).max(0.);
        }
        perimeter
    }
    /// `A (A/P)^(2/3)`, limited by its value with a full roofed section. A
    /// free surface just below a roof would carry slightly more.
    fn shape(&self, depth: f64) -> f64 {
        let conveyance = |depth: f64, roof: f64| {
            let area = self.area(depth);
            if area > 0. {
                area * (area / (self.perimeter(depth) + roof)).powf(2. / 3.)
            } else {
                0.
            }
        };
        let free = conveyance(depth, 0.);
        if self.open_top {
            return free;
        }
        let widths = self.width.values();
        free.min(conveyance(self.height(), widths[widths.len() - 1]))
    }
    /// Depths up to the table height between which the wetted area is linear,
    /// or nearly so where the width varies.
    fn area_depths(&self) -> Vec<f64> {
        let (height, width) = (self.width.coordinates(), self.width.values());
        let finest = 32usize.div_ceil(height.len() - 1);
        height
            .windows(2)
            .zip(width.windows(2))
            .flat_map(|(h, w)| {
                let parts = if w[0] == w[1] { 1 } else { finest };
                (1..=parts).map(move |i| h[0] + (h[1] - h[0]) * i as f64 / parts as f64)
            })
            .collect()
    }
    /// Depths at which to tabulate the conveyance, up to the roof or, in an
    /// open section, until its walls dominate. They are dense at the floor.
    fn depths(&self) -> Vec<f64> {
        let widest = self.width.values().iter().copied().fold(0., f64::max);
        let top = self.height() + if self.open_top { 4. * widest } else { 0. };
        let mut depths: Vec<f64> = (1..=96)
            .map(|i| top * (f64::from(i) / 96.).powi(2))
            .chain(self.width.coordinates()[1..].iter().copied())
            .collect();
        depths.sort_by(f64::total_cmp);
        depths.dedup();
        depths
    }
}

/// Friction of a reach.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum Friction {
    /// Length in m and Strickler coefficient in m^(1/3)/s, the inverse of
    /// Manning's n.
    Strickler { length: f64, coefficient: f64 },
    /// Known loss factor `R` of the full section, s²/m⁵: `R Q²` metres.
    FullLoss { factor: f64 },
}

/// One element of a passage. Elevations are in m.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Element {
    /// Loses `factor · Q|Q|` metres (s²/m⁵) at every level: always submerged.
    Loss { factor: f64 },
    /// Friction along a uniform reach with a horizontal floor.
    Reach {
        floor: f64,
        section: Section,
        friction: Friction,
    },
    /// Contraction at a gate, crest, orifice or inlet.
    Opening {
        floor: f64,
        section: Section,
        /// Contraction `μ` of the wetted area.
        #[serde(default = "critical_contraction")]
        contraction: f64,
        /// Whether the tunnel's `opening` sets the height of the upper edge, as
        /// a fraction of the section height.
        #[serde(default)]
        movable: bool,
    },
    /// Measured conductance: one curve per opening, from water level (m) to
    /// `G` (m⁵/s²), nondecreasing. `√G`, which is proportional to a wetted
    /// area, is linear between the data; the nearest value applies outside the
    /// levels. A curve that starts at zero is dry below its last zero.
    /// Several openings make this the gate of the passage. A wider opening
    /// conducts at least as much at every level.
    Measured {
        openings: Vec<f64>,
        conductance: Vec<TableCurve>,
    },
}
/// `√G` of a measured curve of `G` by level, linear between the data.
fn measured_root(curve: &TableCurve, level: f64) -> f64 {
    let (x, y) = (curve.coordinates(), curve.values());
    let i = x.partition_point(|&v| v <= level);
    if i == 0 {
        return y[0].sqrt();
    }
    let Some(&next) = x.get(i) else {
        return y[i - 1].sqrt();
    };
    let share = (level - x[i - 1]) / (next - x[i - 1]);
    (1. - share) * y[i - 1].sqrt() + share * y[i].sqrt()
}
fn critical_contraction() -> f64 {
    CRITICAL_CONTRACTION
}

impl Element {
    pub fn reach(floor: f64, section: Section, length: f64, strickler: f64) -> Self {
        Self::Reach {
            floor,
            section,
            friction: Friction::Strickler {
                length,
                coefficient: strickler,
            },
        }
    }
    /// A reach whose head loss is known when it flows full.
    pub fn reach_with_loss(floor: f64, section: Section, factor: f64) -> Self {
        Self::Reach {
            floor,
            section,
            friction: Friction::FullLoss { factor },
        }
    }
    pub fn opening(floor: f64, section: Section) -> Self {
        Self::Opening {
            floor,
            section,
            contraction: CRITICAL_CONTRACTION,
            movable: false,
        }
    }
    /// An opening whose upper edge moves with the tunnel's `opening`.
    pub fn gate(floor: f64, section: Section) -> Self {
        Self::Opening {
            floor,
            section,
            contraction: CRITICAL_CONTRACTION,
            movable: true,
        }
    }
    /// A gate whose loss factor (s²/m⁵) is known at each of its openings, and
    /// the same at every water level.
    pub fn gate_with_loss(openings: Vec<f64>, factors: Vec<f64>) -> Result<Self, Error> {
        let constant = |factor: f64| TableCurve::new(vec![0., 1.], vec![factor.recip(); 2]);
        Ok(Self::Measured {
            openings,
            conductance: factors
                .into_iter()
                .map(constant)
                .collect::<Result<_, _>>()?,
        })
    }
    fn movable(&self) -> bool {
        match self {
            Self::Loss { .. } | Self::Reach { .. } => false,
            Self::Opening { movable, .. } => *movable,
            Self::Measured { openings, .. } => openings.len() > 1,
        }
    }
    fn validate(&self) -> Result<(), &'static str> {
        let positive = |v: f64| v.is_finite() && v > 0.;
        let valid = match self {
            Self::Loss { factor } => positive(*factor),
            Self::Reach {
                floor,
                section,
                friction,
            } => {
                section.validate()?;
                floor.is_finite()
                    && match *friction {
                        Friction::Strickler {
                            length,
                            coefficient,
                        } => positive(length) && positive(coefficient),
                        Friction::FullLoss { factor } => positive(factor) && !section.open_top,
                    }
            }
            Self::Opening {
                floor,
                section,
                contraction,
                movable,
            } => {
                section.validate()?;
                floor.is_finite()
                    && positive(*contraction)
                    && *contraction <= 1.
                    && !(*movable && section.open_top)
            }
            Self::Measured {
                openings,
                conductance,
            } => {
                !openings.is_empty()
                    && openings.len() == conductance.len()
                    && openings.iter().all(|b| (0. ..=1.).contains(b))
                    && openings.windows(2).all(|w| w[1] > w[0])
                    && conductance
                        .iter()
                        .all(|c| c.values()[0] >= 0. && c.values().windows(2).all(|w| w[1] >= w[0]))
                    && conductance.windows(2).all(|c| {
                        let mut levels = c.iter().flat_map(|c| c.coordinates());
                        levels.all(|&h| measured_root(&c[0], h) <= measured_root(&c[1], h))
                    })
            }
        };
        if !valid {
            return Err(
                "a passage element needs a finite floor, positive losses, a contraction in (0,1], a roof where the full section or a gate edge is used, and ordered openings with nonnegative conductances that increase or stay level with the water level and with the opening",
            );
        }
        Ok(())
    }

    /// The potential at one opening, or none if no water can pass.
    fn potential<K: Number>(&self, opening: K) -> Option<Potential<K>> {
        let point = |(level, root): (f64, f64)| (K::from(level), K::from(root));
        match self {
            Self::Loss { factor } => {
                let points = vec![point((0., factor.recip().sqrt()))];
                Potential::new(None, points, 0.)
            }
            Self::Reach {
                floor,
                section,
                friction,
            } => {
                let scale = match *friction {
                    Friction::Strickler {
                        length,
                        coefficient,
                    } => coefficient / length.sqrt(),
                    Friction::FullLoss { factor } => {
                        (factor.sqrt() * section.shape(section.height())).recip()
                    }
                };
                let points: Vec<_> = section
                    .depths()
                    .into_iter()
                    .map(|d| (floor + d, scale * section.shape(d)))
                    .collect();
                let end = if section.open_top {
                    let [.., a, b] = points[..] else {
                        unreachable!("a section is tabulated at many depths")
                    };
                    (b.1 - a.1) / (b.0 - a.0)
                } else {
                    0.
                };
                let points = points.into_iter().map(point).collect();
                Potential::new(Some(*floor), points, end)
            }
            Self::Opening {
                floor,
                section,
                contraction,
                movable,
            } => {
                let scale = (2. * GRAVITY).sqrt() * contraction;
                let edge = if section.open_top {
                    None
                } else if *movable {
                    Some(opening * section.height())
                } else {
                    Some(K::from(section.height()))
                };
                let points = section
                    .area_depths()
                    .into_iter()
                    .filter(|&d| edge.is_none_or(|edge| d < edge.re()))
                    .map(K::from)
                    .chain(edge)
                    .map(|d| (d + *floor, section.area(d) * scale))
                    .collect();
                let widths = section.width.values();
                let end = if section.open_top {
                    scale * widths[widths.len() - 1]
                } else {
                    0.
                };
                Potential::new(Some(*floor), points, end)
            }
            Self::Measured {
                openings,
                conductance,
            } => {
                let above = openings
                    .partition_point(|&b| b <= opening.re())
                    .clamp(1, openings.len().max(2) - 1);
                let (low, high) = (above - 1, above.min(openings.len() - 1));
                let share = if low == high {
                    K::from(0.)
                } else {
                    (opening - openings[low]) / (openings[high] - openings[low])
                };
                let (a, b) = (&conductance[low], &conductance[high]);
                let mut levels = [a.coordinates(), b.coordinates()].concat();
                levels.sort_by(f64::total_cmp);
                levels.dedup();
                let points: Vec<_> = levels
                    .into_iter()
                    .map(|h| {
                        let (narrow, wide) = (measured_root(a, h), measured_root(b, h));
                        (K::from(h), share * (wide - narrow) + narrow)
                    })
                    .collect();
                let dry = points.iter().take_while(|p| p.1.re() == 0.);
                let floor = dry.last().map(|p| p.0.re());
                Potential::new(floor, points, 0.)
            }
        }
    }
}

/// Passive elements in series, from source to target.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(transparent)]
pub struct Passage {
    pub elements: Vec<Element>,
}
impl Passage {
    pub fn new(elements: Vec<Element>) -> Self {
        Self { elements }
    }
    /// Discharge in m³/s between two water levels in m, positive from source
    /// to target. `opening` sets the gate, if the passage has one; zero shuts it.
    pub fn discharge(&self, opening: f64, source: f64, target: f64) -> Result<f64, Error> {
        if !source.is_finite() || !target.is_finite() {
            return Err(Error::Input("a passage needs finite water levels".into()));
        }
        self.validate()
            .and_then(|()| self.validate_openings(Bounds::new(opening, opening)))
            .map_err(|e| Error::Input(e.into()))?;
        if opening == 0. {
            return Ok(0.);
        }
        let prepared = PreparedPassage::new(self);
        Ok(prepared.law(opening).discharge(source, target))
    }
    pub(crate) fn validate(&self) -> Result<(), &'static str> {
        self.elements.iter().try_for_each(Element::validate)?;
        let gates = self.elements.iter().filter(|e| e.movable()).count();
        if self.elements.is_empty() || gates > 1 {
            return Err("a passage needs at least one element and at most one gate");
        }
        Ok(())
    }
    /// Check that the passage can take every opening in `range`.
    pub(crate) fn validate_openings(&self, range: Bounds) -> Result<(), &'static str> {
        let open_or_shut = range.min == range.max && [0., 1.].contains(&range.min);
        let gate = self.elements.iter().find(|e| e.movable());
        let valid = match gate {
            None => open_or_shut,
            Some(_) if !(0. <= range.min && range.max <= 1.) => false,
            Some(Element::Measured { openings, .. }) if range.max > 0. => {
                openings[0] <= range.min
                    && range.max <= openings[openings.len() - 1]
                    && openings
                        .iter()
                        .copied()
                        .filter(|&b| range.min < b && b < range.max)
                        .chain([range.min, range.max])
                        .all(|b| gate.unwrap().potential(b).is_some())
            }
            Some(_) => true,
        };
        let passable = self
            .elements
            .iter()
            .filter(|e| !e.movable())
            .all(|e| e.potential(1.).is_some());
        if !valid || !passable {
            return Err(
                "a passage without a gate element is open (1) or shut (0); a gate opens within [0,1] and its measured range, where some water can pass",
            );
        }
        Ok(())
    }
}

/// `Φ(H) = ∫ G dh`, with `√G` linear between knots, so that `Φ` is cubic. The
/// numbers `K` carry derivatives with respect to the opening of a gate.
#[derive(Clone, Debug)]
struct Potential<K = f64> {
    /// Level, `√G`, its slope above the level, and `Φ`.
    knots: Vec<[K; 4]>,
    /// Elevation below which no water passes, if any.
    floor: Option<f64>,
}
impl<K: Number> Potential<K> {
    /// From `(level, √G)` at increasing levels and the slope of `√G` beyond the
    /// last. None if the conductance is zero throughout.
    fn new(floor: Option<f64>, points: Vec<(K, K)>, end: f64) -> Option<Self> {
        if points.last()?.1.re() <= 0. {
            return None;
        }
        let points = match floor {
            None => points,
            Some(floor) => {
                // The film ends 1 cm above the floor, or at the last knot
                // where all points lie closer than that.
                let last = points.last()?.0;
                let film = if last.re() < floor + FILM {
                    last
                } else {
                    K::from(floor + FILM)
                };
                let above = points.partition_point(|p| p.0.re() <= film.re());
                let value = match (above.checked_sub(1).map(|i| points[i]), points.get(above)) {
                    (Some(a), Some(b)) => a.1 + (film - a.0) * (b.1 - a.1) / (b.0 - a.0),
                    (Some(a), None) => a.1,
                    (None, Some(b)) => b.1 * (film - floor) / (b.0 - floor),
                    (None, None) => return None,
                };
                [(K::from(floor), value), (film, value)]
                    .into_iter()
                    .chain(points[above..].iter().copied())
                    .collect()
            }
        };
        let mut knots = Vec::with_capacity(points.len());
        let mut potential = K::from(0.);
        for (i, &(h, k)) in points.iter().enumerate() {
            let Some(&(next, value)) = points.get(i + 1) else {
                knots.push([h, k, K::from(end), potential]);
                break;
            };
            knots.push([h, k, (value - k) / (next - h), potential]);
            potential += (next - h) * (k * k + k * value + value * value) / 3.;
        }
        Some(Self { knots, floor })
    }
    fn root_conductance(&self, level: f64) -> f64 {
        let i = self.knots.partition_point(|k| k[0].re() <= level);
        match i.checked_sub(1).map(|i| self.knots[i].map(|v| v.re())) {
            Some([h, k, slope, _]) => k + slope * (level - h),
            None => self.knots[0][1].re(),
        }
    }
    /// `max √G` over the levels up to `highest`.
    fn greatest_root_conductance(&self, highest: f64) -> f64 {
        let below = self.knots.iter().take_while(|k| k[0].re() <= highest);
        let greatest = below.map(|k| k[1].re()).fold(0., f64::max);
        greatest.max(self.root_conductance(highest))
    }
    fn value<D: Number + From<K>>(&self, level: D) -> D {
        let i = self.knots.partition_point(|k| k[0].re() <= level.re());
        let Some(i) = i.checked_sub(1) else {
            let [h, k, _, _] = self.knots[0].map(D::from);
            return match self.floor {
                Some(_) => D::from(0.),
                None => (level - h) * (k * k),
            };
        };
        let [h, k0, slope, potential] = self.knots[i].map(D::from);
        let rise = level - h;
        let k = rise * slope + k0;
        rise * (k * k + k * k0 + k0 * k0) / 3. + potential
    }
    /// `Φ⁻¹`, at or above the floor.
    fn level<D: Number + From<K>>(&self, potential: D) -> D {
        let i = self
            .knots
            .partition_point(|k| k[3].re() <= potential.re())
            .saturating_sub(1);
        let [h, k0, slope, start] = self.knots[i].map(D::from);
        let excess = potential - start;
        if excess.re() < 0. {
            return excess / (k0 * k0) + h;
        }
        // k³ = k₀³ + 3 m ΔΦ, with m the slope of k.
        let k = (excess * slope * 3. + k0 * k0 * k0).cbrt();
        excess * 3. / (k * k + k * k0 + k0 * k0) + h
    }
}

/// A validated passage with everything tabulated that the gate leaves fixed.
#[derive(Debug)]
pub(crate) struct PreparedPassage {
    /// From source to target; none at the gate.
    elements: Vec<Option<Potential>>,
    gate: Option<Element>,
    /// Highest floor of the fixed elements, or `−∞`.
    sill: f64,
    /// The function `T` that compares levels, and its slope when full.
    comparison: Potential,
    full: f64,
}
impl PreparedPassage {
    pub fn new(passage: &Passage) -> Self {
        let fixed = |e: &Element| (!e.movable()).then(|| e.potential(1.)).flatten();
        let elements: Vec<_> = passage.elements.iter().map(fixed).collect();
        let gate = passage.elements.iter().find(|e| e.movable()).cloned();
        let highest = |a: f64, e: &Potential| a.max(e.floor.unwrap_or(f64::NEG_INFINITY));
        let sill = elements.iter().flatten().fold(f64::NEG_INFINITY, highest);
        // The gate at its positions, from narrow to wide.
        let positions: Vec<Potential> = match &gate {
            None => vec![],
            Some(Element::Measured { openings, .. }) => openings
                .iter()
                .filter_map(|&b| gate.as_ref()?.potential(b))
                .collect(),
            Some(gate) => gate.potential(1.).into_iter().collect(),
        };
        let lowest = positions
            .iter()
            .map(|e| highest(f64::NEG_INFINITY, e))
            .reduce(f64::min);
        let base = lowest.map_or(sill, |floor| floor.max(sill));
        let open: Vec<_> = elements.iter().flatten().chain(positions.last()).collect();
        let top = open.iter().map(|e| e.knots[e.knots.len() - 1][0]);
        let top = top.fold(f64::NEG_INFINITY, f64::max);
        let floor = base.is_finite().then_some(base);
        let base = floor.unwrap_or_else(|| {
            let first = open.iter().map(|e| e.knots[0][0]);
            first.fold(f64::INFINITY, f64::min)
        });
        // Any increasing function compares levels correctly. A few points
        // suffice to follow the conductance from the sill to the highest roof.
        let count = if top > base { 12 } else { 0 };
        let points: Vec<_> = (0..=count)
            .map(|i| {
                let h = base + (top - base) * (f64::from(i) / 12.).powi(2);
                let loss: f64 = open.iter().map(|e| e.root_conductance(h).powi(-2)).sum();
                (h, loss.sqrt().recip())
            })
            .collect();
        let full = points[points.len() - 1].1.powi(2);
        let comparison = Potential::new(floor, points, 0.).expect("every element conducts");
        Self {
            elements,
            gate,
            sill,
            comparison,
            full,
        }
    }
    /// The law at a positive opening that the passage admits.
    pub fn law<K: Number>(&self, opening: K) -> PassageLaw<'_, K> {
        let gate = self.gate.as_ref().map(|gate| {
            let potential = gate.potential(opening);
            potential.expect("validated openings admit water")
        });
        let floor = gate.as_ref().and_then(|g| g.floor);
        PassageLaw {
            passage: self,
            sill: floor.map_or(self.sill, |floor| floor.max(self.sill)),
            gate,
        }
    }
}

impl PreparedPassage {
    /// `1/G_full`, s²/m⁵.
    pub fn full_loss(&self) -> f64 {
        self.full.recip()
    }
    /// `d(Q²/G_full)/dQ` at the least flow, m per m³/s.
    fn least_slope(&self) -> f64 {
        2. * LEAST_FLOW / self.full.sqrt()
    }
    /// The exact `gradient` of a level needed, `T(N(H, Q, b))`, at the flow `q`,
    /// with a loss that is linear in a small flow. In a dry passage `Q = 0`, but
    /// all slopes of the equation vanish and would leave `Q` open.
    pub fn determined_slopes(&self, gradient: [f64; 3], q: f64) -> [f64; 3] {
        let sign = if q < 0. { -1. } else { 1. };
        let loss = (sign * gradient[1]).max(self.least_slope());
        [gradient[0], sign * loss, gradient[2]]
    }
    /// Slopes with which an optimization takes its steps, from the exact
    /// `gradient` at `[H, Q, b]`. The equation stays exact.
    ///
    /// An edge above the water has no influence and, on contact, zero slope,
    /// so a search that starts there would never lower the gate. Let the flow
    /// at given levels change at least in proportion to the opening.
    /// `opening_for` then finds the opening that passes the planned flow. The
    /// optimum stays the same: with a slope `s ≠ 0`, the multiplier `λ` of a
    /// gate that is free to move obeys `λ s = 0`, thus `λ = 0` for every `s`.
    /// This is approximate where one opening holds for several steps or its
    /// changes cost money.
    pub fn step_slopes(&self, gradient: [f64; 3], [_, q, b]: [f64; 3]) -> [f64; 3] {
        let [level, loss, opening] = self.determined_slopes(gradient, q);
        [level, loss, opening.min(-(loss * q).abs() / b)]
    }
    /// Range of the flow between ranges of the end levels, over the openings in
    /// `range`. The flow rises with the source level and falls with the target
    /// level, and a wider opening increases it in either direction.
    pub fn flow_range(&self, range: Bounds, source: Bounds, target: Bounds) -> Bounds {
        let (wide, narrow) = (self.law(range.max), self.law(range.min));
        let most = wide.discharge(source.max, target.min);
        let least = wide.discharge(source.min, target.max);
        Bounds::new(
            if least < 0. {
                least
            } else {
                narrow.discharge(source.min, target.max)
            },
            if most > 0. {
                most
            } else {
                narrow.discharge(source.max, target.min)
            },
        )
    }
    /// The opening in `range` that passes the flows `[H_source, H_target, Q]`
    /// of several steps `t`: a gate holds one position for all of them, so
    ///
    /// ```text
    ///   Σ sign(Qₜ) F(H_source, H_target, Q, b)ₜ = 0,
    /// ```
    ///
    /// which increases with `b`. The nearer end if there is none, or `present`
    /// where the gate has no influence.
    pub fn opening_for(&self, range: Bounds, present: f64, steps: &[[f64; 3]]) -> f64 {
        let excess = |b: f64| -> f64 {
            let law = self.law(b);
            let part = |&[a, b, q]: &[f64; 3]| q.signum() * law.residual(a, b, q);
            steps.iter().filter(|s| s[2] != 0.).map(part).sum()
        };
        let (narrow, wide) = (excess(range.min), excess(range.max));
        // Metres of loss that the flows cause, to judge the excess by.
        let loss: f64 = {
            let law = self.law(range.max);
            let part =
                |&[a, b, q]: &[f64; 3]| (law.residual(a, b, 0. * q) - law.residual(a, b, q)).abs();
            steps.iter().map(part).sum()
        };
        let passes = |excess: f64| excess.abs() <= PHYSICAL * loss;
        if narrow == wide || passes(excess(present)) {
            return present;
        }
        if wide <= 0. || passes(wide) {
            return range.max;
        }
        if narrow >= 0. {
            return range.min;
        }
        let (mut low, mut high) = (range.min, range.max);
        while high - low > 1e-12 {
            let middle = (low + high) / 2.;
            if excess(middle) > 0. {
                high = middle;
            } else {
                low = middle;
            }
        }
        high
    }
}

/// A passage at one gate opening.
#[derive(Debug)]
pub(crate) struct PassageLaw<'a, K = f64> {
    passage: &'a PreparedPassage,
    gate: Option<Potential<K>>,
    /// Highest floor, or `−∞`.
    sill: f64,
}
impl<K: Number> PassageLaw<'_, K> {
    /// `T(H) / G_full`, in metres.
    fn compared<D: Number + From<K>>(&self, level: D) -> D {
        let level = if level.re() < self.sill {
            D::from(self.sill)
        } else {
            level
        };
        self.passage.comparison.value(level) / self.passage.full
    }
    /// The level that element `i` needs on its supplying side.
    fn raised<D: Number + From<K>>(&self, level: D, square: D, i: usize) -> D {
        match (&self.passage.elements[i], &self.gate) {
            (Some(fixed), _) => fixed.level(fixed.value(level) + square),
            (None, Some(gate)) => gate.level(gate.value(level) + square),
            (None, None) => level,
        }
    }
    /// The part `S` of the residual at the source level.
    pub fn supplied<D: Number + From<K>>(&self, source: D, flow: D) -> D {
        if flow.re() >= 0. {
            return self.compared(source);
        }
        let order = 0..self.passage.elements.len();
        self.compared(order.fold(source, |level, i| self.raised(level, flow * flow, i)))
    }
    /// The part `D` of the residual at the target level.
    pub fn received<D: Number + From<K>>(&self, target: D, flow: D) -> D {
        if flow.re() < 0. {
            return self.compared(target);
        }
        let order = (0..self.passage.elements.len()).rev();
        self.compared(order.fold(target, |level, i| self.raised(level, flow * flow, i)))
    }
    fn residual<D: Number + From<K>>(&self, source: D, target: D, flow: D) -> D {
        // Between levels at or below the sill the law reads `Q² = 0`. State the
        // same as `Q = 0`: Newton's method then finds it in one step, and does
        // not leave a trickle that is within the accuracy of `Q²`.
        if source.re() <= self.sill && target.re() <= self.sill {
            return -flow * self.passage.least_slope();
        }
        self.supplied(source, flow) - self.received(target, flow)
    }
}
impl PassageLaw<'_> {
    pub fn sill(&self) -> f64 {
        self.sill
    }
    /// The level needed on the supplying side of a flow, positive from source
    /// to target, into the level `receiving`.
    pub fn needed(&self, receiving: f64, flow: f64) -> f64 {
        let square = flow * flow;
        let raise = |level: f64, i: usize| self.raised(level, square, i);
        let order = 0..self.passage.elements.len();
        if flow >= 0. {
            order.rev().fold(receiving, raise)
        } else {
            order.fold(receiving, raise)
        }
    }
    /// The least `R` in `R Q² ≤` head loss while no level exceeds `highest`:
    ///
    /// ```text
    ///   Q² = Φ(H_a) − Φ(H_b) ≤ (H_a − H_b) max G,    R = Σ 1 / max G.
    /// ```
    pub fn least_loss(&self, highest: f64) -> f64 {
        // Some water passes from a film above the sill.
        let highest = highest.max(self.sill + FILM);
        let loss = |e: &Potential| e.greatest_root_conductance(highest).powi(-2);
        let fixed = self.passage.elements.iter().flatten();
        fixed.chain(&self.gate).map(loss).sum()
    }
    pub fn discharge(&self, source: f64, target: f64) -> f64 {
        let drive = self.residual(source, target, 0.);
        if drive == 0. {
            return 0.;
        }
        let sign = drive.signum();
        let excess = |q: f64| sign * self.residual(source, target, sign * q);
        let (mut low, mut high) = (0., (drive.abs() * self.passage.full).sqrt());
        while excess(high) > 0. {
            low = high;
            high *= 2.;
        }
        // Newton steps that leave the bracket are replaced by bisection.
        let mut q = high;
        for _ in 0..200 {
            let (excess, slope) = first_derivative(
                |q: Dual64| self.residual(source.into(), target.into(), q * sign) * sign,
                q,
            );
            if excess > 0. {
                low = q;
            } else {
                high = q;
            }
            let next = q - excess / slope;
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
}

/// The pressure law of an open tunnel at one gate position.
pub(crate) enum TunnelLaw<'a> {
    /// `H_a − H_b = R Q|Q|`: always submerged.
    Resistance(f64),
    Passage(PassageLaw<'a>),
}
impl<'a> TunnelLaw<'a> {
    /// The law of tunnel `e` at a positive opening.
    pub fn new(p: &'a PreparedProblem<'_>, e: usize, opening: f64) -> Self {
        let tunnel = &p.case().system.tunnels[e];
        match &p.data.topology.passages[e] {
            Some(passage) => Self::Passage(passage.law(opening)),
            None => Self::Resistance(tunnel.loss_factor / opening),
        }
    }
    /// Zero where the flow satisfies the law. In metres; for a passage, metres
    /// of loss when it flows full.
    pub fn residual<D: DualNum<Primitive = f64> + Copy>(&self, source: D, target: D, flow: D) -> D {
        match self {
            Self::Resistance(r) => source - target - flow * flow.abs() * *r,
            Self::Passage(law) => law.residual(source, target, flow),
        }
    }
    /// The flow between known heads, m³/s. Capacity and direction are not
    /// imposed. An ideal link returns zero: conservation determines its flow.
    pub fn discharge(&self, source: f64, target: f64) -> f64 {
        match self {
            Self::Resistance(0.) => 0.,
            Self::Resistance(r) => {
                let drive = source - target;
                drive.signum() * (drive.abs().sqrt() / r.sqrt())
            }
            Self::Passage(law) => law.discharge(source, target),
        }
    }
    /// Whether a common shift of both heads changes the flow.
    pub fn depends_on_elevation(&self) -> bool {
        match self {
            Self::Resistance(..) => false,
            Self::Passage(law) => {
                let fixed = law.passage.elements.iter().flatten();
                fixed.chain(&law.gate).any(|e| {
                    let varies = |k: &[f64; 4]| k[1] != e.knots[0][1];
                    e.floor.is_some() || e.knots.iter().any(varies)
                })
            }
        }
    }
}

impl PreparedProblem<'_> {
    /// Discharge of tunnel `e` at an open gate position, between ranges of the
    /// heads and within `capacity`.
    pub(crate) fn tunnel_flow_range(
        &self,
        e: usize,
        gate: &TunnelPosition,
        source: Bounds,
        target: Bounds,
        capacity: Bounds,
    ) -> Bounds {
        let Some(passage) = &self.data.topology.passages[e] else {
            return gate.discharge_bounds(source, target, capacity);
        };
        let flow = passage.flow_range(gate.range, source, target);
        let within = |q: f64| q.clamp(capacity.min, capacity.max);
        Bounds::new(within(flow.min), within(flow.max))
    }
}
