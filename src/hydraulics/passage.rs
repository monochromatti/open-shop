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
//! function `T`, the integral of the series conductance `1 / Σ 1/G` above the
//! sill. It is flat below the sill, which makes the residual continuous where
//! the flow reverses, and has slope one, in metres, when the passage is full.

use crate::{Bounds, Error, PreparedProblem, TableCurve, Tunnel};
use num_dual::{Dual64, DualNum};
use serde::{Deserialize, Serialize};
use std::{f64::consts::PI, sync::Arc};

const GRAVITY: f64 = 9.81;
/// Contraction of critical flow over a crest: the depth there is 2/3 of the
/// upstream head.
const CRITICAL_CONTRACTION: f64 = 2. / 3.;
/// Below this depth, m, a wet element keeps the conductance it has here. The
/// inverse of `Φ` would otherwise be infinitely steep at the floor.
const FILM: f64 = 0.01;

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
    /// Wetted area (m²) and perimeter (m) at `depth`, without the roof.
    fn wetted(&self, depth: f64) -> (f64, f64) {
        let (height, width) = (self.width.coordinates(), self.width.values());
        let (mut area, mut perimeter) = (0., width[0]);
        for (h, w) in height.windows(2).zip(width.windows(2)) {
            let rise = depth.min(h[1]) - h[0];
            if rise <= 0. {
                break;
            }
            let widening = rise * (w[1] - w[0]) / (h[1] - h[0]);
            area += rise * (w[0] + widening / 2.);
            perimeter += 2. * rise.hypot(widening / 2.);
        }
        let above = (depth - self.height()).max(0.);
        if self.open_top {
            area += above * width[width.len() - 1];
            perimeter += 2. * above;
        }
        (area, perimeter)
    }
    /// `A (A/P)^(2/3)`, limited by its value with a full roofed section. A
    /// free surface just below a roof would carry slightly more.
    fn shape(&self, depth: f64) -> f64 {
        let conveyance = |(a, p): (f64, f64)| {
            if a > 0. {
                a * (a / p).powf(2. / 3.)
            } else {
                0.
            }
        };
        let free = conveyance(self.wetted(depth));
        if self.open_top {
            return free;
        }
        let (area, perimeter) = self.wetted(self.height());
        let widths = self.width.values();
        free.min(conveyance((area, perimeter + widths[widths.len() - 1])))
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
    /// Several openings make this the gate of the passage.
    Measured {
        openings: Vec<f64>,
        conductance: Vec<TableCurve>,
    },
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
            }
        };
        if !valid {
            return Err(
                "a passage element needs a finite floor, positive losses, a contraction in (0,1], a roof where the full section or a gate edge is used, and ordered openings with nonnegative, nondecreasing conductances",
            );
        }
        Ok(())
    }

    /// The potential at one opening, or none if no water can pass.
    fn potential(&self, opening: f64) -> Option<Potential> {
        match self {
            Self::Loss { factor } => Potential::new(None, vec![(0., factor.recip().sqrt())], 0.),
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
                    f64::INFINITY
                } else if *movable {
                    opening * section.height()
                } else {
                    section.height()
                };
                let points = section
                    .area_depths()
                    .into_iter()
                    .filter(|&d| d < edge)
                    .chain(edge.is_finite().then_some(edge))
                    .map(|d| (floor + d, scale * section.wetted(d).0))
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
                    .partition_point(|&b| b <= opening)
                    .clamp(1, openings.len().max(2) - 1);
                let (low, high) = (above - 1, above.min(openings.len() - 1));
                let share = if low == high {
                    0.
                } else {
                    (opening - openings[low]) / (openings[high] - openings[low])
                };
                let root = |c: &TableCurve, level: f64| {
                    let (x, y) = (c.coordinates(), c.values());
                    let i = x.partition_point(|&v| v <= level);
                    if i == 0 {
                        return y[0].sqrt();
                    }
                    let Some(&next) = x.get(i) else {
                        return y[i - 1].sqrt();
                    };
                    let share = (level - x[i - 1]) / (next - x[i - 1]);
                    (1. - share) * y[i - 1].sqrt() + share * y[i].sqrt()
                };
                let (a, b) = (&conductance[low], &conductance[high]);
                let mut levels = [a.coordinates(), b.coordinates()].concat();
                levels.sort_by(f64::total_cmp);
                levels.dedup();
                let points: Vec<_> = levels
                    .into_iter()
                    .map(|h| (h, (1. - share) * root(a, h) + share * root(b, h)))
                    .collect();
                let floor = points.iter().take_while(|p| p.1 == 0.).last().map(|p| p.0);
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
        Ok(PreparedPassage::new(self)
            .law(opening)
            .discharge(source, target))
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
        let whole = range.min == 1. && range.max == 1.;
        let gate = self.elements.iter().find(|e| e.movable());
        let valid = match gate {
            None => whole,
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
                "a passage without a gate has opening 1; a gate opens within [0,1] and its measured range, where some water can pass",
            );
        }
        Ok(())
    }
}

/// `Φ(H) = ∫ G dh`, with `√G` linear between knots, so that `Φ` is cubic.
#[derive(Debug)]
struct Potential {
    /// Level, `√G`, its slope above the level, and `Φ`.
    knots: Vec<[f64; 4]>,
    /// Elevation below which no water passes, if any.
    floor: Option<f64>,
}
impl Potential {
    /// From `(level, √G)` at increasing levels and the slope of `√G` beyond the
    /// last. None if the conductance is zero throughout.
    fn new(floor: Option<f64>, points: Vec<(f64, f64)>, end: f64) -> Option<Self> {
        if points.last()?.1 <= 0. {
            return None;
        }
        let points = match floor {
            None => points,
            Some(floor) => {
                // The film ends 1 cm above the floor, or at the first knot
                // where all points lie closer than that.
                let film = (floor + FILM).min(points.last()?.0);
                let above = points.partition_point(|p| p.0 <= film);
                let value = match (above.checked_sub(1).map(|i| points[i]), points.get(above)) {
                    (Some(a), Some(b)) => a.1 + (film - a.0) * (b.1 - a.1) / (b.0 - a.0),
                    (Some(a), None) => a.1,
                    (None, Some(b)) => b.1 * (film - floor) / (b.0 - floor),
                    (None, None) => return None,
                };
                [(floor, value), (film, value)]
                    .into_iter()
                    .chain(points[above..].iter().copied())
                    .collect()
            }
        };
        let mut knots = Vec::with_capacity(points.len());
        let mut potential = 0.;
        for (i, &(h, k)) in points.iter().enumerate() {
            let Some(&(next, value)) = points.get(i + 1) else {
                knots.push([h, k, end, potential]);
                break;
            };
            knots.push([h, k, (value - k) / (next - h), potential]);
            potential += (next - h) * (k * k + k * value + value * value) / 3.;
        }
        Some(Self { knots, floor })
    }
    fn root_conductance(&self, level: f64) -> f64 {
        let i = self.knots.partition_point(|k| k[0] <= level);
        match i.checked_sub(1).map(|i| self.knots[i]) {
            Some([h, k, slope, _]) => k + slope * (level - h),
            None => self.knots[0][1],
        }
    }
    fn value<D: DualNum<Primitive = f64> + Copy>(&self, level: D) -> D {
        let i = self.knots.partition_point(|k| k[0] <= level.re());
        let Some(i) = i.checked_sub(1) else {
            let [h, k, _, _] = self.knots[0];
            return match self.floor {
                Some(_) => D::from(0.),
                None => (level - h) * (k * k),
            };
        };
        let [h, k0, slope, potential] = self.knots[i];
        let rise = level - h;
        let k = rise * slope + k0;
        rise * (k * k + k * k0 + k0 * k0) / 3. + potential
    }
    /// `Φ⁻¹`, at or above the floor.
    fn level<D: DualNum<Primitive = f64> + Copy>(&self, potential: D) -> D {
        let i = self
            .knots
            .partition_point(|k| k[3] <= potential.re())
            .saturating_sub(1);
        let [h, k0, slope, start] = self.knots[i];
        let excess = potential - start;
        if excess.re() < 0. || slope == 0. {
            return excess / (k0 * k0) + h;
        }
        // k³ = k₀³ + 3 m ΔΦ, with m the slope of k.
        let k = (excess * (3. * slope) + k0 * k0 * k0).cbrt();
        excess * 3. / (k * k + k * k0 + k0 * k0) + h
    }
}

/// A validated passage with its fixed elements tabulated.
#[derive(Clone, Debug)]
pub(crate) struct PreparedPassage {
    elements: Vec<PreparedElement>,
}
#[derive(Clone, Debug)]
enum PreparedElement {
    Fixed(Arc<Potential>),
    Gate(Element),
}
impl PreparedPassage {
    pub fn new(passage: &Passage) -> Self {
        let elements = passage
            .elements
            .iter()
            .map(|e| match e.potential(1.) {
                Some(potential) if !e.movable() => PreparedElement::Fixed(Arc::new(potential)),
                _ => PreparedElement::Gate(e.clone()),
            })
            .collect();
        Self { elements }
    }
    /// The law at a positive opening that the passage admits.
    pub fn law(&self, opening: f64) -> PassageLaw {
        let elements = self
            .elements
            .iter()
            .map(|e| match e {
                PreparedElement::Fixed(potential) => potential.clone(),
                PreparedElement::Gate(gate) => {
                    let potential = gate.potential(opening);
                    Arc::new(potential.expect("validated openings admit water"))
                }
            })
            .collect();
        PassageLaw::new(elements)
    }
}

/// A passage at one gate opening.
#[derive(Debug)]
pub(crate) struct PassageLaw {
    elements: Vec<Arc<Potential>>,
    /// The function `T` that compares levels, and its slope when full.
    comparison: Potential,
    full: f64,
}
impl PassageLaw {
    fn new(elements: Vec<Arc<Potential>>) -> Self {
        let sill = elements
            .iter()
            .filter_map(|e| e.floor)
            .fold(f64::NEG_INFINITY, f64::max);
        let knots = |i: fn(&Potential) -> f64| elements.iter().map(move |e| i(e));
        let top = knots(|e| e.knots[e.knots.len() - 1][0]).fold(f64::NEG_INFINITY, f64::max);
        let base = if sill.is_finite() {
            sill
        } else {
            knots(|e| e.knots[0][0]).fold(f64::INFINITY, f64::min)
        };
        // Any increasing function compares levels correctly. A few points
        // suffice to follow the conductance from the sill to the highest roof.
        let count = if top > base { 12 } else { 0 };
        let points: Vec<_> = (0..=count)
            .map(|i| {
                let h = base + (top - base) * (f64::from(i) / 12.).powi(2);
                let loss: f64 = elements
                    .iter()
                    .map(|e| e.root_conductance(h).powi(-2))
                    .sum();
                (h, loss.sqrt().recip())
            })
            .collect();
        let full = points[points.len() - 1].1.powi(2);
        let floor = sill.is_finite().then_some(sill);
        let comparison = Potential::new(floor, points, 0.).expect("every element conducts");
        Self {
            elements,
            comparison,
            full,
        }
    }
    fn residual<D: DualNum<Primitive = f64> + Copy>(&self, source: D, target: D, flow: D) -> D {
        let square = flow * flow;
        let raise = |level: D, e: &Arc<Potential>| e.level(e.value(level) + square);
        let compare = |level: D| self.comparison.value(level);
        let difference = if flow.re() >= 0. {
            compare(source) - compare(self.elements.iter().rev().fold(target, raise))
        } else {
            compare(self.elements.iter().fold(source, raise)) - compare(target)
        };
        difference / self.full
    }
    fn discharge(&self, source: f64, target: f64) -> f64 {
        let drive = self.residual(source, target, 0.);
        if drive == 0. {
            return 0.;
        }
        let sign = drive.signum();
        let excess = |q: f64| sign * self.residual(source, target, sign * q);
        let (mut low, mut high) = (0., (drive.abs() * self.full).sqrt());
        while excess(high) > 0. {
            low = high;
            high *= 2.;
        }
        // Newton steps that leave the bracket are replaced by bisection.
        let mut q = high;
        for _ in 0..200 {
            let f = self.residual(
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
}

/// The pressure law of an open tunnel at one gate position.
pub(crate) enum TunnelLaw<'a> {
    /// `D(H_a, H_b) = R Q|Q|`, with `D` from `physics::mouth_drive`.
    Resistance(&'a Tunnel, f64),
    Passage(PassageLaw),
}
impl<'a> TunnelLaw<'a> {
    /// The law of tunnel `e` at a positive opening.
    pub fn new(p: &'a PreparedProblem<'_>, e: usize, opening: f64) -> Self {
        let tunnel = &p.case().system.tunnels[e];
        match &p.data.topology.passages[e] {
            Some(passage) => Self::Passage(passage.law(opening)),
            None => Self::Resistance(
                tunnel,
                crate::operation::data::gate_resistance(tunnel, opening),
            ),
        }
    }
    /// Zero where the flow satisfies the law. In metres; for a passage, metres
    /// of loss when it flows full.
    pub fn residual<D: DualNum<Primitive = f64> + Copy>(&self, source: D, target: D, flow: D) -> D {
        match self {
            Self::Resistance(tunnel, r) => {
                super::physics::mouth_drive(tunnel, *r, source, target) - flow * flow.abs() * *r
            }
            Self::Passage(law) => law.residual(source, target, flow),
        }
    }
    /// The flow between known heads, m³/s. Capacity and direction are not
    /// imposed. An ideal link returns zero: conservation determines its flow.
    pub fn discharge(&self, source: f64, target: f64) -> f64 {
        match self {
            Self::Resistance(_, 0.) => 0.,
            Self::Resistance(tunnel, r) => {
                let drive = super::physics::mouth_drive(tunnel, *r, source, target);
                drive.signum() * (drive.abs().sqrt() / r.sqrt())
            }
            Self::Passage(law) => law.discharge(source, target),
        }
    }
    /// Scale of the residual that reconstruction solves to a fixed relative
    /// accuracy. Shallow flow has a small loss compared with a full passage
    /// and needs a finer scale.
    pub fn scale(&self) -> f64 {
        use crate::numerics::accuracy::HEAD;
        match self {
            Self::Resistance(..) => HEAD,
            Self::Passage(_) => 1e-3 * HEAD,
        }
    }
    /// Whether a common shift of both heads changes the flow.
    pub fn depends_on_elevation(&self) -> bool {
        match self {
            Self::Resistance(..) => false,
            Self::Passage(law) => law.elements.iter().any(|e| e.knots.len() > 1),
        }
    }
}

impl PreparedProblem<'_> {
    /// The optimization models state one resistance per gate position. Refuse a
    /// tunnel whose law they would misrepresent.
    pub(crate) fn require_optimizable_tunnels(&self) -> Result<(), Error> {
        let tunnels = &self.case().system.tunnels;
        match tunnels.iter().find(|t| t.passage.is_some()) {
            None => Ok(()),
            Some(t) => Err(Error::Input(format!(
                "{}: optimization does not support a passage yet; use reconstruct and validate_replay with prescribed controls",
                t.name
            ))),
        }
    }
}
