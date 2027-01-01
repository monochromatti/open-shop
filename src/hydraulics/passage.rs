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
//! when the passage is full, and in an open section above the height of its
//! table of widths. For `Q ≥ 0`, with `N` the level needed,
//!
//! ```text
//!   F = S − D,    S = T(H_source),    D = T(N(H_target, Q, b)),
//! ```
//!
//! and with the ends exchanged otherwise. Each part depends on one end level,
//! the flow `Q` and the gate opening `b`.
//!
//! **Measured elements.** Some elements are known by measurement only. A rating
//! gives the discharge `R(h)` at water level `h` when nothing below hinders it.
//! With `H_b` below the crest the law above reads `Q² = Φ(H_a)`, so
//!
//! ```text
//!   Φ(h) = R(h)².
//! ```
//!
//! Where the level needed is computed, `Φ` must have an inverse, so `R` rises
//! strictly. Where water below can rise above the crest, `R` also starts at
//! zero, and `dΦ/dh = 2 R R'` does not fall as a gate opens. The flow
//! `Q² = Φ(H_a) − Φ(H_b)` then rises with the opening at all levels.
//!
//! A measured loss gives the drop `ℓ(Q, h)` directly, with `h` the level on one
//! side. The level needed is `H + ℓ`, which solves `x = H + ℓ(Q, x)` where the
//! table refers to the supplying side.
//!
//! **Free fall.** Where water falls freely from the last element, the
//! discharge depends on the source level and the opening only. It solves
//! `N(floor, Q, b) = H_source`; one element alone passes `Q = √Φ(H_source)`.

use crate::model::PreparedTunnel;
use crate::numerics::accuracy::{PHYSICAL, ROUNDING};
use crate::numerics::curve::CurveFamily;
use crate::operation::data::TunnelPosition;
use crate::{Bounds, Error, PreparedProblem, TableCurve};
use num_dual::{Dual64, DualNum, first_derivative};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;
use std::sync::Arc;

const GRAVITY: f64 = 9.81;
/// Contraction of critical flow over a crest: the depth there is 2/3 of the
/// upstream head.
const CRITICAL_CONTRACTION: f64 = 2. / 3.;
/// Below this depth, m, a wet element keeps the conductance it has here. The
/// inverse of `Φ` would otherwise be infinitely steep at the floor.
const FILM: f64 = 0.01;
/// Opening below which a free fall passes in proportion to the opening, so
/// that a shut gate has a slope to open with.
const LEAST_OPENING: f64 = 1e-4;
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
    /// A crest at `level` that water passes without loss. No water passes below.
    Sill { level: f64 },
    /// Loses `factor · Q|Q|` metres (s²/m⁵) at every level: always submerged.
    /// If `movable`, it is the gate, which loses `factor / opening · Q|Q|`.
    Loss {
        factor: f64,
        #[serde(default)]
        movable: bool,
    },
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
    /// Measured free discharge `R` (m³/s): one curve per opening, from the
    /// water level above it (m), nondecreasing in level and opening. Linear
    /// between the data and beyond the highest level; no water passes below the
    /// lowest level. Several openings make this the gate of the passage.
    Rating {
        openings: Vec<f64>,
        discharge: Vec<TableCurve>,
    },
    /// Measured head loss (m): one curve per water level, from the flow (m³/s),
    /// positive from source to target. Curves pass through zero loss at zero
    /// flow and do not decrease. Those that start at zero flow count in both
    /// directions. The loss is linear between the data and beyond the largest
    /// flow, and holds the nearest curve outside the levels.
    MeasuredLoss {
        /// The side of the element on which `levels` are measured.
        #[serde(default)]
        reference: ReferenceLevel,
        levels: Vec<f64>,
        loss: Vec<TableCurve>,
    },
}
/// One side of a passage element.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ReferenceLevel {
    Upstream,
    #[default]
    Downstream,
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
/// Discharge of a rating by level, linear beyond its data but not negative.
fn rated(curve: &TableCurve, level: f64) -> f64 {
    curve.extended_value(level).max(0.)
}
fn critical_contraction() -> f64 {
    CRITICAL_CONTRACTION
}

impl Element {
    /// Loses `factor · Q|Q|` metres (s²/m⁵) and is always submerged.
    pub fn loss(factor: f64) -> Self {
        let movable = false;
        Self::Loss { factor, movable }
    }
    /// A gate that loses `factor / opening · Q|Q|` metres (s²/m⁵) and is always
    /// submerged.
    pub fn loss_gate(factor: f64) -> Self {
        let movable = true;
        Self::Loss { factor, movable }
    }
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
    /// An outlet, spillway or weir whose free discharge is known by water level.
    pub fn rating(discharge: TableCurve) -> Self {
        Self::gate_with_rating(vec![1.], vec![discharge])
    }
    /// A gate whose free discharge is known by water level at each opening.
    pub fn gate_with_rating(openings: Vec<f64>, discharge: Vec<TableCurve>) -> Self {
        Self::Rating {
            openings,
            discharge,
        }
    }
    /// A head loss (m) measured by flow (m³/s), the same at every water level.
    pub fn measured_loss(loss: TableCurve) -> Self {
        Self::MeasuredLoss {
            reference: ReferenceLevel::default(),
            levels: vec![0.],
            loss: vec![loss],
        }
    }
    /// A channel known by its flow (m³/s) at differences between the source and
    /// target level (m), one curve per reference level. The flow must rise
    /// strictly with the difference.
    pub fn channel_with_flow(
        reference: ReferenceLevel,
        levels: Vec<f64>,
        flow: &[TableCurve],
    ) -> Result<Self, Error> {
        let inverse = |c: &TableCurve| TableCurve::new(c.values().into(), c.coordinates().into());
        Ok(Self::MeasuredLoss {
            reference,
            levels,
            loss: flow.iter().map(inverse).collect::<Result<_, _>>()?,
        })
    }
    fn openings(&self) -> Option<&[f64]> {
        match self {
            Self::Measured { openings, .. } | Self::Rating { openings, .. } => Some(openings),
            _ => None,
        }
    }
    fn movable(&self) -> bool {
        match self {
            Self::Loss { movable, .. } | Self::Opening { movable, .. } => *movable,
            _ => self.openings().is_some_and(|b| b.len() > 1),
        }
    }
    /// Level above which the conductance is taken as that of a full element.
    fn full_level(&self) -> f64 {
        let last = |curves: &[TableCurve]| {
            let ends = curves.iter().map(|c| c.coordinates()[c.values().len() - 1]);
            ends.fold(f64::NEG_INFINITY, f64::max)
        };
        match self {
            Self::Reach { floor, section, .. } | Self::Opening { floor, section, .. } => {
                floor + section.height()
            }
            Self::Measured { conductance, .. } => last(conductance),
            Self::Rating { discharge, .. } => last(discharge),
            Self::Sill { .. } | Self::Loss { .. } | Self::MeasuredLoss { .. } => f64::NEG_INFINITY,
        }
    }
    /// Whether the flow can change without a change in the loss.
    fn sometimes_free(&self) -> bool {
        let loss = match self {
            Self::Sill { .. } => return true,
            Self::MeasuredLoss { loss, .. } => loss,
            _ => return false,
        };
        let mut steps = loss.iter().flat_map(|c| c.values().windows(2));
        steps.any(|w| w[1] <= w[0])
    }
    fn validate(&self) -> Result<(), &'static str> {
        let positive = |v: f64| v.is_finite() && v > 0.;
        let valid = match self {
            Self::Sill { level } => level.is_finite(),
            Self::Loss { factor, .. } => positive(*factor),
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
            Self::Rating {
                openings,
                discharge,
            } => {
                !openings.is_empty()
                    && openings.len() == discharge.len()
                    && openings.iter().all(|b| (0. ..=1.).contains(b))
                    && openings.windows(2).all(|w| w[1] > w[0])
                    && discharge
                        .iter()
                        .all(|c| c.values()[0] >= 0. && c.values().windows(2).all(|w| w[1] >= w[0]))
                    && discharge.windows(2).all(|c| {
                        let mut levels = c.iter().flat_map(|c| c.coordinates());
                        levels.all(|&h| rated(&c[0], h) <= rated(&c[1], h))
                    })
            }
            Self::MeasuredLoss {
                reference: _,
                levels,
                loss,
            } => {
                if !MeasuredLoss::valid(levels, loss) {
                    return Err(
                        "measured losses need one curve per ordered level, which rise from zero loss at zero flow without a fall, and change by less than the level itself",
                    );
                }
                true
            }
        };
        if !valid {
            return Err(
                "a passage element needs a finite floor, positive losses, a contraction in (0,1], a roof where the full section or a gate edge is used, and ordered openings with nonnegative conductances or discharges that do not fall as the water level or the opening rises",
            );
        }
        Ok(())
    }

    /// The potential at one opening, or none if no water can pass.
    fn potential<K: Number>(&self, opening: K, film: f64) -> Option<Potential<K>> {
        let share = |openings: &[f64]| {
            let above = openings
                .partition_point(|&b| b <= opening.re())
                .clamp(1, openings.len().max(2) - 1);
            let (low, high) = (above - 1, above.min(openings.len() - 1));
            let share = if low == high {
                K::from(0.)
            } else {
                (opening - openings[low]) / (openings[high] - openings[low])
            };
            (low, high, share)
        };
        let union = |a: &TableCurve, b: &TableCurve| {
            let mut levels = [a.coordinates(), b.coordinates()].concat();
            levels.sort_by(f64::total_cmp);
            levels.dedup();
            levels
        };
        let point = |(level, root): (f64, f64)| (K::from(level), K::from(root));
        match self {
            Self::Loss { factor, movable } => {
                let share = if *movable { opening } else { K::from(1.) };
                let points = vec![(K::from(0.), (share / *factor).sqrt())];
                Potential::new(None, points, 0., film)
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
                Potential::new(Some(*floor), points, end, film)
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
                Potential::new(Some(*floor), points, end, film)
            }
            Self::Measured {
                openings,
                conductance,
            } => {
                let (low, high, share) = share(openings);
                let (a, b) = (&conductance[low], &conductance[high]);
                let levels = union(a, b);
                let points: Vec<_> = levels
                    .into_iter()
                    .map(|h| {
                        let (narrow, wide) = (measured_root(a, h), measured_root(b, h));
                        (K::from(h), share * (wide - narrow) + narrow)
                    })
                    .collect();
                let dry = points.iter().take_while(|p| p.1.re() == 0.);
                let floor = dry.last().map(|p| p.0.re());
                Potential::new(floor, points, 0., film)
            }
            Self::Rating {
                openings,
                discharge,
            } => {
                let (low, high, share) = share(openings);
                let (a, b) = (&discharge[low], &discharge[high]);
                let points: Vec<_> = union(a, b)
                    .into_iter()
                    .map(|h| {
                        let (narrow, wide) = (rated(a, h), rated(b, h));
                        (K::from(h), share * (wide - narrow) + narrow)
                    })
                    .collect();
                Potential::from_discharge(points)
            }
            Self::Sill { .. } | Self::MeasuredLoss { .. } => None,
        }
    }
}

/// Whether every curve rises strictly once it is positive.
fn rise(discharge: &[TableCurve]) -> bool {
    let mut steps = discharge.iter().flat_map(|c| c.values().windows(2));
    steps.all(|r| r[1] > r[0] || r[1] == 0.)
}

/// Whether `R R'` rises with the opening at every level. Let `R` be linear
/// between two openings, `R = R₀ + s D` with `D = R₁ − R₀`. Then
///
/// ```text
///   d(R R')/ds = (R D)' = R' D + R D',
/// ```
///
/// which is linear in `s`, and in the level between two data points. It has to
/// be nonnegative at the ends of these ranges.
fn rise_with_opening(discharge: &[TableCurve]) -> bool {
    discharge.windows(2).all(|c| {
        let mut levels = [c[0].coordinates(), c[1].coordinates()].concat();
        levels.sort_by(f64::total_cmp);
        levels.dedup();
        levels.windows(2).all(|h| {
            let [narrow, wide] = [&c[0], &c[1]].map(|c| at_ends(c, h));
            let apart = [wide[0] - narrow[0], wide[1] - narrow[1]];
            [narrow, wide].iter().all(|r| {
                let rises = |i: usize| (r[1] - r[0]) * apart[i] + r[i] * (apart[1] - apart[0]);
                let rounding = ROUNDING * wide[1] * wide[1];
                rises(0) >= -rounding && rises(1) >= -rounding
            })
        })
    })
}
fn at_ends(curve: &TableCurve, levels: &[f64]) -> [f64; 2] {
    [rated(curve, levels[0]), rated(curve, levels[1])]
}

/// Passive elements in series, from source to target.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(transparent)]
pub struct Passage {
    pub elements: Vec<Element>,
}
impl From<Element> for Passage {
    fn from(element: Element) -> Self {
        Self::new(vec![element])
    }
}
impl Passage {
    pub fn new(elements: Vec<Element>) -> Self {
        Self { elements }
    }
    /// The factor `R` if the whole law is `H_a − H_b = R / b · Q|Q|` at an
    /// opening `b`. Zero without any element.
    pub(crate) fn loss_factor(&self) -> Option<f64> {
        if self.has_gate() && self.elements.len() > 1 {
            return None;
        }
        self.elements.iter().try_fold(0., |sum, e| match e {
            Element::Loss { factor, .. } => Some(sum + factor),
            _ => None,
        })
    }
    /// Discharge in m³/s between two water levels in m, positive from source
    /// to target. `opening` sets the gate, if the passage has one; zero shuts it.
    pub fn discharge(&self, opening: f64, source: f64, target: f64) -> Result<f64, Error> {
        if !source.is_finite() || !target.is_finite() {
            return Err(Error::Input("a passage needs finite water levels".into()));
        }
        self.validate(false)
            .and_then(|()| self.validate_openings(Bounds::new(opening, opening)))
            .map_err(|e| Error::Input(e.into()))?;
        if opening == 0. {
            return Ok(0.);
        }
        let prepared = PreparedPassage::new(self);
        Ok(prepared.law(opening).discharge(source, target))
    }
    /// Discharge in m³/s at a source level in m when water falls freely from the
    /// last element, as at the head of a river.
    pub fn free_discharge(&self, opening: f64, source: f64) -> Result<f64, Error> {
        if !source.is_finite() {
            return Err(Error::Input("a passage needs finite water levels".into()));
        }
        self.validate(true)
            .and_then(|()| self.validate_openings(Bounds::new(opening, opening)))
            .map_err(|e| Error::Input(e.into()))?;
        if self.rated_levels().is_some_and(|rated| source < rated.min) {
            return Ok(0.);
        }
        Ok(PreparedPassage::falling(self).free_discharge(source, opening))
    }
    /// Check the passage of a tunnel. `falls` tells whether water falls freely
    /// from its last element.
    pub(crate) fn validate(&self, falls: bool) -> Result<(), &'static str> {
        self.validate_elements()?;
        if falls {
            self.validate_free_fall()?;
        }
        self.validate_ratings(falls)?;
        if self.elements.iter().all(Element::sometimes_free) {
            return Err("a passage needs an element whose loss always rises with the flow");
        }
        Ok(())
    }
    fn validate_elements(&self) -> Result<(), &'static str> {
        self.elements.iter().try_for_each(Element::validate)?;
        let gates = self.elements.iter().filter(|e| e.movable()).count();
        if self.elements.is_empty() || gates > 1 {
            return Err("a passage needs at least one element and at most one gate");
        }
        Ok(())
    }
    fn validate_ratings(&self, falls: bool) -> Result<(), &'static str> {
        let last = self.elements.len() - 1;
        if falls && last == 0 {
            return Ok(());
        }
        for (i, element) in self.elements.iter().enumerate() {
            let Element::Rating { discharge, .. } = element else {
                continue;
            };
            if !rise(discharge) {
                return Err(
                    "a rating in series with other elements, or with water below it that can rise, must rise strictly once water passes",
                );
            }
            if falls && i == last {
                continue;
            }
            if discharge.iter().any(|c| c.values()[0] > 0.) {
                return Err("a rating must start at zero discharge where water below it can rise");
            }
            if !rise_with_opening(discharge) {
                return Err(
                    "where water below a gate can rise, the slope of its squared discharge, dR²/dh, may not fall as the gate opens; a wider opening would pass less water",
                );
            }
        }
        Ok(())
    }
    /// Check a passage behind turbines or pumps, which set the flow. It may be
    /// free of loss.
    pub(crate) fn validate_outlet(&self) -> Result<(), &'static str> {
        self.validate_elements()?;
        if self.has_gate() {
            return Err("the outlet of a plant has no gate");
        }
        self.validate_ratings(false)?;
        self.validate_openings(Bounds::new(1., 1.))
    }
    /// The highest elevation below which no water passes at rest, without a gate.
    pub(crate) fn highest_floor(&self) -> Option<f64> {
        let floors = self.elements.iter().filter_map(|e| match e {
            Element::Sill { level } => Some(*level),
            e => e.potential(1., 0.).and_then(|e| e.floor),
        });
        floors.reduce(f64::max)
    }
    pub(crate) fn has_gate(&self) -> bool {
        self.elements.iter().any(Element::movable)
    }
    /// Check that water can fall freely from the last element.
    fn validate_free_fall(&self) -> Result<(), &'static str> {
        let falls = |e: &Element| match e {
            Element::Sill { .. } => true,
            e => e.potential(1., 0.).is_some_and(|e| e.floor.is_some()),
        };
        if !self.elements.last().is_some_and(falls) {
            return Err("water can only fall freely from an element with a floor");
        }
        Ok(())
    }
    /// Range of levels in which the first element is measured, if it is.
    pub(crate) fn rated_levels(&self) -> Option<Bounds> {
        let Some(Element::Rating { discharge, .. }) = self.elements.first() else {
            return None;
        };
        let range = discharge.iter().map(|c| c.coordinates());
        Some(
            range.fold(Bounds::new(f64::NEG_INFINITY, f64::INFINITY), |range, x| {
                Bounds::new(range.min.max(x[0]), range.max.min(x[x.len() - 1]))
            }),
        )
    }
    /// Largest flows, in both directions, for which all losses are measured.
    pub(crate) fn measured_flows(&self) -> Bounds {
        let mut range = Bounds::new(f64::NEG_INFINITY, f64::INFINITY);
        for element in &self.elements {
            let Element::MeasuredLoss { loss, .. } = element else {
                continue;
            };
            for curve in loss {
                let x = curve.coordinates();
                let last = x[x.len() - 1];
                range.min = range.min.max(if x[0] < 0. { x[0] } else { -last });
                range.max = range.max.min(last);
            }
        }
        range
    }
    /// Check that the passage can take every opening in `range`.
    pub(crate) fn validate_openings(&self, range: Bounds) -> Result<(), &'static str> {
        let open_or_shut = range.min == range.max && [0., 1.].contains(&range.min);
        let gate = self.elements.iter().find(|e| e.movable());
        let valid = match gate {
            None => open_or_shut,
            Some(_) if !(0. <= range.min && range.max <= 1.) => false,
            Some(gate) if range.max > 0. => {
                let measured = gate.openings().unwrap_or(&[0., 1.]);
                let least = LEAST_OPENING.clamp(range.min, range.max);
                measured[0] <= range.min
                    && range.max <= measured[measured.len() - 1]
                    && measured
                        .iter()
                        .copied()
                        .filter(|&b| range.min < b && b < range.max)
                        .chain([range.min, least, range.max])
                        .all(|b| b == 0. || gate.potential(b, FILM).is_some())
            }
            Some(_) => true,
        };
        let passable = self.elements.iter().filter(|e| !e.movable()).all(|e| {
            matches!(e, Element::MeasuredLoss { .. } | Element::Sill { .. })
                || e.potential(1., FILM).is_some()
        });
        if !valid || !passable {
            return Err(
                "a passage without a gate element is open (1) or shut (0); a gate opens within [0,1] and its measured range, where some water can pass",
            );
        }
        Ok(())
    }
}

/// `Φ(H) = ∫ G dh`, stated by its root `r`, which is linear between knots:
///
/// ```text
///   r = √G    Φ is cubic
///   r = R     Φ = R² is quadratic, for a rating
/// ```
///
/// The numbers `K` carry derivatives with respect to the opening of a gate.
#[derive(Clone, Debug)]
pub(crate) struct Potential<K = f64> {
    /// Level, root, its slope above the level, and `Φ`.
    knots: Vec<[K; 4]>,
    /// Whether the root is the free discharge.
    rated: bool,
    /// Elevation below which no water passes, if any.
    floor: Option<f64>,
}
impl<K: Number> Potential<K> {
    /// From `(level, √G)` at increasing levels and the slope of `√G` beyond the
    /// last. None if the conductance is zero throughout. With a `film` (m) the
    /// conductance does not vanish at the floor.
    fn new(floor: Option<f64>, points: Vec<(K, K)>, end: f64, film: f64) -> Option<Self> {
        if points.last()?.1.re() <= 0. {
            return None;
        }
        let points = match floor {
            None => points,
            Some(floor) if film == 0. => {
                let above = points.partition_point(|p| p.0.re() <= floor);
                [(K::from(floor), K::from(0.))]
                    .into_iter()
                    .chain(points[above..].iter().copied())
                    .collect()
            }
            Some(floor) => {
                // The film ends 1 cm above the floor, or at the last knot
                // where all points lie closer than that.
                let last = points.last()?.0;
                let film = if last.re() < floor + film {
                    last
                } else {
                    K::from(floor + film)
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
        Some(Self {
            knots,
            rated: false,
            floor,
        })
    }
    /// From `(level, R)` at increasing levels. None if no water passes at any.
    fn from_discharge(points: Vec<(K, K)>) -> Option<Self> {
        if points.last()?.1.re() <= 0. {
            return None;
        }
        let first = points.iter().take_while(|p| p.1.re() <= 0.).count();
        let points = &points[first.saturating_sub(1)..];
        let slope = |i: usize| {
            let (a, b) = (points[i], points[i + 1]);
            (b.1 - a.1) / (b.0 - a.0)
        };
        let knots = points.iter().enumerate();
        let knots = knots.map(|(i, &(h, r))| [h, r, slope(i.min(points.len() - 2)), r * r]);
        Some(Self {
            knots: knots.collect(),
            rated: true,
            floor: Some(points[0].0.re()),
        })
    }
    fn root_conductance(&self, level: f64) -> f64 {
        if self.rated {
            // The mean conductance from the floor; `G` itself has jumps.
            let [floor, ..] = self.knots[0];
            let height = level - floor.re();
            return if height > 0. {
                self.root(level) / height.sqrt()
            } else {
                0.
            };
        }
        self.root(level)
    }
    fn root(&self, level: f64) -> f64 {
        let i = self.knots.partition_point(|k| k[0].re() <= level);
        match i.checked_sub(1).map(|i| self.knots[i].map(|v| v.re())) {
            Some([h, k, slope, _]) => k + slope * (level - h),
            None => self.knots[0][1].re(),
        }
    }
    /// `max √G` over the levels up to `highest`.
    fn greatest_root_conductance(&self, highest: f64) -> f64 {
        if self.rated {
            if self.knots[0][1].re() > 0. {
                return f64::INFINITY;
            }
            // `G = 2 R R'` is greatest at the upper end of a segment.
            let ends = self.knots[1..].iter().map(|k| k[0].re());
            let segments = self.knots.iter().zip(ends.chain([f64::INFINITY]));
            let below = segments.take_while(|(k, _)| k[0].re() <= highest);
            let squares = below.map(|(k, end)| {
                let [h, r, slope, _] = k.map(|v| v.re());
                2. * slope * (r + slope * (end.min(highest) - h))
            });
            return squares.fold(0., f64::max).sqrt();
        }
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
        if self.rated {
            return k * k;
        }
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
        if self.rated {
            // The level at which a jump or a constant discharge ends.
            return if excess.re() > 0. && slope.re() > 0. {
                (potential.sqrt() - k0) / slope + h
            } else {
                h
            };
        }
        if excess.re() < 0. {
            return excess / (k0 * k0) + h;
        }
        // k³ = k₀³ + 3 m ΔΦ, with m the slope of k.
        if excess.re() == 0. && k0.re() == 0. {
            return h;
        }
        let k = (excess * slope * 3. + k0 * k0 * k0).cbrt();
        excess * 3. / (k * k + k * k0 + k0 * k0) + h
    }
}

impl Potential {
    /// The factor `R` if the loss is `R Q|Q|` at every level.
    fn resistance(&self) -> Option<f64> {
        let root = self.knots[0][1];
        let constant = |k: &[f64; 4]| k[1] == root && k[2] == 0.;
        let constant = self.floor.is_none() && self.knots.iter().all(constant);
        constant.then(|| root.powi(-2))
    }
    pub fn floor(&self) -> Option<f64> {
        self.floor
    }
    /// `Φ` at a level, m⁶/s².
    pub fn at(&self, level: f64) -> f64 {
        self.value(level)
    }
}

/// Measured head loss `ℓ(Q, h) = H_source − H_target`.
#[derive(Clone, Debug)]
pub(crate) struct MeasuredLoss {
    pub reference: ReferenceLevel,
    pub curves: CurveFamily,
    /// Whether the data start at zero flow and count in both directions.
    symmetric: bool,
}
impl MeasuredLoss {
    fn valid(levels: &[f64], loss: &[TableCurve]) -> bool {
        let rises = |c: &TableCurve| c.values().windows(2).all(|w| w[1] >= w[0]);
        let starts = |c: &TableCurve| c.coordinates()[0] == 0.;
        let ordered = !levels.is_empty()
            && levels.len() == loss.len()
            && levels.iter().all(|h| h.is_finite())
            && levels.windows(2).all(|w| w[1] > w[0]);
        ordered
            && loss.iter().all(|c| {
                let (x, y) = (c.coordinates(), c.values());
                let zero = x.iter().position(|&q| q == 0.);
                rises(c) && zero.is_some_and(|i| y[i] == 0.) && x[x.len() - 1] > 0.
            })
            && loss.iter().all(|c| starts(c) == starts(&loss[0]))
            // The level needed must rise with the level on the other side.
            && levels.windows(2).zip(loss.windows(2)).all(|(h, c)| {
                let mut flows = c.iter().flat_map(|c| c.coordinates());
                flows.all(|&q| {
                    let change = c[1].extended_value(q) - c[0].extended_value(q);
                    change.abs() < h[1] - h[0]
                })
            })
    }
    fn new(reference: ReferenceLevel, levels: &[f64], loss: &[TableCurve]) -> Self {
        Self {
            reference,
            curves: CurveFamily::new(levels.to_vec(), loss.to_vec()),
            symmetric: loss[0].coordinates()[0] == 0.,
        }
    }
    /// `|ℓ|` at the level `h` on the side that the data refer to.
    fn magnitude<D: Number>(&self, flow: D, h: D) -> D {
        if flow.re() >= 0. {
            self.curves.extended_value(flow, h)
        } else if self.symmetric {
            self.curves.extended_value(-flow, h)
        } else {
            -self.curves.extended_value(flow, h)
        }
    }
    /// The level needed on the supplying side of a flow into `receiving`.
    fn raised<D: Number>(&self, receiving: D, flow: D) -> D {
        let supply_is_measured = (flow.re() >= 0.) == (self.reference == ReferenceLevel::Upstream);
        if !supply_is_measured || self.curves.levels().len() == 1 {
            return receiving + self.magnitude(flow, receiving);
        }
        // `x − |ℓ(Q, x)|` rises, and is linear in `x` between the levels.
        let (q, target) = (flow.re(), receiving.re());
        let excess = |x: f64| x - self.magnitude(q, x) - target;
        let levels = self.curves.levels();
        let above = levels.partition_point(|&h| excess(h) <= 0.);
        let (Some(low), Some(&next)) = (above.checked_sub(1), levels.get(above)) else {
            let end = levels[above.min(levels.len() - 1)];
            return receiving + self.magnitude(flow, D::from(end));
        };
        let (a, b) = (excess(levels[low]), excess(next));
        let slope = (b - a) / (next - levels[low]);
        let x = levels[low] - a / slope;
        // Newton steps from the exact value give its derivatives in turn.
        let step = |x: D| x - (x - self.magnitude(flow, x) - receiving) / slope;
        step(step(D::from(x)))
    }
    /// Greatest `√(Q²/|ℓ|)`. A segment of `ℓ/Q²` is least at one of its ends.
    fn greatest_root_conductance(&self) -> f64 {
        let data = self.curves.curves().iter();
        let points = data.flat_map(|c| c.coordinates().iter().zip(c.values()));
        let squares = points
            .filter(|(q, _)| **q != 0.)
            .map(|(q, loss)| q * q / loss.abs());
        squares.fold(0., f64::max).sqrt()
    }
}

/// One element, prepared where the gate leaves it fixed.
#[derive(Debug)]
enum Stage {
    Sill(f64),
    Fixed(Potential),
    Measured(MeasuredLoss),
    Gate,
}

/// A validated passage with everything tabulated that the gate leaves fixed.
#[derive(Debug)]
pub(crate) struct PreparedPassage {
    /// From source to target.
    elements: Vec<Stage>,
    gate: Option<Element>,
    /// Highest floor of the fixed elements, or `−∞`.
    sill: f64,
    /// The function `T` that compares levels, and its slope when full.
    comparison: Potential,
    full: f64,
    /// Height of the film at each floor, m.
    film: f64,
    /// A passage that consists of one rating: discharge by level and opening.
    rating: Option<CurveFamily>,
    /// Whether water falls freely from the last element.
    falls: bool,
}
impl PreparedPassage {
    pub fn new(passage: &Passage) -> Self {
        Self::with_film(passage, FILM)
    }
    /// For water that falls freely from the last element. Its discharge has
    /// finite slopes without a film.
    pub fn falling(passage: &Passage) -> Self {
        Self {
            falls: true,
            ..Self::with_film(passage, 0.)
        }
    }
    fn with_film(passage: &Passage, film: f64) -> Self {
        let elements: Vec<_> = passage
            .elements
            .iter()
            .map(|e| match e {
                e if e.movable() => Stage::Gate,
                Element::Sill { level } => Stage::Sill(*level),
                Element::MeasuredLoss {
                    reference,
                    levels,
                    loss,
                } => Stage::Measured(MeasuredLoss::new(*reference, levels, loss)),
                e => Stage::Fixed(e.potential(1., film).expect("validated elements conduct")),
            })
            .collect();
        let gate = passage.elements.iter().find(|e| e.movable()).cloned();
        let fixed = || {
            elements.iter().filter_map(|e| match e {
                Stage::Fixed(e) => Some(e),
                _ => None,
            })
        };
        let highest = |a: f64, e: &Potential| a.max(e.floor.unwrap_or(f64::NEG_INFINITY));
        let crests = elements.iter().filter_map(|e| match e {
            Stage::Sill(level) => Some(*level),
            _ => None,
        });
        let sill = fixed().fold(crests.fold(f64::NEG_INFINITY, f64::max), highest);
        // The gate at its positions, from narrow to wide.
        let positions: Vec<Potential> = match &gate {
            None => vec![],
            Some(gate) => gate
                .openings()
                .unwrap_or(&[1.])
                .iter()
                .filter_map(|&b| gate.potential(b, film))
                .collect(),
        };
        let lowest = positions
            .iter()
            .map(|e| highest(f64::NEG_INFINITY, e))
            .reduce(f64::min);
        let base = lowest.map_or(sill, |floor| floor.max(sill));
        let open: Vec<_> = fixed().chain(positions.last()).collect();
        let top = passage.elements.iter().map(Element::full_level);
        let top = top.fold(f64::NEG_INFINITY, f64::max);
        let floor = base.is_finite().then_some(base);
        let base = floor.unwrap_or_else(|| {
            let first = open.iter().map(|e| e.knots[0][0]);
            first.reduce(f64::min).unwrap_or(0.)
        });
        let measured: f64 = elements
            .iter()
            .filter_map(|e| match e {
                Stage::Measured(loss) => Some(loss.greatest_root_conductance().powi(-2)),
                _ => None,
            })
            .sum();
        // Any increasing function compares levels correctly. A few points
        // suffice to follow the conductance from the sill to the highest roof.
        // An open section conducts ever more as it fills. Its loss is counted
        // in metres from the height of its table on, so that the accuracy of
        // the residual does not depend on how deep the section could be.
        let count = if top > base { 12 } else { 0 };
        let points: Vec<_> = (0..=count)
            .map(|i| {
                let h = base + (top - base).max(0.) * (f64::from(i) / 12.).powi(2);
                let loss: f64 = open.iter().map(|e| e.root_conductance(h).powi(-2)).sum();
                (h, (loss + measured).sqrt().recip())
            })
            .collect();
        // Without any loss the levels are compared as they are. Only the outlet
        // of a plant, which sets the flow, can be so.
        let lossless = |(h, root): (f64, f64)| (h, if root.is_finite() { root } else { 1. });
        let points: Vec<_> = points.into_iter().map(lossless).collect();
        let full = points[points.len() - 1].1.powi(2);
        let comparison = Potential::new(floor, points, 0., FILM).expect("every element conducts");
        let rating = match passage.elements.as_slice() {
            [
                Element::Rating {
                    openings,
                    discharge,
                },
            ] => Some(CurveFamily::new(openings.clone(), discharge.clone())),
            _ => None,
        };
        Self {
            elements,
            gate,
            sill,
            comparison,
            full,
            film,
            rating,
            falls: false,
        }
    }
    /// Whether water passes at an opening. Over a shut gate it does only where
    /// it falls freely and a law of the gate says so.
    pub fn conducts(&self, opening: f64) -> bool {
        opening > 0. || (self.falls && self.gate.is_some() && self.open_law(0.).is_some())
    }
    /// The law at a positive opening that the passage admits.
    pub fn law<K: Number>(&self, opening: K) -> PassageLaw<'_, K> {
        self.open_law(opening)
            .expect("validated openings admit water")
    }
    /// The law at any opening, or none if the gate then lets no water pass.
    pub fn open_law<K: Number>(&self, opening: K) -> Option<PassageLaw<'_, K>> {
        let gate = match &self.gate {
            Some(gate) => Some(gate.potential(opening, self.film)?),
            None => None,
        };
        let floor = gate.as_ref().and_then(|g| g.floor);
        Some(PassageLaw {
            passage: self,
            sill: floor.map_or(self.sill, |floor| floor.max(self.sill)),
            gate,
        })
    }
    /// The law at the least of several openings, or none if no water passes
    /// there or its discharge is approximated.
    pub fn least_law(&self, opening: f64) -> Option<PassageLaw<'_>> {
        let approximate = self.falls && opening < LEAST_OPENING && self.open_law(0.).is_none();
        (!approximate).then(|| self.law(opening))
    }
    /// The discharge ratings by opening, if the passage consists of them.
    pub fn rating(&self) -> Option<&CurveFamily> {
        self.rating.as_ref()
    }
    /// Discharge in m³/s at the source level when water falls freely from the
    /// last element. A passage without a gate ignores the opening.
    pub fn free_discharge<D: Number>(&self, source: D, opening: D) -> D {
        if let Some(rating) = &self.rating {
            return rating.extended_value(source, opening);
        }
        if self.gate.is_none() {
            let law = self.law(1.);
            return law.with_derivatives(source, law.free_flow(source.re()));
        }
        if opening.re() < LEAST_OPENING && self.open_law(0.).is_none() {
            let least = self.free_discharge(source, D::from(LEAST_OPENING));
            return least * opening / LEAST_OPENING;
        }
        let flow = self.law(opening.re()).free_flow(source.re());
        self.law(opening).with_derivatives(source, flow)
    }
}

/// The passage from the turbines or pumps of a plant to the receiving water.
/// The plant sets the flow `Q ≥ 0`.
impl PreparedPassage {
    /// The water level `N(H, Q)` behind the machines, for a receiving level `H`.
    /// It rises with both.
    pub fn outlet_level<D: Number>(&self, flow: D, receiving: D) -> D {
        let law = self.law(1.);
        let order = (0..self.elements.len()).rev();
        order.fold(receiving, |level, i| law.raised(level, flow, i))
    }
    /// Range of the level behind the machines.
    pub fn outlet_levels(&self, flow: Bounds, receiving: Bounds) -> Bounds {
        Bounds::new(
            self.outlet_level(flow.min, receiving.min),
            self.outlet_level(flow.max, receiving.max),
        )
    }
    /// Whether the level behind the machines depends on their discharge.
    pub fn loses_head(&self) -> bool {
        self.elements.iter().any(|e| !matches!(e, Stage::Sill(_)))
    }
    /// The factor `R` if the loss is `R Q|Q|` at every level.
    pub fn resistance(&self) -> Option<f64> {
        let mut elements = self.elements.iter();
        elements.try_fold(0., |sum, e| match e {
            Stage::Fixed(e) => Some(sum + e.resistance()?),
            _ => None,
        })
    }
    /// Whether the loss depends on the receiving level.
    pub fn depends_on_elevation(&self) -> bool {
        self.elements.iter().any(|e| match e {
            Stage::Sill(_) => true,
            // A gate with a loss factor for each opening.
            Stage::Gate => self
                .gate
                .as_ref()
                .and_then(|g| g.potential(1., 0.))
                .is_none_or(|e| e.resistance().is_none()),
            Stage::Fixed(e) => e.resistance().is_none(),
            Stage::Measured(e) => e.curves.levels().len() > 1,
        })
    }
    /// A line `a + s (H − H_min)` above `N(H, Q)` over the receiving levels, as
    /// `[a, s]`. `N` is convex where the losses do not depend on the level.
    /// Otherwise `N(x) ≤ N(b)` for `x` in an interval `[a, b]`, and best-first
    /// halving bounds the largest overshoot above the chord.
    pub fn line_above_outlet(&self, flow: f64, receiving: Bounds) -> [f64; 2] {
        use crate::numerics::accuracy::{LINEAR, ROUNDING};
        let level = |h: f64| self.outlet_level(flow, h);
        let width = receiving.max - receiving.min;
        let (low, high) = (level(receiving.min), level(receiving.max));
        if width <= 0. {
            return [high, 0.];
        }
        let convex = self.elements.iter().all(|e| match e {
            Stage::Sill(_) => true,
            Stage::Fixed(e) => e.resistance().is_some(),
            Stage::Measured(e) => e.curves.levels().len() == 1,
            Stage::Gate => false,
        });
        let slope = (high - low) / width;
        let rise = high - low;
        let shift = if convex || rise <= 0. {
            0.
        } else {
            const OUTLET_HALVINGS: usize = 128;
            let chord = |h: f64| low + slope * (h - receiving.min);
            let tol = (LINEAR * rise).max(ROUNDING * high.abs().max(1.));
            crate::numerics::interval_upper_bound(
                receiving,
                tol,
                LINEAR * width,
                OUTLET_HALVINGS,
                level,
                |a, _fa, _b, fb| fb - chord(a),
                |x, fx| fx - chord(x),
            )
            .max(0.)
        };
        [low + shift, slope]
    }
    /// The elements from the receiving water to the machines.
    pub fn outlet_stages(&self) -> impl Iterator<Item = OutletStage<'_>> {
        self.elements.iter().rev().map(|e| match e {
            Stage::Sill(level) => OutletStage::Sill(*level),
            Stage::Measured(loss) => OutletStage::Measured { loss },
            Stage::Fixed(e) => match e.resistance() {
                Some(factor) => OutletStage::Loss(factor),
                None => OutletStage::Conducting(e),
            },
            Stage::Gate => unreachable!("the outlet of a plant has no gate"),
        })
    }
}
/// How one element raises the level `H` on its receiving side to `E`.
pub(crate) enum OutletStage<'a> {
    /// `E = max(H, z)`.
    Sill(f64),
    /// `E = H + R Q²`.
    Loss(f64),
    /// `E = H + ℓ(Q, h)` with `h = E` if measured on the supplying side.
    Measured { loss: &'a MeasuredLoss },
    /// `Φ(E) = Φ(H) + Q²`.
    Conducting(&'a Potential),
}

impl OutletStage<'_> {
    /// `E` for `H` and `Q ≥ 0`.
    pub fn raise(&self, level: f64, flow: f64) -> f64 {
        match self {
            Self::Sill(crest) => level.max(*crest),
            Self::Loss(factor) => level + factor * flow * flow,
            Self::Measured { loss } => loss.raised(level, flow),
            Self::Conducting(e) => e.level(e.value(level) + flow * flow),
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
    /// Slopes with which an optimization takes its steps, from the exact
    /// `gradient` of a level needed, `T(N(H, Q, b))`, at `[H, Q, b]`. The equation
    /// stays exact.
    ///
    /// The loss is linear in a small flow. In a dry passage `Q = 0`, but all
    /// slopes of the equation vanish and would leave `Q` open.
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
        let [level, loss, opening] = gradient;
        let sign = if q < 0. { -1. } else { 1. };
        let loss = sign * (sign * loss).max(self.least_slope());
        [level, loss, opening.min(-(loss * q).abs() / b)]
    }
    /// `step_slopes` for the discharge of a free fall, at the level and the
    /// opening `b`. A rating of an opening is linear, so its slope is exact.
    pub fn falling_step_slopes(&self, gradient: [f64; 3], [level, b, _]: [f64; 3]) -> [f64; 3] {
        if self.rating.is_some() || self.gate.is_none() || b <= 0. {
            return gradient;
        }
        let share = self.free_discharge(level, b) / b;
        [gradient[0], gradient[1].max(share), 0.]
    }
    /// The highest level at which the last element of a free fall lets no
    /// water in, just below its floor. A rating can jump at the floor.
    pub fn outlet_floor(&self) -> f64 {
        let floor = |e: Potential| e.floor;
        match self.elements.last() {
            Some(Stage::Sill(level)) => Some(*level),
            Some(Stage::Fixed(e)) => e.floor,
            // The floor of a measured gate is lowest where it opens widest.
            Some(Stage::Gate) => self
                .gate
                .as_ref()
                .and_then(|g| g.potential(1., 0.).and_then(floor)),
            _ => None,
        }
        .expect("a validated free fall has a floor")
        .next_down()
    }
    /// Range of the flow that falls freely from a range of the source level, over
    /// the openings in `range`.
    pub fn fall_range(&self, range: Bounds, source: Bounds) -> Bounds {
        let flow = |h, b| self.free_discharge(h, b);
        Bounds::new(flow(source.min, range.min), flow(source.max, range.max))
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
    /// The opening in `range` at which `flow` falls freely from the source level,
    /// or else the nearer end.
    pub fn fall_opening(&self, range: Bounds, source: f64, flow: f64) -> f64 {
        // The discharge increases with the opening.
        let (mut low, mut high) = (range.min, range.max);
        while high - low > 1e-12 {
            let middle = (low + high) / 2.;
            if self.free_discharge(source, middle) < flow {
                low = middle;
            } else {
                high = middle;
            }
        }
        (low + high) / 2.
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
    fn raised<D: Number + From<K>>(&self, level: D, flow: D, i: usize) -> D {
        match (&self.passage.elements[i], &self.gate) {
            (Stage::Sill(crest), _) => {
                let above = level.re() - crest;
                // The slope at contact is the mean of both sides.
                if above > 0. {
                    level
                } else if above < 0. {
                    D::from(*crest)
                } else {
                    (level + *crest) / 2.
                }
            }
            (Stage::Fixed(fixed), _) => fixed.level(fixed.value(level) + flow * flow),
            (Stage::Measured(loss), _) => loss.raised(level, flow),
            (Stage::Gate, Some(gate)) => gate.level(gate.value(level) + flow * flow),
            (Stage::Gate, None) => level,
        }
    }
    /// The part `S` of the residual at the source level.
    pub fn supplied<D: Number + From<K>>(&self, source: D, flow: D) -> D {
        if flow.re() >= 0. {
            return self.compared(source);
        }
        let order = 0..self.passage.elements.len();
        self.compared(order.fold(source, |level, i| self.raised(level, flow, i)))
    }
    /// The part `D` of the residual at the target level.
    pub fn received<D: Number + From<K>>(&self, target: D, flow: D) -> D {
        if flow.re() < 0. {
            return self.compared(target);
        }
        let order = (0..self.passage.elements.len()).rev();
        self.compared(order.fold(target, |level, i| self.raised(level, flow, i)))
    }
    /// The level needed at the source for water to fall freely from the last
    /// element.
    fn needed_free_fall<D: Number + From<K>>(&self, flow: D) -> D {
        let elements = &self.passage.elements;
        let floor = match (elements.last(), &self.gate) {
            (Some(Stage::Sill(level)), _) => Some(*level),
            (Some(Stage::Fixed(e)), _) => e.floor,
            (Some(Stage::Gate), Some(gate)) => gate.floor,
            _ => None,
        };
        // Just below the floor, where also a rating with a jump has `Φ = 0`.
        let floor = D::from(
            floor
                .expect("a validated free fall has a floor")
                .next_down(),
        );
        let order = (0..elements.len()).rev();
        order.fold(floor, |level, i| self.raised(level, flow, i))
    }
    /// The root `Q` of `N(Q) = H_source`, from its value and `dN/dQ`. Newton
    /// steps from the exact value give its derivatives in turn.
    fn with_derivatives<D: Number + From<K>>(&self, source: D, (q, slope): (f64, f64)) -> D {
        if q == 0. {
            return D::from(0.);
        }
        let step = |q: D| q - (self.needed_free_fall(q) - source) / slope;
        step(step(D::from(q)))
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
        let raise = |level: f64, i: usize| self.raised(level, flow, i);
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
        let stages = self.passage.elements.iter().map(|e| match e {
            Stage::Sill(_) => 0.,
            Stage::Fixed(e) => loss(e),
            Stage::Measured(e) => e.greatest_root_conductance().powi(-2),
            Stage::Gate => self.gate.as_ref().map_or(0., loss),
        });
        stages.sum()
    }
    /// Discharge `Q` of a free fall and `dN/dQ` there.
    fn free_flow(&self, source: f64) -> (f64, f64) {
        if source <= self.sill {
            return (0., 0.);
        }
        // `N` increases with `Q`, from the sill.
        let excess = |q: Dual64| self.needed_free_fall(q) - source;
        let (mut low, mut high) = (0., self.passage.full.sqrt());
        while excess(high.into()).re < 0. {
            low = high;
            high *= 2.;
        }
        let mut q = high;
        loop {
            let (value, slope) = first_derivative(excess, q);
            if value > 0. {
                high = q;
            } else {
                low = q;
            }
            // Newton steps that leave the bracket are replaced by bisection.
            let next = q - value / slope;
            let next = if low < next && next < high {
                next
            } else {
                (low + high) / 2.
            };
            if value == 0. || (next - q).abs() <= 2. * f64::EPSILON * high {
                return (q, slope);
            }
            q = next;
        }
    }
    pub fn discharge(&self, source: f64, target: f64) -> f64 {
        let only = match (self.passage.elements.as_slice(), &self.gate) {
            ([Stage::Fixed(e)], _) => Some(e),
            ([Stage::Gate], gate) => gate.as_ref(),
            _ => None,
        };
        if let Some(element) = only {
            let square = element.value(source) - element.value(target);
            return square.signum() * square.abs().sqrt();
        }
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

/// How a tunnel links two levels, at every opening of its gate.
#[derive(Clone)]
pub(crate) enum LossLaw {
    /// Always full: `H_a − H_b = R / b · Q|Q|` at opening `b`.
    Pressurized(f64),
    /// Full, partly full or dry, as the levels and the flow decide.
    MixedRegime(Arc<PreparedPassage>),
}
impl LossLaw {
    pub fn new(passage: &Passage) -> Self {
        match passage.loss_factor() {
            Some(factor) => Self::Pressurized(factor),
            None => Self::MixedRegime(Arc::new(PreparedPassage::new(passage))),
        }
    }
    pub fn passage(&self) -> Option<&Arc<PreparedPassage>> {
        match self {
            Self::Pressurized(_) => None,
            Self::MixedRegime(passage) => Some(passage),
        }
    }
    /// The opening in `range` that passes `flow` between two heads, or else the
    /// one that comes nearest.
    pub fn opening(&self, range: Bounds, [source, target]: [f64; 2], flow: f64) -> f64 {
        let drop = source - target;
        match self {
            Self::MixedRegime(passage) => {
                passage.opening_for(range, range.max, &[[source, target, flow]])
            }
            Self::Pressurized(factor) if flow * drop > 0. => {
                (factor * flow * flow.abs() / drop).clamp(range.min, range.max)
            }
            // Only the least flow comes near a flow against the drop.
            Self::Pressurized(_) => range.min,
        }
    }
}

/// The law of an open tunnel at one gate position, with the nodes whose heads
/// it reads.
pub(crate) enum TunnelLaw<'a> {
    /// `H_a − H_b = R Q|Q|`
    Pressurized([usize; 2], f64),
    MixedRegime([usize; 2], PassageLaw<'a>),
    /// `Q = D(H_a, b)`: water falls freely, whatever the level below.
    Fall(usize, &'a PreparedPassage, f64),
}
impl TunnelLaw<'_> {
    /// Zero where the flow satisfies the law. In metres; for a passage, metres
    /// of loss when it flows full; for a free fall, m³/s.
    pub fn residual<D>(&self, head: impl Fn(usize) -> D, flow: D) -> D
    where
        D: DualNum<Primitive = f64> + Copy,
    {
        match self {
            Self::Pressurized([a, b], r) => head(*a) - head(*b) - flow * flow.abs() * *r,
            Self::MixedRegime([a, b], law) => law.residual(head(*a), head(*b), flow),
            Self::Fall(source, passage, opening) => {
                passage.free_discharge(head(*source), D::from(*opening)) - flow
            }
        }
    }
    /// The flow between known heads, m³/s. Capacity and direction are not
    /// imposed. An ideal link returns zero: conservation determines its flow.
    pub fn discharge(&self, head: impl Fn(usize) -> f64) -> f64 {
        match self {
            Self::Pressurized(_, 0.) => 0.,
            Self::Pressurized([a, b], r) => {
                let drive = head(*a) - head(*b);
                drive.signum() * (drive.abs().sqrt() / r.sqrt())
            }
            Self::MixedRegime([a, b], law) => law.discharge(head(*a), head(*b)),
            Self::Fall(source, passage, opening) => passage.free_discharge(head(*source), *opening),
        }
    }
    /// Whether a common shift of both heads changes the flow.
    pub fn depends_on_elevation(&self) -> bool {
        match self {
            Self::Pressurized(..) => false,
            Self::MixedRegime(_, law) => law.passage.depends_on_elevation(),
            Self::Fall(..) => true,
        }
    }
}

impl PreparedProblem<'_> {
    /// Discharge of tunnel `e` over all positions of its gate in interval `j`.
    pub(crate) fn tunnel_flows(
        &self,
        e: usize,
        j: usize,
        head: impl Fn(usize) -> Bounds,
        capacity: Bounds,
    ) -> Bounds {
        let positions = &self.data.operating.tunnels[e][j].positions;
        positions
            .iter()
            .map(|gate| self.tunnel_flow_range(e, gate, &head, capacity))
            .reduce(|a, b| Bounds::new(a.min.min(b.min), a.max.max(b.max)))
            .unwrap_or(capacity)
    }
    /// Discharge of tunnel `e` at one gate position, between ranges of the
    /// heads and within `capacity`.
    pub(crate) fn tunnel_flow_range(
        &self,
        e: usize,
        gate: &TunnelPosition,
        head: impl Fn(usize) -> Bounds,
        capacity: Bounds,
    ) -> Bounds {
        if !gate.conducts {
            return Bounds::new(0., 0.);
        }
        let flow = match &self.data.topology.tunnels[e] {
            PreparedTunnel::Fall(fall) => (fall.passage).fall_range(gate.range, head(fall.source)),
            PreparedTunnel::Link(link) => {
                let [source, target] = link.ends.map(head);
                match &link.loss {
                    LossLaw::Pressurized(_) => {
                        return gate.discharge_bounds(source, target, capacity);
                    }
                    LossLaw::MixedRegime(passage) => passage.flow_range(gate.range, source, target),
                }
            }
        };
        let within = |q: f64| q.clamp(capacity.min, capacity.max);
        Bounds::new(within(flow.min), within(flow.max))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn line_above_outlet_encloses_a_level_dependent_outlet() {
        let section = Section::rectangle(3., 2.).unwrap();
        let passage = PreparedPassage::falling(&Passage::new(vec![
            Element::reach(100., section.clone(), 40., 45.),
            Element::gate(100.2, section),
        ]));
        let receiving = Bounds::new(100.5, 105.5);
        let flow = 12.;
        let [a, slope] = passage.line_above_outlet(flow, receiving);
        for i in 0..=500 {
            let h = receiving.min + (receiving.max - receiving.min) * f64::from(i) / 500.;
            let actual = passage.outlet_level(flow, h);
            let upper = a + slope * (h - receiving.min);
            assert!(
                upper + 1e-9 >= actual,
                "line {upper} below outlet level {actual} at h={h}"
            );
        }
    }

    #[test]
    fn the_opening_inverts_the_loss_and_stops_at_the_range() {
        let range = Bounds::new(0.1, 1.);
        let gate = LossLaw::Pressurized(0.02);
        for opening in [0.1, 0.17, 0.3, 0.62, 1.] {
            for flow in [-8., 8f64] {
                let drop = 0.02 / opening * flow * flow.abs();
                let found = gate.opening(range, [50. + drop, 50.], flow);
                assert!((found - opening).abs() < 1e-12, "{found} {opening}");
            }
        }
        assert_eq!(gate.opening(range, [50.01, 50.], 8.), range.max);
        assert_eq!(gate.opening(range, [90., 50.], 0.1), range.min);
        assert_eq!(gate.opening(range, [40., 50.], 8.), range.min);

        let section = Section::rectangle(2., 1.).unwrap();
        let outlet = PreparedPassage::falling(&Element::gate(40., section).into());
        for opening in [0.17, 0.62] {
            let flow = outlet.free_discharge(50., opening);
            let found = outlet.fall_opening(range, 50., flow);
            assert!((found - opening).abs() < 1e-9, "{found} {opening}");
        }
    }
}
