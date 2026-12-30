//! Planes above and below the discharge of a passage.
//!
//! A passage has no resistance to state a loss with. Its bound rests on two
//! facts instead. The least loss `R Q²` of `PassageLaw::least_loss` enters the
//! energy account like that of a tunnel. And the discharge `Q(H_s, H_r)` from a
//! supplying to a receiving level is monotone:
//!
//! ```text
//!   Q rises with H_s, falls with H_r, and |Q| grows with the opening.
//! ```
//!
//! Over a box of reachable levels we therefore seek planes
//!
//! ```text
//!   Q ≤ α H_s + β H_r + γ,    α ≥ 0 ≥ β,
//! ```
//!
//! with the widest opening where `Q > 0` and the narrowest where `Q < 0`. The
//! same with the ends exchanged bounds `−Q`, and thus `Q` from below.
//!
//! **Constant.** For given slopes, `γ = max Q − α H_s − β H_r`. The level that a
//! flow needs is explicit, `H_s = N(H_r, Q)`, and increases with both. On a cell
//! `[h₀, h₁] × [q₀, q₁]` of receiving levels and flows,
//!
//! ```text
//!   Q − α H_s − β H_r ≤ q₁ − α N(h₀, q₀) − β h₁.
//! ```
//!
//! Halving the cell with the largest right side approaches the maximum from
//! above, so `γ` is valid wherever this stops. Where `Q < 0`, the supplying
//! level and `H_r = N′(H_s, |Q|)` take these roles.
//!
//! **Slopes.** The best plane at a point of the master is a linear program in
//! `(α, β, γ)` over a sample of the law. Its accuracy affects only how close the
//! plane is. A level that cannot change gets the slope zero: any slope would fit
//! it, and a steep one would magnify rounding errors.
//!
//! **Choice.** A position with weight `w` carries no water at `w = 0`. With the
//! least value `m = α min H_s + β max H_r + γ` of the plane over the box,
//!
//! ```text
//!   Q ≤ α H_s + β H_r + γ − (1 − w) m.
//! ```

use super::cuts::Cut;
use crate::Bounds;
use crate::hydraulics::passage::{PassageLaw, PreparedPassage};
use crate::numerics::accuracy::PHYSICAL;
use crate::optimization::nlp::quadratic;
use oximo::expr::{LinearTerms, VarId};
use piqp::{CscMatrix, Problem};
use std::{cmp::Ordering, collections::BinaryHeap, sync::Arc};

/// Flow error of the constant, as a share of the flow range.
const ACCURACY: f64 = 1e-4;
/// Level differences at which the first planes touch the law, as shares of the
/// greatest one.
const DROPS: [f64; 4] = [0.01, 0.04, 0.16, 0.5];
/// Most cells that are halved for one constant.
const CELLS: usize = 1500;
/// Intervals of the sample in a level and in the flow.
const SAMPLES: usize = 10;
/// Greatest slope, in ranges of the flow per range of a level.
const STEEPEST: f64 = 1e3;

/// Head of one end of a passage, with linear estimates on both sides.
#[derive(Clone)]
pub(super) struct End {
    pub above: LinearTerms<'static>,
    pub below: LinearTerms<'static>,
    /// Elevation from which the estimates count.
    pub datum: f64,
    /// Reachable elevations.
    pub range: Bounds,
}

impl End {
    /// A constant level.
    pub fn at(level: f64) -> Self {
        let form = LinearTerms {
            coeffs: Default::default(),
            constant: 0.,
        };
        Self {
            above: form.clone(),
            below: form,
            datum: level,
            range: Bounds::new(level, level),
        }
    }
}

pub(super) fn value(form: &LinearTerms<'_>, x: impl Fn(VarId) -> f64) -> f64 {
    let terms = form.coeffs.iter().map(|&(v, a)| a * x(v));
    form.constant + terms.sum::<f64>()
}

/// A passage at one gate position over one hydraulic step.
pub(super) struct PassageStep {
    pub t: usize,
    pub flow: VarId,
    pub chosen: Option<VarId>,
    /// Flow at this position, m³/s.
    pub range: Bounds,
    pub openings: Bounds,
    pub source: End,
    pub target: End,
    /// Whether water falls freely at the end of the passage.
    pub falls: bool,
    pub passage: Arc<PreparedPassage>,
}

impl PassageStep {
    /// The law at the widest and at the narrowest opening, if that lets water
    /// pass.
    fn laws(&self) -> (PassageLaw<'_>, Option<PassageLaw<'_>>) {
        let Bounds { min, max } = self.openings;
        (self.passage.law(max), self.passage.least_law(min))
    }

    /// Whether the supplying end is the source, for each side of the flow to be
    /// bounded. Nothing but zero lies below the release through a shut gate.
    fn directions(&self, narrow: &Option<PassageLaw<'_>>) -> impl Iterator<Item = bool> + use<> {
        let both = !self.falls || narrow.is_some();
        [Some(true), both.then_some(false)].into_iter().flatten()
    }

    /// Planes that are close in the middle and at the ends of the levels and,
    /// between two bodies of water, where their levels nearly meet: there the
    /// flow changes most with the levels, as `√ΔH`.
    pub fn initial(&self, scale: f64) -> Vec<Cut> {
        let (wide, narrow) = self.laws();
        let middle = |b: Bounds| (b.min + b.max) / 2.;
        let mut rows = Vec::new();
        // Most spillways stay dry. Their planes can wait until water reaches
        // the crest in a solution.
        if wide.discharge(middle(self.source.range), middle(self.target.range)) == 0. {
            return rows;
        }
        for forward in self.directions(&narrow) {
            let side = Side::new(self, &wide, narrow.as_ref().unwrap_or(&wide), forward);
            let sign = if forward { 1. } else { -1. };
            let at = |b: Bounds, share: f64| b.min + share * (b.max - b.min);
            let (supply, receive) = (side.ends.0.range, side.ends.1.range);
            let sample = side.sample();
            let across = [0., 0.5, 1.].map(|share| [at(supply, share), at(receive, 1. - share)]);
            let mut points = across.to_vec();
            if !self.falls {
                let most = supply.max - receive.min;
                for from in [at(supply, 0.5), supply.max] {
                    let near = DROPS.map(|d| (from - d * most).clamp(receive.min, receive.max));
                    points.extend(near.map(|to| [from, to]));
                }
            }
            for levels in points {
                let plane = side.plane(&sample, levels, 1.);
                rows.extend(plane.map(|p| self.row(&p, side.ends, sign, scale)));
            }
        }
        rows
    }

    /// The planes that a point of the master exceeds by more than `tolerance`,
    /// in m³/s. `scale` is the unit of the flow column.
    pub fn violated(&self, x: impl Fn(VarId) -> f64, scale: f64, tolerance: f64) -> Vec<Cut> {
        let share = self.chosen.map_or(1., &x);
        if share < PHYSICAL {
            return vec![];
        }
        let (wide, narrow) = self.laws();
        self.directions(&narrow)
            .filter_map(|forward| {
                let side = Side::new(self, &wide, narrow.as_ref().unwrap_or(&wide), forward);
                let sign = if forward { 1. } else { -1. };
                let flow = sign * x(self.flow) * scale;
                let (supplying, receiving) = side.ends;
                let levels = [
                    value(&supplying.above, &x) + supplying.datum,
                    value(&receiving.below, &x) + receiving.datum,
                ];
                if side.attains(
                    (flow - tolerance) / share,
                    side.chosen_levels(levels, share),
                ) {
                    return None;
                }
                let plane = side.plane(&side.sample(), levels, share)?;
                let row = self.row(&plane, side.ends, sign, scale);
                (row.excess(&x) * scale > tolerance).then_some(row)
            })
            .collect()
    }

    fn row(
        &self,
        plane: &Plane,
        (supplying, receiving): (&End, &End),
        sign: f64,
        scale: f64,
    ) -> Cut {
        let mut terms = vec![(self.flow, sign)];
        let mut upper = plane.constant;
        for (slope, form, datum) in [
            (plane.supply, &supplying.above, supplying.datum),
            (plane.receive, &receiving.below, receiving.datum),
        ] {
            let coefficients = form.coeffs.iter();
            terms.extend(coefficients.map(|&(v, a)| (v, -slope * a / scale)));
            upper += slope * (form.constant + datum);
        }
        if let Some(chosen) = self.chosen {
            let least = plane.supply * supplying.range.min
                + plane.receive * receiving.range.max
                + plane.constant;
            terms.push((chosen, -least / scale));
            upper -= least;
        }
        Cut::new(terms, upper / scale)
    }
}

/// `Q ≤ supply H_s + receive H_r + constant`.
#[derive(Debug)]
struct Plane {
    supply: f64,
    receive: f64,
    constant: f64,
}

/// The flow from one end to the other, positive if it leaves `ends.0`.
struct Side<'a> {
    wide: &'a PassageLaw<'a>,
    narrow: &'a PassageLaw<'a>,
    /// Whether the supplying end is the source.
    forward: bool,
    ends: (&'a End, &'a End),
    flow: Bounds,
}

/// A part of the law: a range of the level that determines the other one, and
/// a range of the flow with its magnitude.
#[derive(Clone, Copy)]
pub(super) struct Cell {
    /// Largest value of the sought quantity that it can hold.
    pub ceiling: f64,
    /// Whether the flow leaves the supplying end.
    pub supplied: bool,
    pub level: Bounds,
    /// Magnitude of the flow.
    pub flow: Bounds,
}

impl Ord for Cell {
    fn cmp(&self, other: &Self) -> Ordering {
        self.ceiling.total_cmp(&other.ceiling)
    }
}
impl PartialOrd for Cell {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl PartialEq for Cell {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}
impl Eq for Cell {}

/// An upper bound on the maximum over the cells and `floor`, at most `accuracy`
/// above it unless the cells run out. `ceiling` bounds the values that a cell
/// holds, exactly for a cell that is a point, and is none for an empty cell.
pub(super) fn greatest(
    cells: impl Iterator<Item = Cell>,
    floor: f64,
    accuracy: f64,
    ceiling: impl Fn(&Cell) -> Option<f64>,
    by_level: impl Fn(&Cell) -> bool,
) -> f64 {
    let mut attained = floor;
    let mut open = BinaryHeap::new();
    let mut add = |cell: Cell, open: &mut BinaryHeap<Cell>| {
        if let Some(most) = ceiling(&cell) {
            // The law itself at one corner of the cell.
            let corner = Cell {
                level: Bounds::new(cell.level.min, cell.level.min),
                flow: Bounds::new(cell.flow.min, cell.flow.min),
                ..cell
            };
            if let Some(value) = ceiling(&corner) {
                attained = attained.max(value);
            }
            open.push(Cell {
                ceiling: most,
                ..cell
            });
        }
        attained
    };
    let mut best = floor;
    for cell in cells {
        best = add(cell, &mut open);
    }
    for _ in 0..CELLS {
        if open
            .peek()
            .is_none_or(|c: &Cell| c.ceiling <= best + accuracy)
        {
            break;
        }
        let cell = open.pop().unwrap();
        let halves = |b: Bounds| {
            let middle = 0.5 * (b.min + b.max);
            [Bounds::new(b.min, middle), Bounds::new(middle, b.max)]
        };
        if by_level(&cell) {
            for level in halves(cell.level) {
                best = add(Cell { level, ..cell }, &mut open);
            }
        } else {
            for flow in halves(cell.flow) {
                best = add(Cell { flow, ..cell }, &mut open);
            }
        }
    }
    open.peek().map_or(floor, |c| c.ceiling.max(floor))
}

impl<'a> Side<'a> {
    fn new(
        step: &'a PassageStep,
        wide: &'a PassageLaw<'a>,
        narrow: &'a PassageLaw<'a>,
        forward: bool,
    ) -> Self {
        let (ends, flow) = if forward {
            ((&step.source, &step.target), step.range)
        } else {
            let reversed = Bounds::new(-step.range.max, -step.range.min);
            ((&step.target, &step.source), reversed)
        };
        Self {
            wide,
            narrow,
            forward,
            ends,
            flow,
        }
    }

    /// The levels of the chosen part, with a share `w` of a choice, if the rest
    /// lies at the corner of the box where the plane is least.
    fn chosen_levels(&self, levels: [f64; 2], share: f64) -> [f64; 2] {
        let (supply, receive) = (self.ends.0.range, self.ends.1.range);
        let part = |level: f64, corner: f64, range: Bounds| {
            ((level - (1. - share) * corner) / share).clamp(range.min, range.max)
        };
        [
            part(levels[0], supply.min, supply),
            part(levels[1], receive.max, receive),
        ]
    }

    /// The greatest flow between two levels.
    fn most(&self, from: f64, to: f64) -> f64 {
        let flow = |law: &PassageLaw<'_>| {
            if self.forward {
                law.discharge(from, to)
            } else {
                -law.discharge(to, from)
            }
        };
        let wide = flow(self.wide);
        let most = if wide > 0. { wide } else { flow(self.narrow) };
        most.min(self.flow.max)
    }

    /// Whether means of flows at reachable levels attain `flow` at the mean
    /// levels. No plane excludes such a flow. We try the ends of either range.
    fn attains(&self, flow: f64, [from, to]: [f64; 2]) -> bool {
        let mean = |range: Bounds, level: f64, most: &dyn Fn(f64) -> f64| {
            let width = range.max - range.min;
            width > 0. && {
                let share = (level - range.min) / width;
                flow <= (1. - share) * most(range.min) + share * most(range.max)
            }
        };
        flow <= self.most(from, to)
            || mean(self.ends.0.range, from, &|from| self.most(from, to))
            || mean(self.ends.1.range, to, &|to| self.most(from, to))
    }

    /// The level needed at one end for a flow of this magnitude from there to
    /// the other end, which has `level`.
    fn needed(&self, supplied: bool, level: f64, flow: f64) -> f64 {
        let law = if supplied { self.wide } else { self.narrow };
        let sign = if self.forward == supplied { 1. } else { -1. };
        // `-0.` would count as a flow from source to target.
        law.needed(
            level,
            if flow > 0. {
                sign * flow
            } else {
                sign * f64::MIN_POSITIVE
            },
        )
    }

    /// Largest `Q − α H_s − β H_r` that a cell can hold, or none if the levels
    /// it needs are out of reach.
    fn ceiling(&self, cell: &Cell, slopes: [f64; 2]) -> Option<f64> {
        let (supply, receive) = (self.ends.0.range, self.ends.1.range);
        if cell.supplied {
            let level = self.needed(true, cell.level.min, cell.flow.min);
            (level <= supply.max).then(|| {
                cell.flow.max - slopes[0] * level.max(supply.min) - slopes[1] * cell.level.max
            })
        } else {
            let least = self.needed(false, cell.level.min, cell.flow.min);
            (least <= receive.max).then(|| {
                let most = self.needed(false, cell.level.max, cell.flow.max);
                -cell.flow.min - slopes[0] * cell.level.min - slopes[1] * most.min(receive.max)
            })
        }
    }

    /// Parts of the law with either direction of flow.
    fn cells(&self) -> impl Iterator<Item = Cell> {
        let (supply, receive) = (self.ends.0.range, self.ends.1.range);
        let positive = Bounds::new(self.flow.min.max(0.), self.flow.max.max(0.));
        let negative = Bounds::new((-self.flow.max).max(0.), (-self.flow.min).max(0.));
        [(true, receive, positive), (false, supply, negative)]
            .into_iter()
            .filter(move |(supplied, _, flow)| {
                flow.max > 0. || (*supplied && self.flow.min <= 0. && self.flow.max >= 0.)
            })
            .map(|(supplied, level, flow)| Cell {
                ceiling: f64::INFINITY,
                supplied,
                level,
                flow,
            })
    }

    /// The corner at which a dry passage weighs most, if both ends can be at
    /// or below the sill. There `Q = 0` whatever the levels.
    fn dry(&self) -> Option<[f64; 2]> {
        let sill = self.wide.sill().max(self.narrow.sill());
        let (supply, receive) = (self.ends.0.range, self.ends.1.range);
        let rests = self.flow.min <= 0. && self.flow.max >= 0.;
        (rests && supply.min <= sill && receive.min <= sill)
            .then(|| [supply.min, receive.max.min(sill)])
    }

    /// The valid constant for two slopes.
    fn constant(&self, slopes: [f64; 2]) -> f64 {
        let span = (self.flow.max - self.flow.min).max(self.flow.max.abs());
        let accuracy = ACCURACY * span;
        let dry = self
            .dry()
            .map(|[s, r]| -slopes[0] * s - slopes[1] * r)
            .unwrap_or(f64::NEG_INFINITY);
        greatest(
            self.cells(),
            dry,
            accuracy,
            |cell| self.ceiling(cell, slopes),
            // Divide the direction that contributes more to the ceiling.
            |cell| {
                let slope = slopes[usize::from(cell.supplied)].abs();
                slope * (cell.level.max - cell.level.min) > cell.flow.max - cell.flow.min
            },
        )
    }

    /// Points `(H_s, H_r, Q)` of the law.
    fn sample(&self) -> Vec<[f64; 3]> {
        let (supply, receive) = (self.ends.0.range, self.ends.1.range);
        let at = |b: Bounds, i: usize| b.min + (b.max - b.min) * i as f64 / SAMPLES as f64;
        let mut points = Vec::new();
        for cell in self.cells() {
            for i in 0..=SAMPLES {
                let level = at(cell.level, i);
                for k in 0..=SAMPLES {
                    let flow = at(cell.flow, k);
                    let other = self.needed(cell.supplied, level, flow);
                    if cell.supplied && other <= supply.max {
                        points.push([other.max(supply.min), level, flow]);
                    } else if !cell.supplied && other <= receive.max {
                        points.push([level, other.max(receive.min), -flow]);
                    }
                }
            }
        }
        points.extend(self.dry().map(|[s, r]| [s, r, 0.]));
        // The greatest flows lie on the edge of the highest supply.
        for i in 0..=SAMPLES {
            let level = at(receive, i);
            points.push([supply.max, level, self.most(supply.max, level)]);
        }
        points
    }

    /// The least plane at two levels and a share `w` of the choice.
    fn plane(&self, points: &[[f64; 3]], levels: [f64; 2], share: f64) -> Option<Plane> {
        let (supply, receive) = (self.ends.0.range, self.ends.1.range);
        let width = |b: Bounds| (b.max - b.min).max(PHYSICAL);
        let flows = points.iter().map(|p| p[2]);
        let least = flows.clone().fold(f64::INFINITY, f64::min);
        let scale = flows.map(|q| q - least).fold(PHYSICAL, f64::max);
        let steepest = |b: Bounds| {
            if b.max - b.min < PHYSICAL {
                0.
            } else {
                STEEPEST
            }
        };
        let share_of = |h: f64, b: Bounds| (h - b.min) / width(b);
        let place = |p: &[f64; 3]| [share_of(p[0], supply), share_of(p[1], receive)];
        let column = |f: &dyn Fn(&[f64; 3]) -> f64| -> Vec<(usize, f64)> {
            points.iter().map(f).enumerate().collect()
        };
        let columns = vec![
            column(&|p| place(p)[0]),
            column(&|p| place(p)[1]),
            column(&|_| 1.),
        ];
        // α H_s + β H_r + γ − (1 − w)(α min H_s + β max H_r + γ)
        let cost = [
            share_of(levels[0], supply),
            share_of(levels[1], receive) - (1. - share),
            share,
        ];
        let flows: Vec<f64> = points.iter().map(|p| (p[2] - least) / scale).collect();
        let rows = quadratic::matrix(points.len(), &columns).ok()?;
        let program = Problem::new(CscMatrix::zeros(3, 3), cost.to_vec())
            .inequalities(rows, flows, vec![f64::INFINITY; points.len()])
            .bounds(
                vec![0., -steepest(receive), -4. * STEEPEST],
                vec![steepest(supply), 0., 4. * STEEPEST],
            );
        let solution = quadratic::solve(&program, quadratic::settings()).ok()?;
        let slopes = [
            solution.x[0].max(0.) * scale / width(supply),
            solution.x[1].min(0.) * scale / width(receive),
        ];
        if !slopes.iter().all(|s| s.is_finite()) {
            return None;
        }
        let constant = self.constant(slopes);
        constant.is_finite().then_some(Plane {
            supply: slopes[0],
            receive: slopes[1],
            constant,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Element, Passage, Section};

    fn end(range: Bounds) -> End {
        let zero = LinearTerms::owned(vec![], 0.);
        End {
            above: zero.clone(),
            below: zero,
            datum: 0.,
            range,
        }
    }

    #[test]
    fn planes_hold_over_the_box_and_touch_the_law() {
        let section = Section::circle(5.).unwrap();
        let passage = Arc::new(PreparedPassage::new(&Passage::new(vec![
            Element::reach(100., section.clone(), 800., 35.),
            Element::gate(100.5, section.clone()),
            Element::reach(99., section, 1200., 35.),
        ])));
        let openings = Bounds::new(0.2, 0.9);
        // Partly full, filling to full, dry to wet, and either direction.
        for (source, target) in [
            (Bounds::new(102., 104.), Bounds::new(98., 101.)),
            (Bounds::new(103., 109.), Bounds::new(101., 103.)),
            (Bounds::new(98., 102.), Bounds::new(97., 101.)),
            (Bounds::new(101., 103.), Bounds::new(101., 103.)),
            // One or both levels are known.
            (Bounds::new(104., 104.), Bounds::new(98., 101.)),
            (Bounds::new(104., 104.), Bounds::new(101., 101.)),
        ] {
            let step = PassageStep {
                t: 0,
                flow: VarId(0),
                chosen: None,
                range: passage.flow_range(openings, source, target),
                openings,
                source: end(source),
                target: end(target),
                falls: false,
                passage: Arc::clone(&passage),
            };
            let (wide, narrow) = (passage.law(openings.max), passage.law(openings.min));
            for forward in [true, false] {
                let side = Side::new(&step, &wide, &narrow, forward);
                let (supply, receive) = (side.ends.0.range, side.ends.1.range);
                let at = |b: Bounds, f: f64| b.min + f * (b.max - b.min);
                for middle in [0.2, 0.5, 0.9] {
                    let levels = [at(supply, middle), at(receive, 1. - middle)];
                    let plane = side.plane(&side.sample(), levels, 1.).unwrap();
                    // Rounding errors in a level must not matter.
                    assert!(plane.supply.abs().max(plane.receive.abs()) < 1e6);
                    let mut least = f64::INFINITY;
                    for i in 0..=40 {
                        for k in 0..=40 {
                            let h = [at(supply, i as f64 / 40.), at(receive, k as f64 / 40.)];
                            let above = plane.supply * h[0] + plane.receive * h[1] + plane.constant;
                            let excess = above - side.most(h[0], h[1]);
                            assert!(excess >= -1e-9, "{h:?} {excess}");
                            least = least.min(excess);
                        }
                    }
                    let span = (step.range.max - step.range.min).max(step.range.max.abs());
                    assert!(least < 0.02 * span, "{least} {span}");
                }
            }
        }
    }
}
