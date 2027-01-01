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

use super::cuts::Inequality;
use super::local::{Argument, Law, column_id};
use crate::Bounds;
use crate::hydraulics::passage::{PassageLaw, PreparedPassage};
use crate::numerics::{
    VariableForm,
    accuracy::{PHYSICAL, linear},
};
use crate::operation::limits::intersect;
use crate::optimization::nlp::quadratic;
use oximo::expr::VarId;
use piqp::{CscMatrix, Problem};
use std::{cmp::Ordering, collections::BinaryHeap, sync::Arc};

/// Most cells that are halved for one constant.
const CELLS: usize = 1500;
/// Intervals of the sample in a level and in the flow.
const SAMPLES: usize = 10;
/// Greatest slope, in ranges of the flow per range of a level.
const STEEPEST: f64 = 1e3;

/// A passage at one gate position over one hydraulic step.
#[derive(Clone)]
pub(super) struct PassageStep {
    pub flow: VarId,
    pub chosen: Option<VarId>,
    /// Flow at this position, m³/s.
    pub range: Bounds,
    pub openings: Bounds,
    /// Elevations at both ends.
    pub source: Argument,
    pub target: Argument,
    /// Whether water falls freely at the end of the passage.
    pub falls: bool,
    pub passage: Arc<PreparedPassage>,
    /// Unit of the flow column, m³/s.
    pub scale: f64,
    /// Most income from an error of one unit of the flow, in currency.
    pub worth: f64,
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

    /// The same passage with the elevations that a node allows while it is chosen, and the
    /// flows that the node and these elevations allow. Elevations close together leave a
    /// small part of the flows, and planes around all others would be far from the law.
    fn within(&self, node: &[Bounds]) -> Self {
        let flow = Argument {
            form: VariableForm::variable(self.flow.index(), self.scale),
            range: self.range,
        };
        let end = |end: &Argument| Argument {
            form: end.form.clone(),
            range: end.within(Some(node)),
        };
        let (source, target) = (end(&self.source), end(&self.target));
        let passed = if self.falls {
            self.passage.fall_range(self.openings, source.range)
        } else {
            let (from, to) = (source.range, target.range);
            self.passage.flow_range(self.openings, from, to)
        };
        let allowed = flow.within(Some(node));
        let range = intersect(allowed, passed);
        Self {
            // No flow is left where the node holds no schedule.
            range: if range.min <= range.max {
                range
            } else {
                allowed
            },
            source,
            target,
            ..self.clone()
        }
    }

    /// For each bounded side of the flow: its sign, the side, the flow at a point and
    /// the levels there.
    fn sides<T>(
        &self,
        point: &[f64],
        visit: impl Fn(f64, &Side<'_>, f64, [f64; 2]) -> Option<T>,
    ) -> Vec<T> {
        let (wide, narrow) = self.laws();
        let directions = self.directions(&narrow);
        let values = directions.filter_map(|forward| {
            let side = Side::new(self, &wide, narrow.as_ref().unwrap_or(&wide), forward);
            let sign = if forward { 1. } else { -1. };
            let levels = [side.ends.0, side.ends.1].map(|end| end.form.value(point));
            visit(
                sign,
                &side,
                sign * point[self.flow.index()] * self.scale,
                levels,
            )
        });
        values.collect()
    }

    /// The share of the choice at a point, if it has any.
    fn share(&self, point: &[f64]) -> Option<f64> {
        let share = self.chosen.map_or(1., |chosen| point[chosen.index()]);
        (share >= PHYSICAL).then_some(share)
    }

    fn row(
        &self,
        plane: &Plane,
        (supplying, receiving): (&Argument, &Argument),
        sign: f64,
    ) -> Inequality {
        let scale = self.scale;
        let mut terms = vec![(self.flow, sign)];
        let mut upper = plane.constant;
        for (slope, end) in [(plane.supply, supplying), (plane.receive, receiving)] {
            let coefficients = end.form.coefficients.iter();
            terms.extend(coefficients.map(|(&i, &a)| (column_id(i), -slope * a / scale)));
            upper += slope * end.form.constant;
        }
        if let Some(chosen) = self.chosen {
            let least = plane.supply * supplying.range.min
                + plane.receive * receiving.range.max
                + plane.constant;
            terms.push((chosen, -least / scale));
            upper -= least;
        }
        terms.sort_unstable_by_key(|&(v, _)| v.index());
        terms.dedup_by(|next, kept| {
            let same = next.0 == kept.0;
            if same {
                kept.1 += next.1;
            }
            same
        });
        Inequality {
            terms,
            upper: upper / scale,
        }
    }
}

impl Law for PassageStep {
    fn excess(&self, point: &[f64]) -> f64 {
        let Some(share) = self.share(point) else {
            return 0.;
        };
        let excess = self.sides(point, |_, side, flow, levels| {
            let [from, to] = side.chosen_levels(levels, share);
            Some((flow - share * side.most(from, to)) / self.scale)
        });
        excess.into_iter().fold(0., f64::max)
    }

    fn worth_at(&self, _: &[f64]) -> f64 {
        self.worth
    }

    /// None, as the best planes at a point take long to find.
    fn initial(&self, _: f64) -> Vec<Inequality> {
        vec![]
    }

    fn rows(&self, point: &[f64], node: Option<&[Bounds]>, tolerance: f64) -> Vec<Inequality> {
        let Some(share) = self.share(point) else {
            return vec![];
        };
        let here = node.map_or_else(|| self.clone(), |node| self.within(node));
        let tolerance = tolerance * self.scale;
        here.sides(point, |sign, side, flow, levels| {
            let chosen = side.chosen_levels(levels, share);
            if side.attains((flow - tolerance) / share, chosen) {
                return None;
            }
            let plane = side.plane(&side.sample(), levels, share, tolerance)?;
            Some(here.row(&plane, side.ends, sign))
        })
    }

    fn columns(&self) -> Vec<usize> {
        let ends = [&self.source, &self.target].into_iter();
        let levels = ends.flat_map(|end| end.form.coefficients.keys().copied());
        levels.chain([self.flow.index()]).collect()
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
    ends: (&'a Argument, &'a Argument),
    flow: Bounds,
}

/// A part of the law: a range of the level that determines the other one, and
/// a range of the flow with its magnitude.
#[derive(Clone, Copy)]
struct Cell {
    /// Largest `Q − α H_s − β H_r` that it can hold.
    ceiling: f64,
    /// Whether the flow leaves the supplying end.
    supplied: bool,
    level: Bounds,
    /// Magnitude of the flow.
    flow: Bounds,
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

    /// The valid constant for two slopes, at most `accuracy` above the least one
    /// unless that takes too many cells.
    fn constant(&self, slopes: [f64; 2], accuracy: f64) -> f64 {
        let dry = self
            .dry()
            .map(|[s, r]| -slopes[0] * s - slopes[1] * r)
            .unwrap_or(f64::NEG_INFINITY);
        let mut attained = dry;
        let mut open = BinaryHeap::new();
        let mut add = |cell: Cell, open: &mut BinaryHeap<Cell>| {
            if let Some(ceiling) = self.ceiling(&cell, slopes) {
                // The law itself at one corner of the cell.
                let corner = Cell {
                    level: Bounds::new(cell.level.min, cell.level.min),
                    flow: Bounds::new(cell.flow.min, cell.flow.min),
                    ..cell
                };
                if let Some(value) = self.ceiling(&corner, slopes) {
                    attained = attained.max(value);
                }
                open.push(Cell { ceiling, ..cell });
            }
            attained
        };
        let mut best = dry;
        for cell in self.cells() {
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
            // Divide the direction that contributes more to the ceiling.
            let slope = slopes[usize::from(cell.supplied)].abs();
            let by_level = slope * (cell.level.max - cell.level.min);
            let halves = |b: Bounds| {
                let middle = 0.5 * (b.min + b.max);
                [Bounds::new(b.min, middle), Bounds::new(middle, b.max)]
            };
            if by_level > cell.flow.max - cell.flow.min {
                for level in halves(cell.level) {
                    best = add(Cell { level, ..cell }, &mut open);
                }
            } else {
                for flow in halves(cell.flow) {
                    best = add(Cell { flow, ..cell }, &mut open);
                }
            }
        }
        open.peek().map_or(dry, |c| c.ceiling.max(dry))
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

    /// The least plane at two levels and a share `w` of the choice, for a calculation
    /// that tells flows apart by `tolerance`.
    fn plane(
        &self,
        points: &[[f64; 3]],
        levels: [f64; 2],
        share: f64,
        tolerance: f64,
    ) -> Option<Plane> {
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
        let constant = self.constant(slopes, linear(tolerance));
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

    fn end(range: Bounds) -> Argument {
        Argument {
            form: VariableForm::constant(0.),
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
                flow: VarId(0),
                chosen: None,
                range: passage.flow_range(openings, source, target),
                openings,
                source: end(source),
                target: end(target),
                falls: false,
                passage: Arc::clone(&passage),
                scale: 1.,
                worth: 1.,
            };
            let (wide, narrow) = (passage.law(openings.max), passage.law(openings.min));
            let span = (step.range.max - step.range.min).max(step.range.max.abs());
            for forward in [true, false] {
                let side = Side::new(&step, &wide, &narrow, forward);
                let (supply, receive) = (side.ends.0.range, side.ends.1.range);
                let at = |b: Bounds, f: f64| b.min + f * (b.max - b.min);
                for middle in [0.2, 0.5, 0.9] {
                    let levels = [at(supply, middle), at(receive, 1. - middle)];
                    let plane = side.plane(&side.sample(), levels, 1., 1e-3 * span).unwrap();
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
                    assert!(least < 0.02 * span, "{least} {span}");
                }
            }
        }
    }

    /// Columns: flow, both levels and the choice of the position. The planes hold over the
    /// ranges of a node and where the position is not chosen, and meet the law as the
    /// ranges shrink.
    #[test]
    fn planes_meet_the_discharge_in_narrow_ranges() {
        let section = Section::circle(5.).unwrap();
        let passage = Arc::new(PreparedPassage::new(&Passage::new(vec![Element::reach(
            100., section, 800., 35.,
        )])));
        let opening = Bounds::new(1., 1.);
        let reach = Bounds::new(98., 109.);
        let level = |i: usize| Argument {
            form: VariableForm::variable(i, 1.),
            range: reach,
        };
        let range = passage.flow_range(opening, reach, reach);
        let law = PassageStep {
            flow: column_id(0),
            chosen: Some(column_id(3)),
            range,
            openings: opening,
            source: level(1),
            target: level(2),
            falls: false,
            passage: Arc::clone(&passage),
            scale: 1.,
            worth: 1.,
        };
        // Partly full, full, and the other way.
        for levels in [[102.5, 101.2], [108., 106.5], [101.1, 103.]] {
            let sign = f64::signum(levels[0] - levels[1]);
            let discharge = |[a, b]: [f64; 2]| {
                let (from, to) = if sign > 0. { (a, b) } else { (b, a) };
                sign * passage.law(1.).discharge(from, to)
            };
            let mut gaps = vec![];
            for width in [0.5, 0.05, 0.005] {
                let around = levels.map(|h| Bounds::new(h - width, h + width));
                let ranges = [range, around[0], around[1], Bounds::new(0., 1.)];
                // A plane takes away most of the flow beyond the law, the next one most
                // of the rest.
                let mut beyond = [discharge(levels) + sign * 10., levels[0], levels[1], 1.];
                for _ in 0..6 {
                    let Some((row, excess)) = law.most_violated(&beyond, Some(&ranges), 1e-6)
                    else {
                        break;
                    };
                    let excess_at = |x: &[f64]| row.excess(|v| x[v.index()]);
                    for (i, k) in (0..=6).flat_map(|i| (0..=6).map(move |k| (i, k))) {
                        let at = |i: i32, r: Bounds| r.min + (r.max - r.min) * f64::from(i) / 6.;
                        let h = [at(i, around[0]), at(k, around[1])];
                        assert!(excess_at(&[discharge(h), h[0], h[1], 1.]) <= 1e-9, "{h:?}");
                        assert!(excess_at(&[0., h[0], h[1], 0.]) <= 1e-9, "not chosen {h:?}");
                    }
                    beyond[0] -= sign * excess.max(0.);
                }
                gaps.push((beyond[0] - discharge(levels)).abs());
            }
            assert!(gaps[1] < gaps[0] / 5., "{levels:?} {gaps:?}");
            assert!(gaps[2] < 0.01, "{levels:?} {gaps:?}");
        }
    }
}
