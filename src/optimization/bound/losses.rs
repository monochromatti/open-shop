//! Planes below the energy lost between two bodies of water.
//!
//! A conduit between levels `H_a` and `H_b` loses the energy flux
//!
//! ```text
//!   L = Q (H_a − H_b).
//! ```
//!
//! The tangents to `L ≥ R|Q|³` price the flow alone, and other rows tie the flow
//! to the levels. Between them a small flow against the level difference costs
//! next to nothing, and then lifts the lower lake. We therefore seek planes in
//! the flow and both levels together,
//!
//! ```text
//!   L ≥ α H_a + β H_b + κ Q − c,
//!   c = max α H_a + β H_b + κ Q − Q (H_a − H_b)    over the law.
//! ```
//!
//! **Full tunnel.** With `H_a − H_b = R Q|Q|` and `β = −α`, the levels drop out:
//!
//! ```text
//!   c = max α R Q|Q| + κ Q − R|Q|³.
//! ```
//!
//! For `Q = s r` with `s = ±1`, the maximum lies at an end of the range or at
//! `3 r = s α ± √(α² + 3 s κ / R)`. The maximand is linear in `R`, so the ends of
//! the range of a gate's resistance suffice.
//!
//! **Passage.** The level `N(H_r, q)` needed to supply a flow `q ≥ 0` increases
//! with both. On a cell `[h₀, h₁] × [q₀, q₁]` of receiving levels and flows, the
//! supplying level lies in `[N(h₀, q₀), N(h₁, q₁)]`, at the widest and narrowest
//! opening. The maximand is linear in each of these three quantities and thus
//! greatest at a corner. Halving cells approaches `c` from above (passages.rs).
//! At levels below the sill `Q = 0`, whatever they are.
//!
//! **Slopes.** At a point of the master they solve a linear program over a sample
//! of the law. They affect only how close the plane is.
//!
//! **Choice.** A position with weight `w` carries no water at `w = 0`. With the
//! largest value `m` of `α H_a + β H_b − c` over the levels, the plane becomes
//! `L ≥ α H_a + β H_b + κ Q − c − (1 − w) m`.

use super::cuts::Cut;
use super::passages::{Cell, End, greatest, value};
use crate::Bounds;
use crate::hydraulics::passage::{PassageLaw, PreparedPassage};
use crate::numerics::accuracy::PHYSICAL;
use crate::optimization::nlp::quadratic;
use oximo::expr::VarId;
use piqp::{CscMatrix, Problem};
use std::sync::Arc;

/// Error of the constant, as a share of the excess that the plane removes.
const ACCURACY: f64 = 0.05;
/// Intervals of the sample in the flow of a full tunnel.
const FULL_FLOWS: usize = 64;
/// Intervals of the sample in the flow and the receiving level of a passage.
const FLOWS: usize = 32;
const LEVELS: usize = 4;
/// Greatest slope, in losses per range of a level or of the flow.
const STEEPEST: f64 = 30.;

pub(super) enum Conduit {
    /// Always full, with a range of `R`.
    Full(Bounds),
    Passage {
        passage: Arc<PreparedPassage>,
        openings: Bounds,
    },
}

/// The loss of a conduit at one gate position over one hydraulic step.
pub(super) struct LossStep {
    pub t: usize,
    pub flow: VarId,
    pub loss: VarId,
    pub chosen: Option<VarId>,
    /// Flow at this position, m³/s.
    pub range: Bounds,
    pub source: End,
    pub target: End,
    pub law: Conduit,
}

/// Slopes `α`, `β` and `κ`.
type Slopes = [f64; 3];

/// Values of the master: estimates of both levels, the flow and the loss.
struct Point {
    levels: [Bounds; 2],
    flow: f64,
    loss: f64,
    share: f64,
}

impl LossStep {
    /// The plane that a point of the master violates by more than `tolerance`,
    /// in m³/s · m. The scales are the units of the flow and loss columns.
    pub fn violated(
        &self,
        x: impl Fn(VarId) -> f64,
        flow_scale: f64,
        energy_scale: f64,
        tolerance: f64,
    ) -> Option<Cut> {
        let share = self.chosen.map_or(1., &x);
        if share < PHYSICAL {
            return None;
        }
        let level = |end: &End| {
            let [low, high] = [&end.below, &end.above].map(|form| value(form, &x) + end.datum);
            Bounds::new(low.min(high), high)
        };
        let point = Point {
            levels: [level(&self.source), level(&self.target)],
            flow: x(self.flow) * flow_scale,
            loss: x(self.loss) * energy_scale,
            share,
        };
        let slopes = self.slopes(&point)?;
        // The sample cannot state the excess exactly, only what is worth it.
        let free = self.below(slopes, 0., &point);
        let sampled = self.sampled_constant(slopes, &point);
        let excess = free - share * sampled - point.loss;
        if excess <= tolerance {
            return None;
        }
        let constant = self.constant(slopes, sampled, ACCURACY * excess);
        let row = self.row(slopes, constant, flow_scale, energy_scale);
        (row.excess(&x) * energy_scale > tolerance).then_some(row)
    }

    fn ends(&self) -> [&End; 2] {
        [&self.source, &self.target]
    }

    /// `α H_a + β H_b + κ Q − w c − (1 − w) max(α H_a + β H_b)` at a point, with
    /// the estimate of each level that holds for the sign of its slope.
    fn below(&self, slopes: Slopes, constant: f64, point: &Point) -> f64 {
        let levels = (0..2).map(|i| {
            let (slope, range) = (slopes[i], self.ends()[i].range);
            let Bounds { min, max } = point.levels[i];
            let level = if slope >= 0. { min } else { max };
            slope * level - (1. - point.share) * (slope * range.min).max(slope * range.max)
        });
        levels.sum::<f64>() + slopes[2] * point.flow - point.share * constant
    }

    /// Points `(H_a, H_b, Q)` of the law, on a grid and near a point.
    fn sample(&self, point: &Point) -> Vec<[f64; 3]> {
        let at = |b: Bounds, i: usize, n: usize| b.min + (b.max - b.min) * i as f64 / n as f64;
        let near = (point.flow / point.share).clamp(self.range.min, self.range.max);
        let intervals = match self.law {
            Conduit::Full(_) => FULL_FLOWS,
            Conduit::Passage { .. } => FLOWS,
        };
        let flows = (0..=intervals)
            .map(|i| at(self.range, i, intervals))
            .chain([near]);
        let middle = |i: usize| 0.5 * (point.levels[i].min + point.levels[i].max);
        match &self.law {
            Conduit::Full(resistance) => {
                // The levels matter only by their difference.
                let base = middle(1);
                let drop = middle(0) - base;
                let mut points = Vec::new();
                for r in [resistance.min, resistance.max] {
                    let driven = drop.signum() * (drop.abs() / r).sqrt();
                    let driven = driven.clamp(self.range.min, self.range.max);
                    for q in flows.clone().chain([driven]) {
                        points.push([base + r * q * q.abs(), base, q]);
                    }
                }
                points
            }
            Conduit::Passage { passage, openings } => {
                let wide = passage.law(openings.max);
                // One law suffices without a gate.
                let narrow = (openings.min < openings.max).then(|| passage.law(openings.min));
                let mut points = Vec::new();
                let driven = wide
                    .discharge(middle(0), middle(1))
                    .clamp(self.range.min, self.range.max);
                for q in flows.chain([driven, 0.]) {
                    if q < self.range.min || q > self.range.max {
                        continue;
                    }
                    let forward = q >= 0.;
                    let (from, to) = (usize::from(!forward), usize::from(forward));
                    let (supply, receive) = (self.ends()[from].range, self.ends()[to].range);
                    let levels = (0..=LEVELS).map(|i| at(receive, i, LEVELS));
                    for h in levels.chain([middle(to).clamp(receive.min, receive.max)]) {
                        for law in [Some(&wide), narrow.as_ref()].into_iter().flatten() {
                            let needed = law.needed(h, q);
                            if supply.min <= needed && needed <= supply.max {
                                let mut p = [0., 0., q];
                                (p[from], p[to]) = (needed, h);
                                points.push(p);
                            }
                        }
                    }
                }
                points.extend(self.dry().into_iter().flatten().map(|[a, b]| [a, b, 0.]));
                points
            }
        }
    }

    /// The corners of the levels at which a passage is dry.
    fn dry(&self) -> Option<[[f64; 2]; 4]> {
        let Conduit::Passage { passage, openings } = &self.law else {
            return None;
        };
        let sill = (passage.law(openings.max).sill()).max(passage.law(openings.min).sill());
        let [a, b] = self.ends().map(|end| end.range);
        let rests = self.range.min <= 0. && self.range.max >= 0.;
        (rests && a.min <= sill && b.min <= sill).then(|| {
            let (high_a, high_b) = (a.max.min(sill), b.max.min(sill));
            [
                [a.min, b.min],
                [a.min, high_b],
                [high_a, b.min],
                [high_a, high_b],
            ]
        })
    }

    fn sampled_constant(&self, slopes: Slopes, point: &Point) -> f64 {
        let sample = self.sample(point).into_iter();
        sample
            .map(|p| maximand(slopes, p))
            .fold(f64::NEG_INFINITY, f64::max)
    }

    /// The slopes of the highest plane at a point, below a sample of the law.
    fn slopes(&self, point: &Point) -> Option<Slopes> {
        let sample = self.sample(point);
        let full = matches!(self.law, Conduit::Full(_));
        let [a, b] = self.ends().map(|end| end.range);
        // One coordinate `H_a − H_b` in a full tunnel, else both levels, each
        // with the estimates of its value and its range.
        let known = point.levels;
        let coordinates = if full {
            vec![(
                Bounds::new(known[0].min - known[1].max, known[0].max - known[1].min),
                Bounds::new(a.min - b.max, a.max - b.min),
            )]
        } else {
            vec![(known[0], a), (known[1], b)]
        };
        let coordinate = |p: &[f64; 3], i: usize| if full { p[0] - p[1] } else { p[i] };
        let most = self.range.min.abs().max(self.range.max.abs());
        let losses: Vec<f64> = sample.iter().map(|p| p[2] * (p[0] - p[1])).collect();
        let unit = losses.iter().copied().fold(0., f64::max);
        if most < PHYSICAL || unit < PHYSICAL {
            return None;
        }
        let column = |f: &dyn Fn(&[f64; 3]) -> f64| -> Vec<(usize, f64)> {
            sample.iter().map(f).enumerate().collect()
        };
        // Maximize the plane at the point. A slope has a positive and a negative
        // part, because each uses its own estimate of the level.
        let (mut columns, mut cost, mut upper) = (Vec::new(), Vec::new(), Vec::new());
        for (i, (known, range)) in coordinates.iter().enumerate() {
            let width = (range.max - range.min).max(PHYSICAL);
            let place = |h: f64| (h - range.min) / width;
            columns.push(column(&|p| place(coordinate(p, i))));
            columns.push(column(&|p| -place(coordinate(p, i))));
            cost.extend([(1. - point.share) - place(known.min), place(known.max)]);
            let steepest = if range.max - range.min < PHYSICAL {
                0.
            } else {
                STEEPEST
            };
            upper.extend([steepest; 2]);
        }
        let mut lower = vec![0.; upper.len()];
        columns.push(column(&|p| p[2] / most));
        columns.push(column(&|_| -1.));
        cost.extend([-point.flow / most, point.share]);
        lower.extend([-STEEPEST, -4. * STEEPEST]);
        upper.extend([STEEPEST, 4. * STEEPEST]);
        let n = cost.len();
        let rows = quadratic::matrix(sample.len(), &columns).ok()?;
        let program = Problem::new(CscMatrix::zeros(n, n), cost)
            .inequalities(
                rows,
                vec![f64::NEG_INFINITY; sample.len()],
                losses.iter().map(|l| l / unit).collect(),
            )
            .bounds(lower, upper);
        let y = quadratic::solve(&program, quadratic::settings()).ok()?.x;
        let slope = |i: usize| {
            let (_, range) = coordinates[i];
            (y[2 * i] - y[2 * i + 1]) * unit / (range.max - range.min).max(PHYSICAL)
        };
        let flow = y[n - 2] * unit / most;
        let slopes = if full {
            [slope(0), -slope(0), flow]
        } else {
            [slope(0), slope(1), flow]
        };
        slopes.iter().all(|s| s.is_finite()).then_some(slopes)
    }

    /// The valid constant for these slopes, given a value that the law attains.
    fn constant(&self, slopes: Slopes, attained: f64, accuracy: f64) -> f64 {
        match &self.law {
            Conduit::Full(resistance) => {
                let [alpha, _, kappa] = slopes;
                let mut most = f64::NEG_INFINITY;
                for r in [resistance.min, resistance.max] {
                    let mut flows = vec![self.range.min, self.range.max];
                    if self.range.min < 0. && self.range.max > 0. {
                        flows.push(0.);
                    }
                    for s in [1., -1.] {
                        let square = alpha * alpha + 3. * s * kappa / r;
                        if square >= 0. {
                            let roots =
                                [1., -1.].map(|sign| (s * alpha + sign * square.sqrt()) / 3.);
                            let inside = |q: &f64| self.range.min < *q && *q < self.range.max;
                            flows.extend(roots.map(|q| s * q.max(0.)).into_iter().filter(inside));
                        }
                    }
                    let values = flows
                        .iter()
                        .map(|q| maximand(slopes, [r * q * q.abs(), 0., *q]));
                    most = values.fold(most, f64::max);
                }
                most
            }
            Conduit::Passage { passage, openings } => {
                let (wide, narrow) = (passage.law(openings.max), passage.law(openings.min));
                let dry = self.dry().into_iter().flatten();
                let floor = dry
                    .map(|[a, b]| maximand(slopes, [a, b, 0.]))
                    .fold(f64::NEG_INFINITY, f64::max);
                let ranges = self.ends().map(|end| end.range);
                // Here a flow that is `supplied` leaves the source.
                let ends = |cell: &Cell| if cell.supplied { [0, 1] } else { [1, 0] };
                let ceiling = |cell: &Cell| {
                    let [from, to] = ends(cell);
                    let sign = if cell.supplied { 1. } else { -1. };
                    // `-0.` would count as a flow from source to target.
                    let needed = |law: &PassageLaw<'_>, h, q: f64| {
                        law.needed(h, sign * q.max(f64::MIN_POSITIVE))
                    };
                    let least = needed(&wide, cell.volume.min, cell.flow.min);
                    let largest = needed(&narrow, cell.volume.max, cell.flow.max);
                    if least > ranges[from].max || largest < ranges[from].min {
                        return None;
                    }
                    let supply =
                        Bounds::new(least.max(ranges[from].min), largest.min(ranges[from].max));
                    let mut most = f64::NEG_INFINITY;
                    for h in [supply.min, supply.max] {
                        for k in [cell.volume.min, cell.volume.max] {
                            for q in [cell.flow.min, cell.flow.max] {
                                let mut p = [0., 0., sign * q];
                                (p[from], p[to]) = (h, k);
                                most = most.max(maximand(slopes, p));
                            }
                        }
                    }
                    Some(most)
                };
                let forward = Bounds::new(self.range.min.max(0.), self.range.max.max(0.));
                let back = Bounds::new((-self.range.max).max(0.), (-self.range.min).max(0.));
                let cells = [(true, forward), (false, back)]
                    .into_iter()
                    .filter(|(supplied, flow)| {
                        flow.max > 0. || (*supplied && self.range.min <= 0. && self.range.max >= 0.)
                    })
                    .map(|(supplied, flow)| Cell {
                        ceiling: f64::INFINITY,
                        supplied,
                        volume: ranges[receiving(supplied)],
                        flow,
                    });
                let span = |b: Bounds| b.max - b.min;
                let most = self.range.min.abs().max(self.range.max.abs());
                // The sample may lie on the law, but only cells prove a bound.
                let accuracy = accuracy.max(PHYSICAL * attained.abs());
                greatest(cells, floor, accuracy, ceiling, |cell| {
                    let levels = span(ranges[receiving(cell.supplied)]).max(PHYSICAL);
                    span(cell.volume) / levels > span(cell.flow) / most
                })
            }
        }
    }

    fn row(&self, slopes: Slopes, constant: f64, flow_scale: f64, energy_scale: f64) -> Cut {
        let mut terms = vec![
            (self.loss, -1.),
            (self.flow, slopes[2] * flow_scale / energy_scale),
        ];
        let mut upper = constant;
        let mut largest = -constant;
        for (slope, end) in slopes.into_iter().zip(self.ends()) {
            let form = if slope >= 0. { &end.below } else { &end.above };
            let coefficients = form.coeffs.iter();
            terms.extend(coefficients.map(|&(v, a)| (v, slope * a / energy_scale)));
            upper -= slope * (form.constant + end.datum);
            largest += (slope * end.range.min).max(slope * end.range.max);
        }
        if let Some(chosen) = self.chosen {
            terms.push((chosen, largest / energy_scale));
            upper += largest;
        }
        Cut::new(terms, upper / energy_scale)
    }
}

fn receiving(supplied: bool) -> usize {
    usize::from(supplied)
}

/// `α H_a + β H_b + κ Q − Q (H_a − H_b)`
fn maximand(slopes: Slopes, [a, b, q]: [f64; 3]) -> f64 {
    slopes[0] * a + slopes[1] * b + slopes[2] * q - q * (a - b)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::optimization::bound::stage::Stage;
    use crate::{Element, Passage, Section};
    use oximo::expr::LinearTerms;

    /// An end whose level is the variable `index`.
    fn end(index: u32, range: Bounds) -> End {
        let form = LinearTerms::owned(vec![(VarId(index), 1.)], 0.);
        End {
            volume: LinearTerms::owned(vec![], 0.),
            stage: Stage::fixed(range),
            above: form.clone(),
            below: form,
            datum: 0.,
            range,
        }
    }

    fn passage(elements: Vec<Element>, openings: Bounds) -> Conduit {
        Conduit::Passage {
            passage: Arc::new(PreparedPassage::new(&Passage::new(elements))),
            openings,
        }
    }

    /// Levels, flow and whether a gate position is chosen, all consistent.
    fn states(step: &LossStep) -> Vec<[f64; 4]> {
        const N: usize = 30;
        let [a, b] = step.ends().map(|end| end.range);
        let at = |b: Bounds, i: usize| b.min + (b.max - b.min) * i as f64 / N as f64;
        let mut states = Vec::new();
        for (i, k) in (0..=N).flat_map(|i| (0..=N).map(move |k| (i, k))) {
            let (h, g) = (at(a, i), at(b, k));
            let flows = match &step.law {
                Conduit::Full(r) => [r.min, 0.5 * (r.min + r.max), r.max]
                    .map(|r| (h - g).signum() * ((h - g).abs() / r).sqrt()),
                Conduit::Passage { passage, openings } => [
                    openings.min,
                    0.5 * (openings.min + openings.max),
                    openings.max,
                ]
                .map(|opening| passage.law(opening).discharge(h, g)),
            };
            let possible = flows
                .into_iter()
                .filter(|q| step.range.min <= *q && *q <= step.range.max);
            states.extend(possible.map(|q| [h, g, q, 1.]));
            if step.chosen.is_some() {
                states.push([h, g, 0., 0.]);
            }
        }
        states
    }

    #[test]
    fn planes_hold_for_every_state_and_exclude_flow_without_loss() {
        let circle = Section::circle(5.).unwrap();
        let one = Bounds::new(1., 1.);
        let sill = |level| Element::Sill { level };
        let gated = vec![
            Element::reach(100., circle.clone(), 800., 35.),
            Element::gate(100.5, circle),
        ];
        let (high, low) = (Bounds::new(680., 684.), Bounds::new(677., 683.));
        let cases = [
            (Conduit::Full(Bounds::new(1.3e-4, 1.3e-4)), high, low),
            (Conduit::Full(Bounds::new(1e-3, 1e-2)), high, low),
            // A sill above some or none of the levels.
            (
                passage(vec![Element::loss(1.3e-4), sill(680.)], one),
                high,
                low,
            ),
            (
                passage(vec![Element::loss(1.3e-4), sill(681.)], one),
                high,
                low,
            ),
            (
                passage(vec![Element::loss(1.3e-4), sill(600.)], one),
                high,
                low,
            ),
            // Partly full, and with a gate that can move.
            (
                passage(gated, Bounds::new(0.2, 0.9)),
                Bounds::new(101., 107.),
                Bounds::new(99., 105.),
            ),
        ];
        for (law, a, b) in cases {
            for (chosen, capacity) in [(None, 300.), (Some(VarId(4)), 300.), (None, 20.)] {
                let law = match &law {
                    Conduit::Full(r) => Conduit::Full(*r),
                    Conduit::Passage { passage, openings } => Conduit::Passage {
                        passage: Arc::clone(passage),
                        openings: *openings,
                    },
                };
                let step = LossStep {
                    t: 0,
                    flow: VarId(2),
                    loss: VarId(3),
                    chosen,
                    range: Bounds::new(-capacity, capacity),
                    source: end(0, a),
                    target: end(1, b),
                    law,
                };
                let states = states(&step);
                let mut planes = 0;
                for share in [1., 0.4] {
                    if chosen.is_none() && share < 1. {
                        continue;
                    }
                    for (h, g, q) in [
                        // Against, along and across the level difference.
                        (0.2, 0.9, 0.2),
                        (0.4, 0.8, 0.05),
                        (0.9, 0.1, 0.3),
                        (0.5, 0.5, -0.5),
                        (0.1, 0.1, 0.1),
                    ] {
                        let at = |r: Bounds, f: f64| r.min + f * (r.max - r.min);
                        let point = [at(a, h), at(b, g), q * capacity * share, 0., share];
                        let plane = step.violated(|v| point[v.index()], 100., 1e4, 1e-3);
                        let Some(plane) = plane else { continue };
                        planes += 1;
                        assert!(plane.excess(|v| point[v.index()]) > 0.);
                        for &[h, g, q, w] in &states {
                            let state = [h, g, q / 100., q * (h - g) / 1e4, w];
                            let excess = 1e4 * plane.excess(|v| state[v.index()]);
                            assert!(excess < 1e-6, "{state:?} {excess}");
                        }
                    }
                }
                assert!(planes > 0);
            }
        }
    }

    /// The highest plane reaches the least loss that a mix of states can have.
    #[test]
    fn flow_against_the_level_difference_loses_what_a_mix_of_states_does() {
        let (high, low) = (Bounds::new(9., 11.), Bounds::new(9., 11.));
        let step = LossStep {
            t: 0,
            flow: VarId(2),
            loss: VarId(3),
            chosen: None,
            range: Bounds::new(-1., 1.),
            source: end(0, high),
            target: end(1, low),
            law: Conduit::Full(Bounds::new(1., 1.)),
        };
        for (drop, flow, least) in [(-0.05, 0.1, 0.09758), (-0.01, 0.1, 0.02658)] {
            let point = [10. + drop, 10., flow, 0.];
            let plane = step.violated(|v| point[v.index()], 1., 1., 1e-6).unwrap();
            let loss = plane.excess(|v| point[v.index()]);
            assert!(
                loss <= least + 1e-5 && loss > 0.98 * least,
                "{loss} {least}"
            );
        }
    }
}
