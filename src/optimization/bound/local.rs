//! Laws that the linear relaxation approaches with planes.
//!
//! A [`Law`] draws planes over any ranges of the columns, for the whole case or for a
//! node of the tree, and names the columns whose ranges decide how close they are:
//!
//! ```text
//!   product, curve     here
//!   mean level         mean_level.rs
//!   lost energy        cuts.rs
//!   unit power         surface.rs, machine.rs
//!   unit discharge     discharge.rs, machine.rs
//!   passage            passages.rs
//! ```
//!
//! A [`Relation`] holds a quantity `y` on one or both sides of a product or a curve:
//!
//! ```text
//!   product     y ≤ q h  or  y ≥ q h     flow times head
//!   curve       y = Ψ(v)                 energy stored in it
//!               y = R q|q|               friction, with R in a range
//!               y = q w(q)               part of a release that arrives in some hours
//! ```
//!
//! Over given ranges of its arguments it lies between planes `y − a·x ∈ [b, c]`:
//! the corner planes of a product (McCormick), and for any slope the extremes of
//! the curve less that slope. The relaxation starts with the planes over all that
//! the case allows. A node of the search tree allows less, and closer planes hold
//! there. They meet the law where the ranges shrink to a point, so dividing them
//! again and again closes the distance to the physics.

use super::cuts::{Cut, Inequality};
use super::relaxation::tunnel_residual_bounds;
use super::scip::{LocalCut, Node};
use crate::hydraulics::physics::WATER_WEIGHT;
use crate::numerics::{
    VariableForm,
    accuracy::{LINEAR, PHYSICAL, ROUNDING},
    enclose,
};
use crate::river::transport::ReleaseFraction;
use crate::{Bounds, StorageCurve};
use oximo::expr::VarId;
use std::sync::Arc;

/// A physical law and the planes around it.
pub(super) trait Law: Send + Sync {
    /// How far a point lies beyond the law, in units of its rows. Not positive if
    /// the point obeys it.
    fn excess(&self, point: &[f64]) -> f64;

    /// Most income from an excess of one unit at a point, in currency.
    fn worth_at(&self, point: &[f64]) -> f64;

    /// Planes over all that the case allows, before any solution, that leave an error
    /// worth `energy`, in MWh.
    fn initial(&self, energy: f64) -> Vec<Inequality>;

    /// Planes over the ranges of a node or of the case, the closest at a point to
    /// within `tolerance` rows.
    fn rows(&self, point: &[f64], node: Option<&[Bounds]>, tolerance: f64) -> Vec<Inequality>;

    /// The columns whose ranges the planes depend on. The narrower the ranges, the
    /// closer the planes.
    fn columns(&self) -> Vec<usize>;

    fn most_violated(
        &self,
        point: &[f64],
        node: Option<&[Bounds]>,
        tolerance: f64,
    ) -> Option<(Inequality, f64)> {
        let rows = self.rows(point, node, tolerance).into_iter().map(|row| {
            let excess = row.excess(|v| point[v.index()]);
            (row, excess)
        });
        rows.max_by(|a, b| a.1.total_cmp(&b.1))
    }

    /// Planes that a point violates by more than `tolerance`: one for the whole case, and
    /// one over the ranges of a node if it is closer. Planes over a part of the ranges are
    /// no further away, so without one there we need not look over the whole.
    fn violated(
        &self,
        point: &[f64],
        node: Option<&Node>,
        tolerance: f64,
    ) -> (Option<Cut>, Option<LocalCut>) {
        let violated = |ranges: Option<&[Bounds]>| {
            let most = self.most_violated(point, ranges, tolerance);
            most.filter(|&(_, excess)| excess > tolerance)
        };
        let Some(node) = node else {
            return (violated(None).map(|(row, _)| Cut(row)), None);
        };
        let Some((row, excess)) = violated(Some(&node.region.ranges)) else {
            return (None, None);
        };
        let everywhere = violated(None);
        let reached = everywhere.as_ref().map_or(0., |&(_, excess)| excess);
        let closer = (excess > reached + LINEAR).then(|| node.confine(row));
        (everywhere.map(|(row, _)| Cut(row)), closer)
    }

    /// Most income that a plane over some ranges takes from a point of them, in
    /// currency.
    fn taken(&self, region: &Region) -> f64 {
        let Region { point, ranges } = region;
        let most = self.most_violated(point, Some(ranges), PHYSICAL);
        most.map_or(0., |(_, excess)| excess.max(0.)) * self.worth_at(point)
    }

    /// Most income from the error of the law at a point, in currency.
    fn error(&self, point: &[f64]) -> f64 {
        self.excess(point).max(0.) * self.worth_at(point)
    }
}

/// The ranges of all columns in one part of the tree, and a point there.
#[derive(Clone)]
pub(super) struct Region {
    pub point: Vec<f64>,
    pub ranges: Vec<Bounds>,
}

impl Region {
    pub fn width(&self, column: usize) -> f64 {
        let range = self.ranges[column];
        range.max - range.min
    }
}

/// An argument of a law, with the values that the case allows.
#[derive(Clone, Debug)]
pub(super) struct Argument {
    pub form: VariableForm,
    pub range: Bounds,
}

impl Argument {
    pub fn at(value: f64) -> Self {
        Self {
            form: VariableForm::constant(value),
            range: Bounds::new(value, value),
        }
    }

    /// The part of the range that a node allows. Ranges that miss each other, by
    /// rounding or in a node about to be cut off, give a point.
    pub fn within(&self, node: Option<&[Bounds]>) -> Bounds {
        let Some(ranges) = node else {
            return self.range;
        };
        let here = self.form.bounds(ranges);
        let min = self.range.min.max(here.min);
        Bounds::new(min, self.range.max.min(here.max).max(min))
    }

    /// The line `a x` with the values that `y − a x` may take.
    fn plane(&self, (slope, range): (f64, Bounds)) -> (VariableForm, Bounds) {
        (self.form.clone().scaled(slope), range)
    }
}

/// Which side of a product a quantity is held on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Side {
    Below,
    Above,
}

impl Side {
    /// The direction in which the quantity stays free.
    pub fn sign(self) -> f64 {
        match self {
            Self::Below => -1.,
            Self::Above => 1.,
        }
    }
}

#[derive(Clone, Debug)]
pub(super) enum Curve {
    /// Energy `∫ (level − zero) dv` from the volume `start`, m³ · m.
    Stored {
        curve: StorageCurve,
        zero: f64,
        start: f64,
    },
    /// Loss of head at a flow, for a range of resistances.
    Friction(Bounds),
    /// Flow that arrives of a release, if its delay depends on the flow.
    Arriving(Arc<ReleaseFraction>),
}

impl Curve {
    /// Values that `y` may take at `x`.
    pub fn at(&self, x: f64) -> Bounds {
        match self {
            Self::Stored { curve, zero, start } => {
                let energy = (x - start) * (curve.trial_mean_level(*start, x) - zero);
                Bounds::new(energy, energy)
            }
            Self::Friction(r) => {
                let (a, b) = (r.min * x * x.abs(), r.max * x * x.abs());
                Bounds::new(a.min(b), a.max(b))
            }
            Self::Arriving(part) => {
                let flow = part.data(x).value;
                Bounds::new(flow, flow)
            }
        }
    }

    /// The line that touches stored energy from below, which is convex as the level
    /// rises with the volume. The other curves are not.
    fn tangent(&self, v: f64) -> Option<(f64, Bounds)> {
        let Self::Stored { curve, zero, .. } = self else {
            return None;
        };
        let (slope, energy) = (curve.trial_level(v) - zero, self.at(v).min);
        let least = energy - slope * v - LINEAR * energy.abs();
        Some((slope, Bounds::new(least, f64::INFINITY)))
    }

    /// Slopes `a` with the values of `y − a x` over a range, close at `x`.
    fn lines(&self, range: Bounds, x: f64) -> Vec<(f64, Bounds)> {
        let Bounds { min, max } = range;
        let secant = |a: f64, b: f64| if max > min { (b - a) / (max - min) } else { 0. };
        match self {
            // Tangents, and last the chord.
            Self::Stored { .. } => {
                let (a, b) = (self.at(min).max, self.at(max).max);
                let pad = LINEAR * a.abs().max(b.abs());
                let slope = secant(a, b);
                let chord = Bounds::new(f64::NEG_INFINITY, a - slope * min + pad);
                let tangents = [min, x, max].into_iter().filter_map(|v| self.tangent(v));
                tangents.chain([(slope, chord)]).collect()
            }
            Self::Arriving(part) => {
                let pad = LINEAR * max.max(1.);
                let tangents = [min, x, max].map(|q| part.data(q).gradient[0]);
                let secant = secant(part.data(min).value, part.data(max).value);
                let lines = tangents.into_iter().chain([secant]).map(|slope| {
                    let range = part.affine_residual_bounds_on(slope, range);
                    (slope, Bounds::new(range.min - pad, range.max + pad))
                });
                lines.collect()
            }
            // The secant, and tangents at `x` and where a tangent passes through
            // the curve at the far end `q` of the range: at `(1 − √2) q`.
            Self::Friction(r) => {
                let far = 1. - 2_f64.sqrt();
                let tangents = [x, far * min, far * max].map(|q| 2. * q.abs());
                let secant = secant(min * min.abs(), max * max.abs());
                let slopes = tangents.into_iter().chain([secant]);
                let slopes = slopes.flat_map(|s| [r.min * s, r.max * s]);
                let mut slopes: Vec<_> = slopes.collect();
                slopes.sort_by(f64::total_cmp);
                slopes.dedup();
                let bounds = |a| (a, tunnel_residual_bounds(range, *r, a));
                slopes.into_iter().map(bounds).collect()
            }
        }
    }
}

#[derive(Clone, Debug)]
pub(super) enum Shape {
    Product {
        flow: Argument,
        head: Argument,
        side: Side,
    },
    Curve {
        curve: Curve,
        x: Argument,
    },
}

#[derive(Clone, Debug)]
pub(super) struct Relation {
    pub y: VariableForm,
    pub shape: Shape,
    /// Column that is one if the law applies, and the range of `y` if not. The
    /// arguments of the law are then zero.
    pub chosen: Option<(VarId, Bounds)>,
    /// Unit of `y` in the rows.
    pub scale: f64,
    /// Most income from an error of one unit of the rows, in currency. The sign
    /// has no meaning. An error in head is worth the flow that moves at it.
    pub worth: VariableForm,
}

impl Relation {
    /// Planes over the ranges of a node or of the case, close at a point or else in
    /// the middle.
    fn planes(&self, point: Option<&[f64]>, node: Option<&[Bounds]>) -> Vec<Inequality> {
        let planes: Vec<(VariableForm, Bounds)> = match &self.shape {
            // y ≤ q c + (h − c) l     (c, l) = (h_min, q_max), (h_max, q_min)
            // y ≥ q c + (h − c) l     (c, l) = (h_min, q_min), (h_max, q_max)
            Shape::Product { flow, head, side } => {
                let (q, h) = (flow.within(node), head.within(node));
                let corners = match side {
                    Side::Below => [(h.min, q.max), (h.max, q.min)],
                    Side::Above => [(h.min, q.min), (h.max, q.max)],
                };
                let plane = |(c, l): (f64, f64)| {
                    let mut plane = flow.form.clone().scaled(c);
                    plane.add_scaled(&head.form, l);
                    let range = match side {
                        Side::Below => Bounds::new(f64::NEG_INFINITY, -c * l),
                        Side::Above => Bounds::new(-c * l, f64::INFINITY),
                    };
                    (plane, range)
                };
                corners.map(plane).into()
            }
            Shape::Curve { curve, x } => {
                let range = x.within(node);
                let middle = (range.min + range.max) / 2.;
                let at = point.map_or(middle, |point| x.form.value(point));
                let lines = curve.lines(range, at.clamp(range.min, range.max));
                lines.into_iter().map(|line| x.plane(line)).collect()
            }
        };
        self.around(planes)
    }

    /// Hold `y` less each plane within its range.
    fn around(&self, planes: impl IntoIterator<Item = (VariableForm, Bounds)>) -> Vec<Inequality> {
        let rows = planes.into_iter().flat_map(|(plane, range)| {
            let mut above = self.y.clone();
            above.add_scaled(&plane, -1.);
            let below = above.clone().scaled(-1.);
            let free = self.chosen.map_or(range, |(_, free)| free);
            [(above, range.max, free.max), (below, -range.min, -free.min)]
        });
        rows.filter(|(_, limit, _)| limit.is_finite())
            .map(|(form, limit, free)| self.row(form, limit, free))
            .collect()
    }

    /// `form ≤ limit` where the law applies, else `form ≤ free`.
    fn row(&self, form: VariableForm, limit: f64, free: f64) -> Inequality {
        let size = limit.abs() + form.constant.abs() + self.scale;
        let terms = form.coefficients.iter();
        let mut terms: Vec<_> = terms
            .map(|(&i, &a)| (column_id(i), a / self.scale))
            .collect();
        let mut upper = limit;
        if let Some((chosen, _)) = self.chosen {
            terms.push((chosen, (free - limit) / self.scale));
            upper = free;
        }
        Inequality {
            terms,
            upper: (upper - form.constant + ROUNDING * size) / self.scale,
        }
    }

    fn arguments(&self) -> Vec<&Argument> {
        match &self.shape {
            Shape::Product { flow, head, .. } => vec![flow, head],
            Shape::Curve { x, .. } => vec![x],
        }
    }
}

impl Law for Relation {
    fn excess(&self, point: &[f64]) -> f64 {
        if (self.chosen).is_some_and(|(chosen, _)| point[chosen.index()] < 1. - PHYSICAL) {
            return 0.;
        }
        let allowed = match &self.shape {
            Shape::Product { flow, head, side } => {
                let product = flow.form.value(point) * head.form.value(point);
                match side {
                    Side::Below => Bounds::new(f64::NEG_INFINITY, product),
                    Side::Above => Bounds::new(product, f64::INFINITY),
                }
            }
            Shape::Curve { curve, x, .. } => curve.at(x.form.value(point)),
        };
        let y = self.y.value(point);
        (y - allowed.max).max(allowed.min - y) / self.scale
    }

    fn worth_at(&self, point: &[f64]) -> f64 {
        self.worth.value(point).abs()
    }

    /// Only the planes of stored energy look at `energy`. What an error in head is worth
    /// depends on the flow, which only a solution tells.
    fn initial(&self, energy: f64) -> Vec<Inequality> {
        if let Shape::Curve {
            curve: Curve::Arriving(_),
            ..
        } = self.shape
        {
            // The water balance holds these planes.
            return vec![];
        }
        let Shape::Curve {
            curve: curve @ Curve::Stored { .. },
            x,
            ..
        } = &self.shape
        else {
            return self.planes(None, None);
        };
        let tolerance = (3600. * energy / WATER_WEIGHT).max(PHYSICAL * self.scale);
        let below = |&(slope, above): &(f64, Bounds), v: f64| -(above.min + slope * v);
        let tangents = enclose(x.range, tolerance, |v| curve.tangent(v), below);
        let chord = curve.lines(x.range, x.range.min).pop();
        self.around(tangents.into_iter().chain(chord).map(|line| x.plane(line)))
    }

    fn rows(&self, point: &[f64], node: Option<&[Bounds]>, _: f64) -> Vec<Inequality> {
        self.planes(Some(point), node)
    }

    fn columns(&self) -> Vec<usize> {
        let arguments = self.arguments().into_iter();
        let columns = arguments.flat_map(|x| x.form.coefficients.keys().copied());
        columns.collect()
    }
}

pub(super) fn column_id(index: usize) -> VarId {
    VarId(u32::try_from(index).expect("a model has fewer columns"))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Evenly spread numbers in `[0, 1)`.
    fn spread() -> impl FnMut() -> f64 {
        let mut k = 0_f64;
        move || {
            k += 1.;
            (k * 0.618_033_988_749_895).fract()
        }
    }

    /// Columns `y`, `a` and `b`. Planes over part of the ranges hold wherever the
    /// law holds there, and meet it once that part is narrow.
    #[test]
    fn planes_enclose_every_law_and_meet_it_in_narrow_ranges() {
        let (v, h) = (vec![0., 30., 60., 100.], vec![50., 70., 80., 85.]);
        let table = StorageCurve::Table(crate::TableCurve::new(v, h).unwrap());
        let bent = StorageCurve::Polynomial {
            reference_volume: 40.,
            elevation: 70.,
            slope: 0.4,
            curvature: -1e-3,
        };
        let argument = |i: usize, min: f64, max: f64| Argument {
            form: VariableForm::variable(i, 1.),
            range: Bounds::new(min, max),
        };
        let product = |side| Shape::Product {
            flow: argument(1, -8., 12.),
            head: argument(2, 5., 40.),
            side,
        };
        let curve = |curve, min, max| Shape::Curve {
            curve,
            x: argument(1, min, max),
        };
        let mut shapes = vec![
            product(Side::Below),
            product(Side::Above),
            curve(Curve::Friction(Bounds::new(0.02, 0.05)), -8., 12.),
        ];
        let part = ReleaseFraction {
            references: vec![0., 15., 40.],
            coefficients: vec![0.1, 0.7, 0.9],
        };
        shapes.push(curve(Curve::Arriving(Arc::new(part)), 0., 40.));
        for lake in [table, bent] {
            let (zero, start) = (45., 20.);
            let stored = Curve::Stored {
                curve: lake,
                zero,
                start,
            };
            shapes.push(curve(stored, 0., 100.));
        }
        let mut next = spread();
        for shape in shapes {
            let law = Relation {
                y: VariableForm::variable(0, 1.),
                shape,
                chosen: None,
                scale: 1.,
                worth: VariableForm::constant(1.),
            };
            for width in [1., 0.3, 1e-4] {
                for _ in 0..200 {
                    let mut ranges = vec![Bounds::new(-1e4, 1e4); 3];
                    for x in law.arguments() {
                        let span = x.range.max - x.range.min;
                        let min = x.range.min + next() * (1. - width) * span;
                        let column = *x.form.coefficients.keys().next().unwrap();
                        ranges[column] = Bounds::new(min, min + width * span);
                    }
                    let mut draw = || {
                        let within = |r: &Bounds| r.min + next() * (r.max - r.min);
                        ranges.iter().map(within).collect::<Vec<f64>>()
                    };
                    let (solution, mut other) = (draw(), draw());
                    let node = Region {
                        point: solution.clone(),
                        ranges,
                    };
                    let row = law
                        .most_violated(&node.point, Some(&node.ranges), 0.)
                        .unwrap()
                        .0;
                    let excess = |x: &[f64]| row.excess(|v| x[v.index()]);

                    let (a, b) = (other[1], other[2]);
                    let ends = match &law.shape {
                        Shape::Product { .. } => Bounds::new(a * b, a * b),
                        Shape::Curve { curve, .. } => curve.at(a),
                    };
                    for y in [ends.min, ends.max] {
                        other[0] = y;
                        assert!(law.excess(&other) <= 1e-9);
                        assert!(excess(&other) <= 1e-9, "{law:?} cuts off {other:?}");
                    }
                    let left = law.excess(&solution) - excess(&solution);
                    assert!(
                        law.excess(&solution) <= 0. || left < 5e3 * width,
                        "{left} left of {law:?} at {width}"
                    );
                }
            }
        }
    }
}
