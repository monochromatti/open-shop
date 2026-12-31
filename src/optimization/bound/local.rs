//! Curved laws of the energy account, and the planes around them.
//!
//! Every law holds a quantity `y` on one or both sides of a product or a curve:
//!
//! ```text
//!   product     y ≤ q h  or  y ≥ q h     flow times head
//!   curve       y = z(v)                 level of a lake
//!               y ≤ Ψ(v)                 energy stored in it
//!               y = R q|q|               friction, with R in a range
//! ```
//!
//! Over given ranges of its arguments a law lies between planes `y − a·x ∈ [b, c]`:
//! the corner planes of a product (McCormick), and for any slope the extremes of
//! the curve less that slope. The relaxation starts with the planes over all that
//! the case allows. A node of the search tree allows less, and closer planes hold
//! there. They meet the law where the ranges shrink to a point, so dividing them
//! again and again closes the distance to the physics.

use super::cuts::Cut;
use super::energy::level_lines;
use super::relaxation::{storage_residual_bounds, tunnel_residual_bounds};
use super::scip::{LocalCut, Node};
use crate::numerics::{
    VariableForm,
    accuracy::{LINEAR, PHYSICAL, ROUNDING},
};
use crate::{Bounds, StorageCurve};
use oximo::expr::VarId;

/// Share of the greatest flow, or of a range, that counts where the true one is
/// smaller. An error at rest and a point at the end of its range still matter.
const LEAST_SHARE: f64 = 0.05;

/// The ranges of all columns in one part of the tree, and a point there.
#[derive(Clone)]
pub(super) struct Region {
    pub point: Vec<f64>,
    pub ranges: Vec<Bounds>,
}

impl Region {
    fn width(&self, column: VarId) -> f64 {
        let range = self.ranges[column.index()];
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
    /// The part of the range that a node allows. Ranges that miss each other, by
    /// rounding or in a node about to be cut off, give a point.
    fn within(&self, node: Option<&Region>) -> Bounds {
        let Some(node) = node else { return self.range };
        let here = self.form.bounds(&node.ranges);
        let min = self.range.min.max(here.min);
        Bounds::new(min, self.range.max.min(here.max).max(min))
    }

    /// The column whose range contributes most to that of the argument.
    fn widest(&self, node: &Region) -> Option<VarId> {
        let columns = self.form.coefficients.iter();
        let widths = columns.map(|(&i, &a)| (column(i), node.width(column(i)) * a.abs()));
        let (column, _) = widths.max_by(|a, b| a.1.total_cmp(&b.1))?;
        (node.width(column) > PHYSICAL).then_some(column)
    }
}

/// Which side of a product a quantity is held on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Side {
    Below,
    Above,
}

#[derive(Clone, Debug)]
pub(super) enum Curve {
    /// Level above the elevation `zero` at a volume.
    Level { curve: StorageCurve, zero: f64 },
    /// Energy `∫ (level − zero) dv` from the volume `start`, m³ · m.
    Stored {
        curve: StorageCurve,
        zero: f64,
        start: f64,
    },
    /// Loss of head at a flow, for a range of resistances.
    Friction(Bounds),
}

impl Curve {
    /// Values that `y` may take at `x`.
    pub fn at(&self, x: f64) -> Bounds {
        match self {
            Self::Level { curve, zero } => {
                let level = curve.trial_level(x) - zero;
                Bounds::new(level, level)
            }
            Self::Stored { curve, zero, start } => {
                let energy = (x - start) * (curve.trial_mean_level(*start, x) - zero);
                Bounds::new(f64::NEG_INFINITY, energy)
            }
            Self::Friction(r) => {
                let (a, b) = (r.min * x * x.abs(), r.max * x * x.abs());
                Bounds::new(a.min(b), a.max(b))
            }
        }
    }

    /// Slopes `a` with the values of `y − a x` over a range, close at `x`.
    fn lines(&self, range: Bounds, x: f64) -> Vec<(f64, Bounds)> {
        let Bounds { min, max } = range;
        let secant = |a: f64, b: f64| if max > min { (b - a) / (max - min) } else { 0. };
        match self {
            Self::Level { curve, zero } => {
                let (low, high) = (curve.trial_level(min), curve.trial_level(max));
                let slope = secant(low, high);
                let error = storage_residual_bounds(curve, range, min, low, slope);
                let least = error.min + low - zero - slope * min;
                let above = level_lines(curve, range).into_iter().map(|(v, h, slope)| {
                    let most = h - zero - slope * v;
                    (slope, Bounds::new(f64::NEG_INFINITY, most))
                });
                let below = (slope, Bounds::new(least, f64::INFINITY));
                above.chain([below]).collect()
            }
            // The level rises with the volume, so the energy is convex.
            Self::Stored { .. } => {
                let (a, b) = (self.at(min).max, self.at(max).max);
                let pad = LINEAR * a.abs().max(b.abs());
                let slope = secant(a, b);
                let chord = Bounds::new(f64::NEG_INFINITY, a - slope * min + pad);
                vec![(slope, chord)]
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
        /// What `x` passes through if it is a mean over a straight path.
        path: Vec<VariableForm>,
    },
}

#[derive(Clone, Debug)]
pub(super) struct Law {
    pub y: VariableForm,
    pub shape: Shape,
    /// Column that is one if the law applies, and the range of `y` if not. The
    /// arguments of the law are then zero.
    pub chosen: Option<(VarId, Bounds)>,
    /// Unit of `y` in the rows.
    pub scale: f64,
    /// Income from one unit of `y`, in currency. If `y` is a head, that of the
    /// energy which one m³/s of its carrier gains from it.
    pub gain: f64,
    /// Flow at the head `y`, and its greatest value.
    pub carrier: Option<(VariableForm, f64)>,
}

impl Law {
    /// Planes around the law over all that the case allows.
    pub fn planes(&self) -> Vec<Cut> {
        self.rows(None)
    }

    /// The plane over the ranges of a node that its solution violates most.
    pub fn closer(&self, node: &Node) -> Option<LocalCut> {
        let row = self.most_violated(&node.region)?;
        Some(node.confine(row))
    }

    fn most_violated(&self, node: &Region) -> Option<Cut> {
        let excess = |row: &Cut| row.excess(|v| node.point[v.index()]);
        let rows = self.rows(Some(node)).into_iter();
        rows.max_by(|a, b| excess(a).total_cmp(&excess(b)))
    }

    fn rows(&self, node: Option<&Region>) -> Vec<Cut> {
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
            Shape::Curve { curve, x, path } => {
                let corners = path.iter().map(|form| {
                    let (form, range) = (form.clone(), x.range);
                    Argument { form, range }.within(node)
                });
                let hull = corners.reduce(|a, b| Bounds::new(a.min.min(b.min), a.max.max(b.max)));
                let range = hull.unwrap_or_else(|| x.within(node));
                let middle = (range.min + range.max) / 2.;
                let at = node.map_or(middle, |node| x.form.value(&node.point));
                let lines = curve.lines(range, at.clamp(range.min, range.max));
                let plane = |(slope, range)| (x.form.clone().scaled(slope), range);
                lines.into_iter().map(plane).collect()
            }
        };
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
    fn row(&self, form: VariableForm, limit: f64, free: f64) -> Cut {
        let size = limit.abs() + form.constant.abs() + self.scale;
        let terms = form.coefficients.iter();
        let mut terms: Vec<_> = terms.map(|(&i, &a)| (column(i), a / self.scale)).collect();
        let mut upper = limit;
        if let Some((chosen, _)) = self.chosen {
            terms.push((chosen, (free - limit) / self.scale));
            upper = free;
        }
        Cut {
            terms,
            upper: (upper - form.constant + ROUNDING * size) / self.scale,
        }
    }

    /// How far a point lies beyond the law, in units of its rows. Not positive if
    /// the point obeys it.
    pub fn excess(&self, point: &[f64]) -> f64 {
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

    /// Most income from one unit of this excess, in currency.
    pub fn income(&self, point: &[f64]) -> f64 {
        let flow = (self.carrier.as_ref()).map_or(1., |(flow, greatest)| {
            flow.value(point).abs().max(LEAST_SHARE * greatest)
        });
        self.scale * self.gain * flow
    }

    /// What the law depends on. The narrower its ranges, the closer the planes.
    pub fn arguments(&self) -> Vec<&Argument> {
        match &self.shape {
            Shape::Product { flow, head, .. } => vec![flow, head],
            Shape::Curve { x, .. } => vec![x],
        }
    }

    /// The column whose range to divide so that the planes come closer: that of
    /// the argument closest to the middle of its range at the node, relative to
    /// the width that the case allows.
    pub fn division(&self, node: &Region) -> Option<VarId> {
        let candidates = self.arguments().into_iter().filter_map(|argument| {
            let column = argument.widest(node)?;
            let (range, x) = (node.ranges[column.index()], node.point[column.index()]);
            let inner = (x - range.min).min(range.max - x).max(0.) / node.width(column);
            let (here, case) = (argument.within(Some(node)), argument.range);
            let left = (here.max - here.min) / (case.max - case.min).max(PHYSICAL);
            Some(((inner + LEAST_SHARE) * left, column))
        });
        let best = candidates.max_by(|a, b| a.0.total_cmp(&b.0));
        best.map(|(_, column)| column)
    }
}

pub(super) fn column(index: usize) -> VarId {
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
            path: vec![],
        };
        let mut shapes = vec![
            product(Side::Below),
            product(Side::Above),
            curve(Curve::Friction(Bounds::new(0.02, 0.05)), -8., 12.),
        ];
        for lake in [table, bent] {
            let (zero, start) = (45., 20.);
            let level = Curve::Level {
                curve: lake.clone(),
                zero,
            };
            let stored = Curve::Stored {
                curve: lake,
                zero,
                start,
            };
            shapes.extend([curve(level, 0., 100.), curve(stored, 0., 100.)]);
        }
        let mut next = spread();
        for shape in shapes {
            let law = Law {
                y: VariableForm::variable(0, 1.),
                shape,
                chosen: None,
                scale: 1.,
                gain: 1.,
                carrier: None,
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
                    let row = law.most_violated(&node).unwrap();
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
