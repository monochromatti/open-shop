//! Planes around the mean level of a lake over a hydraulic step.
//!
//! The volume moves along straight segments from `a` to `b`, each with a weight `w`. A
//! segment whose ends are equal is a single moment. Over the time `u` of a segment,
//!
//! ```text
//!   h = Σ w ∫₀¹ z((1 − u) a + u b) du
//! ```
//!
//! If `s v + c` lies above the level `z(v)` for all volumes that a part of a segment can
//! reach, its mean over that part lies above the mean level there. That mean is linear in
//! `a` and `b`, and so is the sum over all parts. Lines below the level do the same.
//!
//! The volumes that a part reaches are those of a node and those on the way from `a` to
//! `b`. Ranges that shrink remove the first. Halving the part removes the second, and its
//! error falls to a quarter. Once the ranges are the wider of the two, halving no longer
//! helps.

use super::{
    curves::upper_envelope,
    cuts::Inequality,
    local::{Law, column_id},
    relaxation::storage_residual_bounds,
};
use crate::numerics::{
    VariableForm,
    accuracy::{PHYSICAL, ROUNDING},
};
use crate::{Bounds, StorageCurve};

/// Volumes, m³, along a part of a straight segment, and its share of the mean.
#[derive(Clone)]
pub(super) struct Segment {
    pub ends: [VariableForm; 2],
    pub weight: f64,
}

impl Segment {
    fn halves(&self) -> [Self; 2] {
        let [a, b] = &self.ends;
        let mut middle = a.clone().scaled(0.5);
        middle.add_scaled(b, 0.5);
        let weight = self.weight / 2.;
        let half = |ends| Self { ends, weight };
        [[a.clone(), middle.clone()], [middle, b.clone()]].map(half)
    }
}

/// A slope and a constant.
type Line = (f64, f64);

/// Lines `(volume, level, slope)` above the level curve on a volume range:
/// the upper hull of a table, tangents to a concave parabola at the ends and at
/// `x`, else the chord.
fn level_lines(curve: &StorageCurve, range: Bounds, x: f64) -> Vec<(f64, f64, f64)> {
    let level = |v: f64| curve.trial_level(v);
    if range.max <= range.min {
        return vec![(range.min, level(range.min), 0.)];
    }
    if let StorageCurve::Polynomial {
        reference_volume,
        slope,
        curvature,
        ..
    } = curve
        && *curvature < 0.
    {
        return [range.min, x, range.max]
            .map(|v| (v, level(v), slope + 2. * curvature * (v - reference_volume)))
            .to_vec();
    }
    let knots = match curve {
        StorageCurve::Table(table) => table.coordinates(),
        StorageCurve::Polynomial { .. } => &[],
    };
    let inner = knots.iter().filter(|&&v| range.min < v && v < range.max);
    let volumes = [range.min].into_iter().chain(inner.copied());
    upper_envelope(volumes.chain([range.max]).map(|v| (v, level(v))))
        .windows(2)
        .map(|w| (w[0].0, w[0].1, (w[1].1 - w[0].1) / (w[1].0 - w[0].0)))
        .collect()
}

/// Mean head of a lake above a datum.
pub(super) struct MeanLevel {
    pub head: VariableForm,
    pub curve: StorageCurve,
    /// The datum, as an elevation.
    pub zero: f64,
    /// Volumes that the lake can have.
    pub volumes: Bounds,
    /// The weights sum to one.
    pub path: Vec<Segment>,
    /// Unit of the head in the rows, m.
    pub scale: f64,
    /// Most income from an error of one unit of the rows, in currency.
    pub worth: VariableForm,
}

impl MeanLevel {
    /// Rows above and below the head, from lines that are close at a point or else in the
    /// middle of the ranges. Parts are halved until the lines are within `tolerance`, m.
    fn planes(
        &self,
        point: Option<&[f64]>,
        node: Option<&[Bounds]>,
        tolerance: f64,
    ) -> Vec<Inequality> {
        let (mut above, mut below) = (VariableForm::default(), VariableForm::default());
        let mut parts = self.path.clone();
        while let Some(part) = parts.pop() {
            let ranges = part.ends.each_ref().map(|end| self.within(end, node));
            let at = [0, 1].map(|i| {
                let Bounds { min, max } = ranges[i];
                let volume = point.map(|point| part.ends[i].value(point));
                volume.unwrap_or((min + max) / 2.).clamp(min, max)
            });
            let middle = (at[0] + at[1]) / 2.;
            let lines = self.lines(ranges[0].hull(ranges[1]), middle);
            let [high, low] = lines.map(|(slope, constant)| slope * middle + constant);
            let widest = ranges.iter().map(|r| r.max - r.min).fold(0., f64::max);
            if high - low > tolerance && (at[1] - at[0]).abs() > widest {
                parts.extend(part.halves());
                continue;
            }
            for (sum, (slope, constant)) in [&mut above, &mut below].into_iter().zip(lines) {
                for end in &part.ends {
                    sum.add_scaled(end, slope * part.weight / 2.);
                }
                sum.constant += constant * part.weight;
            }
        }
        vec![self.row(&above, 1.), self.row(&below, -1.)]
    }

    /// Volumes at one end of a part that a node or the case allows.
    fn within(&self, end: &VariableForm, node: Option<&[Bounds]>) -> Bounds {
        let Some(ranges) = node else {
            return self.volumes;
        };
        let here = end.bounds(ranges);
        let min = here.min.clamp(self.volumes.min, self.volumes.max);
        Bounds::new(min, here.max.clamp(min, self.volumes.max))
    }

    /// Lines above and below the head over a range of volumes, close at `v`.
    fn lines(&self, range: Bounds, v: f64) -> [Line; 2] {
        let level = |v: f64| self.curve.trial_level(v) - self.zero;
        let above = level_lines(&self.curve, range, v).into_iter();
        let above = above.map(|(at, h, slope)| (slope, h - self.zero - slope * at));
        let above = above.min_by(|a, b| (a.0 * v + a.1).total_cmp(&(b.0 * v + b.1)));
        let (low, high) = (level(range.min), level(range.max));
        let width = range.max - range.min;
        let slope = if width > 0. { (high - low) / width } else { 0. };
        let start = low + self.zero;
        let error = storage_residual_bounds(&self.curve, range, range.min, start, slope);
        [
            above.expect("a line above a range"),
            (slope, low + error.min - slope * range.min),
        ]
    }

    /// `sign (head − mean) ≤ 0`.
    fn row(&self, mean: &VariableForm, sign: f64) -> Inequality {
        let mut form = self.head.clone().scaled(sign);
        form.add_scaled(mean, -sign);
        let size = mean.constant.abs() + self.zero.abs() + self.scale;
        let terms = form.coefficients.iter();
        Inequality {
            terms: terms
                .map(|(&i, &a)| (column_id(i), a / self.scale))
                .collect(),
            upper: (ROUNDING * size - form.constant) / self.scale,
        }
    }
}

impl Law for MeanLevel {
    fn excess(&self, point: &[f64]) -> f64 {
        let parts = self.path.iter().map(|part| {
            let [a, b] = part.ends.each_ref().map(|end| end.value(point));
            part.weight * (self.curve.trial_mean_level(a, b) - self.zero)
        });
        (self.head.value(point) - parts.sum::<f64>()).abs() / self.scale
    }

    fn worth_at(&self, point: &[f64]) -> f64 {
        self.worth.value(point).abs()
    }

    /// What an error in head is worth depends on the flow, which only a solution tells.
    fn initial(&self, _: f64) -> Vec<Inequality> {
        self.planes(None, None, f64::INFINITY)
    }

    fn rows(&self, point: &[f64], node: Option<&[Bounds]>, tolerance: f64) -> Vec<Inequality> {
        self.planes(Some(point), node, tolerance.max(PHYSICAL) * self.scale)
    }

    fn columns(&self) -> Vec<usize> {
        let ends = self.path.iter().flat_map(|part| &part.ends);
        ends.flat_map(|end| end.coefficients.keys().copied())
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::TableCurve;

    /// Columns: the head and the volumes at the ends of two segments. The planes hold for
    /// every path within the ranges. As these shrink they meet the mean level of the path,
    /// however long it is.
    #[test]
    fn planes_enclose_the_mean_level_and_meet_it() {
        let (v, h) = (vec![0., 30., 60., 100.], vec![50., 70., 80., 85.]);
        let table = StorageCurve::Table(TableCurve::new(v, h).unwrap());
        let bent = StorageCurve::Polynomial {
            reference_volume: 40.,
            elevation: 70.,
            slope: 0.4,
            curvature: -1e-3,
        };
        let volume = |i: usize| VariableForm::variable(i, 1.);
        let segment = |a: usize, b: usize, weight: f64| Segment {
            ends: [volume(a), volume(b)],
            weight,
        };
        for curve in [table, bent] {
            let law = MeanLevel {
                head: volume(0),
                curve: curve.clone(),
                zero: 45.,
                volumes: Bounds::new(0., 100.),
                path: vec![segment(1, 2, 0.3), segment(2, 3, 0.7)],
                scale: 1.,
                worth: VariableForm::constant(1.),
            };
            for path in [[10., 80., 20.], [55., 50., 52.], [90., 91., 5.]] {
                for width in [20., 1., 1e-2, 1e-4] {
                    let range = |v: f64| Bounds::new((v - width).max(0.), (v + width).min(100.));
                    let mut ranges = vec![Bounds::new(0., 50.)];
                    ranges.extend(path.map(range));
                    let at = |ends: [f64; 3]| {
                        let mut point = vec![0.];
                        point.extend(ends);
                        let [a, b, c] = ends;
                        point[0] = 0.3 * curve.trial_mean_level(a, b)
                            + 0.7 * curve.trial_mean_level(b, c)
                            - 45.;
                        point
                    };
                    let point = at(path);
                    let rows = law.rows(&point, Some(&ranges), 0.);
                    let excess = |x: &[f64]| {
                        let rows = rows.iter().map(|row| row.excess(|v| x[v.index()]));
                        rows.fold(f64::NEG_INFINITY, f64::max)
                    };
                    for corner in 0..8 {
                        let ends = [0, 1, 2].map(|i| {
                            let Bounds { min, max } = ranges[i + 1];
                            if corner >> i & 1 == 0 { min } else { max }
                        });
                        assert!(excess(&at(ends)) <= 1e-9, "{ends:?} {width}");
                    }
                    for error in [-1., 1.] {
                        let mut beyond = point.clone();
                        beyond[0] += error;
                        assert!(excess(&beyond) >= 1. - width - 1e-6, "{path:?} {width}");
                    }
                }
            }
        }
    }
}
