//! Algebraic forms of the same interpolants used by physical reconstruction.

use crate::hydraulics::passage::PreparedPassage;
use crate::hydraulics::physics::WATER_WEIGHT;
use crate::numerics::accuracy::LINEAR;
use crate::{Bounds, StorageCurve, TableCurve, TurbineTable};
use oximo::prelude::*;

pub(crate) fn positive(x: Expr<'_>) -> Expr<'_> {
    (x + x.abs()) * 0.5
}

fn segment(knots: &[f64], x: f64) -> usize {
    knots
        .partition_point(|&k| k <= x)
        .saturating_sub(1)
        .min(knots.len() - 2)
}

/// A piecewise affine interpolant with linear end extensions. Ordinates may
/// themselves be functions, as in cross-head interpolation of turbine columns.
pub(crate) fn linear<'m>(
    x: Expr<'m>,
    domain: Bounds,
    knots: &[f64],
    ordinates: &[Expr<'m>],
) -> Expr<'m> {
    if knots.len() == 1 {
        return ordinates[0];
    }
    let first = segment(knots, domain.min);
    let last = segment(knots, domain.max);
    let slope = |i| (ordinates[i + 1] - ordinates[i]) / (knots[i + 1] - knots[i]);
    let mut value = ordinates[first] + (x - knots[first]) * slope(first);
    for (i, &knot) in knots.iter().enumerate().take(last + 1).skip(first + 1) {
        value = value + positive(x - knot) * (slope(i) - slope(i - 1));
    }
    value
}

pub(crate) fn table<'m>(
    x: Expr<'m>,
    domain: Bounds,
    curve: &TableCurve,
    zero: Expr<'m>,
) -> Expr<'m> {
    let ordinates: Vec<_> = curve.values().iter().map(|&y| zero + y).collect();
    linear(x, domain, curve.coordinates(), &ordinates)
}

/// Tables below and above the discharge of a free fall with a fixed opening,
/// over a range of source levels.
pub(super) fn free_fall_tables(
    passage: &PreparedPassage,
    opening: f64,
    range: Bounds,
) -> [TableCurve; 2] {
    let law = passage.least_law(opening);
    let sill = law.map_or(passage.outlet_floor(), |law| law.sill());
    bracket(|level| passage.free_discharge(level, opening), sill, range)
}

/// Tables below and above an increasing function `f` of the water level, which
/// bends most just above `sill`. Each segment's chord deviation is bounded by
/// best-first halving, and the segment with the largest deviation is split
/// until the error is small or the knot cap is reached.
pub(super) fn bracket(f: impl Fn(f64) -> f64, sill: f64, range: Bounds) -> [TableCurve; 2] {
    const MAX_SEGMENTS: usize = 24;
    const TARGET_SHARE: f64 = 1e-4;
    const CHORD_HALVINGS: usize = 64;
    let base = sill.clamp(range.min, range.max);
    let mut initial = vec![range.min, base, range.max];
    initial.dedup();
    let span = f(range.max) - f(range.min);
    if initial.len() < 2 || span <= LINEAR {
        if initial.len() < 2 {
            initial.push(range.min + 1.);
        }
        let values: Vec<f64> = initial.iter().map(|&h| f(h)).collect();
        let shift = span.max(0.);
        return [-shift, shift].map(|s| {
            TableCurve::new(initial.clone(), values.iter().map(|&y| y + s).collect())
                .expect("levels increase")
        });
    }
    let chord_error = |x0: f64, f0: f64, x1: f64, f1: f64| -> f64 {
        let width = x1 - x0;
        if width <= 0. {
            return 0.;
        }
        let slope = (f1 - f0) / width;
        let chord = |x: f64| f0 + slope * (x - x0);
        crate::numerics::interval_upper_bound(
            Bounds::new(x0, x1),
            LINEAR * span,
            LINEAR * width,
            CHORD_HALVINGS,
            &f,
            |a, fa, b, fb| (fb - chord(a)).max(chord(b) - fa),
            |x, fx| (fx - chord(x)).abs(),
        )
    };
    #[derive(Clone, Copy)]
    struct Segment {
        error: f64,
        x0: f64,
        f0: f64,
        x1: f64,
        f1: f64,
    }
    impl Ord for Segment {
        fn cmp(&self, other: &Self) -> std::cmp::Ordering {
            self.error.total_cmp(&other.error)
        }
    }
    impl PartialOrd for Segment {
        fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
            Some(self.cmp(other))
        }
    }
    impl PartialEq for Segment {
        fn eq(&self, other: &Self) -> bool {
            self.cmp(other).is_eq()
        }
    }
    impl Eq for Segment {}

    let mut segments = std::collections::BinaryHeap::new();
    for pair in initial.windows(2) {
        let (x0, x1) = (pair[0], pair[1]);
        let (f0, f1) = (f(x0), f(x1));
        segments.push(Segment {
            error: chord_error(x0, f0, x1, f1),
            x0,
            f0,
            x1,
            f1,
        });
    }
    let target = TARGET_SHARE * span;
    while segments.len() < MAX_SEGMENTS {
        let Some(&top) = segments.peek() else {
            break;
        };
        if top.error <= target || top.x1 - top.x0 <= LINEAR * (range.max - range.min) {
            break;
        }
        let seg = segments.pop().unwrap();
        let mid = 0.5 * (seg.x0 + seg.x1);
        let fm = f(mid);
        for (x0, f0, x1, f1) in [(seg.x0, seg.f0, mid, fm), (mid, fm, seg.x1, seg.f1)] {
            segments.push(Segment {
                error: chord_error(x0, f0, x1, f1),
                x0,
                f0,
                x1,
                f1,
            });
        }
    }
    let distance = segments.peek().map_or(0., |s| s.error);
    let mut ordered: Vec<Segment> = segments.into_vec();
    ordered.sort_unstable_by(|a, b| a.x0.total_cmp(&b.x0));
    let mut levels = Vec::with_capacity(ordered.len() + 1);
    let mut values = Vec::with_capacity(ordered.len() + 1);
    for seg in &ordered {
        levels.push(seg.x0);
        values.push(seg.f0);
    }
    if let Some(last) = ordered.last() {
        levels.push(last.x1);
        values.push(last.f1);
    }
    [-distance, distance].map(|shift| {
        let shifted = values.iter().map(|&y| y + shift).collect();
        TableCurve::new(levels.clone(), shifted).expect("levels increase")
    })
}

/// The height and an antiderivative on a normalized storage coordinate
/// x = (V - V_min) / span. The integral is relative to the height at the
/// minimum admissible volume, to avoid subtracting large absolute potentials.
pub(crate) struct StoragePotential {
    knots: Vec<f64>,
    slopes: Vec<f64>,
    level: f64,
}

impl StoragePotential {
    pub fn new(curve: &TableCurve, volume: Bounds, coordinate: Bounds) -> Self {
        let range = volume.max - volume.min;
        let low = volume.min + coordinate.min * range;
        let high = volume.min + coordinate.max * range;
        let mut volumes = vec![low];
        volumes.extend(
            curve
                .coordinates()
                .iter()
                .copied()
                .filter(|&v| low < v && v < high),
        );
        let knots = volumes.iter().map(|&v| (v - volume.min) / range).collect();
        let slopes = volumes
            .iter()
            .map(|&a| {
                let k = segment(curve.coordinates(), a);
                (curve.values()[k + 1] - curve.values()[k])
                    * (range / (curve.coordinates()[k + 1] - curve.coordinates()[k]))
            })
            .collect();
        Self {
            knots,
            slopes,
            level: curve.extended_value(low),
        }
    }

    pub fn slope_range(&self) -> Bounds {
        self.slopes
            .iter()
            .copied()
            .fold(Bounds::new(f64::INFINITY, f64::NEG_INFINITY), |b, slope| {
                Bounds::new(b.min.min(slope), b.max.max(slope))
            })
    }

    pub fn reference_level(&self) -> f64 {
        self.level
    }

    pub fn relative_level<'m>(&self, x: Expr<'m>) -> Expr<'m> {
        self.evaluate(x, false)
    }

    pub fn integral<'m>(&self, x: Expr<'m>) -> Expr<'m> {
        self.evaluate(x, true)
    }

    fn evaluate<'m>(&self, x: Expr<'m>, integrate: bool) -> Expr<'m> {
        let first = x - self.knots[0];
        let lift = |z: Expr<'m>| if integrate { z.square() * 0.5 } else { z };
        let mut value = lift(first) * self.slopes[0];
        for (i, &knot) in self.knots.iter().enumerate().skip(1) {
            value = value + lift(positive(x - knot)) * (self.slopes[i] - self.slopes[i - 1]);
        }
        value
    }
}

pub(crate) fn polynomial_mean<'m>(
    curve: &StorageCurve,
    a: Expr<'m>,
    b: Expr<'m>,
    volume: Bounds,
) -> Expr<'m> {
    let StorageCurve::Polynomial {
        reference_volume,
        elevation,
        slope,
        curvature,
    } = *curve
    else {
        unreachable!("polynomial storage curve required");
    };
    let range = volume.max - volume.min;
    let offset = volume.min - reference_volume;
    let datum = elevation + offset * (slope + curvature * offset);
    let linear = range * (slope + 2. * curvature * offset) / 2.;
    let quadratic = ((curvature * range) * range) / 3.;
    datum + (a + b) * linear + (a.square() + a * b + b.square()) * quadratic
}

/// A table column represented in normalized discharge. Truncated powers
/// account for changes of derivative at knots, including the end secants.
fn turbine_column<'m>(
    table: &TurbineTable,
    col: usize,
    q: Expr<'m>,
    domain: Bounds,
    scale: f64,
) -> Expr<'m> {
    let knots = table.curves()[col].coordinates();
    let end = knots
        .iter()
        .copied()
        .find(|&k| k > domain.min)
        .unwrap_or(domain.max)
        .min(domain.max);
    let sample = domain.min + (end - domain.min) / 2.;
    let (a, w, c) = table.column_polynomial(col, sample);
    let x = (q - a / scale) * (scale / w);
    let mut value = ((x * c[3] + c[2]) * x + c[1]) * x + c[0];
    for &knot in knots.iter().filter(|&&k| domain.min < k && k < domain.max) {
        let i = knots.partition_point(|x| *x < knot);
        let left_sample = if i == 0 {
            knot - (knots[1] - knot) / 2.
        } else {
            knots[i - 1] + (knot - knots[i - 1]) / 2.
        };
        let right_sample = if i + 1 == knots.len() {
            knot + (knot - knots[i - 1]) / 2.
        } else {
            knot + (knots[i + 1] - knot) / 2.
        };
        let derivatives = |sample| {
            let (a, w, c) = table.column_polynomial(col, sample);
            let t = (knot - a) / w;
            let s = scale / w;
            [
                (c[1] + t * (2. * c[2] + 3. * c[3] * t)) * s,
                (c[2] + 3. * c[3] * t) * s * s,
                c[3] * s * s * s,
            ]
        };
        let l = derivatives(left_sample);
        let r = derivatives(right_sample);
        let x = positive(q - knot / scale);
        value =
            value + x * (r[0] - l[0]) + x.square() * (r[1] - l[1]) + x.square() * x * (r[2] - l[2]);
    }
    value
}

/// Sum the column responses with their piecewise linear weights. Each
/// nonlinear column appears only once in the resulting expression.
pub(crate) fn interpolate_columns<'m>(
    x: Expr<'m>,
    domain: Bounds,
    knots: &[f64],
    column: impl Fn(usize) -> Expr<'m>,
) -> Expr<'m> {
    if knots.len() == 1 {
        return column(0);
    }
    let first = segment(knots, domain.min);
    let last = segment(knots, domain.max);
    let zero = Expr::constant(x.arena(), 0.).into();
    let mut weights: Vec<Expr<'m>> = vec![zero; last - first + 2];
    let fraction = (x - knots[first]) / (knots[first + 1] - knots[first]);
    weights[0] = 1. - fraction;
    weights[1] = fraction;
    for i in first + 1..=last {
        let hinge = positive(x - knots[i]);
        let left = hinge / (knots[i] - knots[i - 1]);
        let right = hinge / (knots[i + 1] - knots[i]);
        let j = i - first;
        weights[j - 1] = weights[j - 1] + left;
        weights[j] = weights[j] - left - right;
        weights[j + 1] = weights[j + 1] + right;
    }
    weights
        .into_iter()
        .enumerate()
        .fold(zero, |sum, (j, w)| sum + w * column(first + j))
}

pub(crate) fn turbine<'m>(
    table: &TurbineTable,
    q: Expr<'m>,
    discharge: Bounds,
    q_scale: f64,
    h: Expr<'m>,
    head: Bounds,
) -> Expr<'m> {
    interpolate_columns(h, head, table.heads(), |j| {
        turbine_column(table, j, q, discharge, q_scale)
    })
}

/// Affine upper bounds for the measured generating power surface. Every
/// coefficient is bounded over a whole polynomial cell in the Bernstein basis.
pub(crate) fn power_planes(
    table: &TurbineTable,
    flow: Bounds,
    head: Bounds,
    electrical_max: f64,
) -> Vec<(f64, f64, f64)> {
    const B4: [[f64; 5]; 5] = [
        [1., 0., 0., 0., 0.],
        [1., 0.25, 0., 0., 0.],
        [1., 0.5, 1. / 6., 0., 0.],
        [1., 0.75, 0.5, 0.25, 0.],
        [1., 1., 1., 1., 1.],
    ];
    const B2: [[f64; 3]; 3] = [[1., 0., 0.], [1., 0.5, 0.], [1., 1., 1.]];
    let (discharge, heads) = knots(table, flow, head);
    let factor = WATER_WEIGHT * electrical_max;
    // Choose directions from the measured surface. The intercepts below
    // certify these slopes on the entire box, including every crossed knot.
    use num_dual::Dual64;
    let work = |q: Dual64, h: Dual64| q * h * table.trial_efficiency(q, h) * factor;
    let mut planes = Vec::with_capacity(15);
    for fraction in [0., 0.25, 0.5, 0.75, 1.] {
        let q = flow.min + fraction * (flow.max - flow.min);
        for fraction in [0., 0.5, 1.] {
            let h = head.min + fraction * (head.max - head.min);
            let a = work(Dual64::new(q, 1.), Dual64::new(h, 0.)).eps;
            let b = work(Dual64::new(q, 0.), Dual64::new(h, 1.)).eps;
            planes.push((a, b, f64::NEG_INFINITY));
        }
    }
    planes.sort_unstable_by(|(a, b, _), (c, d, _)| a.total_cmp(c).then_with(|| b.total_cmp(d)));
    planes.dedup();
    for q in discharge.windows(2) {
        let width = (q[1] - q[0]) / 4.;
        for segment in 0..4 {
            let lower = q[0] + width * f64::from(segment);
            for h in heads.windows(2) {
                let dh = h[1] - h[0];
                let a = coefficients(table, lower, width, h[0]);
                let b = coefficients(table, lower, width, h[1]);
                let mut power = [[0.; 3]; 5];
                for k in 0..4 {
                    let slope = b[k] - a[k];
                    let terms = [h[0] * a[k], h[0] * slope + dh * a[k], dh * slope];
                    for (l, term) in terms.into_iter().enumerate() {
                        power[k][l] += factor * lower * term;
                        power[k + 1][l] += factor * width * term;
                    }
                }
                let scale = power.iter().flatten().map(|x| x.abs()).sum::<f64>();
                for (i, weight_q) in B4.iter().enumerate() {
                    let q = lower + width * i as f64 / 4.;
                    for (j, weight_h) in B2.iter().enumerate() {
                        let head = h[0] + dh * j as f64 / 2.;
                        let coefficient = weight_q
                            .iter()
                            .zip(power)
                            .map(|(wq, row)| {
                                wq * weight_h.iter().zip(row).map(|(wh, p)| wh * p).sum::<f64>()
                            })
                            .sum::<f64>();
                        for (a, b, c) in &mut planes {
                            let residual = coefficient - *a * q - *b * head;
                            let margin =
                                LINEAR * (scale + (*a * q).abs() + (*b * head).abs()).max(1.);
                            *c = c.max(residual + margin);
                        }
                    }
                }
            }
        }
    }
    planes
}

pub(super) fn knots(table: &TurbineTable, flow: Bounds, head: Bounds) -> (Vec<f64>, Vec<f64>) {
    let partition = |domain: Bounds, knots: &mut Vec<f64>| {
        knots.retain(|&x| domain.min < x && x < domain.max);
        knots.sort_unstable_by(f64::total_cmp);
        knots.dedup();
        knots.insert(0, domain.min);
        knots.push(domain.max);
    };
    let mut discharge: Vec<_> = table
        .curves()
        .iter()
        .flat_map(|c| c.coordinates())
        .copied()
        .collect();
    let mut heads = table.heads().to_vec();
    partition(flow, &mut discharge);
    partition(head, &mut heads);
    (discharge, heads)
}

pub(super) fn coefficients(table: &TurbineTable, lower: f64, width: f64, h: f64) -> [f64; 4] {
    let (i, j, w) = table.head_weights(h);
    let column = |column| {
        let (origin, span, c) = table.column_polynomial(column, lower + width / 2.);
        let t = (lower - origin) / span;
        let u = width / span;
        [
            ((c[3] * t + c[2]) * t + c[1]) * t + c[0],
            ((3. * c[3] * t + 2. * c[2]) * t + c[1]) * u,
            (c[2] + 3. * c[3] * t) * u * u,
            c[3] * u * u * u,
        ]
    };
    let a = column(i);
    let b = column(j);
    std::array::from_fn::<_, 4, _>(|k| a[k] + w * (b[k] - a[k]))
}

/// Largest electrical power per discharge over the flow and head ranges, MW
/// per m³/s: the highest point of the Bernstein control polygon.
pub(super) fn peak_conversion(
    table: &TurbineTable,
    flow: Bounds,
    head: Bounds,
    electrical_max: f64,
) -> f64 {
    let (discharge, heads) = knots(table, flow, head);
    let mut peak = f64::NEG_INFINITY;
    for pair in discharge.windows(2) {
        // Efficiency is cubic in discharge and affine in head. Convert
        // the cubic to Bernstein form on this common discharge cell.
        let column = |h| {
            let [a, b, c, d] = coefficients(table, pair[0], pair[1] - pair[0], h);
            [a, a + b / 3., a + (2. * b + c) / 3., a + b + c + d]
        };
        for interval in heads.windows(2) {
            let (l, r) = (interval[0], interval[1]);
            let left = column(l);
            let right = column(r);
            for (u, v) in left.into_iter().zip(right) {
                // Multiplication by head raises the degree to two.
                for w in [l * u, (l * v + r * u) / 2., r * v] {
                    peak = peak.max(w);
                }
            }
        }
    }
    WATER_WEIGHT * electrical_max * (peak + LINEAR * peak.abs().max(1.))
}

/// The points of a curve on its upper concave envelope. The abscissas do not
/// decrease.
pub(super) fn upper_envelope(curve: impl Iterator<Item = (f64, f64)>) -> Vec<(f64, f64)> {
    let mut hull: Vec<(f64, f64)> = Vec::new();
    for c in curve {
        while let Some(&b) = hull.last() {
            let keep = match hull.len().checked_sub(2) {
                // `b` lies above the line from the point before it to `c`.
                Some(k) => {
                    let a = hull[k];
                    (b.1 - a.1) * (c.0 - a.0) > (c.1 - a.1) * (b.0 - a.0)
                }
                None => b.0 < c.0,
            };
            if keep {
                break;
            }
            hull.pop();
        }
        hull.push(c);
    }
    hull
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Weirs bend upwards, submerged gates downwards.
    #[test]
    fn tables_enclose_the_discharge_of_a_free_fall() {
        use crate::{Element, Passage, Section};
        let section = Section::rectangle(2., 1.).unwrap();
        let passage = PreparedPassage::falling(&Passage::new(vec![
            Element::reach(100., section.clone(), 50., 40.),
            Element::gate(100.5, section),
        ]));
        let range = Bounds::new(98., 106.);
        for opening in [0., 0.3, 1.] {
            let [below, above] = free_fall_tables(&passage, opening, range);
            let most = passage.free_discharge(range.max, opening);
            for i in 0..=5000 {
                let level = range.min + f64::from(i) / 5000. * (range.max - range.min);
                let q = passage.free_discharge(level, opening);
                let (low, high) = (below.extended_value(level), above.extended_value(level));
                assert!(low <= q + 1e-9 && q <= high + 1e-9, "{low} {q} {high}");
                assert!(high - low <= 0.02 * most + 1e-9, "{low} {high} {most}");
            }
        }
        // Degenerate zero-width and constant-function ranges must not panic.
        let [low, high] = bracket(|h| h * h, 100., Bounds::new(100., 100.));
        assert_eq!(low.extended_value(100.), 10_000.);
        assert_eq!(high.extended_value(100.), 10_000.);
        let [low, high] = bracket(|_| 5., 100., Bounds::new(98., 106.));
        assert_eq!(low.extended_value(102.), 5.);
        assert_eq!(high.extended_value(102.), 5.);
    }
    use crate::{DischargeInterpolation, Extrapolation, TurbineOptions};

    #[test]
    fn peak_conversion_covers_extrapolated_heads_and_distinct_discharge_knots() {
        for interpolation in [
            DischargeInterpolation::Linear,
            DischargeInterpolation::Pchip,
        ] {
            let flow = Bounds::new(1., 10.);
            let table = TurbineTable::new(
                vec![90., 100., 110.],
                vec![
                    TableCurve::new(vec![1., 3., 10.], vec![0.7, 0.81, 0.77]).unwrap(),
                    TableCurve::new(vec![1., 6., 10.], vec![0.73, 0.9, 0.81]).unwrap(),
                    TableCurve::new(vec![1., 8., 10.], vec![0.75, 0.86, 0.8]).unwrap(),
                ],
                vec![flow; 3],
                TurbineOptions {
                    interpolation,
                    head_extrapolation: Extrapolation::Linear,
                    ..Default::default()
                },
            )
            .unwrap();
            for head in [
                Bounds::new(75., 115.),
                Bounds::new(93., 93.),
                Bounds::new(87., 98.),
            ] {
                let peak = peak_conversion(&table, flow, head, 0.97);
                for i in 0..=80 {
                    let h = head.min + (head.max - head.min) * f64::from(i) / 80.;
                    for j in 0..=90 {
                        let q = 1. + f64::from(j) / 10.;
                        let actual = WATER_WEIGHT * 0.97 * h * table.efficiency(q, h).unwrap();
                        assert!(actual <= peak);
                    }
                }
            }
        }
    }
}
