//! Release that a reservoir's level forces, as rows of the linear master.
//!
//! An outlet with a level rating `R` releases `q = a R(h̄)`, where `a` is the
//! gate opening and `h̄` the mean level of a step. A spillway has `a = 1` and
//! `R = 0` up to its crest, so water stored above the crest must spill. With
//! `V̄` the mean volume of the step:
//!
//! ```text
//!   G(V) = R(level(V)),      line L ≤ G on the reachable volumes
//!   |h̄ − level(V̄)| ≤ δ,     R(h̄) ≥ R(level(V̄)) − δ max R′ ≥ L(V̄) − δ max R′
//!   q ≥ a_min (L(V̄) − δ max R′)
//! ```
//!
//! The level is a mean over the step, and not the level at the mean volume.
//! Write `level(V) − level(V̄) = σ(V) (V − V̄)` with `σ` a slope of the level
//! curve. As `V − V̄` has mean zero, any constant can be subtracted from `σ`:
//!
//! ```text
//!   δ ≤ (σ_max − σ_min) / 2 · mean |V − V̄|
//! ```
//!
//! The row says nothing where `L(V̄) ≤ 0`, so only steps with `V̄ ≥ V₀`, the
//! root of `L`, matter. A straight path that ends below `V_max` then stays
//! above `2 V₀ − V_max`, and its mean distance from `V̄` is a quarter of its
//! length. Other paths may use the whole reachable range.

use super::hydraulics::Network;
use crate::{Bounds, PreparedProblem, RiverLaw, StorageCurve, TableCurve, river::HeadRule};
use oximo::prelude::*;

/// Pieces between two knots of the rating on a parabolic level curve.
const PIECES: usize = 8;

/// `y = slope (x − root)`.
struct Line {
    slope: f64,
    root: f64,
}

/// The rising lines of the convex lower hull of `R(level(V))` on `range`.
fn forced_release(rating: &TableCurve, level: &StorageCurve, range: Bounds) -> Vec<Line> {
    let height = |v: f64| level.trial_level(v);
    let release = |v: f64| rating.extended_value(height(v)).max(0.);
    // The level rises with volume, so bisection finds the volume of a knot.
    let volume = |h: f64| {
        let (mut low, mut high) = (range.min, range.max);
        for _ in 0..60 {
            let middle = 0.5 * (low + high);
            if height(middle) < h {
                low = middle;
            } else {
                high = middle;
            }
        }
        low
    };
    let mut knots = vec![range.min, range.max];
    let inside = |h: f64| height(range.min) < h && h < height(range.max);
    knots.extend(
        rating
            .coordinates()
            .iter()
            .copied()
            .filter(|&h| inside(h))
            .map(volume),
    );
    if let StorageCurve::Table(table) = level {
        let within = |v: &f64| range.min < *v && *v < range.max;
        knots.extend(table.coordinates().iter().copied().filter(within));
    }
    knots.sort_by(f64::total_cmp);
    // `R(level(V))` is linear between knots of a table. On a parabola with
    // curvature `c` a chord of length `d` misses it by `R′ |c| d² / 4`.
    let mut excess = 0_f64;
    if let StorageCurve::Polynomial { curvature, .. } = level {
        let mut fine = Vec::new();
        for pair in knots.windows(2) {
            let d = (pair[1] - pair[0]) / PIECES as f64;
            fine.extend((0..PIECES).map(|k| pair[0] + k as f64 * d));
            excess = excess.max(steepest(rating) * curvature.abs() * d * d / 4.);
        }
        fine.push(range.max);
        knots = fine;
    }
    let mut hull: Vec<(f64, f64)> = Vec::new();
    for v in knots {
        let y = release(v) - excess;
        while let [.., a, b] = hull.as_slice()
            && (b.1 - a.1) * (v - b.0) >= (y - b.1) * (b.0 - a.0)
        {
            hull.pop();
        }
        if hull.last().is_none_or(|last| v > last.0) {
            hull.push((v, y));
        }
    }
    hull.windows(2)
        .filter(|w| w[1].1 > w[0].1 && w[1].1 > 0.)
        .map(|w| {
            let slope = (w[1].1 - w[0].1) / (w[1].0 - w[0].0);
            Line {
                slope,
                root: w[0].0 - w[0].1 / slope,
            }
        })
        .collect()
}

fn steepest(table: &TableCurve) -> f64 {
    slopes(table, Bounds::new(f64::NEG_INFINITY, f64::INFINITY)).max
}

/// Range of the slopes of a table's segments that meet `range`.
fn slopes(table: &TableCurve, range: Bounds) -> Bounds {
    table
        .coordinates()
        .windows(2)
        .zip(table.values().windows(2))
        .filter(|(x, _)| x[1] > range.min && x[0] < range.max)
        .map(|(x, y)| (y[1] - y[0]) / (x[1] - x[0]))
        .fold(Bounds::new(f64::INFINITY, f64::NEG_INFINITY), |b, s| {
            Bounds::new(b.min.min(s), b.max.max(s))
        })
}

/// `δ`: largest distance between the mean level of a step and the level at
/// its mean volume, when that volume is at least `root`.
fn level_error(level: &StorageCurve, range: Bounds, root: f64, straight: bool) -> f64 {
    let (lowest, distance) = if straight {
        let lowest = range.min.max(2. * root - range.max);
        (lowest, (range.max - lowest) / 4.)
    } else {
        (range.min, (range.max - range.min) / 2.)
    };
    let spread = match level {
        StorageCurve::Table(table) => {
            let slope = slopes(table, Bounds::new(lowest, range.max));
            slope.max - slope.min
        }
        StorageCurve::Polynomial { curvature, .. } => 2. * curvature.abs() * (range.max - lowest),
    };
    spread.max(0.) / 2. * distance
}

impl<'m> Network<'_, 'm> {
    pub(super) fn force_spill(&self, problem: &PreparedProblem<'_>, model: &'m Model) {
        let system = &problem.case().system;
        for (k, &e) in problem.routing.outlets.iter().enumerate() {
            let river = &system.rivers[e];
            let RiverLaw::Level { curve } = &river.law else {
                continue;
            };
            let r = system
                .reservoirs
                .iter()
                .position(|r| r.name == river.source)
                .unwrap();
            let level = &system.reservoirs[r].level;
            for (t, &j) in problem.mesh.interval.iter().enumerate() {
                let range = self.storage_domain[r][t];
                let q = self.withdrawal[k][t] / river.capacity.max(1.);
                if curve.extended_value(level.trial_level(range.max)) <= 0. {
                    constraint!(model, q <= 0.);
                    continue;
                }
                let gate = problem.data.operating.river_gate[e][j].min / river.capacity.max(1.);
                if gate <= 0. || range.max <= range.min {
                    continue;
                }
                let path = &problem.routing.storage_shape[r][t];
                let straight = path.len() == 2
                    && path
                        .iter()
                        .all(|(_, c)| c.coefficients.is_empty() && c.constant == 0.)
                    && matches!(problem.routing.head_rules[r][t], HeadRule::Chords);
                let volume = self.mean_volume(problem, r, t);
                for line in forced_release(curve, level, range) {
                    let slack = level_error(level, range, line.root, straight) * steepest(curve);
                    constraint!(
                        model,
                        q >= (volume - line.root) * (line.slope * gate) - slack * gate
                    );
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Releases of straight volume paths satisfy every row.
    #[test]
    fn rows_hold_for_the_mean_level_of_a_step() {
        let rating = TableCurve::new(vec![0., 8., 9., 10.], vec![0., 0., 30., 90.]).unwrap();
        let table = TableCurve::new(vec![0., 20., 60., 100.], vec![0., 5., 8.2, 10.]).unwrap();
        let parabola = StorageCurve::Polynomial {
            reference_volume: 0.,
            elevation: 0.,
            slope: 0.15,
            curvature: -0.0005,
        };
        for level in [StorageCurve::Table(table), parabola] {
            let range = Bounds::new(10., 100.);
            let lines = forced_release(&rating, &level, range);
            assert!(!lines.is_empty());
            let mut closest = f64::INFINITY;
            for a in 10..=100 {
                for b in 10..=100 {
                    let (a, b) = (f64::from(a), f64::from(b));
                    let q = rating.extended_value(level.trial_mean_level(a, b)).max(0.);
                    for line in &lines {
                        let slack = level_error(&level, range, line.root, true) * steepest(&rating);
                        let least = line.slope * ((a + b) / 2. - line.root) - slack;
                        assert!(q >= least - 1e-9, "{a} {b}: {q} < {least}");
                        closest = closest.min(q - least);
                    }
                }
            }
            // The largest release is forced up to the allowance for the mean.
            assert!(closest < 20., "{closest}");
        }
    }
}
