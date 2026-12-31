//! Release that a reservoir's level forces, as rows of the linear master.
//!
//! A free fall releases at least `R(h̄)`, its discharge at the mean level `h̄`
//! of a step through the narrowest opening of its gate. A spillway has no gate
//! and `R = 0` up to its crest, so water stored above the crest must spill.
//! With `V̄` the mean volume of the step:
//!
//! ```text
//!   G(V) = R(level(V)),      line L ≤ G on the reachable volumes
//!   |h̄ − level(V̄)| ≤ δ,     R(h̄) ≥ R(level(V̄)) − δ max R′ ≥ L(V̄) − δ max R′
//!   q ≥ L(V̄) − δ max R′
//! ```
//!
//! `R` is a table here, or lies just above one (`curves::free_fall_tables`).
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

use super::{
    curves::{free_fall_tables, upper_envelope},
    hydraulics::Network,
};
use crate::hydraulics::passage::PreparedPassage;
use crate::model::PreparedTunnel;
use crate::{Bounds, PreparedProblem, StorageCurve, TableCurve, river::HeadRule};
use oximo::prelude::*;

/// Maximum pieces between two knots of the rating on a parabolic level curve.
const MAX_PIECES: usize = 64;

/// A table below the least discharge of a free fall at the levels in `range`,
/// or none if its gate can shut.
fn least_rating(passage: &PreparedPassage, opening: f64, range: Bounds) -> Option<TableCurve> {
    let law = passage.least_law(opening)?;
    let Some(rating) = passage.rating() else {
        return (law.sill() < range.max).then(|| {
            let [below, _] = free_fall_tables(passage, opening, range);
            below
        });
    };
    // Between two openings the discharge has the knots of both curves.
    let mut levels: Vec<f64> = rating
        .curves()
        .iter()
        .flat_map(|c| c.coordinates())
        .copied()
        .collect();
    levels.sort_by(f64::total_cmp);
    levels.dedup();
    let discharge = levels.iter().map(|&h| rating.extended_value(h, opening));
    let discharge = discharge.collect();
    TableCurve::new(levels, discharge).ok()
}

/// `y = slope (x − root)`.
struct Line {
    slope: f64,
    root: f64,
}

/// The rising lines of the convex lower hull of `R(level(V))` on `range`.
fn forced_release(rating: &TableCurve, level: &StorageCurve, range: Bounds) -> Vec<Line> {
    let height = |v: f64| level.trial_level(v);
    let release = |v: f64| rating.extended_value(height(v)).max(0.);
    let mut knots = vec![range.min, range.max];
    let inside = |h: f64| height(range.min) < h && h < height(range.max);
    knots.extend(
        rating
            .coordinates()
            .iter()
            .copied()
            .filter(|&h| inside(h))
            .map(|h| level.volume_at(h, range)),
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
        let rate = steepest(rating).max(0.) * curvature.abs() / 4.;
        let target = crate::numerics::accuracy::PHYSICAL * release(range.max).max(1.);
        let mut fine = Vec::new();
        for pair in knots.windows(2) {
            let width = pair[1] - pair[0];
            let pieces = if rate > 0. && width > 0. {
                (width * (rate / target).sqrt())
                    .ceil()
                    .clamp(1., MAX_PIECES as f64) as usize
            } else {
                1
            };
            let d = width / pieces as f64;
            fine.extend((0..pieces).map(|k| pair[0] + k as f64 * d));
            excess = excess.max(rate * d * d);
        }
        fine.push(range.max);
        knots = fine;
    }
    // The lower hull is the upper one upside down.
    let hull = upper_envelope(knots.into_iter().map(|v| (v, excess - release(v))));
    hull.windows(2)
        .map(|w| ((w[0].0, -w[0].1), (w[1].0, -w[1].1)))
        .filter(|(low, high)| high.1 > low.1 && high.1 > 0.)
        .map(|(low, high)| {
            let slope = (high.1 - low.1) / (high.0 - low.0);
            Line {
                slope,
                root: low.0 - low.1 / slope,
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
        for (e, tunnel) in system.tunnels.iter().enumerate() {
            let PreparedTunnel::Fall(fall) = &problem.data.topology.tunnels[e] else {
                continue;
            };
            let (r, passage) = (fall.source, &fall.passage);
            if r >= system.reservoirs.len() {
                continue;
            }
            let unit = tunnel.capacity.max(1.).recip();
            let level = &system.reservoirs[r].level;
            let reachable = system.reservoirs[r].storage;
            let reachable = Bounds::new(
                level.trial_level(reachable.min),
                level.trial_level(reachable.max),
            );
            let gates = &problem.data.operating.tunnels[e];
            let mut table = None;
            for (t, &j) in problem.mesh.interval.iter().enumerate() {
                let range = self.storage_domain[r][t];
                if range.max <= range.min {
                    continue;
                }
                let q = self.tunnel[e][t] * unit;
                let openings = gates[j].positions.iter().map(|p| p.range.min);
                let opening = openings.fold(1., f64::min);
                if table.as_ref().is_none_or(|(b, _)| *b != opening) {
                    table = Some((opening, least_rating(passage, opening, reachable)));
                }
                let Some((_, Some(curve))) = &table else {
                    continue;
                };
                let path = &problem.routing.storage_shape[r][t];
                let straight = self.inlet[r] == 0.
                    && path.len() == 2
                    && path
                        .iter()
                        .all(|(_, c)| c.coefficients.is_empty() && c.constant == 0.)
                    && matches!(problem.routing.head_rules[r][t], HeadRule::Chords);
                let volume = self.mean_volume(problem, r, t);
                for line in forced_release(curve, level, range) {
                    let slack = level_error(level, range, line.root, straight) * steepest(curve);
                    constraint!(
                        model,
                        q >= (volume - line.root) * (line.slope * unit) - slack * unit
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
