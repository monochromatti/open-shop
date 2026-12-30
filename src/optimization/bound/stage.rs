//! The mean level of a lake over a step, enclosed as a function of its mean
//! volume.
//!
//! Straight lines around a level curve `H` are loose where it bends within the
//! reachable volumes. The bound of a discharge therefore uses the curve itself.
//! Let the volume stay within `W` of its mean `v` during the step. For any such
//! path, a concave `H` gives
//!
//! ```text
//!   (H(v − W) + H(v + W)) / 2  ≤  mean of H  ≤  H(v),
//! ```
//!
//! and a convex one the reverse. The chord of `H` between the least and greatest
//! volume during the step limits the mean on the same side as the average does,
//! and is closer where these volumes differ by less than `2W`. For other tables
//! `H(v ∓ W)` serves. All of these rise with `v` and are linear between the knots
//! of the table, the knots shifted by `±W`, and the crossings with the chord.

use crate::numerics::accuracy::EQUATION;
use crate::{Bounds, StorageCurve};

/// Intervals in which a parabola is replaced by its chords.
const CHORDS: usize = 32;

/// Direction in which a level curve bends.
enum Bend {
    Concave,
    Convex,
    Both,
}

/// Replace one column by the closer one of itself and a chord, with a point where
/// they cross.
fn closer(
    points: &[[f64; 3]],
    column: usize,
    closest: fn(f64, f64) -> f64,
    chord: impl Fn(f64) -> f64,
) -> Vec<[f64; 3]> {
    let mut result: Vec<[f64; 3]> = Vec::with_capacity(points.len() + 2);
    for (i, &point) in points.iter().enumerate() {
        let above = |p: &[f64; 3]| p[column] - chord(p[0]);
        if i > 0 && above(&points[i - 1]) * above(&point) < 0. {
            let (last, a, b) = (points[i - 1], above(&points[i - 1]), above(&point));
            let share = a / (a - b);
            result.push(std::array::from_fn(|k| {
                last[k] + share * (point[k] - last[k])
            }));
        }
        let mut point = point;
        point[column] = closest(point[column], chord(point[0]));
        result.push(point);
    }
    result
}

/// Least and greatest mean level by mean volume, linear between points.
#[derive(Clone, Debug)]
pub(super) struct Stage {
    /// Volume, least level, greatest level. All rise.
    points: Vec<[f64; 3]>,
    /// Levels that are reachable at all.
    reach: Bounds,
}

impl Stage {
    /// A head without a volume, known by its range only.
    pub fn fixed(reach: Bounds) -> Self {
        Self {
            points: vec![[0., reach.min, reach.max]],
            reach,
        }
    }

    /// A lake whose mean volume lies in `range`. During the step its volume
    /// stays in `during` and within `spread` of the mean.
    pub fn lake(
        curve: &StorageCurve,
        range: Bounds,
        during: Bounds,
        spread: f64,
        reach: Bounds,
    ) -> Self {
        let level = |v: f64| curve.trial_level(v);
        let around = |v: f64| 0.5 * (level(v - spread) + level(v + spread));
        let mut volumes = vec![range.min, range.max];
        // Where chords replace a parabola, their largest distance from it.
        let mut error = 0.;
        let bend = match curve {
            StorageCurve::Polynomial { curvature, .. } => {
                let width = (range.max - range.min) / CHORDS as f64;
                volumes.extend((1..CHORDS).map(|i| range.min + i as f64 * width));
                error = curvature.abs() * width * width / 4.;
                if *curvature <= 0. {
                    Bend::Concave
                } else {
                    Bend::Convex
                }
            }
            StorageCurve::Table(table) => {
                let low = during.min.min(range.min - spread);
                let high = during.max.max(range.max + spread);
                let (x, y) = (table.coordinates(), table.values());
                let shifted = x.iter().flat_map(|v| [v - spread, *v, v + spread]);
                volumes.extend(shifted.filter(|v| range.min < *v && *v < range.max));
                let slope = |i: usize| (y[i + 1] - y[i]) / (x[i + 1] - x[i]);
                let bends = (1..x.len() - 1)
                    .filter(|&i| low < x[i] && x[i] < high)
                    .map(|i| slope(i) - slope(i - 1));
                if bends.clone().all(|b| b <= 0.) {
                    Bend::Concave
                } else if bends.clone().all(|b| b >= 0.) {
                    Bend::Convex
                } else {
                    Bend::Both
                }
            }
        };
        let enclose = |v: f64| match bend {
            Bend::Concave => (around(v), level(v) + error),
            Bend::Convex => (level(v) - error, around(v)),
            Bend::Both => (level(v - spread), level(v + spread)),
        };
        volumes.sort_by(f64::total_cmp);
        volumes.dedup();
        let points = volumes.into_iter().map(|v| {
            let (least, greatest) = enclose(v);
            [v, least, greatest]
        });
        let mut points: Vec<[f64; 3]> = points.collect();
        if during.min < during.max {
            let least = level(during.min);
            let slope = (level(during.max) - least) / (during.max - during.min);
            let chord = |v: f64| least + slope * (v - during.min);
            points = match bend {
                Bend::Concave => closer(&points, 1, f64::max, chord),
                Bend::Convex => closer(&points, 2, f64::min, chord),
                Bend::Both => points,
            };
        }
        Self { points, reach }
    }

    /// Mean volumes.
    pub fn volumes(&self) -> Bounds {
        Bounds::new(self.points[0][0], self.points[self.points.len() - 1][0])
    }

    pub fn least(&self, volume: f64) -> f64 {
        self.level(volume, 1)
    }

    pub fn greatest(&self, volume: f64) -> f64 {
        self.level(volume, 2)
    }

    /// The least volume at which the level can be as high as `level`, up to the
    /// accuracy of the equations.
    pub fn first(&self, level: f64) -> Option<f64> {
        let level = level - EQUATION;
        if level > self.reach.max {
            return None;
        }
        let i = self.points.partition_point(|p| p[2] < level);
        match i {
            0 => Some(self.points[0][0]),
            i if i == self.points.len() => None,
            i => Some(self.volume(i, 2, level)),
        }
    }

    /// The greatest volume at which the level can be as low as `level`, up to the
    /// accuracy of the equations.
    pub fn last(&self, level: f64) -> Option<f64> {
        let level = level + EQUATION;
        if level < self.reach.min {
            return None;
        }
        let i = self.points.partition_point(|p| p[1] <= level);
        match i {
            0 => None,
            i if i == self.points.len() => Some(self.points[i - 1][0]),
            i => Some(self.volume(i, 1, level)),
        }
    }

    fn level(&self, volume: f64, column: usize) -> f64 {
        let last = self.points.len() - 1;
        let i = self.points.partition_point(|p| p[0] < volume);
        let level = if i == 0 {
            self.points[0][column]
        } else if i > last {
            self.points[last][column]
        } else {
            let (a, b) = (self.points[i - 1], self.points[i]);
            let share = (volume - a[0]) / (b[0] - a[0]);
            a[column] + share * (b[column] - a[column])
        };
        level.clamp(self.reach.min, self.reach.max)
    }

    /// The volume between points `i − 1` and `i` at a level between theirs.
    fn volume(&self, i: usize, column: usize, level: f64) -> f64 {
        let (a, b) = (self.points[i - 1], self.points[i]);
        let rise = b[column] - a[column];
        if rise <= 0. {
            return if column == 1 { b[0] } else { a[0] };
        }
        a[0] + (level - a[column]) / rise * (b[0] - a[0])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::TableCurve;

    #[test]
    fn the_stage_encloses_the_mean_level_of_every_path() {
        let table = |y: Vec<f64>| {
            StorageCurve::Table(TableCurve::new(vec![0., 6e5, 7.3e6, 1.8e7], y).unwrap())
        };
        let parabola = |curvature: f64| StorageCurve::Polynomial {
            reference_volume: 0.,
            elevation: 100.,
            slope: 2e-6,
            curvature,
        };
        let curves = [
            table(vec![677., 680., 682., 685.]),
            table(vec![677., 677.1, 682., 705.]),
            table(vec![677., 677.1, 682., 683.]),
            parabola(-3e-14),
            parabola(3e-14),
        ];
        let range = Bounds::new(5e5, 9e6);
        for curve in &curves {
            for spread in [0., 2e5, 1e6] {
                for within in [spread, 0.3 * spread] {
                    let during = Bounds::new(range.min - within, range.max + within);
                    let ends = [during.min, during.max];
                    let reach = ends.map(|v| curve.trial_level(v));
                    let reach = Bounds::new(reach[0], reach[1]);
                    let stage = Stage::lake(curve, range, during, spread, reach);
                    let mut loosest = 0_f64;
                    for i in 0..=200 {
                        let v = range.min + (range.max - range.min) * i as f64 / 200.;
                        let (least, greatest) = (stage.least(v), stage.greatest(v));
                        for part in [0., 0.3, 1.] {
                            // A straight path, and a sudden change halfway.
                            let far = spread.min(v - during.min).min(during.max - v);
                            let (a, b) = (v - part * far, v + part * far);
                            let straight = curve.trial_mean_level(a, b);
                            let sudden = 0.5 * (curve.trial_level(a) + curve.trial_level(b));
                            for level in [straight, sudden] {
                                assert!(least <= level + 1e-9 && level <= greatest + 1e-9);
                                assert!(stage.first(level).unwrap() <= v + 1e-3);
                                assert!(stage.last(level).unwrap() >= v - 1e-3);
                            }
                        }
                        if spread == 0. {
                            loosest = loosest.max(greatest - least);
                        }
                    }
                    assert!(loosest < 0.01, "{loosest}");
                }
            }
        }
    }
}
