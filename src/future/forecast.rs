//! Scores and bands of the forecast of one day.
//!
//! A forecast gives the course of a quantity over the intervals of a day, as percentiles or
//! as an ensemble. Its mean over the day has a distribution `F`. The score of an outcome with
//! mean `y` is `Φ⁻¹(F(y))`, where `Φ` is the standard normal distribution: 0 at the median
//! and about 1.3 at the 90th percentile. A band is a range of probabilities `[a, b]`. Its
//! course has the mean of the quantity over that part of the distribution.
use crate::Error;

/// Scores beyond these probabilities say more about the tails that we assume than about
/// the forecast.
const TAIL: f64 = 0.01;

/// The forecast of a quantity for one day. A course has a value for each interval of the
/// day. Inflows that rise together can share their uncertainty: join their courses into one.
#[derive(Clone, Debug)]
pub struct DayForecast(Distribution);

#[derive(Clone, Debug)]
enum Distribution {
    /// Courses at rising probabilities from 0 to 1, linear between them.
    Quantiles {
        nodes: Vec<f64>,
        courses: Vec<Vec<f64>>,
    },
    /// Equally probable courses, in the order of their means.
    Members(Vec<Vec<f64>>),
}

/// Scores in percentiles and in ensembles differ, so an archive needs the kind in use.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Kind {
    Percentiles,
    Ensemble,
}

pub(super) fn mean(course: &[f64]) -> f64 {
    course.iter().sum::<f64>() / course.len() as f64
}

impl DayForecast {
    /// A course for each probability in `levels`, between 0 and 1 and increasing. Values
    /// between them are interpolated, and the outer segments continue to 0 and 1. If no
    /// value is negative, they end at zero.
    pub fn percentiles(levels: &[f64], courses: &[Vec<f64>]) -> Result<Self, Error> {
        same_length(courses)?;
        if levels.len() != courses.len() || levels.len() < 2 {
            return Err(invalid(
                "expected a course for each of at least two percentiles",
            ));
        }
        if levels.iter().any(|p| !(*p > 0. && *p < 1.)) || levels.windows(2).any(|p| p[0] >= p[1]) {
            return Err(invalid("percentiles must increase between 0 and 100"));
        }
        for (p, pair) in levels.windows(2).zip(courses.windows(2)) {
            for (k, (low, high)) in pair[0].iter().zip(&pair[1]).enumerate() {
                if low > high {
                    return Err(invalid(&format!(
                        "in interval {k}, percentile {} is {low}, above percentile {} with {high}; \
                         sort the values of each interval",
                        percent(p[0]),
                        percent(p[1])
                    )));
                }
            }
        }
        let last = levels.len() - 1;
        let floor = if courses[0].iter().all(|v| *v >= 0.) {
            0.
        } else {
            f64::NEG_INFINITY
        };
        let outer = |at: f64, a: usize, b: usize| -> Vec<f64> {
            let share = (at - levels[a]) / (levels[b] - levels[a]);
            (courses[a].iter().zip(&courses[b]))
                .map(|(x, y)| (x + share * (y - x)).max(floor))
                .collect()
        };
        let (lowest, highest) = (outer(0., 0, 1), outer(1., last - 1, last));
        Ok(Self(Distribution::Quantiles {
            nodes: [&[0.], levels, &[1.]].concat(),
            courses: [&[lowest], courses, &[highest]].concat(),
        }))
    }

    /// Equally probable courses, in any order.
    pub fn ensemble(mut members: Vec<Vec<f64>>) -> Result<Self, Error> {
        same_length(&members)?;
        members.sort_by(|a, b| mean(a).total_cmp(&mean(b)));
        Ok(Self(Distribution::Members(members)))
    }

    pub(super) fn kind(&self) -> Kind {
        match self.0 {
            Distribution::Quantiles { .. } => Kind::Percentiles,
            Distribution::Members(_) => Kind::Ensemble,
        }
    }

    fn courses(&self) -> &[Vec<f64>] {
        match &self.0 {
            Distribution::Quantiles { courses, .. } | Distribution::Members(courses) => courses,
        }
    }

    /// Values in each course.
    pub fn intervals(&self) -> usize {
        self.courses()[0].len()
    }

    /// Mean of the forecast over the day.
    pub fn mean(&self) -> f64 {
        match &self.0 {
            Distribution::Quantiles { .. } => mean(&self.bands(&[0., 1.])[0]),
            Distribution::Members(members) => {
                members.iter().map(|m| mean(m)).sum::<f64>() / members.len() as f64
            }
        }
    }

    /// Standard normal score of a course in this forecast, by its mean. Values that
    /// several percentiles or members share count half below and half above.
    pub fn score(&self, outcome: &[f64]) -> Result<f64, Error> {
        if outcome.len() != self.intervals() || outcome.iter().any(|v| !v.is_finite()) {
            return Err(Error::Input(
                "an outcome needs a finite value for each interval of its forecast".into(),
            ));
        }
        let y = mean(outcome);
        let tie = 1e-9 * y.abs().max(1.);
        let means: Vec<_> = self.courses().iter().map(|c| mean(c)).collect();
        let below = |y: f64| means.partition_point(|m| *m < y);
        let share = match &self.0 {
            Distribution::Quantiles { nodes, .. } => {
                // The probabilities at which the quantity reaches and passes y.
                let crossing = |y: f64| {
                    let k = below(y);
                    if k == 0 {
                        0.
                    } else if k == means.len() {
                        1.
                    } else {
                        let part = (y - means[k - 1]) / (means[k] - means[k - 1]);
                        nodes[k - 1] + part * (nodes[k] - nodes[k - 1])
                    }
                };
                0.5 * (crossing(y - tie) + crossing(y + tie))
            }
            // An outcome outside all members lies half a member beyond the last.
            Distribution::Members(members) => {
                let rank = 0.5 * (below(y - tie) + below(y + tie)) as f64;
                (rank + 0.5) / (members.len() + 1) as f64
            }
        };
        Ok(normal_quantile(share.clamp(TAIL, 1. - TAIL)))
    }

    /// The course of each band between successive probabilities in `edges`.
    pub(super) fn bands(&self, edges: &[f64]) -> Vec<Vec<f64>> {
        edges
            .windows(2)
            .map(|edge| match &self.0 {
                Distribution::Quantiles { nodes, courses } => {
                    mean_between(nodes, courses, edge[0], edge[1])
                }
                Distribution::Members(members) => typical(members, edge[0], edge[1]),
            })
            .collect()
    }
}

fn invalid(message: &str) -> Error {
    Error::Input(format!("forecast: {message}"))
}

/// A probability as a percentage, without the rounding of its division by 100.
fn percent(probability: f64) -> f64 {
    (1e8 * probability).round() / 1e6
}

fn same_length(courses: &[Vec<f64>]) -> Result<(), Error> {
    let size = courses.first().map_or(0, Vec::len);
    if size == 0 || courses.iter().any(|c| c.len() != size) {
        return Err(invalid("expected courses of one length"));
    }
    if courses.iter().flatten().any(|v| !v.is_finite()) {
        return Err(invalid("values must be finite"));
    }
    Ok(())
}

/// Mean of the quantiles between two probabilities.
fn mean_between(nodes: &[f64], courses: &[Vec<f64>], from: f64, to: f64) -> Vec<f64> {
    let mut course = vec![0.; courses[0].len()];
    // The quantiles are linear between nodes, so the middle of a part has its mean.
    for (node, pair) in nodes.windows(2).zip(courses.windows(2)) {
        let (a, b) = (node[0].max(from), node[1].min(to));
        if a >= b {
            continue;
        }
        let share = (0.5 * (a + b) - node[0]) / (node[1] - node[0]);
        let weight = (b - a) / (to - from);
        for (sum, (x, y)) in course.iter_mut().zip(pair[0].iter().zip(&pair[1])) {
            *sum += weight * (x + share * (y - x));
        }
    }
    course
}

/// The member of a band that is nearest to the mean course of the band, with the mean of
/// the band over the day. The mean course itself would hide the variation within the day.
fn typical(order: &[Vec<f64>], from: f64, to: f64) -> Vec<f64> {
    let count = order.len() as f64;
    let members: Vec<_> = (order.iter().enumerate())
        .map(|(n, course)| {
            let (a, b) = (n as f64 / count, (n + 1) as f64 / count);
            ((b.min(to) - a.max(from)) / (to - from), course)
        })
        .filter(|(weight, _)| *weight > 1e-12)
        .collect();
    let mut centre = vec![0.; order[0].len()];
    for (weight, course) in &members {
        for (sum, v) in centre.iter_mut().zip(*course) {
            *sum += weight * v;
        }
    }
    let distance = |course: &[f64]| -> f64 {
        (course.iter().zip(&centre))
            .map(|(a, b)| (a - b).powi(2))
            .sum()
    };
    let (_, nearest) = (members.iter())
        .min_by(|a, b| distance(a.1).total_cmp(&distance(b.1)))
        .unwrap();
    // Move towards the highest or lowest value of each interval in the band until the mean
    // agrees. A factor or a shift could leave the range of the forecast.
    let (found, wanted) = (mean(nearest), mean(&centre));
    let extreme = if wanted > found { f64::max } else { f64::min };
    let limit: Vec<f64> = (0..nearest.len())
        .map(|k| (members.iter().map(|(_, m)| m[k])).fold(nearest[k], extreme))
        .collect();
    let range = mean(&limit) - found;
    let share = if range == 0. {
        0.
    } else {
        ((wanted - found) / range).min(1.)
    };
    (nearest.iter().zip(&limit))
        .map(|(v, end)| v + share * (end - v))
        .collect()
}

/// `Φ⁻¹(p)` by the rational approximations of Acklam, with a relative error of 1.2e-9.
pub(super) fn normal_quantile(p: f64) -> f64 {
    const A: [f64; 6] = [
        -3.969683028665376e1,
        2.209460984245205e2,
        -2.759285104469687e2,
        1.38357751867269e2,
        -3.066479806614716e1,
        2.506628277459239,
    ];
    const B: [f64; 6] = [
        -5.447609879822406e1,
        1.615858368580409e2,
        -1.556989798598866e2,
        6.680131188771972e1,
        -1.328068155288572e1,
        1.,
    ];
    const C: [f64; 6] = [
        -7.784894002430293e-3,
        -3.223964580411365e-1,
        -2.400758277161838,
        -2.549732539343734,
        4.374664141464968,
        2.938163982698783,
    ];
    const D: [f64; 5] = [
        7.784695709041462e-3,
        3.224671290700398e-1,
        2.445134137142996,
        3.754408661907416,
        1.,
    ];
    let polynomial = |c: &[f64], x: f64| c.iter().fold(0., |sum, a| sum * x + a);
    let tail = |p: f64| {
        let q = (-2. * p.ln()).sqrt();
        polynomial(&C, q) / polynomial(&D, q)
    };
    if p <= 0. {
        f64::NEG_INFINITY
    } else if p >= 1. {
        f64::INFINITY
    } else if p < 0.02425 {
        tail(p)
    } else if p > 1. - 0.02425 {
        -tail(1. - p)
    } else {
        let q = p - 0.5;
        q * polynomial(&A, q * q) / polynomial(&B, q * q)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn normal_quantiles_match_tables() {
        for (p, z) in [
            (0.5, 0.),
            (0.9, 1.2815515655446004),
            (0.025, -1.959963984540054),
            (0.999, 3.090232306167813),
        ] {
            assert!((normal_quantile(p) - z).abs() < 1e-8);
        }
    }

    #[test]
    fn bands_keep_the_size_of_a_rare_flood_and_continue_the_outer_percentiles() {
        // Ten members, one with a flood that rises within the day.
        let mut members = vec![vec![2., 4.]; 9];
        members.push(vec![10., 50.]);
        let bands = DayForecast::ensemble(members)
            .unwrap()
            .bands(&[0., 0.7, 0.9, 1.]);
        assert_eq!(bands[2], [10., 50.]);
        // The continued segments reach 0 and 10.
        let courses = [vec![1.], vec![5.], vec![9.]];
        let bands =
            (DayForecast::percentiles(&[0.1, 0.5, 0.9], &courses).unwrap()).bands(&[0., 0.5, 1.]);
        assert!((bands[0][0] - 2.5).abs() < 1e-9 && (bands[1][0] - 7.5).abs() < 1e-9);
        // They stop at zero if no value is negative: the lowest tenth has the mean 1/2.
        let courses = [vec![1.], vec![9.]];
        let low = (DayForecast::percentiles(&[0.1, 0.3], &courses).unwrap()).bands(&[0., 0.1, 1.]);
        assert!((low[0][0] - 0.5).abs() < 1e-9, "{low:?}");
    }

    #[test]
    fn a_band_has_the_shape_of_a_member() {
        // Half of the days have an early peak and half a late one. Their mean has none.
        let members = (0..10)
            .map(|n| [vec![9., 1., 1.], vec![1., 1., 9.5]][n % 2].clone())
            .collect();
        let band = &DayForecast::ensemble(members).unwrap().bands(&[0., 1.])[0];
        assert!(band.iter().any(|v| *v > 8.), "{band:?}");
    }

    #[test]
    fn bands_divide_a_forecast_without_changing_it() {
        let mut state = 7_u64;
        let mut random = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 33) as f64 / (1_u64 << 31) as f64
        };
        for round in 0..50 {
            let size = 2 + round % 9;
            let mut courses: Vec<Vec<f64>> = (0..size)
                .map(|_| (0..4).map(|_| 30. * random().powi(4)).collect())
                .collect();
            let forecast = if round % 2 == 0 {
                DayForecast::ensemble(courses.clone())
            } else {
                for k in 0..4 {
                    let mut column: Vec<_> = courses.iter().map(|c| c[k]).collect();
                    column.sort_by(f64::total_cmp);
                    courses.iter_mut().zip(column).for_each(|(c, v)| c[k] = v);
                }
                let levels: Vec<_> = (1..=size).map(|n| n as f64 / (size + 1) as f64).collect();
                DayForecast::percentiles(&levels, &courses)
            }
            .unwrap();
            let edges = [0., 0.4, 0.5 + 0.4 * random(), 1.];
            let bands = forecast.bands(&edges);
            let means: Vec<_> = bands.iter().map(|b| mean(b)).collect();
            let total: f64 = (means.iter().zip(edges.windows(2)))
                .map(|(m, e)| m * (e[1] - e[0]))
                .sum();
            assert!((total - forecast.mean()).abs() < 1e-9);
            assert!(means.windows(2).all(|m| m[0] <= m[1] + 1e-9), "{means:?}");
            for k in 0..4 {
                let values = forecast.courses().iter().map(|c| c[k]);
                let (least, most) =
                    values.fold((f64::INFINITY, 0_f64), |(a, b), v| (a.min(v), b.max(v)));
                assert!((bands.iter()).all(|b| b[k] >= least - 1e-9 && b[k] <= most + 1e-9));
            }
        }
    }

    #[test]
    fn scores_split_shared_values_and_stay_finite_outside() {
        let forecast = DayForecast::ensemble(vec![vec![8.], vec![0.], vec![0.], vec![0.]]).unwrap();
        let score = |y: f64| forecast.score(&[y]).unwrap();
        // Three of the four members are equal: (1.5 + 0.5) / 5.
        assert!((score(0.) - normal_quantile(0.4)).abs() < 1e-12);
        assert!((score(99.) - normal_quantile(0.9)).abs() < 1e-12);
        let courses = [vec![1.], vec![5.], vec![9.]];
        let percentiles = DayForecast::percentiles(&[0.1, 0.5, 0.9], &courses).unwrap();
        assert!((percentiles.score(&[7.]).unwrap() - normal_quantile(0.7)).abs() < 1e-6);
        assert!(percentiles.score(&[1e3]).unwrap() < 2.4);
    }
}
