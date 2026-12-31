//! Scores and bands of the forecast of one day.
//!
//! A forecast gives the course of a quantity over the intervals of a day, as percentiles or
//! as an ensemble. Its mean over the day has a distribution `F`. The score of an outcome with
//! mean `y` is `Φ⁻¹(F(y))`, where `Φ` is the standard normal distribution: 0 at the median
//! and about 1.3 at the 90th percentile. A band is a range of probabilities `[a, b]`. Its
//! course has the mean of the quantity over that part of the distribution.
use crate::Error;
use serde::{Deserialize, Serialize};

/// Scores beyond these probabilities say more about the tails that we assume than about
/// the forecast.
const TAIL: f64 = 0.01;

/// The forecast of a quantity for one day. A course has a value for each interval of the
/// day. Inflows that rise together can share their uncertainty: join their courses into one.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum DayForecast {
    /// A course for each probability in `levels`, between 0 and 1 and increasing. Values
    /// between them are interpolated, and the outer segments continue to 0 and 1. If no
    /// value is negative, they end at zero.
    Percentiles {
        levels: Vec<f64>,
        courses: Vec<Vec<f64>>,
    },
    /// Equally probable courses.
    Ensemble { members: Vec<Vec<f64>> },
}

pub(super) fn mean(course: &[f64]) -> f64 {
    course.iter().sum::<f64>() / course.len() as f64
}

impl DayForecast {
    /// Values in each course.
    pub fn intervals(&self) -> usize {
        self.courses().first().map_or(0, Vec::len)
    }

    fn courses(&self) -> &[Vec<f64>] {
        match self {
            Self::Percentiles { courses, .. } => courses,
            Self::Ensemble { members } => members,
        }
    }

    pub(super) fn validate(&self) -> Result<(), Error> {
        let invalid = |s: &str| Err(Error::Input(format!("forecast: {s}")));
        let courses = self.courses();
        let size = self.intervals();
        if size == 0 || courses.iter().any(|c| c.len() != size) {
            return invalid("expected courses of the same length");
        }
        if courses.iter().flatten().any(|v| !v.is_finite()) {
            return invalid("values must be finite");
        }
        if let Self::Percentiles { levels, .. } = self {
            if levels.len() != courses.len() || levels.len() < 2 {
                return invalid("expected a course for each of at least two percentiles");
            }
            if levels.iter().any(|p| !(*p > 0. && *p < 1.))
                || levels.windows(2).any(|p| p[0] >= p[1])
            {
                return invalid("percentiles must increase between 0 and 100");
            }
            if (courses.windows(2)).any(|c| c[0].iter().zip(&c[1]).any(|(a, b)| a > b)) {
                return invalid("a higher percentile has a lower value");
            }
        }
        Ok(())
    }

    /// Percentiles with the continuation of the outer segments to 0 and 1.
    fn quantiles(levels: &[f64], courses: &[Vec<f64>]) -> (Vec<f64>, Vec<Vec<f64>>) {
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
        let mut nodes = vec![0.];
        nodes.extend(levels);
        nodes.push(1.);
        let mut values = vec![outer(0., 0, 1)];
        values.extend(courses.iter().cloned());
        values.push(outer(1., last - 1, last));
        (nodes, values)
    }

    /// Mean of the forecast over the day.
    pub fn mean(&self) -> Result<f64, Error> {
        self.validate()?;
        Ok(match self {
            Self::Percentiles { .. } => mean(&self.bands(&[0., 1.])[0]),
            Self::Ensemble { members } => {
                members.iter().map(|m| mean(m)).sum::<f64>() / members.len() as f64
            }
        })
    }

    /// Standard normal score of a course in this forecast, by its mean. Values that
    /// several percentiles or members share count half below and half above.
    pub fn score(&self, outcome: &[f64]) -> Result<f64, Error> {
        self.validate()?;
        if outcome.len() != self.intervals() || outcome.iter().any(|v| !v.is_finite()) {
            return Err(Error::Input(
                "an outcome needs a finite value for each interval of its forecast".into(),
            ));
        }
        let y = mean(outcome);
        let tie = 1e-9 * y.abs().max(1.);
        let share = match self {
            Self::Percentiles { levels, courses } => {
                let (nodes, values) = Self::quantiles(levels, courses);
                let means: Vec<_> = values.iter().map(|c| mean(c)).collect();
                // The probabilities at which the quantity reaches and passes y.
                let crossing = |y: f64| {
                    let k = means.partition_point(|m| *m < y);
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
            Self::Ensemble { members } => {
                let below = |y: f64| members.iter().filter(|m| mean(m) < y).count() as f64;
                // An outcome outside all members lies half a member beyond the last.
                (0.5 * (below(y - tie) + below(y + tie)) + 0.5) / (members.len() + 1) as f64
            }
        };
        Ok(normal_quantile(share.clamp(TAIL, 1. - TAIL)))
    }

    /// The course of each band between successive probabilities in `edges`.
    pub(super) fn bands(&self, edges: &[f64]) -> Vec<Vec<f64>> {
        let mut order: Vec<_> = self.courses().iter().collect();
        order.sort_by(|a, b| mean(a).total_cmp(&mean(b)));
        edges
            .windows(2)
            .map(|edge| match self {
                Self::Percentiles { levels, courses } => {
                    let (nodes, values) = Self::quantiles(levels, courses);
                    let mut course = vec![0.; self.intervals()];
                    // The quantiles are linear between nodes, so the middle of a part has its mean.
                    for k in 1..nodes.len() {
                        let (a, b) = (nodes[k - 1].max(edge[0]), nodes[k].min(edge[1]));
                        if a >= b {
                            continue;
                        }
                        let share = (0.5 * (a + b) - nodes[k - 1]) / (nodes[k] - nodes[k - 1]);
                        let weight = (b - a) / (edge[1] - edge[0]);
                        for (sum, (x, y)) in
                            course.iter_mut().zip(values[k - 1].iter().zip(&values[k]))
                        {
                            *sum += weight * (x + share * (y - x));
                        }
                    }
                    course
                }
                Self::Ensemble { .. } => typical(&order, edge[0], edge[1]),
            })
            .collect()
    }
}

/// The member of a band that is nearest to the mean course of the band, with the mean of
/// the band over the day. The mean course itself would hide the variation within the day.
fn typical(order: &[&Vec<f64>], from: f64, to: f64) -> Vec<f64> {
    let count = order.len() as f64;
    let members: Vec<_> = (order.iter().enumerate())
        .map(|(n, course)| {
            let (a, b) = (n as f64 / count, (n + 1) as f64 / count);
            ((b.min(to) - a.max(from)) / (to - from), *course)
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
    fn bands_keep_the_mean_and_the_size_of_a_rare_flood() {
        // Ten members, one with a flood that rises within the day.
        let mut members = vec![vec![2., 4.]; 9];
        members.push(vec![10., 50.]);
        let forecast = DayForecast::Ensemble { members };
        let bands = forecast.bands(&[0., 0.7, 0.9, 1.]);
        assert_eq!(bands[2], [10., 50.]);
        let mean = |k: usize| 0.7 * bands[0][k] + 0.2 * bands[1][k] + 0.1 * bands[2][k];
        assert!((mean(0) + mean(1) - (0.9 * 6. + 0.1 * 60.)).abs() < 1e-12);

        let percentiles = DayForecast::Percentiles {
            levels: vec![0.1, 0.5, 0.9],
            courses: vec![vec![1.], vec![5.], vec![9.]],
        };
        // The continued segments reach 0 and 10.
        let bands = percentiles.bands(&[0., 0.5, 1.]);
        assert!((bands[0][0] - 2.5).abs() < 1e-9 && (bands[1][0] - 7.5).abs() < 1e-9);
    }

    #[test]
    fn a_band_stays_within_its_members() {
        // Nine nearly dry days with a short shower, and a flood.
        let mut members = vec![vec![0., 0.01, 0., 0.]; 9];
        members.push(vec![48.; 4]);
        let band = &DayForecast::Ensemble { members }.bands(&[0., 1.])[0];
        assert!(band.iter().all(|v| (0. ..=48.).contains(v)), "{band:?}");
        assert!((mean(band) - (4.8 + 0.9 * 0.0025)).abs() < 1e-9);
    }

    #[test]
    fn bands_of_percentiles_keep_the_mean() {
        let forecast = DayForecast::Percentiles {
            levels: vec![0.1, 0.5, 0.9, 0.99],
            courses: vec![vec![0.], vec![2.], vec![5.], vec![60.]],
        };
        let bands = forecast.bands(&[0., 0.7, 0.9, 1.]);
        let sum = 0.7 * bands[0][0] + 0.2 * bands[1][0] + 0.1 * bands[2][0];
        assert!((sum - forecast.mean().unwrap()).abs() < 1e-12);
    }

    #[test]
    fn scores_split_shared_values_and_stay_finite_outside() {
        let forecast = DayForecast::Ensemble {
            members: vec![vec![0.], vec![0.], vec![0.], vec![8.]],
        };
        let score = |y: f64| forecast.score(&[y]).unwrap();
        // Three of the four members are equal: (1.5 + 0.5) / 5.
        assert!((score(0.) - normal_quantile(0.4)).abs() < 1e-12);
        assert!((score(99.) - normal_quantile(0.9)).abs() < 1e-12);
        let percentiles = DayForecast::Percentiles {
            levels: vec![0.1, 0.5, 0.9],
            courses: vec![vec![1.], vec![5.], vec![9.]],
        };
        assert!((percentiles.score(&[7.]).unwrap() - normal_quantile(0.7)).abs() < 1e-6);
        assert!(percentiles.score(&[1e3]).unwrap() < 2.4);
    }
}
