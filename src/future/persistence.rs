//! How likely a quantity that is high in its forecast stays so on the next day.
//!
//! The score of an outcome is its place in the forecast, on the scale of the normal
//! distribution. Persistence is the correlation of the scores `x` of one day with those of the
//! next, and between quantities on one day, as means over the mornings of an archive:
//!
//! ```text
//! corr(x_ki, x_lj) = E[(x_ki − m_ki)(x_lj − m_lj)] / (s_ki s_lj)
//! ```
use super::forecast::{DayForecast, Kind, mean};
use crate::Error;

pub(super) type Matrix = Vec<Vec<f64>>;

/// Correlation of the scores within a day and from each day to the next.
#[derive(Clone, Debug)]
pub struct Persistence {
    days: Days,
    /// By quantity, if there is an archive.
    kinds: Option<Vec<Kind>>,
}

/// `next[i][j]` correlates quantity i on the next day with quantity j on this day.
#[derive(Clone, Debug)]
enum Days {
    Alike {
        same: Matrix,
        next: Matrix,
    },
    /// `next` has a matrix less than `same`.
    Each {
        same: Vec<Matrix>,
        next: Vec<Matrix>,
    },
}

/// How forecasts for a day some time ahead have compared with the outcomes.
#[derive(Clone, Copy, Debug)]
pub struct Reliability {
    /// Mean of outcome minus mean of the forecast, in the unit of the quantity.
    pub error: f64,
    /// Uncertainty of `error`. Mornings up to the days ahead apart share some of the days
    /// to come, which is counted if the archive is in order.
    pub standard_error: f64,
    /// Standard deviation of the scores: near 1 if the mean over the day varies as much as
    /// forecast.
    pub spread: f64,
}

/// By quantity and day ahead: the forecast of one morning, and what came.
pub type Morning = Vec<Vec<(DayForecast, Vec<f64>)>>;

impl Persistence {
    /// Assume the same correlation from every day to the next, `next[i]` for quantity i.
    /// It depends on the others only through the correlation `same_day` within a day.
    pub fn constant(next: &[f64], same_day: Matrix) -> Result<Self, Error> {
        let step = (next.iter().zip(&same_day))
            .map(|(phi, row)| row.iter().map(|c| phi * c).collect())
            .collect();
        check(&same_day, next.len(), true)?;
        check(&step, next.len(), false)?;
        Ok(Self {
            days: Days::Alike {
                same: same_day,
                next: step,
            },
            kinds: None,
        })
    }

    /// Learn from past forecasts and what came. The mornings are in order, and each has
    /// forecasts for the same days ahead. Returns also how the forecasts compared with the
    /// outcomes, by quantity and day ahead.
    pub fn from_archive(archive: &[Morning]) -> Result<(Self, Vec<Vec<Reliability>>), Error> {
        let Some(first) = archive.first() else {
            return Err(Error::Input("the archive has no mornings".into()));
        };
        let days = first.first().map_or(0, Vec::len);
        if days == 0 {
            return Err(Error::Input("the archive has no forecasts".into()));
        }
        if archive.len() < 3 {
            return Err(Error::Input(
                "the archive needs at least three mornings".into(),
            ));
        }
        let kinds: Vec<_> = first.iter().map(|q| q[0].0.kind()).collect();
        // By quantity, day and morning.
        let empty = vec![vec![Vec::new(); days]; first.len()];
        let (mut scores, mut errors) = (empty.clone(), empty);
        for (n, morning) in archive.iter().enumerate() {
            let invalid = |s: &str| Error::Input(format!("morning {n} of the archive: {s}"));
            if morning.len() != first.len() || morning.iter().any(|q| q.len() != days) {
                return Err(invalid(
                    "expected the quantities and days of the first morning",
                ));
            }
            for (q, row) in morning.iter().enumerate() {
                for (k, (forecast, outcome)) in row.iter().enumerate() {
                    if forecast.kind() != kinds[q] {
                        return Err(invalid("the archive mixes percentiles and ensembles"));
                    }
                    let score = (forecast.score(outcome))
                        .map_err(|e| invalid(&format!("quantity {q}, day {k}: {e}")))?;
                    scores[q][k].push(score);
                    errors[q][k].push(mean(outcome) - forecast.mean());
                }
            }
        }
        let reliability = (errors.iter().zip(&scores))
            .map(|(errors, scores)| {
                (0..days)
                    .map(|k| Reliability::of(&errors[k], &scores[k], k))
                    .collect()
            })
            .collect();
        let matrix = |later: usize, earlier: usize| -> Matrix {
            let mut found: Matrix = (scores.iter())
                .map(|a| {
                    (scores.iter())
                        .map(|b| correlation(&a[later], &b[earlier]))
                        .collect()
                })
                .collect();
            if later == earlier {
                // Also for a quantity that always has the same score.
                (0..found.len()).for_each(|q| found[q][q] = 1.);
            }
            found
        };
        let found = Self {
            days: Days::Each {
                same: (0..days).map(|k| matrix(k, k)).collect(),
                next: (1..days).map(|k| matrix(k, k - 1)).collect(),
            },
            kinds: Some(kinds),
        };
        Ok((found, reliability))
    }

    /// Correlation of quantity i with quantity j on a day, if the archive goes so far.
    pub(super) fn same_day(&self, day: usize) -> Option<&[Vec<f64>]> {
        match &self.days {
            Days::Alike { same, .. } => Some(same),
            Days::Each { same, .. } => same.get(day).map(Vec::as_slice),
        }
    }

    /// Correlation of quantity i on the day after `day` with quantity j on `day`.
    pub(super) fn next_day(&self, day: usize) -> Option<&[Vec<f64>]> {
        match &self.days {
            Days::Alike { next, .. } => Some(next),
            Days::Each { next, .. } => next.get(day).map(Vec::as_slice),
        }
    }

    /// Whether it speaks of the quantities and days of these forecasts, by day and quantity.
    pub(super) fn check_fits(&self, forecasts: &[Vec<DayForecast>]) -> Result<(), Error> {
        let invalid = |s: String| Err(Error::Input(format!("persistence: {s}")));
        let size = self.same_day(0).map_or(0, <[_]>::len);
        if size != forecasts[0].len() {
            return invalid(format!("it is known for {size} quantities"));
        }
        if self.same_day(forecasts.len() - 1).is_none() {
            let days = forecasts.len();
            return invalid(format!("the archive has fewer than {days} days ahead"));
        }
        for (k, day) in forecasts.iter().enumerate() {
            for (q, (forecast, kind)) in day.iter().zip(self.kinds.iter().flatten()).enumerate() {
                if forecast.kind() != *kind {
                    return invalid(format!(
                        "quantity {q}, day {k}: expected {kind:?}, as in the archive"
                    ));
                }
            }
        }
        Ok(())
    }

    #[cfg(test)]
    pub(super) fn by_day(same: Vec<Matrix>, next: Vec<Matrix>) -> Self {
        Self {
            days: Days::Each { same, next },
            kinds: None,
        }
    }
}

fn check(matrix: &Matrix, size: usize, same_day: bool) -> Result<(), Error> {
    let shaped = size > 0
        && matrix.len() == size
        && (matrix.iter()).all(|r| r.len() == size && r.iter().all(|x| x.abs() <= 1.));
    if !shaped {
        return Err(Error::Input(format!(
            "persistence: expected correlations between -1 and 1 of {size} quantities"
        )));
    }
    let differs = |a: f64, b: f64| (a - b).abs() > 1e-9;
    let asymmetric = (0..size)
        .any(|i| differs(matrix[i][i], 1.) || (0..i).any(|j| differs(matrix[i][j], matrix[j][i])));
    if same_day && asymmetric {
        return Err(Error::Input(
            "persistence: correlations within a day must be symmetric, and 1 with itself".into(),
        ));
    }
    Ok(())
}

/// `Σ (a − mean a)(b − mean b)`.
fn products(a: &[f64], b: &[f64]) -> f64 {
    let (x, y) = (mean(a), mean(b));
    a.iter().zip(b).map(|(a, b)| (a - x) * (b - y)).sum()
}

fn correlation(a: &[f64], b: &[f64]) -> f64 {
    let spread = (products(a, a) * products(b, b)).sqrt();
    if spread > 1e-12 * a.len() as f64 {
        (products(a, b) / spread).clamp(-1., 1.)
    } else {
        // A quantity that always has the same score tells nothing about others.
        0.
    }
}

impl Reliability {
    fn of(errors: &[f64], scores: &[f64], day: usize) -> Self {
        let count = errors.len() as f64;
        let error = mean(errors);
        let variance = products(errors, errors) / (count - 1.);
        // Errors up to `day` mornings apart.
        let shared: f64 = (1..=day.min(errors.len() - 1))
            .flat_map(|lag| errors.iter().zip(&errors[lag..]))
            .map(|(a, b)| 2. * (a - error) * (b - error))
            .sum();
        Self {
            error,
            standard_error: ((variance + shared / count).max(variance) / count).sqrt(),
            spread: (products(scores, scores) / (count - 1.)).sqrt(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rounding_takes_no_correlation_beyond_one() {
        for (x, y) in [(0.10078, 0.37608), (-0.27204, -0.38094), (0.3, 0.1)] {
            let a: Vec<_> = (0..30).map(|n| if n % 7 < 3 { x } else { y }).collect();
            let b: Vec<_> = (0..30)
                .map(|n| if n % 7 < 3 { y } else { x / 5. })
                .collect();
            let found = correlation(&a, &b).abs();
            assert!(found <= 1. && found > 1. - 1e-9);
            assert_eq!(correlation(&a, &[1.; 30]), 0.);
        }
    }

    #[test]
    fn errors_shared_by_successive_mornings_count_in_the_standard_error() {
        // Each error comes twice in a row, and the next pair is as often alike as opposite.
        let errors: Vec<_> = (0..400)
            .map(|n| if n / 4 % 2 == 0 { 3. } else { -3. })
            .collect();
        let error = |day: usize| Reliability::of(&errors, &errors, day).standard_error;
        assert!((error(0) - 3. / 20.).abs() < 1e-3);
        assert!((error(1) - 2_f64.sqrt() * 3. / 20.).abs() < 1e-3);
    }
}
