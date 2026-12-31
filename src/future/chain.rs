//! Probabilities from one day to the next.
//!
//! The scores `x_k` of the uncertain quantities on day `k` are standard normal if the
//! forecasts are reliable. They have the correlations `C_k` on one day and `D_k` with the
//! next, estimated from an archive of forecasts and outcomes. We take them as jointly normal:
//!
//! ```text
//! (x_k, x_{k+1}) ~ N(0, [C_k  D_kᵀ; D_k  C_{k+1}])
//! ```
//!
//! A state holds a band of probabilities for each quantity. The probability of moving from one
//! state to another is that of the two boxes of scores, found with evenly spread points.
//! Proportional fitting then gives every band exactly the probability of the forecast.
use super::forecast::{DayForecast, normal_quantile};
use crate::Error;
use serde::{Deserialize, Serialize};

type Matrix = Vec<Vec<f64>>;

/// Evenly spread points: some for each pair of states, within these limits.
const POINTS_PER_PAIR: usize = 16;
const POINTS: [usize; 2] = [1 << 16, 1 << 22];
/// Bases of the evenly spread points, two for each quantity.
const BASES: [usize; 8] = [2, 3, 5, 7, 11, 13, 17, 19];
const FITTING_ROUNDS: usize = 2000;
/// Relative error of the probability of a band.
const FITTED: f64 = 1e-10;

/// Correlation of the scores within a day and from each day to the next.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Persistence {
    /// By day: correlation of quantity i with quantity j.
    pub same_day: Vec<Matrix>,
    /// By day, except the last: correlation of quantity i on the next day with j on this day.
    pub next_day: Vec<Matrix>,
}

impl Persistence {
    /// The same correlation from every day to the next, `next[i]` for quantity i, which
    /// depends on the others only through the correlation within a day.
    pub fn constant(days: usize, next: &[f64], same_day: Matrix) -> Self {
        let step = (next.iter().zip(&same_day))
            .map(|(phi, row)| row.iter().map(|c| phi * c).collect())
            .collect();
        Self {
            same_day: vec![same_day; days],
            next_day: vec![step; days.saturating_sub(1)],
        }
    }

    /// Correlations over the mornings of an archive. `scores[morning][day][quantity]` is
    /// the score of an outcome in the forecast of that morning for that day. Mornings can
    /// be pooled, but the correlations depend on how far ahead a day lies.
    pub fn from_scores(scores: &[Vec<Vec<f64>>]) -> Result<Self, Error> {
        let invalid = |s: &str| Err(Error::Input(format!("scores of an archive: {s}")));
        let Some(first) = scores.first() else {
            return invalid("there are no mornings");
        };
        let (days, size) = (first.len(), first.first().map_or(0, Vec::len));
        if days == 0
            || size == 0
            || (scores.iter()).any(|m| m.len() != days || m.iter().any(|d| d.len() != size))
        {
            return invalid("every morning needs a score for each day and quantity");
        }
        if scores.iter().flatten().flatten().any(|x| !x.is_finite()) {
            return invalid("scores must be finite");
        }
        if scores.len() < 3 {
            return invalid("at least three mornings are needed");
        }
        let count = scores.len() as f64;
        let mean = |k: usize, i: usize| scores.iter().map(|m| m[k][i]).sum::<f64>() / count;
        let covariance = |(k, i): (usize, usize), (l, j): (usize, usize)| {
            let (a, b) = (mean(k, i), mean(l, j));
            let terms = scores.iter().map(|m| (m[k][i] - a) * (m[l][j] - b));
            terms.sum::<f64>() / count
        };
        let correlation = |a: (usize, usize), b: (usize, usize)| {
            if a == b {
                return 1.;
            }
            let spread = (covariance(a, a) * covariance(b, b)).sqrt();
            // A quantity that always has the same score tells nothing about others.
            if spread > 1e-12 {
                (covariance(a, b) / spread).clamp(-1., 1.)
            } else {
                0.
            }
        };
        let matrix = |later: usize, earlier: usize| -> Matrix {
            (0..size)
                .map(|i| {
                    (0..size)
                        .map(|j| correlation((later, i), (earlier, j)))
                        .collect()
                })
                .collect()
        };
        Ok(Self {
            same_day: (0..days).map(|k| matrix(k, k)).collect(),
            next_day: (1..days).map(|k| matrix(k, k - 1)).collect(),
        })
    }

    fn validate(&self, days: usize, size: usize) -> Result<(), Error> {
        let shaped = |m: &Matrix| {
            m.len() == size
                && (m.iter())
                    .all(|r| r.len() == size && r.iter().all(|x| x.is_finite() && x.abs() <= 1.))
        };
        if self.same_day.len() < days
            || self.next_day.len() + 1 < days
            || !self.same_day.iter().chain(&self.next_day).all(shaped)
        {
            return Err(Error::Input(format!(
                "persistence: expected correlations between -1 and 1 of {size} quantities on {days} days"
            )));
        }
        let symmetric = |m: &Matrix| {
            (0..size).all(|i| {
                (m[i][i] - 1.).abs() < 1e-9 && (0..i).all(|j| (m[i][j] - m[j][i]).abs() < 1e-9)
            })
        };
        if !self.same_day.iter().all(symmetric) {
            return Err(Error::Input(
                "persistence: correlations within a day must be symmetric, and 1 with itself"
                    .into(),
            ));
        }
        Ok(())
    }
}

/// What may happen on the days ahead: a course of every quantity for each state of each
/// day, and the probabilities from one day to the next.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Outlook {
    /// By day, quantity and band.
    courses: Vec<Vec<Vec<Vec<f64>>>>,
    /// Probability of each state on the first day.
    pub initial: Vec<f64>,
    /// By day, except the last: from each state to each state of the next day.
    pub transitions: Vec<Matrix>,
}

impl Outlook {
    /// Join forecasts by day and quantity. `bands` holds for each quantity the
    /// probabilities between its bands, from 0 to 1, such as `[0., 0.7, 0.9, 1.]`. Narrow
    /// bands at the top keep a rare flood apart.
    pub fn new(
        forecasts: &[Vec<DayForecast>],
        bands: &[Vec<f64>],
        persistence: &Persistence,
    ) -> Result<Self, Error> {
        let invalid = |s: &str| Err(Error::Input(format!("outlook: {s}")));
        let size = bands.len();
        if forecasts.is_empty() || size == 0 || forecasts.iter().any(|day| day.len() != size) {
            return invalid("expected a forecast and bands for each quantity on each day");
        }
        if 2 * size > BASES.len() {
            return invalid(
                "at most four uncertain quantities; join the inflows that rise together",
            );
        }
        for edges in bands {
            if edges.len() < 2
                || edges[0] != 0.
                || edges[edges.len() - 1] != 1.
                || !edges.windows(2).all(|e| e[0] < e[1])
            {
                return invalid("the probabilities between bands must increase from 0 to 1");
            }
        }
        persistence.validate(forecasts.len(), size)?;
        let mut courses = Vec::new();
        for day in forecasts {
            let mut row = Vec::new();
            for (forecast, edges) in day.iter().zip(bands) {
                forecast.validate()?;
                row.push(forecast.bands(edges));
            }
            courses.push(row);
        }
        let states = States::new(bands);
        let mut initial = states.first(&persistence.same_day[0])?;
        let mut transitions = Vec::new();
        let first = initial.clone();
        for k in 1..forecasts.len() {
            let (same, next) = (&persistence.same_day, &persistence.next_day[k - 1]);
            let joint = states.joint(&same[k - 1], &same[k], next, &initial)?;
            let next: Vec<_> = (0..states.count)
                .map(|b| joint.iter().map(|row| row[b]).sum())
                .collect();
            let step = (joint.iter().zip(&initial))
                .map(|(row, p)| {
                    if *p > 0. {
                        let sum: f64 = row.iter().sum();
                        row.iter().map(|x| x / sum).collect()
                    } else {
                        next.clone()
                    }
                })
                .collect();
            transitions.push(step);
            initial = next;
        }
        Ok(Self {
            courses,
            initial: first,
            transitions,
        })
    }

    /// The probabilities are public, so a caller can replace them.
    pub(super) fn validate(&self) -> Result<(), Error> {
        let count = self.initial.len();
        let sums_to_one = |row: &Vec<f64>| {
            row.len() == count
                && row.iter().all(|p| *p >= 0.)
                && (row.iter().sum::<f64>() - 1.).abs() < 1e-6
        };
        let rows = self.transitions.iter().flatten();
        if self.transitions.len() + 1 != self.days()
            || self.transitions.iter().any(|step| step.len() != count)
            || !std::iter::once(&self.initial).chain(rows).all(sums_to_one)
        {
            return Err(Error::Input(
                "outlook: expected probabilities of all states that sum to 1".into(),
            ));
        }
        Ok(())
    }

    pub fn days(&self) -> usize {
        self.courses.len()
    }

    /// Number of states on each day: the product of the numbers of bands.
    pub fn states(&self) -> usize {
        self.initial.len()
    }

    /// The course of each quantity in a state of a day.
    pub fn courses(&self, day: usize, state: usize) -> Vec<&[f64]> {
        let counts: Vec<_> = self.courses[day].iter().map(Vec::len).collect();
        (self.courses[day].iter().zip(bands_of(&counts, state)))
            .map(|(bands, b)| bands[b].as_slice())
            .collect()
    }
}

/// The band of each quantity in a state. The last quantity varies fastest.
fn bands_of(counts: &[usize], mut state: usize) -> Vec<usize> {
    let mut bands = vec![0; counts.len()];
    for (band, count) in bands.iter_mut().zip(counts).rev() {
        *band = state % count;
        state /= count;
    }
    bands
}

struct States {
    counts: Vec<usize>,
    count: usize,
    /// Scores between the bands, without the ends.
    edges: Vec<Vec<f64>>,
    /// Probability of each band.
    shares: Vec<Vec<f64>>,
    /// The band of each quantity by state.
    bands: Vec<Vec<usize>>,
}

impl States {
    fn new(bands: &[Vec<f64>]) -> Self {
        let counts: Vec<_> = bands.iter().map(|e| e.len() - 1).collect();
        let count = counts.iter().product();
        Self {
            count,
            bands: (0..count).map(|s| bands_of(&counts, s)).collect(),
            counts,
            edges: (bands.iter())
                .map(|e| {
                    e[1..e.len() - 1]
                        .iter()
                        .map(|p| normal_quantile(*p))
                        .collect()
                })
                .collect(),
            shares: (bands.iter())
                .map(|e| e.windows(2).map(|p| p[1] - p[0]).collect())
                .collect(),
        }
    }

    fn of(&self, scores: &[f64]) -> usize {
        (scores.iter().zip(&self.edges).zip(&self.counts)).fold(0, |state, ((x, edges), count)| {
            state * count + edges.partition_point(|e| e <= x)
        })
    }

    /// Scale a table once so that each band of each quantity has its share of the columns.
    /// Returns the largest relative error before.
    fn fit_columns(&self, table: &mut [Vec<f64>]) -> f64 {
        let mut error = 0_f64;
        for (q, shares) in self.shares.iter().enumerate() {
            let mut factors = vec![0.; shares.len()];
            for row in table.iter() {
                for (bands, x) in self.bands.iter().zip(row) {
                    factors[bands[q]] += x;
                }
            }
            for (factor, share) in factors.iter_mut().zip(shares) {
                *factor = share / *factor;
                error = error.max((*factor - 1.).abs());
            }
            for row in table.iter_mut() {
                for (bands, x) in self.bands.iter().zip(row) {
                    *x *= factors[bands[q]];
                }
            }
        }
        error
    }

    fn first(&self, same_day: &Matrix) -> Result<Vec<f64>, Error> {
        let mut table = vec![vec![1e-12; self.count]];
        let points = POINTS[0];
        spread(same_day, points, |x| {
            table[0][self.of(x)] += 1. / points as f64
        })?;
        for _ in 0..FITTING_ROUNDS {
            if self.fit_columns(&mut table) < FITTED {
                break;
            }
        }
        Ok(table.remove(0))
    }

    /// Probability of each pair of states on two successive days.
    fn joint(
        &self,
        before: &Matrix,
        after: &Matrix,
        next: &Matrix,
        initial: &[f64],
    ) -> Result<Matrix, Error> {
        let size = self.counts.len();
        let correlation: Matrix = (0..2 * size)
            .map(|i| {
                (0..2 * size)
                    .map(|j| match (i < size, j < size) {
                        (true, true) => before[i][j],
                        (false, false) => after[i - size][j - size],
                        (false, true) => next[i - size][j],
                        (true, false) => next[j - size][i],
                    })
                    .collect()
            })
            .collect();
        // Every move keeps a trace of probability, so that the fitting has a solution.
        let mut table = vec![vec![1e-12; self.count]; self.count];
        let points = (POINTS_PER_PAIR * self.count * self.count).clamp(POINTS[0], POINTS[1]);
        spread(&correlation, points, |x| {
            table[self.of(&x[..size])][self.of(&x[size..])] += 1. / points as f64;
        })?;
        for _ in 0..FITTING_ROUNDS {
            let error = self.fit_columns(&mut table);
            for (row, p) in table.iter_mut().zip(initial) {
                let sum: f64 = row.iter().sum();
                row.iter_mut().for_each(|x| *x *= p / sum);
            }
            if error < FITTED {
                break;
            }
        }
        Ok(table)
    }
}

/// Visit evenly spread points of a normal distribution with these correlations.
fn spread(correlation: &Matrix, points: usize, mut visit: impl FnMut(&[f64])) -> Result<(), Error> {
    let size = correlation.len();
    // Lower triangle L with L Lᵀ equal to the correlations. Quantities that follow
    // from others have a zero on the diagonal.
    let mut lower = vec![vec![0.; size]; size];
    for j in 0..size {
        let known = |i: usize, l: &Matrix| (0..j).map(|k| l[i][k] * l[j][k]).sum::<f64>();
        let rest = correlation[j][j] - known(j, &lower);
        if rest < -1e-6 {
            return Err(Error::Input(
                "persistence: these correlations contradict each other".into(),
            ));
        }
        lower[j][j] = rest.max(0.).sqrt();
        for i in j + 1..size {
            let rest = correlation[i][j] - known(i, &lower);
            if lower[j][j] > 1e-4 {
                lower[i][j] = rest / lower[j][j];
            } else if rest.abs() > 1e-3 {
                return Err(Error::Input(
                    "persistence: these correlations contradict each other".into(),
                ));
            }
        }
    }
    let mut normal = vec![0.; size];
    let mut point = vec![0.; size];
    for n in 0..points {
        for (z, base) in normal.iter_mut().zip(BASES) {
            *z = normal_quantile(radical_inverse(n + 1, base));
        }
        for (x, row) in point.iter_mut().zip(&lower) {
            *x = row.iter().zip(&normal).map(|(l, z)| l * z).sum();
        }
        visit(&point);
    }
    Ok(())
}

/// The digits of `n` in a base, mirrored at the point: Halton's evenly spread numbers.
fn radical_inverse(mut n: usize, base: usize) -> f64 {
    let (mut value, mut place) = (0., 1. / base as f64);
    while n > 0 {
        value += (n % base) as f64 * place;
        n /= base;
        place /= base as f64;
    }
    value
}

#[cfg(test)]
mod tests {
    use super::*;

    fn flat(values: &[f64]) -> DayForecast {
        DayForecast::Ensemble {
            members: values.iter().map(|v| vec![*v]).collect(),
        }
    }

    #[test]
    fn two_halves_move_with_the_known_orthant_probability() {
        // P(x₁ > 0, x₂ > 0) = 1/4 + asin(ρ) / 2π.
        for rho in [-0.5, 0., 0.8, 1.] {
            let persistence = Persistence::constant(2, &[rho], vec![vec![1.]]);
            let days = vec![vec![flat(&[1., 2.])]; 2];
            let outlook = Outlook::new(&days, &[vec![0., 0.5, 1.]], &persistence).unwrap();
            let stay = 0.5 + f64::asin(rho) / std::f64::consts::PI;
            assert!((outlook.transitions[0][1][1] - stay).abs() < 1e-3, "{rho}");
            assert_eq!(outlook.courses(1, 1), [&[2.]]);
        }
    }

    #[test]
    fn every_band_keeps_its_probability_on_every_day() {
        let days = vec![vec![flat(&[1., 2., 3.]), flat(&[0., 0., 9.])]; 4];
        let bands = [vec![0., 0.3, 1.], vec![0., 0.7, 0.95, 1.]];
        let same_day = vec![vec![1., -0.4], vec![-0.4, 1.]];
        let persistence = Persistence::constant(4, &[0.7, 0.9], same_day);
        let outlook = Outlook::new(&days, &bands, &persistence).unwrap();
        assert_eq!(outlook.states(), 6);
        let mut now = outlook.initial.clone();
        for k in 0..4 {
            assert!((now[0] + now[1] + now[2] - 0.3).abs() < 1e-9, "{k}");
            assert!((now[2] + now[5] - 0.05).abs() < 1e-9);
            // High inflow comes with low prices more often than by chance.
            assert!(now[2] > 0.3 * 0.05);
            if let Some(step) = outlook.transitions.get(k) {
                assert!((step.iter()).all(|r| (r.iter().sum::<f64>() - 1.).abs() < 1e-9));
                now = (0..6)
                    .map(|b| now.iter().zip(step).map(|(p, r)| p * r[b]).sum())
                    .collect();
            }
        }
    }

    #[test]
    fn an_archive_returns_the_persistence_of_its_scores() {
        // x' = φ x + sqrt(1 − φ²) e, with φ = 0.8 at first and 0.3 later.
        let normal = |n: usize, d: usize| normal_quantile(radical_inverse(n + 1, BASES[d]));
        let scores: Vec<_> = (0..5000)
            .map(|n| {
                let mut x = normal(n, 0);
                let mut days = vec![vec![x]];
                for (d, phi) in [(1, 0.8_f64), (2, 0.3)] {
                    x = phi * x + (1. - phi * phi).sqrt() * normal(n, d);
                    days.push(vec![x]);
                }
                days
            })
            .collect();
        let found = Persistence::from_scores(&scores).unwrap();
        assert!((found.next_day[0][0][0] - 0.8).abs() < 0.01);
        assert!((found.next_day[1][0][0] - 0.3).abs() < 0.01);
    }

    #[test]
    fn quantities_that_always_move_together_are_accepted() {
        for (a, b) in [(0.10078, 0.37608), (-0.27204, -0.38094), (0.3, 0.1)] {
            let scores: Vec<_> = (0..30)
                .map(|n| {
                    vec![
                        if n % 7 < 3 {
                            vec![a, b]
                        } else {
                            vec![b, a / 3.]
                        };
                        2
                    ]
                })
                .collect();
            let persistence = Persistence::from_scores(&scores).unwrap();
            let days = vec![vec![flat(&[1., 2.]), flat(&[1., 2.])]; 2];
            Outlook::new(&days, &[vec![0., 0.5, 1.], vec![0., 1.]], &persistence).unwrap();
        }
    }

    #[test]
    fn contradictions_and_malformed_bands_are_refused() {
        let days = vec![vec![flat(&[1., 2.]), flat(&[1., 2.])]; 2];
        let halves = vec![0., 0.5, 1.];
        let same_day = vec![vec![1., 0.9], vec![0.9, 1.]];
        // Two quantities that are nearly equal today cannot part entirely tomorrow.
        let mut parted = Persistence::constant(2, &[1., 1.], same_day.clone());
        parted.next_day[0] = vec![vec![1., 0.9], vec![-0.9, -1.]];
        let bands = [halves.clone(), halves.clone()];
        assert!(Outlook::new(&days, &bands, &parted).is_err());
        let persistence = Persistence::constant(2, &[0.5, 0.5], same_day);
        let bands = [halves, vec![0., 0.9]];
        assert!(Outlook::new(&days, &bands, &persistence).is_err());
        for same_day in [
            vec![vec![1., 0.9], vec![-0.9, 1.]],
            vec![vec![0.5, 0.], vec![0., 1.]],
        ] {
            let wrong = Persistence::constant(2, &[0.5, 0.5], same_day);
            assert!(Outlook::new(&days, &[vec![0., 1.], vec![0., 1.]], &wrong).is_err());
        }
        assert!(Persistence::from_scores(&vec![vec![vec![0.]]; 2]).is_err());
    }
}
