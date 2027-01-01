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
use super::persistence::{Matrix, Persistence};
use crate::Error;

/// Evenly spread points: some for each pair of states, within these limits.
const POINTS_PER_PAIR: usize = 16;
const POINTS: [usize; 2] = [1 << 16, 1 << 22];
/// Bases of the evenly spread points, two for each quantity.
const BASES: [usize; 8] = [2, 3, 5, 7, 11, 13, 17, 19];
const FITTING_ROUNDS: usize = 2000;
/// Relative error of the probability of a band.
const FITTED: f64 = 1e-10;

/// What may happen on the days ahead: a course of every quantity for each state of each
/// day, and the probabilities from one day to the next.
#[derive(Clone, Debug)]
pub struct Outlook {
    /// By day, quantity and band.
    courses: Vec<Vec<Vec<Vec<f64>>>>,
    /// Probability of each state on the first day.
    initial: Vec<f64>,
    /// By day, except the last: from each state to each state of the next day.
    transitions: Vec<Matrix>,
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
                return invalid("the edges of the bands must rise from 0 to 100%");
            }
        }
        persistence.check_fits(forecasts)?;
        let courses = (forecasts.iter())
            .map(|day| {
                (day.iter().zip(bands))
                    .map(|(f, edges)| f.bands(edges))
                    .collect()
            })
            .collect();
        let known = "the persistence covers these days";
        let same_day = |k: usize| persistence.same_day(k).expect(known);
        let states = States::new(bands);
        let initial = states.first(same_day(0))?;
        let mut transitions = Vec::new();
        let mut today = initial.clone();
        for k in 1..forecasts.len() {
            let next_day = persistence.next_day(k - 1).expect(known);
            let joint = states.joint([same_day(k - 1), same_day(k)], next_day, &today)?;
            let tomorrow = expected(&vec![1.; states.count], &joint);
            let step = (joint.into_iter().zip(&today))
                .map(|(row, p)| {
                    if *p > 0. {
                        let sum: f64 = row.iter().sum();
                        row.iter().map(|x| x / sum).collect()
                    } else {
                        tomorrow.clone()
                    }
                })
                .collect();
            transitions.push(step);
            today = tomorrow;
        }
        Ok(Self {
            courses,
            initial,
            transitions,
        })
    }

    pub fn days(&self) -> usize {
        self.courses.len()
    }

    /// Number of states on each day: the product of the numbers of bands.
    pub fn states(&self) -> usize {
        self.initial.len()
    }

    /// Probability of each state on the first day.
    pub fn initial(&self) -> &[f64] {
        &self.initial
    }

    /// By day, except the last: from each state to each state of the next day.
    pub fn transitions(&self) -> &[Vec<Vec<f64>>] {
        &self.transitions
    }

    /// Probability of each state on a day, seen from today.
    pub fn probabilities(&self, day: usize) -> Vec<f64> {
        assert!(day < self.days(), "the outlook has no day {day}");
        (self.transitions[..day].iter())
            .fold(self.initial.clone(), |today, step| expected(&today, step))
    }

    /// The course of each quantity in a state of a day. Both count from 0.
    pub fn courses(&self, day: usize, state: usize) -> Vec<&[f64]> {
        assert!(state < self.states(), "the outlook has no state {state}");
        let counts: Vec<_> = self.courses[day].iter().map(Vec::len).collect();
        (self.courses[day].iter().zip(bands_of(&counts, state)))
            .map(|(bands, b)| bands[b].as_slice())
            .collect()
    }
}

/// `Σ_i p_i x_i`, the average of rows.
pub(super) fn expected(chances: &[f64], rows: &[Vec<f64>]) -> Vec<f64> {
    (0..rows[0].len())
        .map(|n| chances.iter().zip(rows).map(|(p, row)| p * row[n]).sum())
        .collect()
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

    fn first(&self, same_day: &[Vec<f64>]) -> Result<Vec<f64>, Error> {
        let mut table = vec![vec![1e-12; self.count]];
        let points = POINTS[0];
        visit_normal_points(same_day, points, |x| {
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
        [before, after]: [&[Vec<f64>]; 2],
        next: &[Vec<f64>],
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
        visit_normal_points(&correlation, points, |x| {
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
fn visit_normal_points(
    correlation: &[Vec<f64>],
    points: usize,
    mut visit: impl FnMut(&[f64]),
) -> Result<(), Error> {
    let lower = factor(correlation).ok_or_else(|| {
        Error::Input("persistence: these correlations contradict each other".into())
    })?;
    let mut normal = vec![0.; lower.len()];
    let mut point = normal.clone();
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

/// Lower triangle `L` with `L Lᵀ` equal to the correlations, if they can hold together.
/// A quantity that follows from those before it has a zero on the diagonal.
fn factor(correlation: &[Vec<f64>]) -> Option<Matrix> {
    let size = correlation.len();
    let mut lower = vec![vec![0.; size]; size];
    for j in 0..size {
        let known = |i: usize, l: &Matrix| (0..j).map(|k| l[i][k] * l[j][k]).sum::<f64>();
        let rest = correlation[j][j] - known(j, &lower);
        if rest < -1e-6 {
            return None;
        }
        lower[j][j] = rest.max(0.).sqrt();
        for i in j + 1..size {
            let rest = correlation[i][j] - known(i, &lower);
            if lower[j][j] > 1e-4 {
                lower[i][j] = rest / lower[j][j];
            } else if rest.abs() > 1e-3 {
                return None;
            }
        }
    }
    Some(lower)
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
    use super::super::persistence::Morning;
    use super::*;

    fn flat(values: &[f64]) -> DayForecast {
        DayForecast::ensemble(values.iter().map(|v| vec![*v]).collect()).unwrap()
    }

    const HALVES: [f64; 3] = [0., 0.5, 1.];

    /// `P(x₁ > 0 | x₂ > 0)` of two normal scores.
    fn both_high(correlation: f64) -> f64 {
        0.5 + f64::asin(correlation) / std::f64::consts::PI
    }

    #[test]
    fn two_halves_move_with_the_known_orthant_probability() {
        for rho in [-0.5, 0., 0.8, 1.] {
            let persistence = Persistence::constant(&[rho], vec![vec![1.]]).unwrap();
            let days = vec![vec![flat(&[1., 2.])]; 2];
            let outlook = Outlook::new(&days, &[HALVES.to_vec()], &persistence).unwrap();
            assert!(
                (outlook.transitions[0][1][1] - both_high(rho)).abs() < 1e-3,
                "{rho}"
            );
            assert_eq!(outlook.courses(1, 1), [&[2.]]);
        }
    }

    #[test]
    fn every_band_keeps_its_probability_on_every_day() {
        let days = vec![vec![flat(&[1., 2., 3.]), flat(&[0., 0., 9.])]; 4];
        let bands = [vec![0., 0.3, 1.], vec![0., 0.7, 0.95, 1.]];
        let same_day = vec![vec![1., -0.4], vec![-0.4, 1.]];
        let persistence = Persistence::constant(&[0.7, 0.9], same_day).unwrap();
        let outlook = Outlook::new(&days, &bands, &persistence).unwrap();
        assert_eq!(outlook.states(), 6);
        assert!(
            (outlook.transitions.iter().flatten())
                .all(|row| (row.iter().sum::<f64>() - 1.).abs() < 1e-9)
        );
        for k in 0..4 {
            let now = outlook.probabilities(k);
            assert!((now[0] + now[1] + now[2] - 0.3).abs() < 1e-9, "{k}");
            assert!((now[2] + now[5] - 0.05).abs() < 1e-9);
            // High inflow comes with low prices more often than by chance.
            assert!(now[2] > 0.3 * 0.05);
        }
    }

    #[test]
    fn an_archive_tells_which_quantity_leads_on_each_day() {
        // The first quantity leads the second from day 0 to 1, and the second leads the
        // first from day 1 to 2. On the last day they move together.
        let normal = |n: usize, d: usize| normal_quantile(radical_inverse(n + 1, BASES[d]));
        let follow = |x: f64, rho: f64, z: f64| rho * x + (1. - rho * rho).sqrt() * z;
        let members = (1..200).map(|n| vec![normal_quantile(f64::from(n) / 200.)]);
        let forecast = DayForecast::ensemble(members.collect()).unwrap();
        let archive: Vec<Morning> = (0..4000)
            .map(|n| {
                let first = [normal(n, 0), normal(n, 1)];
                let second = [normal(n, 2), follow(first[0], 0.8, normal(n, 3))];
                let a = follow(second[1], 0.6, normal(n, 4));
                let days = [first, second, [a, follow(a, -0.7, normal(n, 5))]];
                let row = |q: usize| {
                    days.iter()
                        .map(|d| (forecast.clone(), vec![d[q]]))
                        .collect()
                };
                vec![row(0), row(1)]
            })
            .collect();
        let (persistence, reliability) = Persistence::from_archive(&archive).unwrap();
        for found in reliability.iter().flatten() {
            assert!(
                found.error.abs() < 0.03 && (found.spread - 1.).abs() < 0.05,
                "{found:?}"
            );
        }
        let halves = [HALVES.to_vec(), HALVES.to_vec()];
        let days = vec![vec![forecast.clone(); 2]; 3];
        let outlook = Outlook::new(&days, &halves, &persistence).unwrap();
        // The last quantity varies fastest: both are high in state 3.
        let high = [[2, 3], [1, 3]];
        let chance = |k: usize, from: usize, to: usize| {
            let today = outlook.probabilities(k);
            let row = |s: usize| {
                high[to]
                    .iter()
                    .map(|t| outlook.transitions[k][s][*t])
                    .sum::<f64>()
            };
            let joint: f64 = high[from].iter().map(|s| today[*s] * row(*s)).sum();
            joint / 0.5
        };
        for (k, from, to, rho) in [(0, 0, 1, 0.8), (0, 1, 0, 0.), (1, 1, 0, 0.6), (1, 0, 1, 0.)] {
            let found = chance(k, from, to);
            assert!(
                (found - both_high(rho)).abs() < 0.02,
                "{k} {from} {to}: {found}"
            );
        }
        for (k, rho) in [(0, 0.), (2, -0.7)] {
            let together = outlook.probabilities(k)[3] / 0.5;
            assert!((together - both_high(rho)).abs() < 0.02, "{k}: {together}");
        }
    }

    #[test]
    fn contradictions_and_malformed_input_are_refused() {
        let day = vec![flat(&[1., 2.]), flat(&[1., 2.])];
        let days = vec![day.clone(); 2];
        let halves = || HALVES.to_vec();
        let same_day = vec![vec![1., 0.9], vec![0.9, 1.]];
        // Two quantities that are nearly equal today cannot part entirely tomorrow.
        let next = vec![vec![1., 0.9], vec![-0.9, -1.]];
        let parted = Persistence::by_day(vec![same_day.clone(); 2], vec![next]);
        assert!(Outlook::new(&days, &[halves(), halves()], &parted).is_err());
        let persistence = Persistence::constant(&[0.5, 0.5], same_day.clone()).unwrap();
        assert!(Outlook::new(&days, &[halves(), vec![0., 0.9]], &persistence).is_err());
        let one = Persistence::constant(&[0.5], vec![vec![1.]]).unwrap();
        assert!(Outlook::new(&days, &[halves(), halves()], &one).is_err());
        for (next, same_day) in [
            (vec![0.5, 0.5], vec![vec![1., 0.9], vec![-0.9, 1.]]),
            (vec![0.5, 0.5], vec![vec![0.5, 0.], vec![0., 1.]]),
            (vec![0.5, 0.9], vec![vec![1.]]),
            (vec![60., 0.5], same_day),
        ] {
            assert!(Persistence::constant(&next, same_day).is_err());
        }
        let morning: Morning = vec![vec![(flat(&[1., 2.]), vec![1.])]];
        assert!(Persistence::from_archive(&vec![morning.clone(); 2]).is_err());
        assert!(Persistence::from_archive(&vec![morning.clone(); 3]).is_ok());
        let percentiles = DayForecast::percentiles(&[0.1, 0.9], &[vec![1.], vec![2.]]).unwrap();
        let other: Morning = vec![vec![(percentiles, vec![1.])]];
        assert!(Persistence::from_archive(&[morning.clone(), morning, other]).is_err());
    }
}
