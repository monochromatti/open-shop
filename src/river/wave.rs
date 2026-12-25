//! Unaveraged transport through flow-independent travel times.

use super::order_times;
use crate::numerics::accuracy::PHYSICAL;
use crate::{Error, RiverTransport, TimeSide, numerics::LinearForm};

/// A piecewise-polynomial river flow in m³/s, zero outside its time support.
/// Knots are in hours. Between knots, the polynomial is stored in the
/// Bernstein basis on that interval: this permits restricting and integrating
/// a short wave without subtracting long cumulative histories.
///
/// Use this for independent transport calculations. It does not change the
/// transport discretization used by the scheduling solver.
#[derive(Clone, Debug)]
pub struct RiverWave {
    grid: Vec<f64>,
    coefficients: Vec<Vec<LinearForm>>,
}

impl RiverWave {
    /// Construct a held release, in m³/s, for each consecutive pair of grid times.
    pub fn from_releases(grid: &[f64], release: &[f64]) -> Result<Self, Error> {
        if release.iter().any(|q| !q.is_finite() || *q < 0.) {
            return Err(Error::Input(
                "river releases must be finite and nonnegative".into(),
            ));
        }
        Self::from_affine_releases(
            grid,
            release.iter().map(|&constant| LinearForm {
                constant,
                ..Default::default()
            }),
        )
    }

    pub(crate) fn from_affine_releases(
        grid: &[f64],
        release: impl IntoIterator<Item = LinearForm>,
    ) -> Result<Self, Error> {
        let coefficients: Vec<_> = release.into_iter().map(|q| vec![q]).collect();
        if grid.len() < 2 || grid.len() - 1 != coefficients.len() || !valid_grid(grid) {
            return Err(Error::Input(
                "river releases need one rate per interval of a finite, increasing grid".into(),
            ));
        }
        // Incidental hydraulic vertices must not become river events when
        // the same discharge column is held on both sides.
        let mut times = vec![grid[0]];
        let mut rows = Vec::new();
        for (w, row) in grid.windows(2).zip(coefficients) {
            if rows.last() == Some(&row) {
                *times.last_mut().unwrap() = w[1];
            } else {
                times.push(w[1]);
                rows.push(row);
            }
        }
        Ok(Self {
            grid: times,
            coefficients: rows,
        })
    }

    /// Times at which the formula for the rate changes, including the ends of its support.
    pub fn knots(&self) -> &[f64] {
        &self.grid
    }

    /// Propagate the wave through a fixed delay or a flow-independent delay
    /// distribution. Uniform travel-time bins are integrated without averaging
    /// the resulting rate across intervals.
    pub fn routed(&self, transport: &RiverTransport) -> Result<Self, Error> {
        match transport {
            RiverTransport::Fixed { delay } => Ok(Self {
                grid: shifted(&self.grid, *delay, false)?,
                coefficients: self.coefficients.clone(),
            }),
            RiverTransport::Distributed { curves } => {
                let [curve] = curves.as_slice() else {
                    return Err(Error::Input(
                        "wave transport needs one flow-independent delay curve".into(),
                    ));
                };
                let bins: Vec<_> = curve
                    .edges()
                    .windows(2)
                    .zip(curve.weights())
                    .filter(|(_, weight)| **weight > 0.)
                    .map(|(edges, &weight)| {
                        let low = shifted(&self.grid, edges[0], true)?;
                        let high = shifted(&self.grid, edges[1], true)?;
                        let density = weight / (edges[1] - edges[0]);
                        if !density.is_finite() || low.iter().zip(&high).any(|(a, b)| a >= b) {
                            return Err(Error::Input(
                                "delay bin cannot be represented on the wave's time grid".into(),
                            ));
                        }
                        Ok((edges[0], edges[1], low, high, density))
                    })
                    .collect::<Result<_, Error>>()?;
                let mut grid: Vec<_> = bins
                    .iter()
                    .flat_map(|(_, _, low, high, _)| low.iter().chain(high).copied())
                    .collect();
                order_times(&mut grid);
                let order = self.coefficients[0].len();
                let mut coefficients = Vec::with_capacity(grid.len() - 1);
                for w in grid.windows(2) {
                    let (a, b) = (w[0], w[1]);
                    let mut initial = LinearForm::default();
                    let mut final_rate = LinearForm::default();
                    let mut increments = vec![LinearForm::default(); order - 1];
                    for (lo, hi, low, high, density) in &bins {
                        // A(t) = density * integral(t-hi, t-lo, release).
                        // A' is the difference of two shifted release waves.
                        // Anchor at a local integral, then integrate A' on this
                        // segment. No cumulative volume from earlier segments enters.
                        let window = |t| {
                            self.integral(self.unshift(high, t, *hi), self.unshift(low, t, *lo))
                        };
                        initial.add_scaled(&window(a), *density);
                        final_rate.add_scaled(&window(b), *density);
                        let scale = (b - a) * density / order as f64;
                        for (d, (l, h)) in increments.iter_mut().zip(
                            self.on_interval(low, a, b)
                                .into_iter()
                                .zip(self.on_interval(high, a, b)),
                        ) {
                            d.add_scaled(&l, scale);
                            d.add_scaled(&h, -scale);
                        }
                    }
                    let mut row = vec![initial.clone()];
                    for d in &increments {
                        initial.add_scaled(d, 1.);
                        row.push(initial.clone());
                    }
                    // Recover the right endpoint from a local integral too:
                    // integrating a falling rate to zero can lose a small tail.
                    row.push(final_rate);
                    coefficients.push(row);
                }
                Self::from_segments(grid, coefficients)
            }
        }
    }

    /// Combine weighted waves at a river junction. Each weight is a
    /// nonnegative multiplier, for example the fraction sent down a branch.
    pub fn sum(waves: &[(f64, &Self)]) -> Result<Self, Error> {
        if waves.is_empty() || waves.iter().any(|(w, _)| !w.is_finite() || *w < 0.) {
            return Err(Error::Input(
                "a river junction needs waves with finite, nonnegative weights".into(),
            ));
        }
        let mut grid: Vec<_> = waves
            .iter()
            .flat_map(|(_, w)| w.grid.iter().copied())
            .collect();
        order_times(&mut grid);
        let order = waves
            .iter()
            .map(|(_, w)| w.coefficients[0].len())
            .max()
            .unwrap();
        let coefficients = grid
            .windows(2)
            .map(|interval| {
                let mut row = vec![LinearForm::default(); order];
                for &(weight, wave) in waves {
                    if weight == 0. {
                        continue;
                    }
                    let mut part = wave.on_interval(&wave.grid, interval[0], interval[1]);
                    while part.len() < order {
                        part = raise_degree(&part);
                    }
                    for (total, rate) in row.iter_mut().zip(part) {
                        total.add_scaled(&rate, weight);
                    }
                }
                row
            })
            .collect();
        Self::from_segments(grid, coefficients)
    }

    /// Keep the wave only on `[start, end]` in hours. This can splice known
    /// release history before a planning horizon with routed arrivals after it.
    pub fn window(&self, start: f64, end: f64) -> Result<Self, Error> {
        check_interval(start, end)?;
        let mut grid = vec![start];
        grid.extend(self.grid.iter().copied().filter(|&t| start < t && t < end));
        grid.push(end);
        let coefficients = grid
            .windows(2)
            .map(|w| self.on_interval(&self.grid, w[0], w[1]))
            .collect();
        Ok(Self { grid, coefficients })
    }

    /// Instantaneous flow in m³/s, using the selected limit at a jump.
    pub fn rate(&self, time: f64, side: TimeSide) -> Result<f64, Error> {
        if !time.is_finite() {
            return Err(Error::Input("finite wave observation time required".into()));
        }
        finite(self.form_at(time, side).constant)
    }

    pub(super) fn form_at(&self, time: f64, side: TimeSide) -> LinearForm {
        let i = self.grid.partition_point(|&t| match side {
            TimeSide::Left => t < time,
            TimeSide::Right => t <= time,
        });
        let Some(k) = i.checked_sub(1).filter(|&k| k < self.coefficients.len()) else {
            return LinearForm::default();
        };
        let x = (time - self.grid[k]) / (self.grid[k + 1] - self.grid[k]);
        split(&self.coefficients[k], x).0.pop().unwrap()
    }

    /// Water volume in m³ over a finite, increasing interval in hours.
    pub fn volume(&self, start: f64, end: f64) -> Result<f64, Error> {
        check_interval(start, end)?;
        finite(3600. * self.integral(start, end).constant)
    }

    // Integral in (m³/s)·hours; the 3600 conversion belongs at the observation.
    pub(crate) fn integral(&self, start: f64, end: f64) -> LinearForm {
        self.weighted_integral(start, end, |_| 1.)
    }

    /// Water still in transit at a vertex, in m³. Integrate the surviving
    /// part locally instead of subtracting two long cumulative volumes.
    pub(super) fn inventory(&self, time: f64, law: &RiverTransport) -> LinearForm {
        match law {
            RiverTransport::Fixed { delay } => self.integral(time - delay, time).scaled(3600.),
            RiverTransport::Distributed { curves } => {
                let curve = &curves[0];
                let mut transit = LinearForm::default();
                for (bin, &mass) in curve.edges().windows(2).zip(curve.weights()) {
                    let start = time - bin[1];
                    let end = time - bin[0];
                    transit.add_scaled(&self.integral(end, time), mass);
                    transit.add_scaled(
                        &self.weighted_integral(start, end, |s| {
                            ((s - start) / (bin[1] - bin[0])).clamp(0., 1.)
                        }),
                        mass,
                    );
                }
                transit.scaled(3600.)
            }
        }
    }

    // The mean of s in the normalized Bernstein basis function B_i^d is
    // (i+1)/(d+2). This integrates a polynomial times a linear weight.
    fn weighted_integral(&self, start: f64, end: f64, weight: impl Fn(f64) -> f64) -> LinearForm {
        let mut result = LinearForm::default();
        let first = self.grid.partition_point(|&t| t <= start).saturating_sub(1);
        for (k, w) in self
            .grid
            .windows(2)
            .enumerate()
            .skip(first)
            .take_while(|(_, w)| w[0] < end)
        {
            let (a, b) = (start.max(w[0]), end.min(w[1]));
            if a < b {
                let row = &self.coefficients[k];
                let width = w[1] - w[0];
                let restricted;
                let coefficients = if a == w[0] && b == w[1] {
                    row.as_slice()
                } else {
                    restricted = restrict(row, (a - w[0]) / width, (b - w[0]) / width);
                    &restricted
                };
                let width = (b - a) / coefficients.len() as f64;
                let (lo, hi) = (weight(a), weight(b));
                for (i, c) in coefficients.iter().enumerate() {
                    let f = (i + 1) as f64 / (coefficients.len() + 1) as f64;
                    result.add_scaled(c, width * ((1. - f) * lo + f * hi));
                }
            }
        }
        result
    }

    pub(super) fn history(reach: &crate::River) -> Result<Option<Self>, Error> {
        if reach.history_grid.is_empty() && reach.history_bernstein.is_empty() {
            return Ok(None);
        }
        if reach.history_bernstein.is_empty() {
            return Self::from_releases(&reach.history_grid, &reach.history_release).map(Some);
        }
        let rows = &reach.history_bernstein;
        let order = rows[0].len();
        let tolerance = PHYSICAL * reach.capacity.max(1.);
        if order == 0
            || rows.len() != reach.history_release.len()
            || matches!(&reach.transport, RiverTransport::Distributed { curves } if curves.len()>1)
            || rows.iter().zip(&reach.history_release).any(|(row, &q)| {
                row.len() != order
                    || row.iter().any(|v| !v.is_finite())
                    || (row.iter().sum::<f64>() / order as f64 - q).abs() > tolerance
                    || super::paths::extrema(row).any(|(_, rate)| rate < -tolerance)
            })
        {
            return Err(Error::Input(format!(
                "{}: invalid polynomial release history",
                reach.name
            )));
        }
        Self::from_segments(
            reach.history_grid.clone(),
            rows.iter()
                .map(|row| {
                    row.iter()
                        .map(|&constant| LinearForm {
                            constant,
                            ..Default::default()
                        })
                        .collect()
                })
                .collect(),
        )
        .map(Some)
    }

    pub(super) fn values(&self, columns: &[f64]) -> Result<Self, Error> {
        Self::from_segments(
            self.grid.clone(),
            self.bernstein_values(columns)
                .into_iter()
                .map(|row| {
                    row.into_iter()
                        .map(|constant| LinearForm {
                            constant,
                            ..Default::default()
                        })
                        .collect()
                })
                .collect(),
        )
    }

    pub(super) fn bernstein_values(&self, columns: &[f64]) -> Vec<Vec<f64>> {
        self.coefficients
            .iter()
            .map(|row| row.iter().map(|q| q.value(columns)).collect())
            .collect()
    }

    pub(super) fn jumps(&self) -> impl Iterator<Item = f64> + '_ {
        self.coefficients
            .windows(2)
            .zip(&self.grid[1..])
            .filter_map(|(w, &t)| (w[0].last().unwrap() != &w[1][0]).then_some(t))
    }

    pub(super) fn storage_degree(&self) -> usize {
        self.coefficients.iter().map(Vec::len).max().unwrap_or(1)
    }

    pub(super) fn varies_within_intervals(&self) -> bool {
        self.coefficients
            .iter()
            .any(|row| row[1..].iter().any(|q| q != &row[0]))
    }

    fn from_segments(grid: Vec<f64>, coefficients: Vec<Vec<LinearForm>>) -> Result<Self, Error> {
        if !valid_grid(&grid)
            || coefficients
                .iter()
                .flatten()
                .any(|c| !c.constant.is_finite() || c.coefficients.values().any(|a| !a.is_finite()))
        {
            return Err(Error::Model("nonfinite river wave segment".into()));
        }
        Ok(Self { grid, coefficients })
    }

    fn unshift(&self, shifted: &[f64], time: f64, delay: f64) -> f64 {
        match shifted.binary_search_by(|t| t.partial_cmp(&time).unwrap()) {
            Ok(k)
                if (k == 0 || shifted[k - 1] < time)
                    && (k + 1 == shifted.len() || time < shifted[k + 1]) =>
            {
                self.grid[k]
            }
            _ => time - delay,
        }
    }

    pub(super) fn coefficients_on(&self, a: f64, b: f64) -> Vec<LinearForm> {
        self.on_interval(&self.grid, a, b)
    }

    // [a,b] is contained in one segment of `grid`, which may be shifted.
    fn on_interval(&self, grid: &[f64], a: f64, b: f64) -> Vec<LinearForm> {
        let i = grid.partition_point(|&t| t <= a);
        let Some(k) = i.checked_sub(1).filter(|&k| k < self.coefficients.len()) else {
            return vec![LinearForm::default(); self.coefficients[0].len()];
        };
        debug_assert!(b <= grid[k + 1]);
        let length = grid[k + 1] - grid[k];
        let (lo, hi) = ((a - grid[k]) / length, (b - grid[k]) / length);
        restrict(&self.coefficients[k], lo, hi)
    }
}

fn restrict(row: &[LinearForm], lo: f64, hi: f64) -> Vec<LinearForm> {
    let left = if hi < 1. {
        split(row, hi).0
    } else {
        row.to_vec()
    };
    if lo > 0. {
        split(&left, lo / hi).1
    } else {
        left
    }
}

fn shifted(grid: &[f64], delay: f64, dispersed: bool) -> Result<Vec<f64>, Error> {
    let times: Vec<_> = grid.iter().map(|&t| t + delay).collect();
    // Coincident knots are harmless to a dispersed wave: endpoint values
    // still integrate the unshifted, original release intervals.
    let valid = if dispersed {
        times.iter().all(|t| t.is_finite()) && times.windows(2).all(|w| w[0] <= w[1])
    } else {
        valid_grid(&times)
    };
    if !delay.is_finite() || delay < 0. || !valid {
        return Err(Error::Input(
            "delay cannot be represented on the wave's time grid".into(),
        ));
    }
    Ok(times)
}

fn valid_grid(grid: &[f64]) -> bool {
    grid.iter().all(|t| t.is_finite())
        && grid
            .windows(2)
            .all(|w| w[0] < w[1] && (w[1] - w[0]).is_finite())
}

fn check_interval(start: f64, end: f64) -> Result<(), Error> {
    if start.is_finite() && end.is_finite() && start < end && (end - start).is_finite() {
        Ok(())
    } else {
        Err(Error::Input(
            "ordered finite river wave interval required".into(),
        ))
    }
}

fn finite(value: f64) -> Result<f64, Error> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(Error::Model("nonfinite river wave observation".into()))
    }
}

// De Casteljau subdivision: repeated affine interpolation gives the
// Bernstein coefficients on each side of x without a change of basis.
fn split(coefficients: &[LinearForm], x: f64) -> (Vec<LinearForm>, Vec<LinearForm>) {
    let mut work = coefficients.to_vec();
    let mut left = vec![work[0].clone()];
    let mut right = vec![work.last().unwrap().clone()];
    for n in (1..work.len()).rev() {
        for k in 0..n {
            let mut value = work[k].clone().scaled(1. - x);
            value.add_scaled(&work[k + 1], x);
            work[k] = value;
        }
        left.push(work[0].clone());
        right.push(work[n - 1].clone());
    }
    right.reverse();
    (left, right)
}

// Express the same polynomial at the next degree before adding two waves.
fn raise_degree(row: &[LinearForm]) -> Vec<LinearForm> {
    (0..=row.len())
        .map(|j| {
            let x = j as f64 / row.len() as f64;
            let mut value = row[j.min(row.len() - 1)].clone().scaled(1. - x);
            value.add_scaled(&row[j.saturating_sub(1)], x);
            value
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::DelayCurve;

    #[test]
    fn arrival_integral_retains_independent_discharge_coefficients() {
        let first =
            RiverWave::from_affine_releases(&[0., 1.], [LinearForm::variable(0, 1.)]).unwrap();
        let second =
            RiverWave::from_affine_releases(&[1., 2.], [LinearForm::variable(1, 1.)]).unwrap();
        let delay = RiverTransport::Distributed {
            curves: vec![DelayCurve::new(0., vec![0., 1.], vec![1.]).unwrap()],
        };
        let routed = RiverWave::sum(&[(1., &first), (0.5, &second)])
            .unwrap()
            .routed(&delay)
            .unwrap()
            .routed(&delay)
            .unwrap();
        // In [0,2], the first release arrives with probability 5/6 and
        // the second with probability 1/6, from the sum of three uniforms.
        let volume = routed.integral(0., 2.);
        assert!((volume.value(&[1., 0.]) - 5. / 6.).abs() < 2e-15);
        assert!((volume.value(&[0., 1.]) - 1. / 12.).abs() < 2e-15);
    }
}
