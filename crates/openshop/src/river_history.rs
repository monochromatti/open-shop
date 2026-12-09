//! Exact queries for the releases represented by a hydraulic schedule.

use crate::{Error, RiverTransport, Schedule, SchedulingProblem, TimeSide};

/// Historical and scheduled releases and their travel-time law.
#[derive(Clone, Debug)]
pub struct RiverReleaseHistory {
    grid: Vec<f64>,
    release: Vec<f64>,
    transport: RiverTransport,
}

/// Minimum downstream arrival within an observation window.
#[derive(Clone, Copy, Debug)]
pub struct MinimumArrival {
    pub time: f64,
    pub side: TimeSide,
    /// Instantaneous arrival in m³/s.
    pub rate: f64,
}

impl RiverReleaseHistory {
    /// Absolute time boundaries in hours.
    pub fn grid(&self) -> &[f64] {
        &self.grid
    }

    /// Release in m³/s between consecutive boundaries.
    pub fn release(&self) -> &[f64] {
        &self.release
    }

    /// Downstream arrival in m³/s, using the selected limit at a jump.
    pub fn arrival_rate(&self, time: f64, side: TimeSide) -> Result<f64, Error> {
        if !time.is_finite() {
            return Err(Error::Input("finite arrival time required".into()));
        }
        if let RiverTransport::Fixed { delay } = self.transport {
            let index = self.grid.partition_point(|&t| match side {
                TimeSide::Left => t + delay < time,
                TimeSide::Right => t + delay <= time,
            });
            return Ok(index
                .checked_sub(1)
                .and_then(|i| self.release.get(i))
                .copied()
                .unwrap_or(0.));
        }
        self.grid
            .windows(2)
            .zip(&self.release)
            .try_fold(0., |sum, (w, &q)| {
                Ok(sum + self.transport.arrival_rate((w[0], w[1]), q, time, side)?)
            })
    }

    /// Check the endpoints and response knots of the piecewise-affine arrival
    /// wave. Use inward limits at the window endpoints and both limits inside.
    pub fn minimum_arrival(&self, start: f64, end: f64) -> Result<MinimumArrival, Error> {
        if !start.is_finite() || !end.is_finite() || start >= end {
            return Err(Error::Input(
                "ordered finite arrival window required".into(),
            ));
        }
        let delays = match &self.transport {
            RiverTransport::Fixed { delay } => vec![*delay],
            RiverTransport::Distributed { curves } => curves
                .iter()
                .flat_map(|curve| curve.edges().iter().copied())
                .collect(),
        };
        let mut times = vec![start, end];
        for &edge in &self.grid {
            times.extend(
                delays
                    .iter()
                    .map(|&delay| edge + delay)
                    .filter(|&t| start < t && t < end),
            );
        }
        times.sort_unstable_by(f64::total_cmp);
        times.dedup();
        let mut minimum = MinimumArrival {
            time: start,
            side: TimeSide::Right,
            rate: f64::INFINITY,
        };
        for time in times {
            let sides: &[TimeSide] = if time == start {
                &[TimeSide::Right]
            } else if time == end {
                &[TimeSide::Left]
            } else {
                &[TimeSide::Left, TimeSide::Right]
            };
            for &side in sides {
                let rate = self.arrival_rate(time, side)?;
                if rate < minimum.rate {
                    minimum = MinimumArrival { time, side, rate };
                }
            }
        }
        Ok(minimum)
    }
}

impl SchedulingProblem<'_> {
    /// Reconstruct a directed river's releases, including its supplied history.
    /// The result retains release knots inside hydraulic cells.
    pub fn river_release_history(
        &self,
        schedule: &Schedule,
        river: &str,
    ) -> Result<RiverReleaseHistory, Error> {
        let (r, reach) = self
            .case()
            .system
            .rivers
            .iter()
            .enumerate()
            .find(|(_, reach)| reach.name == river)
            .ok_or_else(|| Error::Input(format!("unknown river {river}")))?;
        if reach.law.is_delta() {
            return Err(Error::Input(
                "a signed channel has no directed release history".into(),
            ));
        }
        if schedule.operating_grid != self.case().grid {
            return Err(Error::Input(
                "schedule operating grid does not match the case".into(),
            ));
        }
        let problem = self.on_time_before(
            &schedule.time,
            schedule.transport_substeps,
            crate::deadline::Deadline::default(),
        )?;
        let physical = problem.reconstruct(&schedule.controls()?)?;
        if !physical.validation.feasible {
            return Err(Error::Input(
                "release history needs feasible physical controls".into(),
            ));
        }
        let columns = problem.routing.physical_columns(&physical);
        let series = &problem.routing.releases[r];
        let mut grid = reach.history_grid.clone();
        let mut release = reach.history_release.clone();
        if let Some(&end) = grid.last()
            && end < series.grid[0]
        {
            grid.push(series.grid[0]);
            release.push(0.);
        }
        grid.extend(series.grid.iter().skip(usize::from(!grid.is_empty())));
        release.extend(series.rates.iter().map(|q| q.value(&columns).max(0.)));
        Ok(RiverReleaseHistory {
            grid,
            release,
            transport: reach.transport.clone(),
        })
    }
}
