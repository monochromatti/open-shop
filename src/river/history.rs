//! Exact queries for the releases represented by a hydraulic schedule.

use crate::{Error, PreparedProblem, RiverWave, Schedule, TimeSide};

/// Historical and scheduled releases and their routed arrival wave.
#[derive(Clone, Debug)]
pub struct RiverReleaseHistory {
    grid: Vec<f64>,
    release: Vec<f64>,
    arrival: RiverWave,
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

    /// Mean release in m³/s between consecutive boundaries. The downstream
    /// queries retain the full wave, not just these means.
    pub fn release(&self) -> &[f64] {
        &self.release
    }

    /// Downstream arrival in m³/s, using the selected limit at a jump.
    pub fn arrival_rate(&self, time: f64, side: TimeSide) -> Result<f64, Error> {
        self.arrival.rate(time, side)
    }

    /// Check all arrival extrema, including both one-sided limits at jumps.
    pub fn minimum_arrival(&self, start: f64, end: f64) -> Result<MinimumArrival, Error> {
        if !start.is_finite() || !end.is_finite() || start >= end || !(end - start).is_finite() {
            return Err(Error::Input(
                "ordered finite arrival window required".into(),
            ));
        }
        let mut minimum = MinimumArrival {
            time: start,
            side: TimeSide::Right,
            rate: f64::INFINITY,
        };
        let mut a = start;
        for b in super::paths::interior_knots(&self.arrival, start, end)
            .iter()
            .copied()
            .chain([end])
        {
            let coefficients: Vec<_> = self
                .arrival
                .coefficients_on(a, b)
                .iter()
                .map(|q| q.constant)
                .collect();
            for (x, rate) in super::paths::extrema(&coefficients) {
                if rate < minimum.rate {
                    minimum = MinimumArrival {
                        time: a + x * (b - a),
                        side: if x == 1. {
                            TimeSide::Left
                        } else {
                            TimeSide::Right
                        },
                        rate,
                    };
                }
            }
            a = b;
        }
        Ok(minimum)
    }
}

impl PreparedProblem<'_> {
    /// Reconstruct a directed river's releases, including its supplied history.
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
        let wave = &problem.routing.paths.release[r];
        let grid = wave.knots().to_vec();
        let release = grid
            .windows(2)
            .map(|w| wave.integral(w[0], w[1]).value(&columns) / (w[1] - w[0]))
            .collect();
        let arrival = problem.routing.paths.arrival[r].values(&columns)?;
        Ok(RiverReleaseHistory {
            grid,
            release,
            arrival,
        })
    }
}
