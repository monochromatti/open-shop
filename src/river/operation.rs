//! Environmental arrival requirements on the represented release waves.
//!
//! The compiled rows observe the wave at fixed times. The final pointwise
//! check also evaluates any stationary points between those observations.

use crate::{
    Bounds, Error, RiverWave, ScheduleCase, TimeSide,
    numerics::LinearForm,
    operation::{data::OperatingData, flow_requirements::FlowRow},
};

use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ArrivalPolicy {
    /// Minimum duration-weighted arrival rate on each observation window.
    #[default]
    IntervalAverage,
    /// Minimum instantaneous rate throughout the horizon, including jumps.
    Pointwise,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct RiverOperation {
    /// Minimum downstream arrival, m³/s; includes historical releases.
    pub minimum_arrival: f64,
    pub arrival_policy: ArrivalPolicy,
    /// Observation-window edges, hours. Empty uses the control grid.
    /// A supplied grid must span the horizon; it need not match control edges.
    pub arrival_window_grid: Vec<f64>,
    /// Changes in upstream interval-average discharge, (m³/s)/hour.
    pub flow_ramp: crate::RampRates,
    /// Previous upstream interval-average release, m³/s. If omitted, use the
    /// last historical release and its duration; absent history skips this ramp.
    pub initial_release: Option<f64>,
    pub initial_interval_hours: f64,
    /// Currency per m³/s of absolute change, charged once per control change.
    pub flow_change_cost: f64,
    /// Usage cost of the released water, currency per (m³/s)·hour (SHOP
    /// `flow_cost_const`), charged on the reach entry flow including natural
    /// inflow: `cost · release · hours`, i.e. `cost / 3600` per m³.
    pub flow_cost: f64,
    /// Optional disjunction: total release is zero or at least this rate, m³/s.
    pub minimum_on_flow: Option<f64>,
    pub startup_cost: f64,
    pub shutdown_cost: f64,
}

impl Default for RiverOperation {
    fn default() -> Self {
        Self {
            minimum_arrival: 0.,
            arrival_policy: Default::default(),
            arrival_window_grid: vec![],
            flow_ramp: Default::default(),
            initial_release: None,
            initial_interval_hours: 1.,
            flow_change_cost: 0.,
            flow_cost: 0.,
            minimum_on_flow: None,
            startup_cost: 0.,
            shutdown_cost: 0.,
        }
    }
}

impl crate::River {
    /// Classification is unambiguous on the two allowed release domains.
    /// Validation separately rejects the gap between zero and the on minimum.
    pub(crate) fn flow_on(&self, flow: f64) -> bool {
        self.operation
            .minimum_on_flow
            .is_some_and(|q| flow >= q / 2.)
    }
    pub(crate) fn previous_release(&self) -> Option<(f64, f64)> {
        self.operation
            .initial_release
            .map(|q| (q, self.operation.initial_interval_hours))
            .or_else(|| {
                self.history_release
                    .last()
                    .zip(self.history_grid.windows(2).last())
                    .map(|(&q, w)| (q, w[1] - w[0]))
            })
    }
}

impl RiverOperation {
    pub(crate) fn validate(&self, grid: &[f64]) -> Result<(), Error> {
        if !self.minimum_arrival.is_finite()
            || self.minimum_arrival < 0.
            || !self.initial_interval_hours.is_finite()
            || self.initial_interval_hours <= 0.
            || self.initial_release.is_some_and(|q| !q.is_finite())
            || !self.flow_change_cost.is_finite()
            || self.flow_change_cost < 0.
            || !self.flow_cost.is_finite()
            || self.flow_cost < 0.
            || [self.startup_cost, self.shutdown_cost]
                .iter()
                .any(|v| !v.is_finite() || *v < 0.)
            || self
                .minimum_on_flow
                .is_some_and(|q| !q.is_finite() || q <= 0.)
            || (self.minimum_on_flow.is_none()
                && (self.startup_cost > 0. || self.shutdown_cost > 0.))
            || self
                .flow_ramp
                .up
                .into_iter()
                .chain(self.flow_ramp.down)
                .any(|q| !q.is_finite() || q < 0.)
            || (!self.arrival_window_grid.is_empty()
                && (self.arrival_window_grid.len() < 2
                    || self.arrival_window_grid.first() != grid.first()
                    || self.arrival_window_grid.last() != grid.last()
                    || !self.arrival_window_grid.iter().all(|t| t.is_finite())
                    || !self
                        .arrival_window_grid
                        .windows(2)
                        .all(|w| w[1] > w[0] && (w[1] - w[0]).is_finite())))
        {
            return Err(Error::Input(
                "river limits, ramp rates and costs must be finite and nonnegative; observation windows must span the horizon with finite ordered edges".into(),
            ));
        }
        Ok(())
    }
}

/// Compile linear observations of the already lifted reference fluxes.
/// The constraints are linear in these columns even when the release-dependent
/// mixture defining each reference flux is nonlinear.
pub(crate) fn arrival_limits(
    case: &ScheduleCase,
    operating: &OperatingData,
    river: usize,
    wave: &RiverWave,
) -> Vec<FlowRow> {
    let r = &case.system.rivers[river];
    let minimum = &operating.river_min_arrival[river];
    if minimum.iter().all(|q| *q == 0.) {
        return vec![];
    }
    let nt = case.prices.len();
    let (start, end) = (case.grid[0], case.grid[nt]);
    let mut rows = vec![];
    let mut add = |expression: LinearForm, lower: f64| {
        if lower > 0. {
            rows.push(FlowRow {
                expression,
                bounds: Bounds::new(lower, f64::INFINITY),
                scale: r.capacity.max(1.),
            });
        }
    };
    match r.operation.arrival_policy {
        ArrivalPolicy::IntervalAverage => {
            let grid = if r.operation.arrival_window_grid.is_empty() {
                &case.grid
            } else {
                &r.operation.arrival_window_grid
            };
            for w in grid.windows(2) {
                let required: f64 = case
                    .grid
                    .windows(2)
                    .zip(minimum)
                    .map(|(cell, q)| {
                        q * (w[1].min(cell[1]) - w[0].max(cell[0])).max(0.) / (w[1] - w[0])
                    })
                    .sum();
                add(
                    wave.integral(w[0], w[1]).scaled(1. / (w[1] - w[0])),
                    required,
                );
            }
        }
        ArrivalPolicy::Pointwise => {
            let mut knots = case.grid.clone();
            knots.extend(
                wave.knots()
                    .iter()
                    .copied()
                    .filter(|t| start < *t && *t < end),
            );
            super::order_times(&mut knots);
            for time in knots {
                for side in [TimeSide::Left, TimeSide::Right] {
                    if (time == start && matches!(side, TimeSide::Left))
                        || (time == end && matches!(side, TimeSide::Right))
                    {
                        continue;
                    }
                    let t = case
                        .grid
                        .partition_point(|v| match side {
                            TimeSide::Left => *v < time,
                            TimeSide::Right => *v <= time,
                        })
                        .saturating_sub(1)
                        .min(nt - 1);
                    add(wave.form_at(time, side), minimum[t]);
                }
            }
        }
    }
    rows
}
