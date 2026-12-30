//! Limits on the range of a water level over a period, including prior storage.
//!
//! The extrema of the level occur at vertices and interior knots of the
//! represented storage. With an unknown floor `f` for each period,
//!
//! ```text
//!   f ≤ z(t) ≤ f + max_change
//! ```
use super::{
    breaches::{Breaches, Subject},
    limits::{Place, ResolvedLimit, Window},
};
use crate::numerics::accuracy::{HEAD, PHYSICAL};
use crate::{Bounds, Error, ScheduleCase, numerics::LinearForm, river::Routing};

pub(crate) struct StoragePoint {
    pub interval: usize,
    pub fraction: f64,
    pub correction: LinearForm,
}
pub(crate) struct LevelBand {
    /// Index of the limit in the case.
    pub limit: usize,
    /// Beginning of the period, hours.
    pub start: f64,
    pub reservoir: usize,
    pub max_change: f64,
    pub floor: Bounds,
    pub points: Vec<StoragePoint>,
    pub cells: std::ops::Range<usize>,
    pub known_levels: Vec<f64>,
}
#[derive(Default)]
pub(crate) struct LevelEquations {
    pub bands: Vec<LevelBand>,
}
impl LevelEquations {
    pub fn new(
        case: &ScheduleCase,
        limits: &[ResolvedLimit],
        routing: &Routing,
        layout: &crate::model::time_layout::HydraulicLayout,
    ) -> Result<Self, Error> {
        let mut bands = Vec::new();
        let (start, end) = (case.grid[0], *case.grid.last().unwrap());
        for (i, r) in case.system.reservoirs.iter().enumerate() {
            let mesh = layout.node(i);
            let invalid = |message: &str| Error::Input(format!("{}: {message}", r.name));
            let history = &r.history;
            history.validate(&r.name, start)?;
            if history.last().is_some_and(|v| v != r.initial_storage) {
                return Err(invalid("past storage must end at the initial storage"));
            }
            if !history.is_empty() {
                let past = history.range(history.times[0], start)?;
                let lo = past.min.min(r.storage.min);
                let hi = past.max.max(r.storage.max);
                r.level.validate(Bounds::new(lo, hi), &r.name)?;
            }
            let own = limits.iter().enumerate();
            let own = own.filter(|(_, l)| l.place == Place::LevelRange(i));
            for (index, limit, times) in own.filter_map(|(k, l)| match l.input.observed() {
                Window::Periods(times) => Some((k, l, times)),
                _ => None,
            }) {
                for w in times.windows(2) {
                    let invalid =
                        |message: &str| Error::Input(format!("{}: {message}", limit.input.name));
                    // An infinite value lifts the limit from the whole period.
                    let paused = limit.input.max.as_ref().is_some_and(|side| {
                        side.value.range(w[0], w[1].min(end)).max == f64::INFINITY
                    });
                    let max_change = limit.bounds(w[0]).max;
                    if w[0] >= end || w[1] <= start || paused || max_change == f64::INFINITY {
                        continue;
                    }
                    for time in [w[0], w[1]] {
                        if start <= time && time <= end && !case.grid.contains(&time) {
                            return Err(invalid(
                                "control grid must include the ends of each period inside the horizon",
                            ));
                        }
                    }
                    let mut known_levels = Vec::new();
                    if w[0] < start {
                        if !history.reaches(w[0]) {
                            return Err(invalid(
                                "a period that begins earlier needs the storage from then on",
                            ));
                        }
                        let past = history.range(w[0], w[1].min(start))?;
                        known_levels.extend([r.level.level(past.min)?, r.level.level(past.max)?]);
                    }
                    if w[0] <= start {
                        known_levels.push(r.level.level(r.initial_storage)?);
                    }
                    let lower = r.level.level(r.storage.min)?;
                    let upper = r.level.level(r.storage.max)?;
                    let mut floor = Bounds::new(lower - max_change, upper);
                    for &level in &known_levels {
                        floor.min = floor.min.max(level - max_change);
                        floor.max = floor.max.min(level);
                    }
                    floor.validate(&r.name).map_err(|_| {
                        invalid("known history violates the level range or its numeric domain")
                    })?;
                    if lower == upper {
                        continue;
                    }
                    let mut points = Vec::new();
                    let mut previous = None;
                    for (t, path) in routing.storage_shape[i].iter().enumerate() {
                        for (fraction, correction) in path {
                            let time = if *fraction == 0. {
                                mesh.grid[t]
                            } else if *fraction == 1. {
                                mesh.grid[t + 1]
                            } else {
                                mesh.grid[t] + fraction * (mesh.grid[t + 1] - mesh.grid[t])
                            };
                            if time < start.max(w[0])
                                || time > end.min(w[1])
                                || time == start
                                || previous == Some(time)
                            {
                                continue;
                            }
                            points.push(StoragePoint {
                                interval: t,
                                fraction: *fraction,
                                correction: correction.clone(),
                            });
                            previous = Some(time);
                        }
                    }
                    bands.push(LevelBand {
                        limit: index,
                        start: w[0],
                        reservoir: i,
                        max_change,
                        cells: mesh.grid.partition_point(|&t| t < start.max(w[0]))
                            ..mesh.grid.partition_point(|&t| t < end.min(w[1])),
                        floor,
                        points,
                        known_levels,
                    });
                }
            }
        }
        Ok(Self { bands })
    }
    pub fn residual(
        &self,
        case: &ScheduleCase,
        storage: &[Vec<f64>],
        columns: &[f64],
        seen: &mut Breaches,
    ) -> f64 {
        self.bands
            .iter()
            .map(|band| {
                let r = &case.system.reservoirs[band.reservoir];
                let mut low = f64::INFINITY;
                let mut high = f64::NEG_INFINITY;
                for level in band
                    .known_levels
                    .iter()
                    .copied()
                    .chain(band.points.iter().map(|p| {
                        r.level
                            .trial_level(p.volume(&storage[band.reservoir], columns))
                    }))
                {
                    if !level.is_finite() {
                        return f64::INFINITY;
                    }
                    low = low.min(level);
                    high = high.max(level);
                }
                let excess = (high - low - band.max_change).max(0.);
                seen.note(
                    Subject::Limit(band.limit),
                    band.start,
                    excess,
                    excess / HEAD,
                )
            })
            .fold(0., f64::max)
    }

    /// Maximum level-range residual and the extremal times of violated windows.
    pub(crate) fn path_residual(
        &self,
        case: &ScheduleCase,
        paths: &[crate::river::StoragePath],
        events: &mut Vec<(usize, f64)>,
        seen: &mut Breaches,
    ) -> f64 {
        let mut residual = 0_f64;
        for band in &self.bands {
            let curve = &case.system.reservoirs[band.reservoir].level;
            let mut low = (
                None,
                band.known_levels
                    .iter()
                    .copied()
                    .fold(f64::INFINITY, f64::min),
            );
            let mut high = (
                None,
                band.known_levels
                    .iter()
                    .copied()
                    .fold(f64::NEG_INFINITY, f64::max),
            );
            for cell in &paths[band.reservoir].cells[band.cells.clone()] {
                let a = curve.trial_level(cell.minimum.1);
                let b = curve.trial_level(cell.maximum.1);
                if !a.is_finite() || !b.is_finite() {
                    return f64::INFINITY;
                }
                if a < low.1 {
                    low = (Some(cell.minimum.0), a);
                }
                if b > high.1 {
                    high = (Some(cell.maximum.0), b);
                }
            }
            let excess = (high.1 - low.1 - band.max_change).max(0.);
            let subject = Subject::Limit(band.limit);
            let excess = seen.note(subject, band.start, excess, excess / HEAD);
            if excess > PHYSICAL {
                events.extend(
                    [low.0, high.0]
                        .into_iter()
                        .flatten()
                        .map(|t| (band.reservoir, t)),
                );
            }
            residual = residual.max(excess);
        }
        residual
    }
}
impl StoragePoint {
    pub fn volume(&self, storage: &[f64], columns: &[f64]) -> f64 {
        let t = self.interval;
        storage[t] * (1. - self.fraction)
            + storage[t + 1] * self.fraction
            + self.correction.value(columns)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{HydroSystem, Limit, Measure, Quantity, Reservoir, StorageCurve};
    #[test]
    fn level_windows_check_intermediate_storage_after_hydraulic_refinement() {
        let reservoir = Reservoir {
            inflow: Default::default(),
            name: "Pool".into(),
            storage: Bounds::new(0., 1e6),
            initial_storage: 5e5,
            water_value: 0.,
            history: Default::default(),
            level: StorageCurve::Polynomial {
                reference_volume: 0.,
                elevation: 0.,
                slope: 1e-4,
                curvature: 0.,
            },
        };
        let mut c = ScheduleCase::new(
            HydroSystem {
                reservoirs: vec![reservoir],
                ..Default::default()
            },
            vec![0., 1.],
            vec![0.],
        );
        c.limits.push(
            Limit::new("range", Quantity::level("Pool"))
                .measure(Measure::Range)
                .between(0., 1.)
                .max(5.),
        );
        let topology = c.topology().unwrap();
        let operating = crate::operation::data::OperatingData::new(&c, &topology).unwrap();
        let mesh =
            crate::numerics::time_grid::TimeDiscretization::new(&c.grid, &[0., 0.5, 1.]).unwrap();
        let routing = Routing::new(&c, &topology, &operating, &mesh, c.transport_substeps).unwrap();
        let layout =
            crate::model::time_layout::HydraulicLayout::common(&c, &topology, &mesh).unwrap();
        let equations = LevelEquations::new(&c, &operating.limits, &routing, &layout).unwrap();
        let residual = |storage| equations.residual(&c, &[storage], &[], &mut Breaches::ignored());
        assert!(residual(vec![5e5, 6e5, 5e5]) > 0.);
        assert_eq!(residual(vec![5e5, 5e5, 5e5]), 0.);
    }
}
