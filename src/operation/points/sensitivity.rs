//! Instants for the pricing of inflow. A level crossing moves in time with the
//! water, `dt = −d(C − K) / C′`, and what is observed there moves with it.
//!
//! Where a crossing coincides with an event of another pressure system, a loss
//! and a gain of water have different slopes. The rate at which another
//! reservoir fills can change there. At the time of the other event, which does
//! not move, the level of the crossing reservoir has the slope of either side.

use super::{LevelCrossing, OperatingPoint, OperatingPoints, StorageEvent};
use crate::deadline::Deadline;
use crate::{
    Bounds, Controls, Error, PreparedProblem, Schedule,
    hydraulics::{PressureSystems, machine_head},
    numerics::LinearForm,
};
use std::sync::Arc;

/// Greatest time between events that can coincide, h.
const NEARBY: f64 = 1e-3;
/// Time from an event at which the rates before and after it are taken, h.
const STEP: f64 = 1e-7;
/// Relative difference of slopes that counts as roundoff. Arrivals that spread
/// out in time also change the rate of storage a little over `STEP`.
const SMOOTH: f64 = 1e-5;

/// First variation of a pressure observation that moves with a level crossing.
/// The crossing is where `C = K`.
pub(super) struct CrossingDerivative {
    /// Index of its change `δC` among those that select slopes.
    pub change: usize,
    pub reservoir: usize,
    pub volume: f64,
    /// Rate of storage of each reservoir over that of the crossing one, as a gain
    /// of `C − K` sees it.
    pub rate_ratios: Vec<f64>,
    pub chord_offset: LinearForm,
}

/// A level with different slopes for a loss and a gain:
/// `H = H₀ + slope dV + kink min(ds, 0)`.
#[derive(Clone)]
pub(super) struct OneSidedLevel {
    pub reservoir: usize,
    /// Volume `V₀` at the instant, m³.
    pub volume: f64,
    /// Slope for a gain, m/m³.
    pub slope: f64,
    /// Slope for a loss less that for a gain, m/m³.
    pub kink: f64,
    /// Index of `s`: the change `δC` at the crossing, or that of the volume `V`
    /// where the instant itself moves with another crossing.
    pub change: usize,
    /// Volume of the knot, m³, if this reservoir is on one.
    pub knot: Option<f64>,
}

/// A schedule and its pressure at the instants.
struct Observed<'a> {
    p: &'a PreparedProblem<'a>,
    schedule: &'a Schedule,
    controls: Controls,
    columns: Vec<f64>,
    pressure: PressureSystems<'a>,
    tolerance: f64,
}

impl Observed<'_> {
    fn volume(&self, point: &OperatingPoint, r: usize) -> f64 {
        point.volume(r, &self.schedule.storage[r], &self.columns)
    }

    /// Rate of storage of reservoir `r` at a time, m³/h.
    fn storage_rate(&self, r: usize, time: f64) -> f64 {
        let (mesh, v) = (self.p.layout.node(r), &self.schedule.storage[r]);
        let t = mesh.cell_at(time);
        let (start, end) = (mesh.grid[t], mesh.grid[t + 1]);
        let paths = &self.p.routing.paths;
        (v[t + 1] - v[t]) / mesh.dt[t]
            + paths.storage_correction_rate(r, start, end, time, &self.columns)
    }

    /// Net head of each machine that runs at an instant, m, and its discharge.
    fn machines(&self, point: &OperatingPoint) -> Result<Vec<Option<(f64, f64)>>, Error> {
        let (p, pressure) = (self.p, &self.pressure);
        let (state, _) =
            point.evaluate(p, pressure, &self.controls, self.schedule, &self.columns)?;
        let j = p.mesh.interval[point.interval];
        let machine = |g: usize| {
            let runs = point.has_unit(p, g) && self.controls.commitment[g][j];
            runs.then(|| {
                (
                    machine_head(p, g, &state.head, &state.unit_flow),
                    state.unit_flow[g],
                )
            })
        };
        Ok((0..p.case().system.units.len()).map(machine).collect())
    }

    /// Whether two instants are equally close to the limits of a machine that
    /// both observe. Pricing then holds a limit at both instants if it binds at
    /// one, so the events there must count as simultaneous.
    ///
    /// Limits on the power `P(q, h)` and on the head are shares of the range `w`
    /// of the input that moves them most. There, a difference `dh` in head counts
    /// as `dh / max(w_h, w_q h / q)`.
    fn coincide(&self, a: &OperatingPoint, b: &OperatingPoint) -> Result<bool, Error> {
        let interval = |point: &OperatingPoint| self.p.mesh.interval[point.interval];
        if (a.time - b.time).abs() > NEARBY || interval(a) != interval(b) {
            return Ok(false);
        }
        let machines = self.machines(a)?.into_iter().zip(self.machines(b)?);
        let mut units = self.p.case().system.units.iter().zip(machines);
        Ok(units.any(|(unit, machines)| {
            let (Some((h, q)), Some((other, _))) = machines else {
                return false;
            };
            let width = |range: Bounds| range.max - range.min;
            let range = width(unit.head).max(width(unit.flow) * (h / q).abs());
            (h - other).abs() <= self.tolerance * range
        }))
    }

    /// An instant that moves with a level crossing. Every reservoir observed there
    /// follows `dV = δV − (V′/C′) δC`.
    fn moving_point(
        &self,
        event: &LevelCrossing<'_>,
        change: usize,
    ) -> (OperatingPoint, CrossingDerivative) {
        let (p, r) = (self.p, event.reservoir);
        let mut owners = vec![false; p.layout.components.count + 1];
        owners[p.layout.component(r)] = true;
        let point = OperatingPoint::new(
            &p.routing,
            &p.layout,
            &p.mesh,
            (event.interval, event.fraction),
            owners,
            &p.data.topology,
            p.case(),
        );
        // Replay locates the crossing on the sampled storage chord. Pressure uses
        // the actual integrated arrival wave at that time.
        let mut chord_offset = event.segment[0].1.clone().scaled(1. - event.alpha);
        chord_offset.add_scaled(&event.segment[1].1, event.alpha);
        chord_offset.add_scaled(&point.storage[r].2, -1.);
        let reservoirs = 0..p.case().system.reservoirs.len();
        let ratio = |i| self.storage_rate(i, point.time) / event.speed;
        let crossing = CrossingDerivative {
            change,
            reservoir: r,
            volume: event.volume,
            rate_ratios: reservoirs.map(ratio).collect(),
            chord_offset,
        };
        (point, crossing)
    }

    /// Rates of storage over that of the crossing reservoir, as a loss and a gain
    /// of `C − K` see them, where the filling of reservoir `i` changes at the
    /// crossing. A crossing that gets earlier sees the rate before the change, and
    /// one that gets later the rate after it.
    fn two_rates(
        &self,
        points: &[Arc<OperatingPoint>],
        point: &OperatingPoint,
        speed: f64,
        i: usize,
    ) -> Result<Option<(f64, f64)>, Error> {
        let component = self.p.layout.component(i);
        for event in points.iter().filter(|event| event.owners[component]) {
            if !self.coincide(point, event)? {
                continue;
            }
            let [before, after] =
                [-STEP, STEP].map(|dt| self.storage_rate(i, event.time + dt) / speed);
            if (after - before).abs() > SMOOTH * (after.abs() + before.abs() + 1.) {
                return Ok(Some(if speed > 0. {
                    (after, before)
                } else {
                    (before, after)
                }));
            }
        }
        Ok(None)
    }
}

impl OperatingPoints {
    /// The instants at which replay judges a schedule, with their motion in time.
    /// The tolerance is that within which pricing treats a limit as binding.
    pub fn for_sensitivity(
        &self,
        p: &PreparedProblem<'_>,
        schedule: &Schedule,
        tolerance: f64,
        deadline: Deadline,
    ) -> Result<Self, Error> {
        let observed = Observed {
            p,
            schedule,
            controls: schedule.controls()?,
            columns: p.routing.physical_columns(schedule),
            pressure: PressureSystems::new(p),
            tolerance,
        };
        let reservoirs = &p.case().system.reservoirs;
        let paths = Self::storage_paths(p, schedule, deadline)?;
        let mut still = vec![Vec::new(); p.mesh.dt.len()];
        let mut crossings = Vec::new();
        self.storage_events(p, schedule, &observed.columns, &paths, |event| {
            let (interval, fraction, reservoir) = event.location();
            let bounds = reservoirs[reservoir].storage;
            match event {
                // Replay still checks pressure at a crossing at the end of the
                // storage range. A strict crossing needs admissible volumes on both
                // sides of the knot. Roundoff at a full or empty reservoir cannot
                // define a moving event.
                StorageEvent::Crossing(event)
                    if bounds.min < event.volume && event.volume < bounds.max =>
                {
                    let (point, crossing) = observed.moving_point(&event, crossings.len());
                    crossings.push((point, crossing, event.speed));
                }
                // The level does not change at its extremum, so the motion of that
                // instant has no first-order effect.
                StorageEvent::Crossing(_) | StorageEvent::Extremum { .. } => {
                    still[interval].push((fraction, p.layout.component(reservoir)));
                }
            }
        });
        let fixed = self.with_events(p, still);
        let fixed = fixed.as_ref().unwrap_or(self).points.iter().cloned();
        let mut changes = crossings.len();
        let mut moving = Vec::new();
        for (mut point, mut crossing, speed) in crossings {
            for (i, reservoir) in reservoirs.iter().enumerate() {
                // Within its own pressure system, events must keep their order.
                let own = p.layout.component(i) == p.layout.component(crossing.reservoir);
                if own || point.storage_vertex(i) == Some(0) {
                    continue;
                }
                if let Some((loss, gain)) = observed.two_rates(&self.points, &point, speed, i)? {
                    let volume = observed.volume(&point, i);
                    let [_, slope] = reservoir.level.slopes_at(volume);
                    crossing.rate_ratios[i] = gain;
                    point.one_sided.push(OneSidedLevel {
                        reservoir: i,
                        volume,
                        slope,
                        kink: slope * (gain - loss),
                        change: crossing.change,
                        knot: None,
                    });
                }
            }
            point.crossing = Some(Arc::new(crossing));
            moving.push(Arc::new(point));
        }
        let mut points: Vec<_> = fixed.chain(moving.iter().cloned()).collect();
        for crossing_point in moving {
            let crossing = crossing_point.crossing.as_ref().unwrap();
            let (r, knot) = (crossing.reservoir, crossing.volume);
            let [below, above] = reservoirs[r].level.slopes_at(knot);
            for point in &mut points {
                let moves = point.crossing.as_ref().is_some_and(|c| c.reservoir == r);
                let own = point.storage_vertex(r).is_some();
                if moves || own || !observed.coincide(&crossing_point, point)? {
                    continue;
                }
                match point.one_sided_level(r).map(|level| level.knot) {
                    // A sill can lie at a knot of the level table.
                    Some(Some(_)) => continue,
                    Some(None) => {
                        return Err(Error::Model(
                            "a filling rate and a level slope change at once".into(),
                        ));
                    }
                    None => {}
                }
                let volume = observed.volume(point, r);
                let change = if point.crossing.is_some() {
                    changes += 1;
                    changes - 1
                } else {
                    crossing.change
                };
                Arc::make_mut(point).one_sided.push(OneSidedLevel {
                    reservoir: r,
                    volume,
                    slope: above,
                    kink: below - above,
                    change,
                    knot: Some(knot),
                });
            }
        }
        points.sort_by(|a, b| {
            a.interval
                .cmp(&b.interval)
                .then(a.fraction.total_cmp(&b.fraction))
        });
        Ok(Self {
            points,
            cuts: self.cuts.clone(),
        })
    }
}
