//! Physical controls, returned trajectories, and time-axis conversions.

use crate::numerics::time_grid::map_rows;
use crate::{Error, PreparedProblem, ScheduleCase, numerics::time_grid::TimeDiscretization};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Schedule {
    /// Union of the hydraulic observation times (hours). Individual physical
    /// rows use the native partitions recorded in `time`.
    pub grid: Vec<f64>,
    pub time: crate::ScheduleTime,
    /// Original decision times, hours; controls remain held on these intervals.
    pub operating_grid: Vec<f64>,
    /// Reservoir by native node-grid vertex, m³.
    pub storage: Vec<Vec<f64>>,
    /// Unit by native discharge cell, m³/s.
    pub unit_flow: Vec<Vec<f64>>,
    /// Unit by plant pressure-overlap cell, MW.
    pub unit_power: Vec<Vec<f64>>,
    /// Net working head or pumping lift, unit by plant pressure-overlap cell, m.
    /// An idle generating unit can have negative head if its declared range permits it.
    pub unit_head: Vec<Vec<f64>>,
    pub plant_flow: Vec<Vec<f64>>,
    pub plant_power: Vec<Vec<f64>>,
    pub tunnel_flow: Vec<Vec<f64>>,
    pub tunnel_opening: Vec<Vec<f64>>,
    pub gate_adjustment_cost: f64,
    /// Water that each river draws from its source reservoir, m³/s, by river and
    /// hydraulic cell. Water from tunnels, plants and natural inflow comes on top.
    pub river_withdrawal: Vec<Vec<f64>>,
    pub river_release: Vec<Vec<f64>>,
    /// Downstream arrival volume, m³, by reach and receiving time cell.
    pub river_arrival_volume: Vec<Vec<f64>>,
    /// Water in transit, m³, by reach and receiving time vertex.
    pub river_storage: Vec<Vec<f64>>,
    /// Node by native pressure cell, mean head in metres.
    pub head: Vec<Vec<f64>>,
    pub commitment: Vec<Vec<bool>>,
    /// Outcome of each limit of the case, in input order. Limits that hold at
    /// every moment, and those on states, report no windows.
    pub limits: Vec<crate::LimitOutcome>,
    #[serde(default)]
    pub reserves: Option<crate::ReserveSchedule>,
    /// Absolute terminal income and active cuts, by input group.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub terminal_income: Vec<crate::TerminalIncome>,
    pub objective: f64,
    /// How the nonlinear dispatch stopped; `None` for pure reconstruction.
    pub solver_status: Option<crate::SolverStatus>,
    pub iterations: usize,
    /// Physical and operating errors on the time steps of this schedule.
    pub validation: Validation,
    /// What finer steps showed. `None` if these controls were not replayed.
    pub replay: Option<crate::Replay>,
}

impl Schedule {
    pub(crate) fn check_grid(&self, case: &ScheduleCase) -> Result<(), crate::Error> {
        if self.operating_grid == case.grid {
            return Ok(());
        }
        let message = "schedule operating grid does not match the case";
        Err(crate::Error::Input(message.into()))
    }

    /// Whether the schedule keeps every limit, on its own steps and on finer
    /// ones, and the finer steps change it by no more than the accuracy. This reads
    /// `validation` and `replay`; verify a schedule again after changing it.
    pub fn is_verified(&self) -> bool {
        self.validation.feasible && self.replay.as_ref().is_some_and(|r| r.passed())
    }
    /// Production minus pumping consumption, MW, in control-interval order.
    pub fn net_power(&self, case: &ScheduleCase) -> Result<Vec<f64>, crate::Error> {
        self.time.validate_schedule(self)?;
        self.check_grid(case)?;
        if self.unit_power.len() != case.system.units.len() {
            return Err(crate::Error::Input(
                "unit power axes do not match the case".into(),
            ));
        }
        let power = map_rows(&self.unit_power, |g, row| {
            crate::numerics::time_grid::TimeDiscretization::new(
                &case.grid,
                self.time.unit_power(g),
            )?
            .mean_row(row, 0.)
        })?;
        Ok((0..case.intervals())
            .map(|t| {
                case.system
                    .units
                    .iter()
                    .enumerate()
                    .map(|(g, u)| u.mode.power_sign() * power[g][t])
                    .sum()
            })
            .collect())
    }
}

/// A schedule for which [`Schedule::is_verified`] holds. It can be read like
/// any schedule, but not changed.
#[derive(Clone, Debug, Serialize)]
pub struct VerifiedSchedule(Schedule);

impl VerifiedSchedule {
    /// Gives a schedule that is not verified back.
    #[allow(clippy::result_large_err)]
    pub(crate) fn new(schedule: Schedule) -> Result<Self, Schedule> {
        if schedule.is_verified() {
            Ok(Self(schedule))
        } else {
            Err(schedule)
        }
    }

    pub fn into_inner(self) -> Schedule {
        self.0
    }
}

impl std::ops::Deref for VerifiedSchedule {
    type Target = Schedule;
    fn deref(&self) -> &Schedule {
        &self.0
    }
}

/// Errors of a schedule on one choice of time steps.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct Validation {
    /// Whether the controls reproduce the schedule within every limit.
    pub feasible: bool,
    /// Maximum unadjusted water-balance error, m³/s.
    pub water_balance: f64,
    /// Maximum pressure-law error, metres.
    pub pressure_balance: f64,
    /// Maximum bound violation divided by the quantity's scale.
    pub operating_limits: f64,
}

impl Validation {
    /// Include the scaled excess over another limit.
    pub(crate) fn include_excess(&mut self, excess: f64, tolerance: f64) {
        self.operating_limits = self.operating_limits.max(excess);
        self.feasible &= excess <= tolerance;
    }
}
impl Validation {
    /// Record how far a quantity lies outside its limits, relative to its scale.
    pub(crate) fn limit(&mut self, excess: f64) {
        self.operating_limits = self.operating_limits.max(excess);
    }
    /// Record a rule that a schedule keeps or breaks.
    pub(crate) fn require(&mut self, kept: bool) {
        self.limit(if kept { 0. } else { f64::INFINITY });
    }
    /// Record an error of a pressure law, metres.
    pub(crate) fn pressure(&mut self, error: f64) {
        self.pressure_balance = self.pressure_balance.max(magnitude(error));
    }
    /// Record an error of a water balance, m³/s.
    pub(crate) fn balance(&mut self, error: f64) {
        self.water_balance = self.water_balance.max(magnitude(error));
    }
}

/// Size of an equation error. An undefined one is infinite, since `f64::max`
/// would ignore it.
pub(super) fn magnitude(error: f64) -> f64 {
    if error.is_finite() {
        error.abs()
    } else {
        f64::INFINITY
    }
}

/// Initial interval-mean node heads, metres, on an explicit time grid.
/// Reservoir and boundary heads are calculated from their physical data.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HeadGuess {
    pub grid: Vec<f64>,
    pub head: Vec<Vec<f64>>,
}
impl HeadGuess {
    pub(crate) fn validate(&self, p: &PreparedProblem<'_>) -> Result<(), Error> {
        crate::numerics::time_grid::check_grid(&self.grid)?;
        if self.grid.first() != p.case().grid.first()
            || self.grid.last() != p.case().grid.last()
            || self.head.len() != p.data.topology.nodes.len()
            || self
                .head
                .iter()
                .any(|row| row.len() + 1 != self.grid.len() || row.iter().any(|h| !h.is_finite()))
        {
            return Err(Error::Input(
                "head guesses must span the horizon with finite node-by-interval values".into(),
            ));
        }
        Ok(())
    }
    pub(crate) fn mean_head(&self, node: usize, begin: f64, end: f64) -> f64 {
        let first = self.grid.partition_point(|&t| t <= begin).saturating_sub(1);
        (first..self.grid.len() - 1)
            .take_while(|&k| self.grid[k] < end)
            .map(|k| {
                self.head[node][k]
                    * ((self.grid[k + 1].min(end) - self.grid[k].max(begin)) / (end - begin))
            })
            .sum()
    }
}

/// Physical controls and numerical starting values, with objects as rows and
/// operating intervals as columns.
/// Adjustable unit discharge is in m³/s. For a running fixed-speed pump its
/// discharge entry is only an initial guess; the characteristic determines flow.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Controls {
    /// Optional time-dependent head guesses, metres; None uses the hydraulic
    /// initialization. Only junction entries are used. These choose a pressure
    /// solution when the equations leave it undetermined, and never replace a
    /// pressure or conservation equation.
    #[serde(default)]
    pub head_guess: Option<HeadGuess>,
    /// Reserved MW, held on the operating grid. Omit for zero allocations.
    #[serde(default)]
    pub reserve_capacity: Option<crate::ReserveCapacity>,
    pub commitment: Vec<Vec<bool>>,
    pub unit_flow: Vec<Vec<f64>>,
    /// Water that each river draws from its source reservoir, m³/s, by river and
    /// operating interval. Water from tunnels, plants and natural inflow comes on
    /// top. The entry has no effect for a river that starts at a river junction.
    pub river_withdrawal: Vec<Vec<f64>>,
    /// Opening of the gate of each tunnel, 1 without a gate.
    pub tunnel_opening: Vec<Vec<f64>>,
}

impl Schedule {
    /// Copy physical controls and head guesses for independent reconstruction.
    /// The guesses preserve an optimized pressure allocation between machines
    /// when discharges alone do not determine the intermediate pressure.
    pub fn controls(&self) -> Result<Controls, Error> {
        self.time.validate_schedule(self)?;
        let report = TimeDiscretization::new(&self.operating_grid, &self.grid)?;
        let mesh = |grid: &[f64]| TimeDiscretization::new(&self.operating_grid, grid);
        fn held<T: Copy + PartialEq>(
            mesh: &TimeDiscretization,
            row: &[T],
        ) -> Result<Vec<T>, Error> {
            if row.len() != mesh.dt.len() {
                return Err(Error::Input(
                    "control data must match its physical time partition".into(),
                ));
            }
            let controls: Vec<_> = mesh.cells.iter().map(|cells| row[cells.start]).collect();
            if mesh.hold_row(&controls)? != row {
                return Err(Error::Input(
                    "commands must be held over operating intervals".into(),
                ));
            }
            Ok(controls)
        }
        if self.commitment.len() != self.unit_flow.len()
            || (self.tunnel_opening.iter().flatten()).any(|v| !v.is_finite())
        {
            return Err(Error::Input("invalid schedule control arrays".into()));
        }
        Ok(Controls {
            reserve_capacity: self.reserves.as_ref().map(|r| r.capacity.clone()),
            head_guess: Some(HeadGuess {
                grid: self.grid.clone(),
                head: map_rows(&self.head, |n, row| {
                    mesh(self.time.node(n))?.project_rates(row, &report)
                })?,
            }),
            commitment: map_rows(&self.commitment, |g, row| {
                held(&mesh(self.time.unit_flow(g))?, row)
            })?,
            unit_flow: map_rows(&self.unit_flow, |g, row| {
                mesh(self.time.unit_flow(g))?.mean_row(row, 0.)
            })?,
            river_withdrawal: map_rows(&self.river_withdrawal, |r, row| {
                // The hydraulic solution can add rounding errors to the command.
                let mesh = mesh(self.time.river_withdrawal(r))?;
                held(&mesh, row).or_else(|_| mesh.mean_row(row, 0.))
            })?,
            tunnel_opening: map_rows(&self.tunnel_opening, |e, row| {
                held(&mesh(self.time.tunnel(e))?, row)
            })?,
        })
    }
}

impl Controls {
    /// Hold existing decisions and reserve offers on a finer operating grid.
    pub fn on_grid(&self, original: &[f64], refined: &[f64]) -> Result<Self, Error> {
        let mesh = crate::numerics::time_grid::TimeDiscretization::new(original, refined)?;
        let mut controls = Self {
            head_guess: self.head_guess.clone(),
            reserve_capacity: self.reserve_capacity.clone(),
            commitment: mesh.hold(&self.commitment)?,
            unit_flow: mesh.hold(&self.unit_flow)?,
            river_withdrawal: mesh.hold(&self.river_withdrawal)?,
            tunnel_opening: mesh.hold(&self.tunnel_opening)?,
        };
        if let Some(capacity) = &mut controls.reserve_capacity {
            for group in capacity.up.iter_mut().chain(&mut capacity.down) {
                *group = mesh.hold(group)?;
            }
        }
        Ok(controls)
    }

    /// The same decisions for the objects and intervals of another case, with
    /// times mapped by `t_to = t_from + shift` (`shift = origin_from - origin_to`).
    /// After the last interval of `from`, its decisions are held; objects absent
    /// from `from` receive default idle controls. Reserve offers and the head
    /// guess are left out.
    pub fn for_case(
        &self,
        from: &ScheduleCase,
        to: &ScheduleCase,
        shift: f64,
    ) -> Result<Self, Error> {
        if !shift.is_finite() {
            return Err(Error::Input("time shift must be finite".into()));
        }
        crate::numerics::time_grid::check_grid(&from.grid)?;
        crate::numerics::time_grid::check_grid(&to.grid)?;
        let old_intervals = from.intervals();
        let new_intervals = to.intervals();
        let (a, b) = (&from.system, &to.system);
        if self.commitment.len() != a.units.len()
            || self.unit_flow.len() != a.units.len()
            || self.river_withdrawal.len() != a.rivers.len()
            || self.tunnel_opening.len() != a.tunnels.len()
        {
            return Err(Error::Input(
                "starting controls do not match the earlier case".into(),
            ));
        }
        let columns: Vec<usize> = (to.grid[..new_intervals].iter())
            .map(|t| {
                let k = from.grid.partition_point(|e| e + shift <= *t + 1e-9);
                k.saturating_sub(1).min(old_intervals - 1)
            })
            .collect();
        let mut matched = false;
        let total = b.units.len() + b.rivers.len() + b.tunnels.len();
        macro_rules! rows {
            ($field:ident, $objects:ident, $default:expr) => {
                (b.$objects.iter())
                    .map(|object| {
                        let Some(row) = a.$objects.iter().position(|x| x.name == object.name)
                        else {
                            return Ok(vec![$default; new_intervals]);
                        };
                        matched = true;
                        let source = self
                            .$field
                            .get(row)
                            .filter(|r| r.len() == old_intervals)
                            .ok_or_else(|| {
                                Error::Input(
                                    "starting controls do not match the earlier case".into(),
                                )
                            })?;
                        Ok(columns.iter().map(|&k| source[k]).collect())
                    })
                    .collect::<Result<_, Error>>()?
            };
        }
        let commitment = rows!(commitment, units, false);
        let unit_flow = rows!(unit_flow, units, 0.);
        let river_withdrawal = rows!(river_withdrawal, rivers, 0.);
        let tunnel_opening = rows!(tunnel_opening, tunnels, 1.);
        if total > 0 && !matched {
            return Err(Error::Input(
                "the starting schedule shares no units, rivers or tunnels with this case".into(),
            ));
        }
        Ok(Self {
            head_guess: None,
            reserve_capacity: None,
            commitment,
            unit_flow,
            river_withdrawal,
            tunnel_opening,
        })
    }

    pub(crate) fn validate_shape(&self, p: &PreparedProblem<'_>) -> Result<(), Error> {
        let s = &p.case().system;
        let nt = p.case().intervals();
        if self.commitment.len() != s.units.len()
            || self.commitment.iter().any(|r| r.len() != nt)
            || [
                (&self.unit_flow, s.units.len()),
                (&self.river_withdrawal, s.rivers.len()),
                (&self.tunnel_opening, s.tunnels.len()),
            ]
            .iter()
            .any(|(a, n)| {
                a.len() != *n
                    || a.iter()
                        .any(|r| r.len() != nt || r.iter().any(|x| !x.is_finite()))
            })
        {
            return Err(Error::Input(
                "control arrays must have the case's object and interval axes and finite values"
                    .into(),
            ));
        }
        if let Some(guess) = &self.head_guess {
            guess.validate(p)?;
        }
        p.data
            .reserves
            .capacity(p.case(), self.reserve_capacity.as_ref())?;
        for (g, row) in self.unit_flow.iter().enumerate() {
            for (t, &q) in row.iter().enumerate() {
                if q < 0. || (!self.commitment[g][t] && q != 0.) {
                    return Err(Error::Input(
                        "unit discharges must be nonnegative and zero when stopped".into(),
                    ));
                }
            }
        }
        if self.river_withdrawal.iter().flatten().any(|&q| q < 0.) {
            return Err(Error::Input("withdrawals must be nonnegative".into()));
        }
        Ok(())
    }

    pub(crate) fn validate(&self, p: &PreparedProblem<'_>) -> Result<(), Error> {
        self.validate_shape(p)?;
        for (e, row) in self.tunnel_opening.iter().enumerate() {
            for (t, a) in row.iter().enumerate() {
                if p.data.operating.tunnels[e][t].position_of(*a).is_none() {
                    return Err(Error::Input(
                        "tunnel opening is not an allowed position in this interval".into(),
                    ));
                }
            }
        }
        Ok(())
    }

    /// Project controls onto the case's allowed unit states, flow ranges,
    /// withdrawal bounds and gate positions for warm starting. Returns `None`
    /// if the shape does not match or an interval admits no gate position.
    pub(crate) fn adapt(&self, p: &PreparedProblem<'_>) -> Option<Self> {
        self.validate_shape(p).ok()?;
        let operating = &p.data.operating;
        let mut commitment = self.commitment.clone();
        let mut unit_flow = self.unit_flow.clone();
        for (g, (on_row, flow_row)) in commitment.iter_mut().zip(&mut unit_flow).enumerate() {
            for (t, (on, q)) in on_row.iter_mut().zip(flow_row).enumerate() {
                let limits = &operating.units[g][t];
                if let Some(forced) = limits.forced {
                    *on = forced;
                }
                *q = if *on {
                    q.clamp(limits.flow.min, limits.flow.max)
                } else {
                    0.
                };
            }
        }
        let river_withdrawal = self
            .river_withdrawal
            .iter()
            .enumerate()
            .map(|(r, row)| {
                row.iter()
                    .enumerate()
                    .map(|(t, &q)| q.clamp(0., operating.greatest_withdrawal(r, t)))
                    .collect()
            })
            .collect();
        let tunnel_opening = self
            .tunnel_opening
            .iter()
            .enumerate()
            .map(|(e, row)| {
                row.iter()
                    .enumerate()
                    .map(|(t, &a)| operating.tunnels[e][t].nearest_opening(a))
                    .collect::<Option<Vec<_>>>()
            })
            .collect::<Option<Vec<_>>>()?;
        let mut reserve_capacity = self.reserve_capacity.clone();
        if let Some(capacity) = &mut reserve_capacity {
            for (k, group) in p.data.reserves.groups.iter().enumerate() {
                for rows in [&mut capacity.up, &mut capacity.down] {
                    let Some(members) = rows.get_mut(k) else {
                        continue;
                    };
                    for (&g, row) in group.units.iter().zip(members.iter_mut()) {
                        for (t, value) in row.iter_mut().enumerate() {
                            if !commitment[g][t] {
                                *value = 0.;
                            }
                        }
                    }
                }
            }
        }
        Some(Self {
            head_guess: self.head_guess.clone(),
            reserve_capacity,
            commitment,
            unit_flow,
            river_withdrawal,
            tunnel_opening,
        })
    }
}
