//! Physical controls, returned trajectories, and time-axis conversions.

use crate::{Error, PreparedProblem, ScheduleCase, numerics::time_grid::TimeDiscretization};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Schedule {
    /// Union of the hydraulic observation times (hours). Individual physical
    /// rows use the native partitions recorded in `time`.
    pub grid: Vec<f64>,
    pub time: crate::ScheduleTime,
    /// Transport subdivisions per junction cell or reservoir operating interval.
    pub transport_substeps: usize,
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
    /// River by hydraulic cell. Withdrawal excludes local river inflow/outfalls.
    pub river_withdrawal: Vec<Vec<f64>>,
    /// Reservoir outlet gate fraction, river by hydraulic cell; zero for signed channels and river junctions.
    pub river_opening: Vec<Vec<f64>>,
    pub river_release: Vec<Vec<f64>>,
    /// Downstream arrival volume, m³, by reach and receiving time cell.
    pub river_arrival_volume: Vec<Vec<f64>>,
    /// Water in transit, m³, by reach and receiving time vertex.
    pub river_storage: Vec<Vec<f64>>,
    /// Node by native pressure cell, mean head in metres.
    pub head: Vec<Vec<f64>>,
    pub commitment: Vec<Vec<bool>>,
    /// Named flow requirement by control interval, m³/s.
    pub observed_flow: Vec<Vec<f64>>,
    /// Previously counted water plus integrated observations, m³, at vertices.
    pub observed_volume: Vec<Vec<f64>>,
    /// Minimal deviations from the declared operating targets, in physical units.
    pub soft_slacks: Vec<crate::SoftSlack>,
    /// Total target-deviation cost, already subtracted from the objective.
    pub soft_penalty_cost: f64,
    /// Missing release volume, m³, by river and original operating interval.
    /// Only priced minimum releases are included here.
    pub release_shortfall_volume: Vec<Vec<f64>>,
    /// Shortfall cost subtracted from the objective.
    pub release_penalty_cost: f64,
    #[serde(default)]
    pub reserves: Option<crate::ReserveSchedule>,
    /// Absolute terminal income and active cuts, by input group.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub terminal_income: Vec<crate::TerminalIncome>,
    pub objective: f64,
    /// How the nonlinear dispatch stopped; `None` for pure reconstruction.
    pub solver_status: Option<crate::SolverStatus>,
    pub iterations: usize,
    pub validation: Validation,
    /// Independent finer-grid differences for an optimized schedule. None means
    /// that time convergence has not been checked for these controls and states.
    pub time_error: Option<crate::TimeIntegrationError>,
}

impl Schedule {
    /// Production minus pumping consumption, MW, in control-interval order.
    pub fn net_power(&self, case: &ScheduleCase) -> Result<Vec<f64>, crate::Error> {
        self.time.validate_schedule(self)?;
        if self.operating_grid != case.grid {
            return Err(crate::Error::Input(
                "schedule operating grid does not match the case".into(),
            ));
        }
        if self.unit_power.len() != case.system.units.len() {
            return Err(crate::Error::Input(
                "unit power axes do not match the case".into(),
            ));
        }
        let power = self
            .unit_power
            .iter()
            .enumerate()
            .map(|(g, row)| {
                crate::numerics::time_grid::TimeDiscretization::new(
                    &case.grid,
                    self.time.unit_power(g),
                )?
                .mean_row(row, 0.)
            })
            .collect::<Result<Vec<_>, _>>()?;
        Ok((0..case.prices.len())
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

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct Validation {
    pub feasible: bool,
    /// Maximum unadjusted water-balance error, m³/s.
    pub water_balance: f64,
    /// Maximum pressure-law error, metres.
    pub pressure_balance: f64,
    /// Maximum bound violation divided by the quantity's scale.
    pub operating_limits: f64,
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
        let system = &p.case().system;
        let nodes = system.reservoirs.len() + system.junctions.len() + system.boundaries.len();
        if self.grid.first() != p.case().grid.first()
            || self.grid.last() != p.case().grid.last()
            || self.head.len() != nodes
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
#[derive(Clone, Debug, Serialize, Deserialize)]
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
    pub river_opening: Vec<Vec<f64>>,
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
            || self
                .river_opening
                .iter()
                .chain(&self.tunnel_opening)
                .flatten()
                .any(|v| !v.is_finite())
        {
            return Err(Error::Input("invalid schedule control arrays".into()));
        }
        Ok(Controls {
            reserve_capacity: self.reserves.as_ref().map(|r| r.capacity.clone()),
            head_guess: Some(HeadGuess {
                grid: self.grid.clone(),
                head: self
                    .head
                    .iter()
                    .enumerate()
                    .map(|(n, row)| mesh(self.time.node(n))?.project_rates(row, &report))
                    .collect::<Result<Vec<_>, _>>()?,
            }),
            commitment: self
                .commitment
                .iter()
                .enumerate()
                .map(|(g, row)| held(&mesh(self.time.unit_flow(g))?, row))
                .collect::<Result<Vec<_>, _>>()?,
            unit_flow: self
                .unit_flow
                .iter()
                .enumerate()
                .map(|(g, row)| mesh(self.time.unit_flow(g))?.mean_row(row, 0.))
                .collect::<Result<Vec<_>, _>>()?,
            river_opening: self
                .river_opening
                .iter()
                .enumerate()
                .map(|(e, row)| held(&mesh(self.time.river_withdrawal(e))?, row))
                .collect::<Result<Vec<_>, _>>()?,
            tunnel_opening: self
                .tunnel_opening
                .iter()
                .enumerate()
                .map(|(e, row)| held(&mesh(self.time.tunnel(e))?, row))
                .collect::<Result<Vec<_>, _>>()?,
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
            river_opening: mesh.hold(&self.river_opening)?,
            tunnel_opening: mesh.hold(&self.tunnel_opening)?,
        };
        if let Some(capacity) = &mut controls.reserve_capacity {
            for group in capacity.up.iter_mut().chain(&mut capacity.down) {
                *group = mesh.hold(group)?;
            }
        }
        Ok(controls)
    }

    pub(crate) fn validate(&self, p: &PreparedProblem<'_>) -> Result<(), Error> {
        let s = &p.case().system;
        let nt = p.case().prices.len();
        if self.commitment.len() != s.units.len()
            || self.commitment.iter().any(|r| r.len() != nt)
            || [
                (&self.unit_flow, s.units.len()),
                (&self.river_opening, s.rivers.len()),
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
        for (g, row) in self.unit_flow.iter().enumerate() {
            for (t, &q) in row.iter().enumerate() {
                if q < 0. || (!self.commitment[g][t] && q != 0.) {
                    return Err(Error::Input(
                        "unit discharges must be nonnegative and zero when stopped".into(),
                    ));
                }
            }
        }
        if self
            .river_opening
            .iter()
            .flatten()
            .any(|a| !(0. ..=1.).contains(a))
        {
            return Err(Error::Input("river gate openings must be in [0,1]".into()));
        }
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
}
