//! Nonlinear hydropower scheduling.
//!
//! Physical inputs use metres, cubic metres, cubic metres per second, hours,
//! megawatts and currency per megawatt-hour. Optimization variables are scaled
//! internally; returned schedules use the input units.

mod commitment;
mod constitutive;
mod curve;
mod deadline;
mod dispatch;
mod economics;
mod flow_requirements;
mod gate_interlocks;
mod global_curves;
mod global_hydraulics;
mod global_relaxation;
mod head_limits;
mod hydraulics;
mod level_windows;
mod machine;
mod model;
mod native_ipopt;
mod nlp;
mod objective_bound;
mod operating_data;
mod operating_equations;
mod operating_points;
mod operation;
mod physics;
mod planning_state;
mod reserves;
mod restart;
mod river;
mod river_history;
mod river_laws;
mod river_operation;
mod river_transport;
mod schedule;
mod soft_constraints;
mod time_discretization;
mod time_integration;
mod trajectory;
mod turbine;

pub use curve::TableCurve;
pub use economics::{ObjectiveComponents, energy_conversion_factor, volume_water_value};
pub use flow_requirements::{FlowRequirement, PeriodRamp, RollingRamp, VolumeWindow};
pub use gate_interlocks::{ClosureWait, TunnelInterlock};
pub use hydraulics::{Controls, HeadGuess};
pub use level_windows::{LevelWindow, StorageHistory};
pub use machine::PumpCharacteristic;
pub use model::{
    Boundary, Bounds, CommitmentExclusion, Efficiency, HydroSystem, Junction, Plant, Reservoir,
    River, ScheduleCase, StorageCurve, Tunnel, Unit, UnitMode,
};
pub use objective_bound::{BoundScope, BoundedSchedule, ObjectiveBound};
pub use operating_data::{Attribute, Object, OperationalSeries, ReservoirOperation};
pub use operation::{PlantOperation, RampRates, UnitOperation};
pub use reserves::{ReserveCapacity, ReserveGroup, ReserveQualification, ReserveSchedule};
pub use river_history::{MinimumArrival, RiverReleaseHistory};
pub use river_laws::{LevelFlowCurve, ReferenceLevel, RiverLaw};
pub use river_operation::{ArrivalPolicy, RiverOperation};
pub use river_transport::{DelayCurve, RiverTransport, TimeSide};
pub use schedule::SchedulingProblem;
pub use soft_constraints::{
    PenaltyLimit, PenaltyOrigin, PenaltySettings, ReleasePenalty, ReservePenalty, SoftConstraint,
    SoftSlack, SoftTarget, TargetPenalty,
};
pub use time_discretization::ScheduleTime;
pub use time_integration::{TimeAccuracy, TimeIntegrationError};
pub use trajectory::{Schedule, Validation};
pub use turbine::{DischargeInterpolation, Extrapolation, TurbineOptions, TurbineTable};

use serde::{Deserialize, Serialize};

#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("invalid input: {0}")]
    Input(String),
    #[error("nonlinear model: {0}")]
    Model(String),
    #[error("solver: {0}")]
    Solver(String),
    /// An implicit hydraulic time step did not converge. The local pressure
    /// component can be refined without changing the operating controls.
    #[error("hydraulic time step [{start}, {end}] in component {component}: {message}")]
    HydraulicStep {
        component: usize,
        start: f64,
        end: f64,
        message: String,
    },
}

impl From<oximo::ModelError> for Error {
    fn from(error: oximo::ModelError) -> Self {
        Self::Model(error.to_string())
    }
}

/// Shared time and accuracy limits. Time is wall-clock seconds.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields, default)]
pub struct SolveOptions {
    /// Wall-clock solve allowance in seconds, including hydraulic replay.
    /// Numerical work checks the deadline at points where it can stop safely.
    pub time_limit: f64,
    pub max_iterations: i32,
    pub tolerance: f64,
    pub time_accuracy: TimeAccuracy,
}

impl Default for SolveOptions {
    fn default() -> Self {
        Self {
            time_limit: 60.0,
            max_iterations: 1000,
            tolerance: 1e-8,
            time_accuracy: TimeAccuracy::default(),
        }
    }
}

impl SolveOptions {
    fn validate(&self) -> Result<(), Error> {
        self.time_accuracy.validate()?;
        if !self.time_limit.is_finite()
            || self.time_limit <= 0.0
            || std::time::Duration::try_from_secs_f64(self.time_limit).is_err()
            || !self.tolerance.is_finite()
            || self.tolerance <= 0.0
            || self.max_iterations < 0
        {
            return Err(Error::Input(
                "positive finite time and tolerance, and a nonnegative iteration limit, required"
                    .into(),
            ));
        }
        Ok(())
    }
}
