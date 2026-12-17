//! Nonlinear hydropower scheduling.
//!
//! Physical inputs use metres, cubic metres, cubic metres per second, hours,
//! megawatts and currency per megawatt-hour. Optimization variables are scaled
//! internally; returned schedules use the input units.

mod deadline;
mod economics;
mod hydraulics;
mod model;
mod numerics;
mod operation;
mod optimization;
mod reserves;
mod river;
mod schedule;

use model::prepared::PreparedProblem;

pub use economics::{ObjectiveComponents, energy_conversion_factor, volume_water_value};
pub use hydraulics::machine::PumpCharacteristic;
pub use hydraulics::turbine::{
    DischargeInterpolation, Extrapolation, TurbineOptions, TurbineTable,
};
pub use model::time_layout::ScheduleTime;
pub use model::{
    Boundary, Bounds, CommitmentExclusion, Efficiency, HydroSystem, Junction, Plant, Reservoir,
    River, ScheduleCase, StorageCurve, Tunnel, Unit, UnitMode,
};
pub use numerics::curve::TableCurve;
pub use operation::data::{Attribute, Object, OperationalSeries, ReservoirOperation};
pub use operation::flow_requirements::{FlowRequirement, PeriodRamp, RollingRamp, VolumeWindow};
pub use operation::gate_interlocks::{ClosureWait, TunnelInterlock};
pub use operation::level_windows::{LevelWindow, StorageHistory};
pub use operation::soft_constraints::{
    PenaltyLimit, PenaltyOrigin, PenaltySettings, ReleasePenalty, ReservePenalty, SoftConstraint,
    SoftSlack, SoftTarget, TargetPenalty,
};
pub use operation::{PlantOperation, RampRates, UnitOperation};
pub use optimization::bound::{BoundScope, BoundedSchedule, ObjectiveBound};
pub use optimization::nlp::SolverStatus;
pub use reserves::{ReserveCapacity, ReserveGroup, ReserveQualification, ReserveSchedule};
pub use river::history::{MinimumArrival, RiverReleaseHistory};
pub use river::laws::{LevelFlowCurve, ReferenceLevel, RiverLaw};
pub use river::operation::{ArrivalPolicy, RiverOperation};
pub use river::transport::{DelayCurve, RiverTransport, TimeSide};
pub use river::wave::RiverWave;
pub use schedule::refinement::{TimeAccuracy, TimeIntegrationError};
pub use schedule::solution::{Controls, HeadGuess, Schedule, Validation};
pub use schedule::{BoundedOutcome, BoundedReport, BoundedTimings, SchedulingProblem};

use serde::{Deserialize, Serialize};

#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("invalid input: {0}")]
    Input(String),
    #[error("nonlinear model: {0}")]
    Model(String),
    #[error("solver: {0}")]
    Solver(String),
    /// The time allowance in `SolveOptions` ran out before a result was found.
    #[error("solve time allowance expired")]
    TimeLimit,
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
