//! Nonlinear hydropower scheduling.
//!
//! Physical inputs use metres, cubic metres, cubic metres per second, hours,
//! megawatts and currency per megawatt-hour. Optimization variables are scaled
//! internally; returned schedules use the input units.

mod deadline;
mod economics;
mod terminal;
pub use terminal::{
    BindingCut, PriceSlice, StorageCoefficient, TerminalIncome, TerminalValueGroup, WaterValueCut,
};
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
pub use hydraulics::passage::{Element, Friction, Passage, Section};
pub use hydraulics::turbine::{
    DischargeInterpolation, Extrapolation, TurbineOptions, TurbineTable,
};
pub use model::time_layout::ScheduleTime;
pub use model::{
    Boundary, Bounds, CommitmentExclusion, Efficiency, HydroSystem, Junction, Plant, Reservoir,
    River, ScheduleCase, StorageCurve, TailraceLoss, Tunnel, TunnelMouth, Unit, UnitMode,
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
pub use river::laws::{GateRating, LevelFlowCurve, ReferenceLevel, RiverLaw};
pub use river::operation::{ArrivalPolicy, RiverOperation};
pub use river::transport::{DelayCurve, RiverTransport, TimeSide};
pub use river::wave::RiverWave;
pub use schedule::refinement::{TimeAccuracy, TimeIntegrationError};
pub use schedule::solution::{Controls, HeadGuess, Schedule, Validation};
pub use schedule::{
    BoundedOutcome, BoundedReport, BoundedTimings, InflowValues, SchedulingProblem, SearchEvent,
    SearchStep, SolveReport, Trial,
};

use serde::{Deserialize, Serialize};

/// Why a call failed. `Input` and `Model` indicate invalid data or an
/// inconsistent formulation; the others report how a solve ended.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// The case or options are invalid.
    #[error("invalid input: {0}")]
    Input(String),
    /// The prepared optimization model is inconsistent.
    #[error("nonlinear model: {0}")]
    Model(String),
    /// An external solver library (SCIP, PIQP) failed or returned an
    /// inconsistent result.
    #[error("solver: {0}")]
    Solver(String),
    /// A function, derivative or factorization was singular or not finite,
    /// or a local Newton iteration did not converge.
    #[error("numerical failure: {0}")]
    Numerical(String),
    /// A search ended without a candidate that passed verification.
    #[error("no solution: {0}")]
    NoSolution(String),
    /// A verified schedule was found, but its bound is not tight enough.
    /// The gap is `(upper_bound - verified) / max(1, |verified|)`.
    #[error(
        "case objective gap {gap} exceeds requested {requested} (verified {verified}, upper bound {upper_bound})"
    )]
    GapNotReached {
        gap: f64,
        requested: f64,
        verified: f64,
        upper_bound: f64,
    },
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

impl Error {
    /// A failed attempt that a search may recover from by trying other
    /// controls, a finer grid or a previous schedule. Invalid input, model
    /// errors and hydraulic step failures are not included.
    pub(crate) fn failed_attempt(&self) -> bool {
        matches!(
            self,
            Self::Solver(_) | Self::Numerical(_) | Self::NoSolution(_) | Self::TimeLimit
        )
    }

    /// A failed attempt, or a hydraulic step that did not converge on the
    /// current grid.
    pub(crate) fn failed_replay(&self) -> bool {
        self.failed_attempt() || matches!(self, Self::HydraulicStep { .. })
    }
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
            tolerance: numerics::accuracy::EQUATION,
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
