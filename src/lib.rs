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
mod future;
pub use future::{
    FutureError, FutureValue, StorageSamples,
    chain::{Outlook, Persistence},
    cuts::{SampledIncome, cuts_from_incomes},
    forecast::DayForecast,
    value_future,
};
mod hydraulics;
mod model;
mod numerics;
mod operation;
mod optimization;
#[cfg(feature = "record")]
pub mod record;
mod reserves;
mod river;
mod schedule;

use model::prepared::PreparedProblem;

pub use economics::{ObjectiveComponents, energy_conversion_factor, volume_water_value};
pub use hydraulics::gate::{Gate, Opening};
pub use hydraulics::machine::{ElectricalEfficiency, PumpCharacteristic};
pub use hydraulics::passage::{Element, Friction, Passage, ReferenceLevel, Section};
pub use hydraulics::turbine::{
    DischargeInterpolation, Extrapolation, TurbineOptions, TurbineTable,
};
pub use model::time_layout::ScheduleTime;
pub use model::{
    Boundary, Bounds, CommitmentExclusion, Efficiency, HydroSystem, Plant, Reservoir, River,
    ScheduleCase, StorageCurve, Tunnel, Unit, UnitMode,
};
pub use numerics::curve::TableCurve;
pub use operation::Switching;
pub use operation::gate_interlocks::ClosureWait;
pub use operation::history::{History, UnitHistory};
pub use operation::limit_equations::LimitOutcome;
pub use operation::limits::{Limit, LimitValue, Measure, Quantity, When, Window};
pub use operation::series::Series;
pub use optimization::bound::{BoundScope, Gap, ObjectiveBound};
pub use optimization::nlp::SolverStatus;
pub use reserves::{ReserveCapacity, ReserveGroup, ReserveQualification, ReserveSchedule};
pub use river::history::{MinimumArrival, RiverReleaseHistory};
pub use river::transport::{DelayCurve, RiverTransport, TimeSide};
pub use river::wave::RiverWave;
pub use schedule::refinement::{Replay, TimeAccuracy, TimeIntegrationError};
pub use schedule::solution::{Controls, HeadGuess, Schedule, Validation, VerifiedSchedule};
pub use schedule::{
    FailedSearch, Problem, SearchBuilder, SearchEvent, SearchLog, SearchStep, Solution, SolveError,
    Start, Trial, UnverifiedSchedule, Violation,
};

use serde::{Deserialize, Serialize};

/// Why a call failed. `Input` and `Model` indicate invalid data or an
/// inconsistent formulation; the others report how a calculation ended. A
/// search says more, with [`SolveError`].
#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// The case or options are invalid.
    #[error("invalid input: {0}")]
    Input(String),
    /// The prepared optimization model is inconsistent.
    #[error("nonlinear model: {0}")]
    Model(String),
    /// SCIP or the quadratic solver failed or returned an
    /// inconsistent result.
    #[error("solver: {0}")]
    Solver(String),
    /// A function, derivative or factorization was singular or not finite,
    /// or a local Newton iteration did not converge.
    #[error("numerical failure: {0}")]
    Numerical(String),
    /// No schedule can keep every limit of the case, on its operating grid and
    /// time steps. The relaxation allows more than the case does, and still has
    /// no solution.
    #[error("no schedule on these time steps can keep every limit: {0}")]
    Infeasible(String),
    /// A search ended without a candidate that passed verification. One may
    /// still exist.
    #[error("no solution: {0}")]
    NoSolution(String),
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
            Self::Solver(_)
                | Self::Numerical(_)
                | Self::Infeasible(_)
                | Self::NoSolution(_)
                | Self::TimeLimit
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

/// Shared time, gap and accuracy limits. Time is wall-clock seconds.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields, default)]
pub struct SolveOptions {
    /// Wall-clock solve allowance in seconds, including hydraulic replay.
    /// Numerical work checks the deadline at points where it can stop safely.
    pub time_limit: f64,
    /// Stop once a case-wide upper bound is within this relative gap of a
    /// verified schedule. When `Some`, remaining time tightens the bound. When
    /// `None`, the search uses `time_accuracy.relative_objective` and ends once
    /// every plan that could be better has a value. A search that
    /// ends outside the gap still returns its schedule, so check
    /// [`Solution::bound`].
    pub max_relative_gap: Option<f64>,
    /// Stop once the bound is within this amount, in the case currency. With both
    /// gaps, either is enough. An amount suits solves whose incomes are averaged,
    /// because the objective of a single day can be near zero.
    pub max_absolute_gap: Option<f64>,
    /// Whether the search may change unit on/off states (`Case`) or holds the
    /// starting schedule's unit commitment fixed (`ScheduleUnitCommitment`).
    pub scope: BoundScope,
    pub max_iterations: i32,
    pub tolerance: f64,
    pub time_accuracy: TimeAccuracy,
}

impl Default for SolveOptions {
    fn default() -> Self {
        Self {
            time_limit: 60.0,
            max_relative_gap: None,
            max_absolute_gap: None,
            scope: BoundScope::Case,
            max_iterations: 1000,
            tolerance: numerics::accuracy::EQUATION,
            time_accuracy: TimeAccuracy::default(),
        }
    }
}

impl SolveOptions {
    /// Without a request, a gap finer than the time steps can resolve is not sought.
    pub(crate) fn gap_target(&self) -> numerics::accuracy::GapTarget {
        let relative = match (self.max_relative_gap, self.max_absolute_gap) {
            (None, None) => self.time_accuracy.relative_objective,
            (relative, _) => relative.unwrap_or(0.),
        };
        numerics::accuracy::GapTarget {
            relative,
            absolute: self.max_absolute_gap.unwrap_or(0.),
        }
    }

    fn validate(&self) -> Result<(), Error> {
        self.time_accuracy.validate()?;
        let gaps = [self.max_relative_gap, self.max_absolute_gap];
        if (gaps.iter().flatten()).any(|gap| !gap.is_finite() || *gap < 0.0) {
            return Err(Error::Input("gaps must be finite and nonnegative".into()));
        }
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
