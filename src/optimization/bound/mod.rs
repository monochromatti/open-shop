//! Upper bounds `U ≥ f(x)` on the objective of every feasible schedule `x`
//! on the declared hydraulic grid and transport quadrature.
//!
//! ```text
//! 1. relaxation   linear master (water balance, routing, commitment)
//!                 + power per discharge over reachable heads   (master.rs)
//!                 + priced target levels and economics          (relaxation.rs)
//!                 + least flows that whole units meet           (minimums.rs)
//! 2. dual bound   with a verified value v: price the rows with PIQP
//!                 multipliers and evaluate the support function  (dual.rs);
//!                 stop if (U − v) / max(1, |v|) meets the target
//!                 the prices also limit the volumes that a better schedule
//!                 can reach, and the relaxation is built again on these
//!                 (dual.rs)
//! 3. plan search  the relaxation with energy conserved through the pressure
//!                 network (energy.rs), gate positions (gates.rs) and planes
//!                 around the discharge of passages (passages.rs); branch
//!                 on decisions and reservoir volumes, and value each complete
//!                 plan by nonlinear dispatch                     (search.rs);
//!                 from a schedule, stations first improve it in turns
//!                                                              (dispatcher.rs);
//!                 completion.rs finds first plans near the relaxation,
//!                 with the tunnel laws near a simulation        (linearized.rs)
//!                 and what contradictions teach                 (decisions.rs)
//! 4. bound only   without dispatch, add pressure envelopes and the coupled
//!                 hydraulics (hydraulics.rs) and let SCIP branch spatially
//!                 on the resulting MINLP
//! ```
//!
//! `U` is the smallest bound found. Every row is valid for all feasible
//! schedules, so `U` holds whatever stage the time limit interrupts.

mod completion;
mod curves;
mod cuts;
mod decisions;
mod dispatcher;
mod dual;
mod energy;
mod gates;
mod hydraulics;
mod linearized;
mod master;
mod minimums;
mod model;
mod passages;
mod program;
mod ranges;
mod relaxation;
mod search;
mod spill;
mod surface;

pub(crate) use master::Candidate;

pub(crate) use relaxation::StorageDomains;

use crate::{Bounds, Error, Schedule, VerifiedSchedule, numerics::accuracy::INCOME};
use serde::{Deserialize, Serialize};

/// A cold search needs a complete set of control decisions. A bound-only
/// request can discard the primal solution, including any gate decisions.
pub(crate) enum Search<'a> {
    /// No verified incumbent yet; may carry a warm-start candidate to dispatch
    /// in parallel with the relaxation.
    Cold(Option<Box<Candidate>>),
    Improve(&'a VerifiedSchedule, BoundScope),
    /// Any feasible schedule on its own steps.
    Bound(&'a Schedule, BoundScope),
    /// Optional second pass on the same case grid, with its existing upper bound.
    Tighten(&'a VerifiedSchedule, f64),
}

/// On/off state by unit and operating interval.
type Commitment = Vec<Vec<bool>>;

impl Search<'_> {
    /// The schedule to compare with.
    fn plan(&self) -> Option<&Schedule> {
        match *self {
            Search::Cold(_) => None,
            Search::Tighten(plan, _) | Search::Improve(plan, _) => Some(plan),
            Search::Bound(plan, _) => Some(plan),
        }
    }

    /// The objective to beat.
    pub(crate) fn value(&self) -> Option<f64> {
        self.plan().map(|plan| plan.objective)
    }

    /// The commitment to hold fixed when the bound is restricted to the
    /// schedule's unit commitment.
    fn fixed_commitment(&self) -> Result<Option<Commitment>, Error> {
        let fixed = BoundScope::ScheduleUnitCommitment;
        match *self {
            Search::Improve(_, scope) | Search::Bound(_, scope) if scope == fixed => {
                let controls = self.plan().map(Schedule::controls).transpose()?;
                Ok(controls.map(|c| c.commitment))
            }
            _ => Ok(None),
        }
    }
}

pub(crate) fn relative_gap(upper: f64, value: f64) -> f64 {
    (upper - value) / value.abs().max(1.)
}

/// Whether a bound is as close to a verified objective as requested.
pub(crate) fn gap_reached(
    upper: f64,
    value: f64,
    target: crate::numerics::accuracy::GapTarget,
) -> bool {
    relative_gap(upper, value) <= target.relative || upper - value <= target.absolute
}

/// Scope of the objective bound. Case-level prescriptions apply in either scope.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BoundScope {
    #[default]
    Case,
    ScheduleUnitCommitment,
}

/// An upper bound on the income of every schedule on the time steps of the problem,
/// which are those of the case unless [`crate::Problem::with_steps_of`] made it.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ObjectiveBound {
    pub scope: BoundScope,
    /// Income of the schedule on its own time steps.
    pub objective: f64,
    /// Numerical upper bound for the time steps of the problem. A schedule that
    /// needs finer steps can earn more.
    pub upper_bound: f64,
    /// Bound from the coupled nonlinear model, when the solver returned one.
    #[serde(default)]
    pub coupled_upper_bound: Option<f64>,
    /// None if the controls miss a limit on the time steps of the problem that
    /// finer steps resolve. The bound does not concern such a schedule.
    pub gap: Option<Gap>,
}

/// How far a schedule can be from the best one on the time steps of the problem.
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
pub struct Gap {
    /// Income of the controls on the time steps of the problem. It differs from
    /// that of the schedule by the error of these steps.
    pub objective: f64,
    /// The upper bound less that income.
    pub absolute: f64,
    /// Absolute gap divided by the size of that income, or by 1 if larger.
    pub relative: f64,
}

pub(crate) struct Relaxation {
    pub(crate) upper_bound: f64,
    pub(crate) coupled_upper_bound: Option<f64>,
    /// From a search that stopped at its first schedule.
    pub(crate) known: Option<Known>,
}

/// What the relaxation proves about schedules better than a verified one.
pub(crate) struct Known {
    /// Volumes by reservoir and hydraulic vertex that they can reach, m³.
    volumes: Vec<Vec<Bounds>>,
    upper_bound: f64,
}

impl ObjectiveBound {
    /// Compare `schedule` with the bound of `model`. Replay accepts limits
    /// exceeded by `PHYSICAL`, so a verified income can pass the bound for
    /// exact limits by `INCOME`. A larger excess on the same time steps means an
    /// invalid bound.
    pub(crate) fn new(
        model: &crate::PreparedProblem,
        schedule: &Schedule,
        scope: BoundScope,
        relaxation: &Relaxation,
    ) -> Result<Self, Error> {
        let mut upper_bound = relaxation.upper_bound;
        if !upper_bound.is_finite() {
            return Err(Error::NoSolution("no finite upper bound".into()));
        }
        let same_steps = model.reconstruct(&schedule.controls()?).ok();
        let value = same_steps
            .filter(|s| s.validation.feasible)
            .map(|s| s.objective);
        if let Some(value) = value {
            let accuracy = INCOME * (1e-3 * model.income_unit() + upper_bound.abs());
            if value - upper_bound > accuracy {
                return Err(Error::Numerical(format!(
                    "the numerical upper bound {upper_bound} is below the reconstructed objective {value}"
                )));
            }
            upper_bound = upper_bound.max(value);
        }
        Ok(Self {
            scope,
            objective: schedule.objective,
            upper_bound,
            coupled_upper_bound: relaxation.coupled_upper_bound,
            gap: value.map(|value| Gap {
                objective: value,
                absolute: upper_bound - value,
                relative: relative_gap(upper_bound, value),
            }),
        })
    }
}
