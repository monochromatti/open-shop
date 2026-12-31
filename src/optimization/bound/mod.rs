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
//! 3. plan search  the relaxation with energy conserved through the pressure
//!                 network (energy.rs), gate positions (gates.rs) and planes
//!                 around the discharge of passages (passages.rs); branch
//!                 on decisions, volumes, flows and heads         (search.rs),
//!                 with closer rows on each part of the tree      (local.rs),
//!                 and value each complete plan by nonlinear dispatch;
//!                 from a schedule, stations first improve it in turns;
//!                 completion.rs finds and improves plans near the relaxation,
//!                 with the tunnel laws near a simulation        (linearized.rs)
//!                 and what contradictions teach                 (decisions.rs),
//!                 in the order of their value                   (dispatcher.rs)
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
mod local;
mod master;
mod minimums;
mod model;
mod passages;
mod program;
mod ranges;
mod relaxation;
mod scip;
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

/// Scope of the objective bound. Case-level prescriptions apply in either scope.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BoundScope {
    #[default]
    Case,
    ScheduleUnitCommitment,
}

/// An upper bound on the income of every schedule on the time steps of the case,
/// compared with a feasible one.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ObjectiveBound {
    pub scope: BoundScope,
    /// Income of the feasible schedule on its own time steps.
    pub feasible_value: f64,
    /// Income of the same controls on the time steps of the case, which the bound
    /// concerns. It differs from `feasible_value` by the error of these steps.
    /// None if the controls miss a limit there that finer steps resolve.
    pub value_on_case_steps: Option<f64>,
    /// Numerical upper bound for the stated interval model.
    pub upper_bound: f64,
    /// Bound from the coupled nonlinear model, when the solver returned one.
    #[serde(default)]
    pub coupled_upper_bound: Option<f64>,
    /// The bound less `value_on_case_steps`, or less `feasible_value` without
    /// one. Zero if finer steps raise that above the bound.
    pub absolute_gap: f64,
    /// Absolute gap divided by the size of that income, or by 1 if larger.
    pub relative_gap: f64,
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
        let same_steps = model.reconstruct(&schedule.controls()?).ok();
        let value_on_case_steps = same_steps
            .filter(|s| s.validation.feasible)
            .map(|s| s.objective);
        let accuracy = INCOME * (1e-3 * model.income_unit() + relaxation.upper_bound.abs());
        if let Some(value) = value_on_case_steps
            && (value - relaxation.upper_bound > accuracy || !relaxation.upper_bound.is_finite())
        {
            return Err(Error::Numerical(format!(
                "the numerical upper bound {} is below the reconstructed objective {value}",
                relaxation.upper_bound
            )));
        }
        let value = value_on_case_steps.unwrap_or(schedule.objective);
        let upper_bound = relaxation.upper_bound.max(value);
        Ok(Self {
            scope,
            feasible_value: schedule.objective,
            value_on_case_steps,
            upper_bound,
            coupled_upper_bound: relaxation.coupled_upper_bound,
            absolute_gap: upper_bound - value,
            relative_gap: relative_gap(upper_bound, value),
        })
    }
}
