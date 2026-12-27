//! Upper bounds `U ≥ f(x)` on the objective of every feasible schedule `x`
//! on the declared hydraulic grid and transport quadrature.
//!
//! ```text
//! 1. relaxation   linear master (water balance, routing, commitment)
//!                 + power per discharge over reachable heads   (master.rs)
//!                 + priced target levels and economics          (relaxation.rs)
//! 2. dual bound   with a verified value v: price the rows with PIQP
//!                 multipliers and evaluate the support function  (dual.rs);
//!                 stop if (U − v) / max(1, |v|) meets the target
//!                 the prices also limit the volumes that a better schedule
//!                 can reach, and the relaxation is built again on these
//!                 (volumes.rs)
//! 3. plan search  the relaxation with energy conserved through the pressure
//!                 network (energy.rs), gate positions (gates.rs) and planes
//!                 around the discharge of passages (passages.rs); branch
//!                 on decisions and reservoir volumes, and value each complete
//!                 plan by nonlinear dispatch                     (search.rs);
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
mod model;
mod passages;
mod program;
mod ranges;
mod relaxation;
mod search;
mod spill;
mod surface;
mod volumes;

pub(crate) use master::Candidate;

pub(crate) use relaxation::StorageDomains;

use crate::{Error, Schedule, numerics::accuracy::INCOME};
use serde::{Deserialize, Serialize};

/// A cold search needs a complete set of control decisions. A bound-only
/// request can discard the primal solution, including any gate decisions.
pub(crate) enum Search<'a> {
    Cold,
    /// Stop at the first verified plan, whatever the bound.
    First,
    Improve(&'a Schedule, BoundScope),
    Bound(&'a Schedule, BoundScope),
    /// Optional second pass on the same case grid, with its existing upper bound.
    Tighten(&'a Schedule, f64),
}

/// On/off state by unit and operating interval.
type Commitment = Vec<Vec<bool>>;

impl Search<'_> {
    /// The verified objective to beat.
    pub(crate) fn value(&self) -> Option<f64> {
        match *self {
            Search::Cold | Search::First => None,
            Search::Tighten(plan, _) | Search::Improve(plan, _) | Search::Bound(plan, _) => {
                Some(plan.objective)
            }
        }
    }

    /// The commitment to hold fixed when the bound is restricted to the
    /// schedule's unit commitment.
    fn fixed_commitment(&self) -> Result<Option<Commitment>, Error> {
        match *self {
            Search::Improve(plan, BoundScope::ScheduleUnitCommitment)
            | Search::Bound(plan, BoundScope::ScheduleUnitCommitment) => {
                plan.controls().map(|c| Some(c.commitment))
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

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ObjectiveBound {
    pub scope: BoundScope,
    /// Time steps of the model that was bounded, in hours.
    pub hydraulic_grid: Vec<f64>,
    pub transport_substeps: usize,
    pub feasible_value: f64,
    /// Numerical upper bound for the stated interval model.
    pub upper_bound: f64,
    /// Bound from the coupled nonlinear model, when the solver returned one.
    #[serde(default)]
    pub coupled_upper_bound: Option<f64>,
    pub absolute_gap: f64,
    /// Absolute gap divided by max(1, |feasible_value|).
    pub relative_gap: f64,
}

/// The best verified schedule and a numerical upper bound. The bound can be for
/// coarser time steps if time ran out before the steps of the schedule had one.
/// See [`ObjectiveBound::covers`].
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct BoundedSchedule {
    pub schedule: Schedule,
    pub bound: ObjectiveBound,
}

pub(crate) struct Relaxation {
    pub(crate) upper_bound: f64,
    pub(crate) coupled_upper_bound: Option<f64>,
}

impl ObjectiveBound {
    /// Whether the bound was computed on the time steps of `schedule`.
    pub fn covers(&self, schedule: &Schedule) -> bool {
        self.hydraulic_grid == schedule.grid
            && self.transport_substeps == schedule.transport_substeps
    }

    /// Compare `schedule` with the bound of `model`. Replay accepts limits
    /// exceeded by `PHYSICAL`, so a verified income can pass the bound for
    /// exact limits by `INCOME`. A larger excess means an invalid bound.
    pub(crate) fn new(
        model: &crate::PreparedProblem,
        schedule: &Schedule,
        scope: BoundScope,
        relaxation: &Relaxation,
    ) -> Result<Self, Error> {
        let feasible_value = schedule.objective;
        let accuracy = INCOME * (1e-3 * model.income_unit() + relaxation.upper_bound.abs());
        let excess = feasible_value - relaxation.upper_bound;
        if !excess.is_finite() || excess > accuracy {
            return Err(Error::Numerical(format!(
                "the numerical upper bound {} is below the reconstructed objective {feasible_value}",
                relaxation.upper_bound
            )));
        }
        let upper_bound = relaxation.upper_bound.max(feasible_value);
        let absolute_gap = upper_bound - feasible_value;
        Ok(Self {
            scope,
            hydraulic_grid: model.mesh.grid.to_vec(),
            transport_substeps: model.routing.transport_substeps,
            feasible_value,
            upper_bound,
            coupled_upper_bound: relaxation.coupled_upper_bound,
            absolute_gap,
            relative_gap: relative_gap(upper_bound, feasible_value),
        })
    }
}
