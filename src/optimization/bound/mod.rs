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
//!                 on decisions, volumes, flows and heads         (search.rs),
//!                 with closer rows on each part of the tree      (local.rs),
//!                 and value each complete plan by nonlinear dispatch;
//!                 other threads round and complete the solutions of the
//!                 relaxation and improve the best schedule station by
//!                 station                                       (dispatcher.rs);
//!                 completion.rs finds plans near the relaxation,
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
mod income;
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

pub(crate) use dispatcher::Value;
pub(crate) use income::{Known, UpperBound};
pub(crate) use master::Candidate;

pub(crate) use relaxation::StorageDomains;

use crate::{Error, PreparedProblem, Schedule, SolveOptions, numerics::accuracy::INCOME};
use serde::{Deserialize, Serialize};

/// A cold search needs a complete set of control decisions. A bound-only
/// request can discard the primal solution, including any gate decisions.
pub(crate) enum Search<'a> {
    /// No verified incumbent yet; may carry a warm-start candidate to dispatch
    /// in parallel with the relaxation.
    Cold(Option<Box<Candidate>>),
    Improve(Compared<'a>, BoundScope),
    /// Any feasible schedule on its own steps.
    Bound(Compared<'a>, BoundScope),
    /// Optional second pass on the same case grid, with its existing upper bound.
    Tighten(Compared<'a>, UpperBound),
}

/// A schedule with its income on the steps of the case.
#[derive(Clone, Copy)]
pub(crate) struct Compared<'a> {
    pub schedule: &'a Schedule,
    /// `None` if its controls miss a limit there that finer steps resolve. The
    /// bound does not concern the schedule then.
    pub on_case: Option<f64>,
}

impl Compared<'_> {
    fn value(self) -> Value {
        Value {
            income: Some(self.schedule.objective),
            on_case: self.on_case,
        }
    }
}

impl PreparedProblem<'_> {
    pub(crate) fn compared<'a>(&self, schedule: &'a Schedule) -> Compared<'a> {
        let controls = schedule.controls();
        let same_steps = controls.and_then(|controls| self.reconstruct(&controls));
        let feasible = same_steps.ok().filter(|s| s.validation.feasible);
        Compared {
            schedule,
            on_case: feasible.map(|s| s.objective),
        }
    }
}

/// On/off state by unit and operating interval.
type Commitment = Vec<Vec<bool>>;

impl Search<'_> {
    /// The schedule to compare with.
    pub(crate) fn compared(&self) -> Option<Compared<'_>> {
        match *self {
            Search::Cold(_) => None,
            Search::Tighten(plan, _) | Search::Improve(plan, _) | Search::Bound(plan, _) => {
                Some(plan)
            }
        }
    }

    /// The commitment to hold fixed when the bound is restricted to the
    /// schedule's unit commitment.
    fn fixed_commitment(&self) -> Result<Option<Commitment>, Error> {
        let fixed = BoundScope::ScheduleUnitCommitment;
        match *self {
            Search::Improve(_, scope) | Search::Bound(_, scope) if scope == fixed => {
                let controls = self.compared().map(|c| c.schedule.controls()).transpose()?;
                Ok(controls.map(|c| c.commitment))
            }
            _ => Ok(None),
        }
    }
}

/// When a search may end.
#[derive(Clone, Copy)]
pub(crate) struct Goal {
    /// Relative gap that is small enough.
    pub gap: f64,
    /// Whether time left once every plan has its value is to tighten the bound.
    pub tighten: bool,
}

impl Goal {
    /// Come within a gap, for as long as there is time.
    pub fn within(gap: f64) -> Self {
        Self { gap, tighten: true }
    }

    /// A gap finer than the time steps can resolve is not sought unless asked.
    pub fn of(options: &SolveOptions) -> Self {
        let resolved = options.time_accuracy.relative_objective;
        Self {
            gap: options.max_relative_gap.unwrap_or(resolved),
            tighten: options.max_relative_gap.is_some(),
        }
    }

    pub fn reached(self, upper: UpperBound, income: Option<f64>) -> bool {
        income.is_some_and(|v| relative_gap(upper.income(), v) <= self.gap)
    }
}

fn relative_gap(upper: f64, value: f64) -> f64 {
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
    pub(crate) upper_bound: UpperBound,
    pub(crate) coupled_upper_bound: Option<UpperBound>,
    /// From a search that stopped at its first schedule.
    pub(crate) known: Option<Known>,
}

impl ObjectiveBound {
    /// Compare a schedule with the bound of `model`. Replay accepts limits
    /// exceeded by `PHYSICAL`, so a verified income can pass the bound for
    /// exact limits by `INCOME`. A larger excess on the same time steps means an
    /// invalid bound.
    pub(crate) fn new(
        model: &PreparedProblem,
        compared: Compared<'_>,
        scope: BoundScope,
        relaxation: &Relaxation,
    ) -> Result<Self, Error> {
        let mut upper_bound = relaxation.upper_bound.income();
        let value = compared.on_case;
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
            objective: compared.schedule.objective,
            upper_bound,
            coupled_upper_bound: relaxation.coupled_upper_bound.map(UpperBound::income),
            gap: value.map(|value| Gap {
                objective: value,
                absolute: upper_bound - value,
                relative: relative_gap(upper_bound, value),
            }),
        })
    }
}
