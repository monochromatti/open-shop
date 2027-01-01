//! Upper bounds on the income of the case, and the models they come from.
//!
//! A verified schedule narrows a model to schedules that earn more than its
//! income `v`. A bound `u` of the narrowed model says nothing about the others,
//! but these earn at most `v`. The case is therefore bounded by `max(u, v)`, also
//! if the schedule needs finer steps than those of the case, or if the narrowed
//! model has no solution.
//!
//! The bound concerns the time steps of the case. A schedule can have a higher
//! income on finer ones, so only a [`CaseIncome`] can be compared with a bound.

use super::dual::Priced;
use crate::numerics::accuracy::PHYSICAL;
use crate::{Bounds, PreparedProblem, Schedule};

/// Upper bound on the income of every schedule, in currency.
#[derive(Clone, Copy, Debug, PartialEq, PartialOrd)]
pub(crate) struct UpperBound(f64);

impl UpperBound {
    pub fn income(self) -> f64 {
        self.0
    }

    #[cfg(test)]
    pub fn stated(income: f64) -> Self {
        Self(income)
    }
}

/// Income of a schedule's controls on the time steps of the case.
#[derive(Clone, Copy, Debug, PartialEq, PartialOrd)]
pub(crate) struct CaseIncome(f64);

impl CaseIncome {
    /// `None` if the controls miss a limit on these steps that finer ones resolve.
    pub fn of(problem: &PreparedProblem, schedule: &Schedule) -> Option<Self> {
        let controls = schedule.controls().ok()?;
        let same_steps = problem.reconstruct(&controls).ok()?;
        let feasible = same_steps.validation.feasible;
        feasible.then_some(Self(same_steps.objective))
    }

    pub fn income(self) -> f64 {
        self.0
    }

    #[cfg(test)]
    pub fn stated(income: f64) -> Self {
        Self(income)
    }
}

pub(super) fn smallest(a: Option<UpperBound>, b: Option<UpperBound>) -> Option<UpperBound> {
    let bounds = a.into_iter().chain(b);
    bounds.min_by(|a, b| a.0.total_cmp(&b.0))
}

/// Error of an income whose schedule exceeds its limits by as much as replay
/// accepts.
pub(super) fn margin(income: f64) -> f64 {
    PHYSICAL * income.abs().max(1.)
}

/// What the objective of a model says about the income of the case.
#[derive(Clone, Copy)]
pub(super) struct Objective {
    /// Currency per unit of the objective.
    pub unit: f64,
    /// Income `v` of the schedule whose betters the model is narrowed to.
    pub exceeds: Option<f64>,
}

impl Objective {
    /// The bound on the case that follows from one on the objective, which is −∞
    /// without a solution. The model holds its limits exactly, so the error of
    /// replay is added. `None` if the result is not finite.
    pub fn bound(&self, value: f64) -> Option<UpperBound> {
        let income = value * self.unit;
        let better = income.is_finite().then(|| income + margin(income));
        let case = match self.exceeds {
            Some(v) if value < f64::INFINITY => Some(better.map_or(v, |u| u.max(v))),
            _ => better,
        };
        case.map(UpperBound)
    }

    /// The largest value whose [`bound`](Self::bound) is within `income`.
    pub fn reaching(&self, income: f64) -> f64 {
        (income - margin(income)) / self.unit
    }
}

/// An upper bound with the income that each column loses away from its best end.
pub(super) struct PricedBound {
    pub upper: UpperBound,
    pub columns: Vec<Priced>,
}

/// What the relaxation proves about schedules that earn more than a verified one.
pub(crate) struct Known {
    /// Income of the verified schedule.
    pub(super) income: f64,
    /// Volumes by reservoir and hydraulic vertex that better ones can reach, m³.
    pub(super) volumes: Vec<Vec<Bounds>>,
    pub(super) upper: UpperBound,
}

impl Known {
    /// Both hold for schedules that earn more than either income.
    pub fn and(mut self, other: &Self) -> Self {
        let others = other.volumes.iter().flatten();
        for (range, other) in self.volumes.iter_mut().flatten().zip(others) {
            range.min = range.min.max(other.min);
            range.max = range.max.min(other.max);
        }
        self.income = self.income.max(other.income);
        self
    }
}
