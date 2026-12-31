//! Upper bounds on the income of the case, and the models they come from.
//!
//! A verified schedule narrows a model to schedules that earn more than its
//! income `v`. A bound `u` of the narrowed model says nothing about the others,
//! but these earn at most `v`. The case is therefore bounded by `max(u, v)`, also
//! if the schedule needs finer steps than those of the case, or if the narrowed
//! model has no solution.

use super::dual::Priced;
use crate::Bounds;
use crate::numerics::accuracy::PHYSICAL;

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
pub(super) struct Objective {
    /// Currency per unit of the objective.
    pub unit: f64,
    /// Income `v` of the schedule whose betters the model is narrowed to.
    pub exceeds: Option<f64>,
}

impl Objective {
    /// The bound on the case that follows from one on the objective, which is −∞
    /// without a solution. `None` if that is not finite.
    pub fn bound(&self, value: f64) -> Option<UpperBound> {
        let income = value * self.unit;
        let case = self.exceeds.map_or(income, |v| income.max(v));
        case.is_finite().then_some(UpperBound(case))
    }

    /// The same for the dual bound of a solver, raised by the error of replay.
    pub fn dual_bound(&self, value: f64) -> Option<UpperBound> {
        self.bound(value + margin(value * self.unit) / self.unit)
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
