//! What the checks of a schedule find outside its limits, for a report.
//!
//! A check returns how far a quantity lies outside its range, relative to its
//! scale, and the greatest of these decides whether a schedule is feasible.
//! The same check states the object, time and distance to [`Breaches`]. A
//! search does not ask for them, and only a report of one schedule gives them
//! names, in `schedule::violations`.

use super::limits::{Machine, Part};
use crate::{Bounds, numerics::accuracy::PHYSICAL};

/// What a limit, range or physical law concerns. Objects are given by index.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Subject {
    /// Volume of a reservoir, m³.
    Volume(usize),
    /// Head at a node, m.
    Level(usize),
    /// Flow, m³/s.
    Flow(Part),
    /// Power, MW.
    Power(Machine),
    /// Changes of flow and power per hour.
    FlowRate(Machine),
    PowerRate(Machine),
    /// Net head of a unit, m.
    NetHead(usize),
    /// Hydraulic efficiency of a unit.
    Efficiency(usize),
    /// Opening of a gate that is not one of its positions.
    Opening(usize),
    /// Prescribed states.
    Running(Machine),
    Flowing(usize),
    /// Least times that a state is kept.
    Switching(Machine),
    RiverSwitching(usize),
    /// Units that must not run together.
    Exclusion(usize),
    /// Plants that stand still after a gate closes.
    ClosureWait(usize),
    /// A limit of the case.
    Limit(usize),
    /// Allocation of a reserve group, MW.
    Reserve(usize),
    /// Activation of the reserves of a machine: power in MW, or flow in m³/s.
    ReservePower(Machine),
    ReserveFlow(Machine),
    /// What the machines of a plant lack to deliver its reserves, as a share.
    ReserveResponse(usize),
    /// Hours for which a unit can deliver its reserves, as MWh.
    ReserveEnergy(usize),
    /// Conservation of water at a node and in a river, m³/s.
    NodeBalance(usize),
    RiverBalance(usize),
    /// Withdrawal that is not held as commanded, m³/s.
    Withdrawal(usize),
    /// Law of a tunnel: loss of head in m, or free fall in m³/s.
    TunnelLoss(usize),
    TunnelFall(usize),
}

/// A quantity outside its range at one time.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Breach {
    pub subject: Subject,
    /// Hours. Just before the end of an interval if the range is that of the
    /// interval, because the next one can have another.
    pub time: f64,
    /// The quantity itself, if the check states one.
    pub value: Option<f64>,
    /// Distance from the range, negative below it.
    pub amount: f64,
    /// Distance relative to the scale of the quantity.
    pub relative: f64,
}

/// Collects breaches if a report asks for them.
pub(crate) struct Breaches(Option<Vec<Breach>>);

impl Breaches {
    /// For a search, which needs only the size of the greatest.
    pub fn ignored() -> Self {
        Self(None)
    }
    pub fn collected() -> Self {
        Self(Some(Vec::new()))
    }
    pub fn into_vec(self) -> Vec<Breach> {
        self.0.unwrap_or_default()
    }
    /// Distance of `value` from `range`, relative to `scale`.
    pub fn outside(
        &mut self,
        subject: Subject,
        time: f64,
        value: f64,
        range: Bounds,
        scale: f64,
    ) -> f64 {
        let relative = range.excess(value, scale);
        self.found(subject, time, Some(value), range.distance(value), relative)
    }
    /// A rule that is broken, whatever the distance of `value` from `range`.
    pub fn broken(&mut self, subject: Subject, time: f64, value: f64, range: Bounds) {
        let amount = range.distance(value);
        self.found(subject, time, Some(value), amount, f64::INFINITY);
    }
    /// A distance that a check has measured, without the value itself.
    pub fn note(&mut self, subject: Subject, time: f64, amount: f64, relative: f64) -> f64 {
        self.found(subject, time, None, amount, relative)
    }
    /// Keep a breach if it exceeds the tolerance, and return `relative`.
    pub fn found(
        &mut self,
        subject: Subject,
        time: f64,
        value: Option<f64>,
        amount: f64,
        relative: f64,
    ) -> f64 {
        if relative > PHYSICAL
            && let Some(found) = &mut self.0
        {
            found.push(Breach {
                subject,
                time,
                value,
                amount,
                relative,
            });
        }
        relative
    }
}
