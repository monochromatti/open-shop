//! Names for what a schedule breaks.
//!
//! The checks of a schedule report objects by index (`operation::breaches`).
//! Here each of them gets the name of the limit that states the broken range,
//! or of the object and its quantity where the range is its own:
//!
//! ```text
//!   Lake.storage     volume outside `Reservoir::storage`, m³
//!   Summer level     a limit of the case with this name, in its own unit
//! ```

use super::{UnverifiedSchedule, trajectory::OperatingValues, validation::validate};
use crate::{
    Bounds, Controls, Error, Measure, PreparedProblem, Schedule, TimeAccuracy,
    deadline::Deadline,
    model::Node,
    numerics::accuracy::PHYSICAL,
    operation::{
        breaches::{Breach, Breaches, Subject},
        limit_equations::LimitValues,
        limits::{Machine, Measured, Part, ResolvedLimit, State, Stored, intersect},
    },
};
use serde::Serialize;
use std::fmt;

/// Relative rounding of a distance, also from a level to a volume and back.
const ROUNDING: f64 = 1e-3;

/// Something that lies outside its range or limit, where it does so the most.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Violation {
    /// Name of the limit, or of an object and its quantity: `Lake.storage`.
    pub name: String,
    /// Hour at which it is farthest outside.
    pub time: f64,
    /// Hour at which it is first broken. What breaks first can be the cause of
    /// the others: an empty reservoir also spoils the head and the power.
    pub since: f64,
    /// How far above the limit, or below if negative, in `unit`.
    pub amount: f64,
    /// Empty for a state, a count or a share.
    pub unit: &'static str,
    /// `amount` relative to the scale of the quantity, by which violations
    /// compare. It is infinite for a broken rule, such as a prescribed state.
    pub relative: f64,
}

impl fmt::Display for Violation {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let Self { name, amount, .. } = self;
        let size = amount.abs();
        if !self.relative.is_finite() || !size.is_finite() {
            write!(f, "{name} is not kept")?;
        } else {
            // Four significant digits.
            let digits = (3. - size.log10().floor()).clamp(0., 9.) as usize;
            let side = if *amount < 0. { "below" } else { "above" };
            let space = if self.unit.is_empty() { "" } else { " " };
            write!(
                f,
                "{name} is {size:.digits$}{space}{} {side} its limit",
                self.unit
            )?;
        }
        write!(f, " at hour {}", hour(self.time))
    }
}

/// Without the digits of a crossing time that nobody reads.
pub(super) fn hour(time: f64) -> f64 {
    (time * 1e4).round() / 1e4
}

impl PreparedProblem<'_> {
    /// What the schedule breaks on its own time steps, or if nothing, on finer
    /// ones, the worst first.
    pub(crate) fn violations(&self, schedule: &Schedule) -> Result<Vec<Violation>, Error> {
        let own = self.violations_on_steps(schedule)?;
        if !own.is_empty() || schedule.is_verified() {
            return Ok(own);
        }
        let (finer, _) = self.validate_replay(schedule, &TimeAccuracy::default())?;
        self.violations_on_steps(&finer)
    }

    pub(super) fn unverified(&self, schedule: Schedule) -> UnverifiedSchedule {
        UnverifiedSchedule {
            violations: self.violations(&schedule).unwrap_or_default(),
            schedule,
        }
    }

    pub(super) fn violations_on_steps(&self, schedule: &Schedule) -> Result<Vec<Violation>, Error> {
        if schedule.time == self.time {
            return self.name_breaches(schedule);
        }
        self.on_time(&schedule.time, Deadline::default())?
            .name_breaches(schedule)
    }

    /// Repeat every check of a schedule on the time steps of this problem.
    fn name_breaches(&self, schedule: &Schedule) -> Result<Vec<Violation>, Error> {
        self.check_objects(schedule)?;
        let mut seen = Breaches::collected();
        let controls = self.held_controls(schedule)?;
        let columns = self.routing.physical_columns(schedule);
        let values = OperatingValues::new(schedule)?;
        validate(self, schedule, &values, PHYSICAL, &mut seen);
        let capacity = controls.reserve_capacity.as_ref();
        (self.data.reserves).assess(self, schedule, capacity, &mut seen)?;
        let limited = LimitValues {
            columns: &columns,
            power: &values.unit_power,
            storage: &values.storage,
            commitment: &controls.commitment,
        };
        let plants = &self.data.topology.plants;
        (self.limits).assess(self.case(), &limited, plants, &mut seen);
        self.moment_excess(schedule, Deadline::default(), &mut seen)?;

        let mut violations: Vec<Violation> = Vec::new();
        for named in (seen.into_vec().iter()).flat_map(|b| self.name_breach(b, &controls)) {
            let Some(known) = violations.iter_mut().find(|v| v.name == named.name) else {
                violations.push(named);
                continue;
            };
            let since = known.since.min(named.since);
            if named.relative > known.relative {
                *known = named;
            }
            known.since = since;
        }
        violations.sort_by(|a, b| b.relative.total_cmp(&a.relative));
        Ok(violations)
    }

    /// The limits of the case that state the broken range, and the object if its
    /// own range is left too or if these do not account for the whole distance.
    fn name_breach(&self, breach: &Breach, controls: &Controls) -> Vec<Violation> {
        let (object, unit) = self.object_name(breach.subject);
        // Each with the share of the breach that it accounts for.
        let mut found = Vec::new();
        if let Some(value) = breach.value {
            for limit in self.data.operating.limits.iter() {
                if let Some((amount, whole)) = self.beyond(limit, breach, value, controls) {
                    found.push((limit.input.name.clone(), amount, limit.unit(), whole));
                }
            }
            if let Some(own) = self.own_range(breach.subject) {
                found.push((object.clone(), own.distance(value), unit, breach.amount));
            }
        }
        let mut found: Vec<_> = (found.into_iter())
            .map(|(name, amount, unit, whole)| {
                let share = if amount == whole { 1. } else { amount / whole };
                (name, amount, unit, share.abs())
            })
            // Another check finds what lies farther away.
            .filter(|(.., share)| *share <= 1. + ROUNDING)
            .collect();
        if !found.iter().any(|(.., share)| *share >= 1. - ROUNDING) {
            found.push((object, breach.amount, unit, 1.));
        }
        let end_of_interval = |t: &&f64| **t == breach.time.next_up();
        let time = self.case().grid.iter().find(end_of_interval);
        let time = *time.unwrap_or(&breach.time);
        (found.into_iter())
            .map(|(name, amount, unit, share)| Violation {
                name,
                time,
                since: time,
                amount,
                unit,
                relative: breach.relative * share,
            })
            .filter(|v| v.relative > PHYSICAL)
            .collect()
    }

    /// How far a value lies outside a limit on its range, in the unit of the
    /// limit, and the whole breach in this unit.
    fn beyond(
        &self,
        limit: &ResolvedLimit,
        breach: &Breach,
        value: f64,
        controls: &Controls,
    ) -> Option<(f64, f64)> {
        // The check of the outputs names rates and prescribed means.
        if limit.narrows() != Some(breach.subject)
            || limit.input.measure != Measure::Value
            || limit.prescribes_mean()
        {
            return None;
        }
        if let Some(State::Running(machine)) = limit.when {
            let t = self.layout.operating.cell_at(breach.time);
            let units = machine.units(&self.data.topology.plants);
            if !units.iter().any(|&g| controls.commitment[g][t]) {
                return None;
            }
        }
        let mut range = limit.bounds(breach.time);
        if let Subject::Volume(_) = breach.subject {
            // Between two intervals the limits on both sides apply.
            range = intersect(range, limit.bounds(breach.time.next_down()));
        }
        if let Measured::Stored(Stored::Level(r)) = limit.measured {
            let level = |volume| self.case().system.reservoirs[r].level.trial_level(volume);
            let whole = level(value) - level(value - breach.amount);
            return Some((range.distance(level(value)), whole));
        }
        Some((range.distance(value), breach.amount))
    }

    /// Range that the object itself states, whatever the limits.
    fn own_range(&self, subject: Subject) -> Option<Bounds> {
        let system = &self.case().system;
        match subject {
            Subject::Volume(r) => Some(system.reservoirs[r].storage),
            Subject::Flow(Part::Machine(Machine::Unit(g))) => Some(system.units[g].flow),
            Subject::Flow(Part::Tunnel(e)) => {
                let capacity = system.tunnels[e].capacity;
                Some(Bounds::new(-capacity, capacity))
            }
            Subject::Flow(Part::River(r)) => Some(Bounds::new(0., system.rivers[r].capacity)),
            Subject::Power(Machine::Unit(g)) => Some(system.units[g].power),
            _ => None,
        }
    }

    /// The object and its quantity, and the unit.
    fn object_name(&self, subject: Subject) -> (String, &'static str) {
        let s = &self.case().system;
        let machine = |m: Machine| match m {
            Machine::Unit(g) => &s.units[g].name,
            Machine::Plant(p) => &s.plants[p].name,
        };
        let node = |n: usize| match self.data.topology.nodes.node(n) {
            Node::Reservoir(r) => s.reservoirs[r].name.as_str(),
            Node::Junction(j) => &self.data.topology.junctions[j],
            Node::Boundary(b) => &s.boundaries[b].name,
        };
        let part = |p: Part| match p {
            Part::Machine(m) => machine(m),
            Part::Tunnel(e) => &s.tunnels[e].name,
            Part::River(r) => &s.rivers[r].name,
        };
        let tunnel = |e: usize| &s.tunnels[e].name;
        match subject {
            Subject::Volume(r) => (format!("{}.storage", s.reservoirs[r].name), "m³"),
            Subject::Level(n) => (format!("{}.level", node(n)), "m"),
            Subject::Flow(p) => (format!("{}.flow", part(p)), "m³/s"),
            Subject::Power(m) => (format!("{}.power", machine(m)), "MW"),
            Subject::NetHead(g) => (format!("{}.head", s.units[g].name), "m"),
            Subject::Efficiency(g) => (format!("{}.efficiency", s.units[g].name), ""),
            Subject::Opening(e) => (format!("{}.opening", tunnel(e)), ""),
            Subject::Running(m) => (format!("{}.running", machine(m)), ""),
            Subject::Flowing(r) => (format!("{}.running", s.rivers[r].name), ""),
            Subject::Switching(m) => (format!("{}.switching", machine(m)), ""),
            Subject::RiverSwitching(r) => (format!("{}.switching", s.rivers[r].name), ""),
            Subject::Exclusion(k) => (s.commitment_exclusions[k].name.clone(), ""),
            Subject::ClosureWait(k) => {
                let tunnels = s.closure_waits[k].tunnels.join(", ");
                (format!("wait after closing {tunnels}"), "")
            }
            Subject::Limit(i) => {
                let limit = &self.data.operating.limits[i];
                (limit.input.name.clone(), limit.unit())
            }
            Subject::Reserve(k) => (
                format!("{}.reserve", self.case().reserve_groups[k].name),
                "MW",
            ),
            Subject::ReservePower(m) => (format!("{}.reserve.power", machine(m)), "MW"),
            Subject::ReserveFlow(m) => (format!("{}.reserve.flow", machine(m)), "m³/s"),
            Subject::ReserveEnergy(g) => (format!("{}.reserve.energy", s.units[g].name), "MWh"),
            Subject::ReserveResponse(p) => (format!("{}.reserve", s.plants[p].name), ""),
            Subject::NodeBalance(n) => (format!("{}.water_balance", node(n)), "m³/s"),
            Subject::RiverBalance(r) => (format!("{}.water_balance", s.rivers[r].name), "m³/s"),
            Subject::Withdrawal(r) => (format!("{}.withdrawal", s.rivers[r].name), "m³/s"),
            Subject::TunnelLoss(e) => (format!("{}.head_loss", tunnel(e)), "m"),
            Subject::TunnelFall(e) => (format!("{}.free_fall", tunnel(e)), "m³/s"),
        }
    }
}
