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

use super::{trajectory::OperatingValues, validation::validate};
use crate::{
    Bounds, Error, Measure, PreparedProblem, Schedule, TimeAccuracy,
    deadline::Deadline,
    model::Node,
    numerics::accuracy::PHYSICAL,
    operation::{
        breaches::{Breach, Breaches, Subject},
        limit_equations::LimitValues,
        limits::{FlowOrPower, Machine, Measured, Part, Place, ResolvedLimit, Stored, intersect},
    },
};
use serde::Serialize;
use std::fmt;

/// Something that lies outside its range or limit, where it does so the most.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Violation {
    /// Name of the limit, or of an object and its quantity: `Lake.storage`.
    pub name: String,
    /// Hours.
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
        let breaches = seen.into_vec();
        // A check of the span between two moments may not state the value, but
        // the checks of the moments do.
        let stated = |b: &Breach| {
            b.value.is_some()
                || !(breaches.iter()).any(|o| o.subject == b.subject && o.value.is_some())
        };
        let stated = breaches.iter().filter(|b| stated(b));
        for named in stated.flat_map(|b| self.name_breach(b)) {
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

    /// The limits of the case that the breach concerns, and the object if its
    /// own range is left too or no limit states the range.
    fn name_breach(&self, breach: &Breach) -> Vec<Violation> {
        let at_end = |t: &&f64| **t == breach.time.next_up();
        let time = self.case().grid.iter().find(at_end).unwrap_or(&breach.time);
        let time = *time;
        // Another range of the quantity counts if it is no farther away than
        // the one that the check found broken.
        let nearer = breach.amount.abs() * (1. + 1e-6);
        let mut found = Vec::new();
        let violation = |name: String, amount: f64, unit, relative: f64| Violation {
            name,
            time,
            since: time,
            amount,
            unit,
            relative,
        };
        let share = |distance: f64| {
            if distance == breach.amount {
                breach.relative
            } else {
                breach.relative * (distance / breach.amount).abs()
            }
        };
        for limit in self.data.operating.limits.iter() {
            let name = || limit.input.name.clone();
            match self.beyond(limit, breach) {
                // In another unit, so that sizes do not compare.
                Some((distance, unit))
                    if matches!(breach.subject, Subject::Volume(_)) && unit == "m" =>
                {
                    found.push(violation(name(), distance, unit, breach.relative));
                }
                Some((distance, unit)) if distance.abs() <= nearer => {
                    found.push(violation(name(), distance, unit, share(distance)));
                }
                _ => {}
            }
        }
        let own = breach.value.zip(self.own_range(breach.subject));
        let own = own.map(|(value, range)| range.distance(value));
        let (name, unit) = self.object_name(breach.subject);
        match own.filter(|d| *d != 0. && d.abs() <= nearer) {
            Some(distance) => found.push(violation(name, distance, unit, share(distance))),
            None if found.is_empty() => {
                found.push(violation(name, breach.amount, unit, breach.relative));
            }
            None => {}
        }
        found
    }

    /// How far the quantity of a breach lies outside a limit on the range of
    /// the same object, and the unit. `None` if it does not.
    fn beyond(&self, limit: &ResolvedLimit, breach: &Breach) -> Option<(f64, &'static str)> {
        // Equations of their own impose the other limits, and name them.
        let rate = matches!(breach.subject, Subject::FlowRate(_) | Subject::PowerRate(_));
        if limit.place != Place::Narrowing || (limit.input.measure == Measure::Rate) != rate {
            return None;
        }
        // At a moment between two intervals the limits on both sides apply.
        let before = breach.time.next_down();
        let range = || limit.bounds(breach.time);
        let both = || intersect(range(), limit.bounds(before));
        let (distance, unit) = match (breach.subject, &limit.measured) {
            (Subject::Volume(r), Measured::Stored(Stored::Volume(i))) if r == *i => {
                (both().distance(breach.value?), "m³")
            }
            (Subject::Volume(r), Measured::Stored(Stored::Level(i))) if r == *i => {
                let curve = &self.case().system.reservoirs[r].level;
                (both().distance(curve.trial_level(breach.value?)), "m")
            }
            (Subject::Level(n), Measured::NodeHead(m)) if n == *m => {
                (range().distance(breach.value?), "m")
            }
            (Subject::Opening(e), Measured::Opening(i)) if e == *i => {
                (range().distance(breach.value?), "")
            }
            (Subject::Running(m), Measured::Running(of)) if m == *of => {
                (range().distance(breach.value?), "")
            }
            (Subject::Flowing(r), Measured::Flowing(i)) if r == *i => {
                (range().distance(breach.value?), "")
            }
            (Subject::Flow(part), Measured::FlowOrPower(FlowOrPower::Flow { through, .. }))
                if through[..] == [part] =>
            {
                (range().distance(breach.value?), "m³/s")
            }
            (Subject::Power(machine), Measured::FlowOrPower(FlowOrPower::Power(of)))
                if of[..] == [machine] =>
            {
                (range().distance(breach.value?), "MW")
            }
            (
                Subject::FlowRate(machine),
                Measured::FlowOrPower(FlowOrPower::Flow { through, .. }),
            ) if through[..] == [Part::Machine(machine)] => {
                (range().distance(breach.value?), "m³/s per hour")
            }
            (Subject::PowerRate(machine), Measured::FlowOrPower(FlowOrPower::Power(of)))
                if of[..] == [machine] =>
            {
                (range().distance(breach.value?), "MW per hour")
            }
            _ => return None,
        };
        // A limit with a condition does not bind a stopped machine.
        let idle = limit.when.is_some() && breach.value == Some(0.);
        // A prescribed mean leaves the moments free.
        let missed = (distance - breach.amount).abs() <= 1e-6 * breach.amount.abs();
        let applies = !idle && (!limit.prescribes_mean() || missed);
        (distance != 0. && applies).then_some((distance, unit))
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
            Subject::FlowRate(m) => (format!("{}.flow.rate", machine(m)), "m³/s per hour"),
            Subject::PowerRate(m) => (format!("{}.power.rate", machine(m)), "MW per hour"),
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
