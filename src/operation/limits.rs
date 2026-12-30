//! Limits on a schedule, and prices of what exceeds them.
//!
//! Every limit has one form. A quantity `x(t)` is observed in windows of time,
//! and a measure `m` of each observation lies between two bounds:
//!
//! ```text
//!   min − s⁻ ≤ m(x; window) ≤ max + s⁺,    0 ≤ s ≤ allowance
//! ```
//!
//! Without a price the deviations `s` are zero. With a price they are charged
//! to the objective. A production target, an environmental flow, a ramp, a
//! maintenance stop and a cost of released water differ only in the quantity,
//! the measure, the window and the bounds.
//!
//! A limit without a price on one unit, plant, gate or reservoir at all times
//! narrows a range that the models use directly. [`Narrowing`] holds these.
//! Every other limit becomes linear equations in `limit_equations`.
use super::{breaches::Subject, series::Series};
use crate::{
    Bounds, Error, History, HydroSystem, ScheduleCase,
    model::{Node, Nodes, PreparedPlant, Topology},
};
use serde::{Deserialize, Deserializer, Serialize};
use std::collections::HashSet;
use std::ops::{Index, IndexMut};

/// What is limited. Objects are given by name.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum Quantity {
    /// Sum of flows, m³/s.
    Flow {
        /// Units, plants, tunnels, and rivers where water enters the reach.
        /// Tunnel flow is negative against the direction of the tunnel.
        #[serde(default)]
        through: Vec<String>,
        /// Rivers where water leaves the reach.
        #[serde(default)]
        arriving: Vec<String>,
        /// Known flow that is added.
        #[serde(default)]
        inflow: Series,
    },
    /// Sum of the power of units and plants, MW. Pumps count as positive.
    Power(Vec<String>),
    /// Water in a reservoir, m³.
    Storage(String),
    /// Level of a reservoir, or head at a junction, m.
    Level(String),
    /// Level of one reservoir or boundary above another, m.
    Head { from: String, to: String },
    /// Opening of the gate of a tunnel, from 0 to 1.
    Opening(String),
    /// Number of tunnels with an open gate, whether or not water flows.
    OpenGates(Vec<String>),
    /// 1 while a unit or plant runs, or water passes a river, and 0 otherwise.
    Running(String),
}

impl Quantity {
    /// Flow through one unit, plant, tunnel or river.
    pub fn flow(name: impl Into<String>) -> Self {
        Self::flows([name])
    }
    /// Sum of the flows through the named objects.
    pub fn flows<S: Into<String>>(names: impl IntoIterator<Item = S>) -> Self {
        Self::Flow {
            through: names.into_iter().map(Into::into).collect(),
            arriving: vec![],
            inflow: Series::default(),
        }
    }
    /// Flow out of the lower end of a river.
    pub fn arrival(river: impl Into<String>) -> Self {
        Self::Flow {
            through: vec![],
            arriving: vec![river.into()],
            inflow: Series::default(),
        }
    }
    /// Power of one unit or plant.
    pub fn power(name: impl Into<String>) -> Self {
        Self::Power(vec![name.into()])
    }
    pub fn storage(reservoir: impl Into<String>) -> Self {
        Self::Storage(reservoir.into())
    }
    pub fn level(name: impl Into<String>) -> Self {
        Self::Level(name.into())
    }
    pub fn head(from: impl Into<String>, to: impl Into<String>) -> Self {
        Self::Head {
            from: from.into(),
            to: to.into(),
        }
    }
    pub fn opening(gate: impl Into<String>) -> Self {
        Self::Opening(gate.into())
    }
    pub fn running(name: impl Into<String>) -> Self {
        Self::Running(name.into())
    }
}

/// What is taken of the quantity in a window.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Measure {
    /// The value itself, or its mean over the window.
    #[default]
    Value,
    /// Change per hour. A flow or power changes between the middles of two
    /// operating intervals, storage and level over an interval.
    Rate,
    /// Flow and power: the mean less that of the window before it. In a
    /// rolling window: the mean in the interval that follows it less the mean
    /// over the window. Storage and level: value at the end less that at the
    /// beginning of the window.
    Change,
    /// Greatest less least value in the window.
    Range,
}

/// When the quantity is observed.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Window {
    /// At every moment.
    Always,
    /// Each operating interval.
    Intervals,
    /// Each period between two consecutive times, in hours.
    Periods(Vec<f64>),
    /// The given number of hours, wherever they begin.
    Rolling(f64),
    /// One moment, in hours.
    At(f64),
}

/// A state in which a limit applies.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum When {
    /// While the named unit or plant runs.
    Running(String),
    /// At the moments when the named unit starts.
    Starting(String),
}

/// One side of a limit. JSON states one without a price as its value alone.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(from = "LimitValueInput", into = "LimitValueInput")]
pub struct LimitValue {
    /// In the unit of the quantity, or per hour for a rate. The limit begins
    /// at the first time of a course. If the value changes within a window,
    /// its mean counts, or for a range the value at the beginning. Where the
    /// value is infinite, −∞ for a minimum and ∞ for a maximum, nothing is
    /// limited, nor in any window that includes such a time. JSON writes it as
    /// `null`.
    pub value: Series,
    /// Currency per m³ of flow, MWh of power, m³ of storage or m of level that
    /// lies outside the limit. For a change, per unit of the quantity. Without
    /// a price the limit must be met.
    pub price: Option<Series>,
    /// Greatest deviation that can be bought. Without it there is none.
    pub allowance: Option<f64>,
}

#[derive(Clone, Serialize, Deserialize)]
#[serde(
    untagged,
    deny_unknown_fields,
    expecting = "a limit is a number, `times` with `values`, or a `value` with a `price` and possibly an `allowance`"
)]
enum LimitValueInput {
    Plain(Series),
    Priced {
        value: Series,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        price: Option<Series>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        allowance: Option<f64>,
    },
}
impl From<LimitValueInput> for LimitValue {
    fn from(input: LimitValueInput) -> Self {
        match input {
            LimitValueInput::Plain(value) => value.into(),
            LimitValueInput::Priced {
                value,
                price,
                allowance,
            } => Self {
                value,
                price,
                allowance,
            },
        }
    }
}
impl From<LimitValue> for LimitValueInput {
    fn from(limit: LimitValue) -> Self {
        let LimitValue {
            value,
            price,
            allowance,
        } = limit;
        if price.is_none() && allowance.is_none() {
            return Self::Plain(value);
        }
        Self::Priced {
            value,
            price,
            allowance,
        }
    }
}
impl<T: Into<Series>> From<T> for LimitValue {
    fn from(value: T) -> Self {
        Self {
            value: value.into(),
            price: None,
            allowance: None,
        }
    }
}
impl LimitValue {
    /// A limit that can be exceeded at a price.
    pub fn priced(value: impl Into<Series>, price: impl Into<Series>) -> Self {
        Self {
            value: value.into(),
            price: Some(price.into()),
            allowance: None,
        }
    }
    /// Greatest deviation that can be bought.
    pub fn within(mut self, allowance: f64) -> Self {
        self.allowance = Some(allowance);
        self
    }
}

/// A minimum from JSON, in which `null` says that nothing is limited.
fn minimum<'de, D: Deserializer<'de>>(d: D) -> Result<Option<LimitValue>, D::Error> {
    Ok(Option::deserialize(d)?.map(|side| unlimited(side, f64::NEG_INFINITY)))
}
fn maximum<'de, D: Deserializer<'de>>(d: D) -> Result<Option<LimitValue>, D::Error> {
    Ok(Option::deserialize(d)?.map(|side| unlimited(side, f64::INFINITY)))
}
fn unlimited(mut side: LimitValue, infinity: f64) -> LimitValue {
    if let Series::Steps { values, .. } = &mut side.value {
        for value in values.iter_mut().filter(|v| v.is_nan()) {
            *value = infinity;
        }
    }
    side
}

/// A side that JSON leaves out: none, or one that is always infinite.
fn limits_nothing(side: &Option<LimitValue>) -> bool {
    side.as_ref()
        .is_none_or(|side| matches!(side.value, Series::Constant(value) if value.is_infinite()))
}

/// Bounds on a measure of a quantity in windows of time. A limit without
/// bounds only reports what it observes.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Limit {
    pub name: String,
    pub quantity: Quantity,
    #[serde(default)]
    pub measure: Measure,
    /// Without a window, a storage, level or opening is observed at every
    /// moment and any other quantity in each operating interval.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub window: Option<Window>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub when: Option<When>,
    #[serde(
        default,
        deserialize_with = "minimum",
        skip_serializing_if = "limits_nothing"
    )]
    pub min: Option<LimitValue>,
    #[serde(
        default,
        deserialize_with = "maximum",
        skip_serializing_if = "limits_nothing"
    )]
    pub max: Option<LimitValue>,
    /// Flow before the start, m³/s, for windows that begin earlier. It is
    /// needed for tunnels and arrivals. Units, plants and rivers have histories
    /// of their own, which count if this one is empty.
    #[serde(default, skip_serializing_if = "History::is_empty")]
    pub history: History,
}

impl Limit {
    pub fn new(name: impl Into<String>, quantity: Quantity) -> Self {
        Self {
            name: name.into(),
            quantity,
            measure: Measure::Value,
            window: None,
            when: None,
            min: None,
            max: None,
            history: History::default(),
        }
    }
    pub fn min(mut self, value: impl Into<LimitValue>) -> Self {
        self.min = Some(value.into());
        self
    }
    pub fn max(mut self, value: impl Into<LimitValue>) -> Self {
        self.max = Some(value.into());
        self
    }
    /// Prescribe the value.
    pub fn equal(self, value: impl Into<LimitValue>) -> Self {
        let value = value.into();
        self.min(value.clone()).max(value)
    }
    pub fn measure(mut self, measure: Measure) -> Self {
        self.measure = measure;
        self
    }
    pub fn window(mut self, window: Window) -> Self {
        self.window = Some(window);
        self
    }
    /// Assess one period, in hours.
    pub fn between(self, start: f64, end: f64) -> Self {
        self.window(Window::Periods(vec![start, end]))
    }
    pub fn always(self) -> Self {
        self.window(Window::Always)
    }
    pub fn at(self, time: f64) -> Self {
        self.window(Window::At(time))
    }
    pub fn while_running(mut self, name: impl Into<String>) -> Self {
        self.when = Some(When::Running(name.into()));
        self
    }
    pub fn when_starting(mut self, unit: impl Into<String>) -> Self {
        self.when = Some(When::Starting(unit.into()));
        self
    }

    /// The window that applies.
    pub(crate) fn observed(&self) -> &Window {
        self.window
            .as_ref()
            .unwrap_or(match (&self.quantity, self.measure) {
                (
                    Quantity::Storage(_) | Quantity::Level(_) | Quantity::Opening(_),
                    Measure::Value,
                ) => &Window::Always,
                _ => &Window::Intervals,
            })
    }
    pub(crate) fn sides(&self) -> [Option<&LimitValue>; 2] {
        [self.min.as_ref(), self.max.as_ref()]
    }
    fn priced(&self) -> bool {
        self.sides().iter().flatten().any(|s| s.price.is_some())
    }
    /// Both sides state the same value.
    pub(crate) fn prescribes(&self) -> bool {
        matches!((&self.min, &self.max), (Some(a), Some(b)) if a.value == b.value)
    }
    /// Names of the units and plants whose operation the limit observes.
    pub(crate) fn names(&self) -> Vec<&str> {
        let list: &[String] = match &self.quantity {
            Quantity::Flow { through, .. } => through,
            Quantity::Power(names) => names,
            Quantity::Running(name) => std::slice::from_ref(name),
            _ => &[],
        };
        let when = self.when.iter().map(|w| match w {
            When::Running(name) | When::Starting(name) => name.as_str(),
        });
        list.iter().map(String::as_str).chain(when).collect()
    }
}

/// A unit, or a plant as a whole, by index.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) enum Machine {
    Unit(usize),
    Plant(usize),
}

impl Machine {
    pub fn units<'a>(&'a self, plants: &'a [PreparedPlant]) -> &'a [usize] {
        match self {
            Self::Unit(g) => std::slice::from_ref(g),
            Self::Plant(p) => &plants[*p].units,
        }
    }
}

/// An object that carries water, by index.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) enum Part {
    Machine(Machine),
    Tunnel(usize),
    River(usize),
}

/// The quantity with its names resolved.
#[derive(Clone, Debug)]
pub(crate) enum Measured {
    FlowOrPower(FlowOrPower),
    Stored(Stored),
    /// Head at a junction, or level at a boundary, by node.
    NodeHead(usize),
    /// Difference between the levels at two nodes.
    Head(usize, usize),
    Opening(usize),
    OpenGates(Vec<usize>),
    Running(Machine),
    /// Whether a river receives water.
    Flowing(usize),
}

/// A flow or power. It has a mean over a window.
#[derive(Clone, Debug)]
pub(crate) enum FlowOrPower {
    Flow {
        through: Vec<Part>,
        arriving: Vec<usize>,
        inflow: Series,
    },
    Power(Vec<Machine>),
}

/// Contents of a reservoir. It has a value at each moment.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Stored {
    Volume(usize),
    Level(usize),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum State {
    Running(Machine),
    Starting(usize),
}

/// The flow in one tunnel, into one river or out of it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Stream {
    Tunnel(usize),
    Entering(usize),
    Arriving(usize),
}

/// Which equations impose a limit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Place {
    /// The range or rate of one unit, plant, gate, river or reservoir.
    Narrowing,
    /// A flow at every moment.
    Moments(Stream),
    /// Range of the level of a reservoir over a period.
    LevelRange(usize),
    /// Difference between two water levels.
    Head,
    /// Number of open gates.
    OpenGates,
    /// Linear equations over windows.
    Windows,
}

/// A limit with its names resolved and its form checked.
#[derive(Clone, Debug)]
pub(crate) struct ResolvedLimit {
    pub input: Limit,
    pub measured: Measured,
    pub when: Option<State>,
    pub place: Place,
}

impl ResolvedLimit {
    /// Unit of the bounds, empty for a state, a count or an opening.
    pub fn unit(&self) -> &'static str {
        let units = match &self.measured {
            Measured::FlowOrPower(FlowOrPower::Flow { .. }) => ["m³/s", "m³/s per hour"],
            Measured::FlowOrPower(FlowOrPower::Power(_)) => ["MW", "MW per hour"],
            Measured::Stored(Stored::Volume(_)) => ["m³", "m³ per hour"],
            Measured::Stored(Stored::Level(_)) | Measured::NodeHead(_) | Measured::Head(..) => {
                ["m", "m per hour"]
            }
            Measured::Opening(_)
            | Measured::OpenGates(_)
            | Measured::Running(_)
            | Measured::Flowing(_) => [""; 2],
        };
        units[usize::from(self.input.measure == Measure::Rate)]
    }
    /// The limit fixes the value, whether or not a machine runs.
    fn prescribes(&self) -> bool {
        self.input.prescribes() && self.when.is_none()
    }
    /// The limit fixes the mean of an interval, and leaves its moments free.
    pub fn prescribes_mean(&self) -> bool {
        self.prescribes() && *self.input.observed() == Window::Intervals
    }
    /// Value of each side from `time` on, where the limit applies.
    pub fn bounds(&self, time: f64) -> Bounds {
        let [min, max] = self.input.sides().map(|s| s.and_then(|s| s.value.at(time)));
        Bounds::new(
            min.unwrap_or(f64::NEG_INFINITY),
            max.unwrap_or(f64::INFINITY),
        )
    }
    /// Change from `a` to `b` that a limit on a rate permits.
    pub fn change(&self, a: f64, b: f64) -> Bounds {
        let [min, max] = self.input.sides().map(|s| {
            s.and_then(|s| s.value.integral(a, b))
                .filter(|v| v.is_finite())
        });
        Bounds::new(
            min.unwrap_or(f64::NEG_INFINITY),
            max.unwrap_or(f64::INFINITY),
        )
    }
    /// The quantity of one object whose range or rate this limits.
    pub fn narrows(&self) -> Option<Subject> {
        if !matches!(self.place, Place::Narrowing | Place::Moments(_)) {
            return None;
        }
        match &self.measured {
            Measured::Stored(Stored::Volume(r) | Stored::Level(r)) => Some(Subject::Volume(*r)),
            Measured::NodeHead(n) => Some(Subject::Level(*n)),
            Measured::Opening(e) => Some(Subject::Opening(*e)),
            Measured::Running(m) => Some(Subject::Running(*m)),
            Measured::Flowing(r) => Some(Subject::Flowing(*r)),
            Measured::FlowOrPower(FlowOrPower::Flow { through, .. }) => match through[..] {
                [part] => Some(Subject::Flow(part)),
                _ => None,
            },
            Measured::FlowOrPower(FlowOrPower::Power(machines)) => match machines[..] {
                [machine] => Some(Subject::Power(machine)),
                _ => None,
            },
            Measured::Head(..) | Measured::OpenGates(_) => None,
        }
    }
}

/// Direction of a change of flow or power.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Direction {
    Up,
    Down,
}

impl Direction {
    pub const BOTH: [Self; 2] = [Self::Up, Self::Down];

    pub fn sign(self) -> f64 {
        match self {
            Self::Up => 1.,
            Self::Down => -1.,
        }
    }
}

/// One value for each direction.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct Directed<T> {
    pub up: T,
    pub down: T,
}

impl<T> Index<Direction> for Directed<T> {
    type Output = T;
    fn index(&self, direction: Direction) -> &T {
        match direction {
            Direction::Up => &self.up,
            Direction::Down => &self.down,
        }
    }
}

impl<T> IndexMut<Direction> for Directed<T> {
    fn index_mut(&mut self, direction: Direction) -> &mut T {
        match direction {
            Direction::Up => &mut self.up,
            Direction::Down => &mut self.down,
        }
    }
}

/// The limits of one kind on one object.
pub(crate) struct Narrowing<'a>(Vec<&'a ResolvedLimit>);

impl<'a> Narrowing<'a> {
    pub fn new(
        limits: &'a [ResolvedLimit],
        measure: Measure,
        select: impl Fn(&Measured) -> bool,
    ) -> Self {
        Self(
            limits
                .iter()
                .filter(|l| {
                    l.place == Place::Narrowing && l.input.measure == measure && select(&l.measured)
                })
                .collect(),
        )
    }
    pub fn flow(limits: &'a [ResolvedLimit], machine: Machine, measure: Measure) -> Self {
        Self::new(limits, measure, |m| {
            matches!(m, Measured::FlowOrPower(FlowOrPower::Flow { through, .. })
                if through[..] == [Part::Machine(machine)])
        })
    }
    pub fn power(limits: &'a [ResolvedLimit], machine: Machine, measure: Measure) -> Self {
        Self::new(
            limits,
            measure,
            |m| matches!(m, Measured::FlowOrPower(FlowOrPower::Power(of)) if of[..] == [machine]),
        )
    }
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }
    /// Common range at every moment from `time` on. A prescribed mean leaves
    /// the moments free.
    pub fn range(&self, time: f64) -> Bounds {
        self.0
            .iter()
            .filter(|l| !l.prescribes_mean())
            .fold(FREE, |range, l| intersect(range, l.bounds(time)))
    }
    pub fn range_before(&self, time: f64) -> Bounds {
        self.range(time.next_down())
    }
    /// Greatest lower bound that holds also for a stopped machine.
    pub fn unconditional_minimum(&self, time: f64) -> f64 {
        self.0
            .iter()
            .filter(|l| l.when.is_none())
            .map(|l| l.bounds(time).min)
            .fold(f64::NEG_INFINITY, f64::max)
    }
    /// The prescribed mean from `time` on.
    pub fn prescribed(&self, time: f64) -> Result<Option<f64>, Error> {
        let mut values = self
            .0
            .iter()
            .filter(|l| l.prescribes())
            .filter_map(|l| l.input.min.as_ref().unwrap().value.at(time));
        let first = values.next();
        if values.any(|v| Some(v) != first) {
            return Err(Error::Input(format!(
                "{}: another limit prescribes a different value",
                self.0[0].input.name
            )));
        }
        Ok(first)
    }
    /// Changes that rate limits permit from `a` to `b`, as positive numbers.
    pub fn change(&self, a: f64, b: f64) -> Directed<Option<f64>> {
        let change = (self.0.iter()).fold(FREE, |range, l| intersect(range, l.change(a, b)));
        Directed {
            up: Some(change.max).filter(|v| v.is_finite()),
            down: Some(-change.min).filter(|v| v.is_finite()),
        }
    }
}

pub(crate) const FREE: Bounds = Bounds {
    min: f64::NEG_INFINITY,
    max: f64::INFINITY,
};
pub(crate) fn intersect(a: Bounds, b: Bounds) -> Bounds {
    Bounds::new(a.min.max(b.min), a.max.min(b.max))
}

/// Resolve names and check that each limit can be imposed.
pub(crate) fn resolve(case: &ScheduleCase) -> Result<Vec<ResolvedLimit>, Error> {
    let mut names = HashSet::new();
    case.limits
        .iter()
        .map(|limit| {
            if limit.name.is_empty() || !names.insert(&limit.name) {
                return Err(Error::Input("limits need unique nonempty names".into()));
            }
            resolve_one(case, limit)
                .map_err(|message| Error::Input(format!("{}: {message}", limit.name)))
        })
        .collect()
}

fn position<'a>(mut names: impl Iterator<Item = &'a String>, name: &str) -> Option<usize> {
    names.position(|n| n == name)
}

/// The only unit, plant, tunnel or river with this name. A plant and its only
/// unit may share a name, because their flow, power and state are the same.
fn part(case: &ScheduleCase, name: &str) -> Result<Part, String> {
    let s = &case.system;
    let found: Vec<Part> = [
        position(s.units.iter().map(|x| &x.name), name).map(|g| Part::Machine(Machine::Unit(g))),
        position(s.plants.iter().map(|x| &x.name), name).map(|p| Part::Machine(Machine::Plant(p))),
        position(s.tunnels.iter().map(|x| &x.name), name).map(Part::Tunnel),
        position(s.rivers.iter().map(|x| &x.name), name).map(Part::River),
    ]
    .into_iter()
    .flatten()
    .collect();
    match found[..] {
        [part] => Ok(part),
        [
            unit @ Part::Machine(Machine::Unit(g)),
            Part::Machine(Machine::Plant(p)),
        ] if (s.units.iter().enumerate())
            .all(|(i, unit)| (unit.plant == s.plants[p].name) == (i == g)) =>
        {
            Ok(unit)
        }
        [] => Err(format!("no unit, plant, tunnel or river is named {name}")),
        _ => Err(format!("{name} names more than one object")),
    }
}

/// Units, plants, tunnels or rivers to sum, each only once. A plant already
/// includes its units.
fn summed(case: &ScheduleCase, names: &[String]) -> Result<Vec<Part>, String> {
    let parts = distinct(names, |name| part(case, name))?;
    for (name, part) in names.iter().zip(&parts) {
        if let Part::Machine(Machine::Unit(g)) = part {
            let plant = &case.system.units[*g].plant;
            let includes = |part: &Part| {
                matches!(part, Part::Machine(Machine::Plant(p))
                if case.system.plants[*p].name == *plant)
            };
            if parts.iter().any(includes) {
                return Err(format!(
                    "{name} is counted twice, because {plant} includes it"
                ));
            }
        }
    }
    Ok(parts)
}

fn distinct<T: std::hash::Hash + Eq + Copy>(
    names: &[String],
    find: impl Fn(&String) -> Result<T, String>,
) -> Result<Vec<T>, String> {
    let mut seen = HashSet::new();
    names
        .iter()
        .map(|name| {
            let found = find(name)?;
            if seen.insert(found) {
                Ok(found)
            } else {
                Err(format!("{name} is counted twice"))
            }
        })
        .collect()
}

/// The objects of a quantity, by index.
pub(crate) fn measured(case: &ScheduleCase, quantity: &Quantity) -> Result<Measured, String> {
    let s = &case.system;
    let reservoir = |name: &str| {
        position(s.reservoirs.iter().map(|x| &x.name), name)
            .ok_or_else(|| format!("no reservoir is named {name}"))
    };
    let level = |name: &str| {
        reservoir(name).or_else(|_| {
            position(s.boundaries.iter().map(|x| &x.name), name)
                .map(|i| s.nodes().boundary(i))
                .ok_or_else(|| format!("no reservoir or boundary is named {name}"))
        })
    };
    Ok(match quantity {
        Quantity::Flow {
            through,
            arriving,
            inflow,
        } => {
            if inflow.values().iter().any(|q| *q < 0.) {
                return Err("added inflow must not be negative".into());
            }
            Measured::FlowOrPower(FlowOrPower::Flow {
                through: summed(case, through)?,
                arriving: distinct(arriving, |name| {
                    position(s.rivers.iter().map(|x| &x.name), name)
                        .ok_or_else(|| format!("no river is named {name}"))
                })?,
                inflow: inflow.clone(),
            })
        }
        Quantity::Power(names) => {
            let machine = |part| match part {
                Part::Machine(machine) => Some(machine),
                Part::Tunnel(_) | Part::River(_) => None,
            };
            let machines: Option<Vec<_>> = summed(case, names)?.into_iter().map(machine).collect();
            let machines = machines.filter(|m| !m.is_empty());
            Measured::FlowOrPower(FlowOrPower::Power(
                machines.ok_or("power belongs to units and plants")?,
            ))
        }
        Quantity::Storage(name) => Measured::Stored(Stored::Volume(reservoir(name)?)),
        Quantity::Level(name) => {
            let junction = || s.junctions().iter().position(|n| n == name);
            match (reservoir(name), junction()) {
                (Ok(r), _) => Measured::Stored(Stored::Level(r)),
                (_, Some(j)) => Measured::NodeHead(s.nodes().junction(j)),
                _ => return Err(format!("no reservoir or junction is named {name}")),
            }
        }
        Quantity::Head { from, to } => Measured::Head(level(from)?, level(to)?),
        Quantity::Opening(name) => match part(case, name)? {
            Part::Tunnel(e) => Measured::Opening(e),
            _ => return Err("only tunnels have gates".into()),
        },
        Quantity::OpenGates(names) => Measured::OpenGates(distinct(names, |name| {
            position(s.tunnels.iter().map(|x| &x.name), name)
                .ok_or_else(|| format!("no tunnel is named {name}"))
        })?),
        Quantity::Running(name) => match part(case, name)? {
            Part::Tunnel(_) => return Err("a tunnel is neither started nor stopped".into()),
            Part::Machine(machine) => Measured::Running(machine),
            Part::River(r) => Measured::Flowing(r),
        },
    })
}

fn resolve_one(case: &ScheduleCase, limit: &Limit) -> Result<ResolvedLimit, String> {
    let measured = measured(case, &limit.quantity)?;
    let when = match &limit.when {
        None => None,
        Some(When::Running(name)) => match part(case, name)? {
            Part::Machine(machine) => Some(State::Running(machine)),
            _ => {
                return Err(
                    "only the operation of units and plants can be a condition; a river states the flow while it runs in `minimum_flow`"
                        .into(),
                );
            }
        },
        Some(When::Starting(name)) => match part(case, name)? {
            Part::Machine(Machine::Unit(g)) => Some(State::Starting(g)),
            _ => return Err("only a unit starts".into()),
        },
    };
    validate_values(case, limit)?;
    let place = place(case, limit, &measured, when)?;
    Ok(ResolvedLimit {
        input: limit.clone(),
        measured,
        when,
        place,
    })
}

pub(crate) fn validate_values(case: &ScheduleCase, limit: &Limit) -> Result<(), String> {
    let check = |series: &Series| {
        series
            .validate("values", &case.grid)
            .map_err(|e| e.to_string())
    };
    for (side, infinity) in [(&limit.min, f64::NEG_INFINITY), (&limit.max, f64::INFINITY)] {
        let Some(side) = side else { continue };
        let mut values = side.value.values().iter();
        if !values.all(|v| v.is_finite() || *v == infinity) {
            return Err("a limit must be finite, or −∞ below and ∞ above".into());
        }
        side.value
            .validate_times("values", &case.grid)
            .map_err(|e| e.to_string())?;
        if let Some(price) = &side.price {
            check(price)?;
            if price.values().iter().any(|p| *p <= 0.) {
                return Err("the price of a deviation must be positive".into());
            }
        }
        if side.allowance.is_some_and(|a| !a.is_finite() || a < 0.) {
            return Err("an allowance must be finite and not negative".into());
        }
        if side.allowance.is_some() && side.price.is_none() {
            return Err("an allowance needs a price".into());
        }
    }
    if let Quantity::Flow { inflow, .. } = &limit.quantity {
        check(inflow)?;
    }
    if let (Some(min), Some(max)) = (&limit.min, &limit.max) {
        let steps = |s: &Series| match s {
            Series::Constant(_) => vec![f64::NEG_INFINITY.next_up()],
            Series::Steps { times, .. } => times.clone(),
        };
        for t in steps(&min.value).into_iter().chain(steps(&max.value)) {
            if matches!((min.value.at(t), max.value.at(t)), (Some(a), Some(b)) if a > b) {
                return Err("the minimum exceeds the maximum".into());
            }
        }
    }
    if limit.measure == Measure::Rate
        && (limit
            .min
            .iter()
            .flat_map(|s| s.value.values())
            .any(|v| *v > 0.)
            || limit
                .max
                .iter()
                .flat_map(|s| s.value.values())
                .any(|v| *v < 0.))
    {
        return Err("rates must permit an unchanged value".into());
    }
    if limit.measure == Measure::Range
        && limit
            .max
            .iter()
            .flat_map(|s| s.value.values())
            .any(|v| *v < 0.)
    {
        return Err("a range is never negative".into());
    }
    match &limit.window {
        Some(Window::Periods(times)) => {
            if times.len() < 2
                || !times
                    .windows(2)
                    .all(|w| w[0].is_finite() && w[1].is_finite() && w[0] < w[1])
            {
                return Err("periods need at least two ordered times".into());
            }
            // A change of storage or level lies between the ends of one period.
            let means = matches!(limit.quantity, Quantity::Flow { .. } | Quantity::Power(_));
            if limit.measure == Measure::Change && means && times.len() < 3 {
                return Err("a change of the mean needs two periods".into());
            }
        }
        Some(Window::Rolling(hours)) if !hours.is_finite() || *hours <= 0. => {
            return Err("a rolling window needs a positive length".into());
        }
        Some(Window::At(time)) if !time.is_finite() => {
            return Err("the time must be finite".into());
        }
        Some(Window::At(time)) if time > case.grid.last().unwrap() => {
            return Err("the time lies after the horizon".into());
        }
        _ => {}
    }
    if !limit.history.is_empty() {
        if !matches!(limit.quantity, Quantity::Flow { .. }) {
            return Err("only a flow has a history here".into());
        }
        limit
            .history
            .validate("history", case.grid[0])
            .map_err(|e| e.to_string())?;
    }
    Ok(())
}

/// Find the equations for a limit, or say why it cannot be imposed.
fn place(
    case: &ScheduleCase,
    limit: &Limit,
    measured: &Measured,
    when: Option<State>,
) -> Result<Place, String> {
    use Measure::{Change, Range, Rate, Value};
    use Window::{Always, At, Intervals, Periods, Rolling};
    let s = &case.system;
    let window = limit.observed();
    let priced = limit.priced();
    // Limits on one object that a range or a rate of the object expresses.
    let added = matches!(measured, Measured::FlowOrPower(FlowOrPower::Flow { inflow, .. })
        if inflow.values().iter().any(|q| *q > 0.));
    let single = match measured {
        Measured::FlowOrPower(FlowOrPower::Flow {
            through, arriving, ..
        }) if arriving.is_empty() && !added => match through[..] {
            [Part::Machine(machine)] => Some((machine, true)),
            _ => None,
        },
        Measured::FlowOrPower(FlowOrPower::Power(machines)) => match machines[..] {
            [machine] => Some((machine, false)),
            _ => None,
        },
        _ => None,
    };
    if let Some((machine, flow)) = single
        && !priced
        && (when.is_none() || when == Some(State::Running(machine)))
    {
        // A held discharge is the same at every moment of its interval. The
        // flow of a pump with constant speed is not held.
        let mut members = s.units.iter().enumerate().filter(|(i, u)| match machine {
            Machine::Unit(g) => *i == g,
            Machine::Plant(p) => u.plant == s.plants[p].name,
        });
        let held = flow && members.all(|(_, u)| u.pump_characteristic.is_none());
        let direct = match (limit.measure, window) {
            // The rate of an object starts from its own history.
            (Rate, Intervals) => when.is_none() && limit.history.is_empty(),
            (Value, Always) => true,
            (Value, Intervals) => held || (limit.prescribes() && when.is_none()),
            _ => false,
        };
        if direct {
            return Ok(Place::Narrowing);
        }
    }
    let unsupported = |message: &str| Err(message.to_string());
    match measured {
        Measured::Head(..) => {
            if priced || limit.measure != Value || !matches!(window, Intervals) {
                return unsupported(
                    "a head difference has a value in each interval, without a price",
                );
            }
            return Ok(Place::Head);
        }
        Measured::NodeHead(_) if priced || limit.measure != Value || *window != Always => {
            return unsupported(
                "the head at a junction is limited at every moment, without a price",
            );
        }
        _ if matches!(when, Some(State::Starting(_))) => {
            return unsupported("only a head difference can be limited at a start");
        }
        Measured::Opening(_)
        | Measured::Running(_)
        | Measured::Flowing(_)
        | Measured::OpenGates(_) => {
            if priced
                || when.is_some()
                || limit.measure != Value
                || !matches!(window, Always | Intervals)
            {
                return unsupported(
                    "a state is limited by its value in every interval, without a price or condition",
                );
            }
            return Ok(match measured {
                Measured::OpenGates(_) => Place::OpenGates,
                _ => Place::Narrowing,
            });
        }
        _ => {}
    }
    if when.is_some() && !matches!(window, Intervals) {
        return unsupported("a limit that depends on operation is assessed in operating intervals");
    }
    if priced && (matches!(window, Always | Rolling(_)) || matches!(limit.measure, Rate | Range)) {
        return unsupported(
            "a price needs a value or change in intervals, in periods or at a time",
        );
    }
    match (measured, limit.measure, window) {
        (Measured::Stored(_) | Measured::NodeHead(_), Value, Always) => {
            if when.is_some() {
                return unsupported("a limit at every moment cannot depend on operation");
            }
            Ok(Place::Narrowing)
        }
        (Measured::Stored(_), Value, At(_))
        | (Measured::Stored(_), Change, Intervals | Periods(_))
        | (Measured::Stored(_), Rate, Intervals) => Ok(Place::Windows),
        (Measured::Stored(Stored::Level(r)), Range, Periods(_)) => {
            if limit.min.is_some() {
                return unsupported("a range has only a maximum");
            }
            Ok(Place::LevelRange(*r))
        }
        (Measured::Stored(_), Value, _) => {
            unsupported("storage and level are limited at every moment or at one time")
        }
        (
            Measured::FlowOrPower(FlowOrPower::Flow {
                through, arriving, ..
            }),
            Value,
            Always,
        ) => match (&through[..], &arriving[..]) {
            ([Part::Tunnel(e)], []) if !added => Ok(Place::Moments(Stream::Tunnel(*e))),
            ([Part::River(r)], []) if !added => Ok(Place::Moments(Stream::Entering(*r))),
            ([], [r]) if !added => Ok(Place::Moments(Stream::Arriving(*r))),
            _ => unsupported("a sum of flows is limited by its mean over a window"),
        },
        (Measured::FlowOrPower(_), Value | Change, Intervals | Periods(_) | Rolling(_))
        | (Measured::FlowOrPower(_), Rate, Intervals) => Ok(Place::Windows),
        _ => unsupported("this measure cannot be taken of the quantity in such a window"),
    }
}

impl FlowOrPower {
    /// Values that the rate can take within the horizon, from the physical
    /// data alone.
    pub fn possible(&self, system: &HydroSystem, topology: &Topology) -> Bounds {
        let most = |machine: &Machine, value: fn(&crate::Unit) -> f64| {
            let units = machine.units(&topology.plants).iter();
            Bounds::new(0., units.map(|&g| value(&system.units[g])).sum())
        };
        let total = |ranges: &mut dyn Iterator<Item = Bounds>| {
            ranges.fold(Bounds::new(0., 0.), |sum, range| {
                Bounds::new(sum.min + range.min, sum.max + range.max)
            })
        };
        match self {
            Self::Flow {
                through,
                arriving,
                inflow,
            } => {
                let flow = total(&mut through.iter().map(|part| match part {
                    Part::Machine(machine) => most(machine, |u| u.flow.max),
                    Part::Tunnel(e) => {
                        let capacity = system.tunnels[*e].capacity;
                        let one_way = topology.tunnels[*e].river().is_some();
                        Bounds::new(if one_way { 0. } else { -capacity }, capacity)
                    }
                    Part::River(r) => Bounds::new(0., system.rivers[*r].capacity),
                }));
                let inflow = inflow.values().iter().copied();
                let least = inflow.clone().fold(f64::INFINITY, f64::min);
                let greatest = match &arriving[..] {
                    [] => inflow.fold(0., f64::max),
                    _ => f64::INFINITY,
                };
                Bounds::new(flow.min + least, flow.max + greatest)
            }
            Self::Power(machines) => total(&mut machines.iter().map(|m| most(m, |u| u.power.max))),
        }
    }
}

impl Stored {
    pub fn possible(self, system: &HydroSystem) -> Bounds {
        match self {
            Self::Volume(r) => system.reservoirs[r].storage,
            Self::Level(r) => {
                let r = &system.reservoirs[r];
                Bounds::new(
                    r.level.trial_level(r.storage.min),
                    r.level.trial_level(r.storage.max),
                )
            }
        }
    }
}

/// Levels that a reservoir or boundary can have.
pub(crate) fn level_range(case: &ScheduleCase, nodes: Nodes, node: usize) -> Bounds {
    match nodes.node(node) {
        Node::Reservoir(r) => Stored::Level(r).possible(&case.system),
        Node::Boundary(b) => case.over_horizon(&case.system.boundaries[b].head),
        Node::Junction(_) => unreachable!("the network bounds the head at a junction"),
    }
}
