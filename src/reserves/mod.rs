//! Spinning reserve capacity at scheduled hydraulic node heads.

use crate::operation::{
    data::OperatingData,
    limits::{Machine, Measure, Narrowing},
};
use crate::{Error, ScheduleCase, Series, UnitMode, model::Topology};
use serde::{Deserialize, Serialize};
use std::collections::HashSet;
use std::ops::{Index, IndexMut};

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ReserveGroup {
    pub name: String,
    pub units: Vec<String>,
    #[serde(default)]
    pub up_requirement: Series,
    #[serde(default)]
    pub down_requirement: Series,
    #[serde(default)]
    pub up_price: Series,
    #[serde(default)]
    pub down_price: Series,
    #[serde(default)]
    pub up_max: Option<Series>,
    #[serde(default)]
    pub down_max: Option<Series>,
    /// Currency/(MW·hour). Omit to make both requirements hard.
    #[serde(default)]
    pub shortfall_cost: Option<f64>,
    /// Time to reach the reserved operating point, in hours.
    pub response_hours: f64,
    /// Sustained activation time, in hours. Positive durations require
    /// qualified energy budgets for each eligible unit.
    #[serde(default)]
    pub activation_hours: f64,
}

impl ReserveGroup {
    /// A group with no minimum offer or capacity price. Set the contractual
    /// requirements, prices, and optional maxima before preparing the case.
    pub fn new(name: impl Into<String>, units: Vec<String>, response_hours: f64) -> Self {
        Self {
            name: name.into(),
            units,
            response_hours,
            up_requirement: Series::default(),
            down_requirement: Series::default(),
            up_price: Series::default(),
            down_price: Series::default(),
            up_max: None,
            down_max: None,
            shortfall_cost: None,
            activation_hours: 0.,
        }
    }
}

/// Per-unit spinning reserve availability and qualified energy in MWh.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ReserveQualification {
    /// 1 while the unit can deliver reserves and 0 otherwise.
    pub available: Series,
    pub up_energy: Option<f64>,
    pub down_energy: Option<f64>,
}

impl Default for ReserveQualification {
    fn default() -> Self {
        Self {
            available: 1.0.into(),
            up_energy: None,
            down_energy: None,
        }
    }
}

/// Reserved power in MW, indexed by group, eligible member, operating interval.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ReserveCapacity {
    pub up: Vec<Vec<Vec<f64>>>,
    pub down: Vec<Vec<Vec<f64>>>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ReserveSchedule {
    pub capacity: ReserveCapacity,
    /// Activated discharges in m³/s, indexed by unit and its plant's pressure-overlap cell.
    pub up_flow: Vec<Vec<f64>>,
    pub down_flow: Vec<Vec<f64>>,
    /// Minimum unserved capacity in MW, by group and operating interval.
    pub up_shortfall: Vec<Vec<f64>>,
    pub down_shortfall: Vec<Vec<f64>>,
    pub revenue: f64,
    pub shortfall_cost: f64,
}

/// Direction in which activation of a reserve changes the power.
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

impl ReserveCapacity {
    fn directed(&self) -> Directed<&[Vec<Vec<f64>>]> {
        Directed {
            up: &self.up,
            down: &self.down,
        }
    }
}

impl ReserveQualification {
    fn energy(&self) -> Directed<Option<f64>> {
        Directed {
            up: self.up_energy,
            down: self.down_energy,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Market {
    pub requirement: f64,
    pub price: f64,
    pub maximum: f64,
}

pub(crate) struct PreparedGroup {
    pub units: Vec<usize>,
    pub market: Vec<Directed<Market>>,
}

pub(crate) struct ReserveData {
    pub groups: Vec<PreparedGroup>,
    pub available: Vec<Vec<bool>>,
    pub response_hours: Vec<Option<f64>>,
}

impl ReserveData {
    pub fn new(case: &ScheduleCase, topology: &Topology) -> Result<Self, Error> {
        let s = &case.system;
        for unit in &s.units {
            if unit
                .reserve
                .up_energy
                .into_iter()
                .chain(unit.reserve.down_energy)
                .any(|x| !x.is_finite() || x < 0.)
            {
                return Err(Error::Input(format!(
                    "{}: reserve energy must be finite and nonnegative",
                    unit.name
                )));
            }
        }
        if case.reserve_groups.is_empty() {
            return Ok(Self {
                groups: vec![],
                available: vec![],
                response_hours: vec![],
            });
        }
        let mut names: HashSet<_> = s
            .reservoirs
            .iter()
            .map(|x| x.name.as_str())
            .chain(s.junctions())
            .chain(s.boundaries.iter().map(|x| x.name.as_str()))
            .chain(s.tunnels.iter().map(|x| x.name.as_str()))
            .chain(s.commitment_exclusions.iter().map(|x| x.name.as_str()))
            .chain(s.plants.iter().map(|x| x.name.as_str()))
            .chain(s.units.iter().map(|x| x.name.as_str()))
            .chain(s.rivers.iter().map(|x| x.name.as_str()))
            .chain(case.limits.iter().map(|x| x.name.as_str()))
            .collect();
        let mut groups = Vec::new();
        let mut response_hours = vec![None::<f64>; s.plants.len()];
        for group in &case.reserve_groups {
            if group.name.is_empty() || !names.insert(group.name.as_str()) || group.units.is_empty()
            {
                return Err(Error::Input(
                    "reserve groups need a unique name and eligible units".into(),
                ));
            }
            if !group.response_hours.is_finite()
                || !(case.grid.last().unwrap() + group.response_hours).is_finite()
                || group.response_hours <= 0.
                || group
                    .shortfall_cost
                    .is_some_and(|p| !p.is_finite() || p <= 0.)
                || !group.activation_hours.is_finite()
                || group.activation_hours < 0.
            {
                return Err(Error::Input(format!(
                    "{}: invalid reserve market, response or activation data",
                    group.name
                )));
            }
            let mut units = Vec::new();
            for name in &group.units {
                let g = s
                    .units
                    .iter()
                    .position(|u| u.name == *name && u.mode == UnitMode::Generate)
                    .filter(|g| !units.contains(g))
                    .ok_or_else(|| {
                        Error::Input(format!(
                            "{}: reserve units must be distinct generating units",
                            group.name
                        ))
                    })?;
                let unit = &s.units[g];
                if group.activation_hours > 0.
                    && (unit.reserve.up_energy.is_none()
                        || unit.reserve.down_energy.is_none()
                        || !(group.activation_hours * unit.power.max).is_finite())
                {
                    return Err(Error::Input(format!(
                        "{name}: sustained reserves need finite up and down energy qualifications"
                    )));
                }
                units.push(g);
                let p = topology.unit_plants[g];
                response_hours[p] = Some(
                    response_hours[p].map_or(group.response_hours, |h| h.min(group.response_hours)),
                );
            }
            let ceiling: f64 = units.iter().map(|&g| s.units[g].power.max).sum();
            let nonnegative = |v: f64| v >= 0.;
            let market = |requirement: &Series, price: &Series, maximum: Option<&Series>| {
                let course =
                    |series: &Series| series.intervals(&group.name, &case.grid, nonnegative);
                let requirement = course(requirement)?;
                let price = price.intervals(&group.name, &case.grid, |_| true)?;
                let maximum = course(maximum.unwrap_or(&ceiling.into()))?;
                Ok::<_, Error>(requirement.into_iter().zip(price).zip(maximum).map(
                    |((requirement, price), maximum)| Market {
                        requirement,
                        price,
                        maximum,
                    },
                ))
            };
            let up = market(
                &group.up_requirement,
                &group.up_price,
                group.up_max.as_ref(),
            )?;
            let down = market(
                &group.down_requirement,
                &group.down_price,
                group.down_max.as_ref(),
            )?;
            let market: Vec<_> = up
                .zip(down)
                .map(|(up, down)| Directed { up, down })
                .collect();
            if market.iter().zip(case.grid.windows(2)).any(|(pair, w)| {
                [pair.up, pair.down].iter().any(|m| {
                    let dt = w[1] - w[0];
                    !m.maximum.is_finite()
                        || !(m.price * m.maximum * dt).is_finite()
                        || !(group.shortfall_cost.unwrap_or(0.) * m.requirement * dt).is_finite()
                })
            }) {
                return Err(Error::Input(format!(
                    "{}: reserve capacity or cost overflows",
                    group.name
                )));
            }
            groups.push(PreparedGroup { units, market });
        }
        let available = s
            .units
            .iter()
            .map(|unit| {
                let states = unit
                    .reserve
                    .available
                    .intervals(&unit.name, &case.grid, |v| v == 0. || v == 1.)?;
                Ok(states.into_iter().map(|v| v > 0.).collect())
            })
            .collect::<Result<_, Error>>()?;
        Ok(Self {
            groups,
            available,
            response_hours,
        })
    }
}

#[derive(Clone, Copy)]
pub(crate) enum Output {
    Flow,
    Power,
}

/// Change of the output that rate limits permit within the response time,
/// upward or downward.
pub(crate) fn response_allowance(
    operating: &OperatingData,
    machine: Machine,
    output: Output,
    time: f64,
    hours: f64,
    direction: Direction,
) -> Option<f64> {
    let rates = match output {
        Output::Flow => Narrowing::flow(&operating.limits, machine, Measure::Rate),
        Output::Power => Narrowing::power(&operating.limits, machine, Measure::Rate),
    };
    let change = rates.change(time, time + hours);
    match direction {
        Direction::Up => change.up,
        Direction::Down => change.down,
    }
}

mod model;
mod trajectory;

pub(crate) use model::{
    CapacityIds, ReserveVariables, allocate, constrain_hydraulics, constrain_power, read_capacity,
};
