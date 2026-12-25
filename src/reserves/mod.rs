//! Spinning reserve capacity at scheduled hydraulic node heads.

use crate::{Attribute, Error, Object, RampRates, ScheduleCase, UnitMode, model::Topology};
use serde::{Deserialize, Serialize};
use std::collections::HashSet;

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ReserveGroup {
    pub name: String,
    pub units: Vec<String>,
    #[serde(default)]
    pub up_requirement: f64,
    #[serde(default)]
    pub down_requirement: f64,
    #[serde(default)]
    pub up_price: f64,
    #[serde(default)]
    pub down_price: f64,
    #[serde(default)]
    pub up_max: Option<f64>,
    #[serde(default)]
    pub down_max: Option<f64>,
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
            up_requirement: 0.,
            down_requirement: 0.,
            up_price: 0.,
            down_price: 0.,
            up_max: None,
            down_max: None,
            shortfall_cost: None,
            activation_hours: 0.,
        }
    }
}

/// Per-unit spinning reserve availability and qualified energy in MWh.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ReserveQualification {
    pub available: bool,
    pub up_energy: Option<f64>,
    pub down_energy: Option<f64>,
}

impl Default for ReserveQualification {
    fn default() -> Self {
        Self {
            available: true,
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

#[derive(Clone, Copy, Debug)]
pub(crate) struct Market {
    pub requirement: f64,
    pub price: f64,
    pub maximum: f64,
}

pub(crate) struct PreparedGroup {
    pub units: Vec<usize>,
    pub market: Vec<[Market; 2]>,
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
            .chain(s.junctions.iter().map(|x| x.name.as_str()))
            .chain(s.boundaries.iter().map(|x| x.name.as_str()))
            .chain(s.tunnels.iter().map(|x| x.name.as_str()))
            .chain(s.tunnel_interlocks.iter().map(|x| x.name.as_str()))
            .chain(s.commitment_exclusions.iter().map(|x| x.name.as_str()))
            .chain(s.plants.iter().map(|x| x.name.as_str()))
            .chain(s.units.iter().map(|x| x.name.as_str()))
            .chain(s.rivers.iter().map(|x| x.name.as_str()))
            .chain(case.flow_requirements.iter().map(|x| x.name.as_str()))
            .chain(case.soft_constraints.iter().map(|x| x.name.as_str()))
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
                || [
                    group.up_requirement,
                    group.down_requirement,
                    group.activation_hours,
                ]
                .into_iter()
                .chain(group.up_max)
                .chain(group.down_max)
                .any(|v| !v.is_finite() || v < 0.)
                || !group.up_price.is_finite()
                || !group.down_price.is_finite()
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
            let object = Object::ReserveGroup(group.name.clone());
            let market = case.grid[..case.prices.len()]
                .iter()
                .map(|&t| {
                    let at = |attribute, default| {
                        case.operations
                            .iter()
                            .find(|s| s.object == object && s.attribute == attribute)
                            .and_then(|s| s.at(t, Some(default), false))
                            .unwrap_or(default)
                    };
                    [
                        Market {
                            requirement: at(Attribute::ReserveUpRequirement, group.up_requirement),
                            price: at(Attribute::ReserveUpPrice, group.up_price),
                            maximum: at(Attribute::ReserveUpMax, group.up_max.unwrap_or(ceiling)),
                        },
                        Market {
                            requirement: at(
                                Attribute::ReserveDownRequirement,
                                group.down_requirement,
                            ),
                            price: at(Attribute::ReserveDownPrice, group.down_price),
                            maximum: at(
                                Attribute::ReserveDownMax,
                                group.down_max.unwrap_or(ceiling),
                            ),
                        },
                    ]
                })
                .collect::<Vec<_>>();
            if market.iter().zip(case.grid.windows(2)).any(|(pair, w)| {
                pair.iter().any(|m| {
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
                let object = Object::Unit(unit.name.clone());
                let series = case
                    .operations
                    .iter()
                    .find(|s| s.object == object && s.attribute == Attribute::ReserveAvailable);
                case.grid[..case.prices.len()]
                    .iter()
                    .map(|&t| {
                        let default = f64::from(unit.reserve.available);
                        series
                            .and_then(|s| s.at(t, Some(default), false))
                            .unwrap_or(default)
                            != 0.
                    })
                    .collect()
            })
            .collect();
        Ok(Self {
            groups,
            available,
            response_hours,
        })
    }
}

pub(crate) fn response_allowance(
    case: &ScheduleCase,
    object: &Object,
    rates: &RampRates,
    attributes: [Attribute; 2],
    time: f64,
    hours: f64,
    direction: usize,
) -> Option<f64> {
    let rate = [rates.up, rates.down][direction];
    let end = time + hours;
    case.operations
        .iter()
        .find(|s| s.object == *object && s.attribute == attributes[direction])
        .map_or_else(|| rate.map(|r| r * hours), |s| s.integral(time, end, rate))
}

mod model;
mod trajectory;

pub(crate) use model::{
    CapacityIds, ReserveVariables, allocate, constrain_hydraulics, constrain_power, read_capacity,
};
