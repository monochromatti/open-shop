//! Resolve named time series into immutable interval and vertex data.
//! Name lookup and input interpretation stop at this preparation boundary.

use crate::{
    Bounds, Error, RampRates, ScheduleCase, model::Topology, operation::points::OperatingRanges,
};
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};

#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Object {
    Reservoir(String),
    Unit(String),
    Plant(String),
    Tunnel(String),
    River(String),
    FlowRequirement(String),
    TunnelInterlock(String),
    ReserveGroup(String),
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Attribute {
    StorageMin,
    StorageMax,
    FlowMin,
    FlowMax,
    PowerMin,
    PowerMax,
    ForcedOn,
    Maintenance,
    Power,
    Discharge,
    StartupCost,
    ShutdownCost,
    PowerRampUp,
    PowerRampDown,
    FlowRampUp,
    FlowRampDown,
    VolumeRampUp,
    VolumeRampDown,
    LevelRampUp,
    LevelRampDown,
    Opening,
    Capacity,
    Inflow,
    GateMin,
    GateMax,
    GrossHeadMin,
    GrossHeadMax,
    StartupGrossHeadMin,
    MinOpen,
    MinRelease,
    ReleasePenalty,
    MinArrival,
    FlowChangeCost,
    FlowCost,
    MaxOpen,
    ReserveAvailable,
    ReserveUpRequirement,
    ReserveDownRequirement,
    ReserveUpPrice,
    ReserveDownPrice,
    ReserveUpMax,
    ReserveDownMax,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OperationalSeries {
    pub object: Object,
    pub attribute: Attribute,
    pub times: Vec<f64>,
    pub values: Vec<f64>,
}
impl OperationalSeries {
    pub(crate) fn at(&self, time: f64, default: Option<f64>, left: bool) -> Option<f64> {
        let k = self
            .times
            .partition_point(|&t| if left { t < time } else { t <= time });
        if k == 0 {
            default
        } else {
            Some(self.values[k - 1])
        }
    }
    pub(crate) fn integral(&self, a: f64, b: f64, default: Option<f64>) -> Option<f64> {
        let mut k = self.times.partition_point(|&t| t <= a);
        let mut rate = self.at(a, default, false)?;
        let mut previous = a;
        let mut integral = 0.;
        while k < self.times.len() && self.times[k] < b {
            integral += rate * (self.times[k] - previous);
            previous = self.times[k];
            rate = self.values[k];
            k += 1;
        }
        Some(integral + rate * (b - previous))
    }
}
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ReservoirOperation {
    pub volume_ramp: RampRates,
    pub level_ramp: RampRates,
    pub level_windows: Vec<crate::LevelWindow>,
    pub history: Option<crate::StorageHistory>,
}
#[derive(Clone, Copy, Default)]
pub(crate) struct ChangeLimit {
    pub up: Option<f64>,
    pub down: Option<f64>,
}
#[derive(Clone)]
pub(crate) struct MachineInterval {
    pub flow: Bounds,
    pub power: Bounds,
    pub forced: Option<bool>,
    pub fixed_power: Option<f64>,
    pub fixed_flow: Option<f64>,
    pub startup_cost: f64,
    pub shutdown_cost: f64,
    pub stopping_power_min: f64,
    pub gross_head_min: Option<f64>,
    pub gross_head_max: Option<f64>,
    pub startup_gross_head_min: Option<f64>,
    pub flow_change: ChangeLimit,
    pub power_change: ChangeLimit,
    /// Power in MW that activation must reach beyond the reserve, upward and
    /// downward. Zero, but for a solve on coarser steps than its check.
    pub reserve_margin: [f64; 2],
}
#[derive(Clone)]
pub(crate) struct PlantInterval {
    pub flow: Bounds,
    pub power: Bounds,
    pub forced: Option<bool>,
    pub fixed_power: Option<f64>,
    pub fixed_flow: Option<f64>,
    pub flow_change: ChangeLimit,
    pub power_change: ChangeLimit,
}
#[derive(Clone)]
pub(crate) struct ReservoirData {
    pub storage: Vec<Bounds>,
    pub interval_storage: Vec<Bounds>,
    pub inflow: Vec<f64>,
    pub volume_change: Vec<ChangeLimit>,
    pub level_change: Vec<ChangeLimit>,
}
/// One selectable gate state. A fixed position has `range = [opening,
/// opening]`. A continuous open range has `opening = range.max` as reference
/// and `resistance` is the least resistance over the range.
#[derive(Clone, Copy)]
pub(crate) struct TunnelPosition {
    pub opening: f64,
    pub resistance: f64,
    pub range: Bounds,
    /// Largest resistance over `range`. Infinite for a passage.
    pub resistance_max: f64,
}
impl TunnelPosition {
    pub fn continuous(&self) -> bool {
        self.range.min < self.range.max
    }
    pub fn contains(&self, opening: f64) -> bool {
        self.range.min <= opening && opening <= self.range.max
    }
    /// Discharge range of this open state over bounded end heads: the union
    /// over its resistance extremes, since flow decreases with resistance.
    /// Mouths raise each end to `max(H, z)` and cap inflow by the inlet weir.
    pub fn discharge_bounds(
        &self,
        tunnel: &crate::Tunnel,
        source: Bounds,
        target: Bounds,
        capacity: Bounds,
    ) -> Bounds {
        let end = |h: Bounds, mouth: Option<crate::TunnelMouth>| {
            mouth.map_or(h, |m| {
                Bounds::new(h.min.max(m.elevation), h.max.max(m.elevation))
            })
        };
        // Inlet weir flow C [H − z]₊^{3/2} at one head; unlimited without a mouth.
        let weir = |h: f64, mouth: Option<crate::TunnelMouth>| {
            mouth.map_or(f64::INFINITY, |m| {
                m.weir_coefficient * (h - m.elevation).max(0.).powf(1.5)
            })
        };
        let (es, et) = (
            end(source, tunnel.source_mouth),
            end(target, tunnel.target_mouth),
        );
        let [a, b] = [self.resistance, self.resistance_max]
            .map(|r| crate::hydraulics::physics::tunnel_discharge_bounds(es, et, r, capacity));
        // Q = clamp(friction flow, −W_b, W_a) is nondecreasing in every argument.
        let clamp = |q: f64, low: f64, high: f64| q.max(low).min(high);
        let (sm, tm) = (tunnel.source_mouth, tunnel.target_mouth);
        Bounds::new(
            clamp(
                a.min.min(b.min),
                -weir(target.max, tm),
                weir(source.min, sm),
            ),
            clamp(
                a.max.max(b.max),
                -weir(target.min, tm),
                weir(source.max, sm),
            ),
        )
    }
}

/// The highest head that either of two nodes may have.
fn highest_head(system: &crate::HydroSystem, (a, b): (usize, usize)) -> f64 {
    let lakes = system.reservoirs.iter();
    let highest: Vec<f64> = lakes
        .map(|r| r.level.trial_level(r.storage.max))
        .chain(system.junctions.iter().map(|j| j.head.max))
        .chain(system.boundaries.iter().map(|b| b.head))
        .collect();
    highest[a].max(highest[b])
}

/// Resistance `R(b)` of an open gate, s²/m⁵: `loss_factor / b` without a
/// gate-loss curve, else `loss_factor + G(b)`.
pub(crate) fn gate_resistance(tunnel: &crate::Tunnel, opening: f64) -> f64 {
    match &tunnel.gate_loss_factor_curve {
        Some(c) => tunnel.loss_factor + c.extended_value(opening),
        None => tunnel.loss_factor / opening,
    }
}

/// The widest opening in `range` with resistance `R(b) = resistance`, or the
/// end of the range whose resistance is nearest. `R` is linear between the
/// knots of a gate-loss curve and `loss_factor / b` without one.
pub(crate) fn opening_at(tunnel: &crate::Tunnel, range: Bounds, resistance: f64) -> f64 {
    let Some(curve) = &tunnel.gate_loss_factor_curve else {
        return (tunnel.loss_factor / resistance).clamp(range.min, range.max);
    };
    let inside = |b: &f64| range.min < *b && *b < range.max;
    let mut knots = vec![range.min];
    knots.extend(curve.coordinates().iter().copied().filter(inside));
    knots.push(range.max);
    let excess = |b: f64| gate_resistance(tunnel, b) - resistance;
    for ends in knots.windows(2).rev() {
        let (narrow, wide) = (excess(ends[0]), excess(ends[1]));
        if narrow * wide <= 0. {
            let share = if narrow == wide {
                1.
            } else {
                narrow / (narrow - wide)
            };
            return ends[0] + share * (ends[1] - ends[0]);
        }
    }
    // Out of reach on one side: take the end with the greater or lesser loss.
    let (narrow, wide) = (
        gate_resistance(tunnel, range.min),
        gate_resistance(tunnel, range.max),
    );
    if (resistance > narrow) == (narrow > wide) {
        range.min
    } else {
        range.max
    }
}

/// The loss law of an adjustable gate, to find its opening.
#[derive(Clone)]
pub(crate) struct GateLaw {
    pub tunnel: std::sync::Arc<crate::Tunnel>,
    pub passage: Option<std::sync::Arc<crate::hydraulics::passage::PreparedPassage>>,
}
impl GateLaw {
    pub fn new(problem: &crate::PreparedProblem<'_>, e: usize) -> Self {
        Self {
            tunnel: std::sync::Arc::new(problem.case().system.tunnels[e].clone()),
            passage: problem.data.topology.passages[e].clone(),
        }
    }
    /// The opening in `range` that passes `flow` between two heads, or else the
    /// one that comes nearest.
    pub fn opening(&self, range: Bounds, source: f64, target: f64, flow: f64) -> f64 {
        if let Some(passage) = &self.passage {
            return passage.opening_for(range, range.max, &[[source, target, flow]]);
        }
        let drop = source - target;
        let resistance = if flow * drop > 0. {
            drop / (flow * flow.abs())
        } else {
            // Only the least flow comes near a flow against the drop.
            f64::INFINITY
        };
        opening_at(&self.tunnel, range, resistance)
    }
}

impl TunnelInterval {
    /// The selectable position that admits `opening`, if any.
    pub fn position_of(&self, opening: f64) -> Option<usize> {
        self.positions.iter().position(|p| p.contains(opening))
    }
}
#[derive(Clone)]
pub(crate) struct TunnelInterval {
    pub capacity: f64,
    pub positions: Vec<TunnelPosition>,
}
#[derive(Clone)]
pub(crate) struct OperatingData {
    pub units: Vec<Vec<MachineInterval>>,
    pub machine_domains: Vec<crate::hydraulics::head_limits::MachineDomain>,
    pub plants: Vec<Vec<PlantInterval>>,
    pub plant_initial_flow: Vec<Option<f64>>,
    pub plant_initial_power: Vec<Option<f64>>,
    pub reservoirs: Vec<ReservoirData>,
    pub tunnels: Vec<Vec<TunnelInterval>>,
    pub river_capacity: Vec<Vec<f64>>,
    pub river_inflow: Vec<Vec<f64>>,
    pub river_min_release: Vec<Vec<f64>>,
    pub river_release_penalty: Vec<Vec<f64>>,
    pub river_min_arrival: Vec<Vec<f64>>,
    pub river_flow_change: Vec<Vec<ChangeLimit>>,
    pub river_change_cost: Vec<Vec<f64>>,
    /// Usage cost of released water, currency per (m³/s)·hour.
    pub river_flow_cost: Vec<Vec<f64>>,
    pub river_startup_cost: Vec<Vec<f64>>,
    pub river_shutdown_cost: Vec<Vec<f64>>,
    pub river_gate: Vec<Vec<Bounds>>,
    pub observed_flow: Vec<Vec<crate::operation::flow_requirements::FlowInterval>>,
}

/// Limits on power computed with coarser time steps, so that power on finer
/// steps obeys `physical`. With `P_fine = P_coarse + δ`, a plan with
/// `P_coarse = P_max` exceeds the limit by `δ`; impose `P_coarse ≤ P_max − δ`.
/// A limit never crosses the opposite one, so prescribed power stays put.
fn move_inward(limits: &mut Bounds, physical: Bounds, coarse: Bounds, fine: Bounds) {
    if fine.max > physical.max {
        let limit = physical.max - (fine.max - coarse.max);
        limits.max = limits.max.min(limit).max(limits.min);
    }
    if fine.min < physical.min {
        let limit = physical.min - (fine.min - coarse.min);
        limits.min = limits.min.max(limit).min(limits.max);
    }
}

impl OperatingData {
    /// Limits for a new solve on coarser time steps, after the plan of the last
    /// one exceeded the `physical` limits on `fine` steps. Discharge and gate
    /// openings are held over each operating interval, but head depends on the
    /// time steps, and with it tunnel flow, stored volume, power, the discharges that the efficiency tables admit and the
    /// power that activated reserves reach. `None` if no limit moves.
    pub fn restricted(
        &self,
        physical: &Self,
        coarse: &OperatingRanges,
        fine: &OperatingRanges,
    ) -> Option<Self> {
        let mut out = self.clone();
        let mut moved = false;
        for (g, row) in out.units.iter_mut().enumerate() {
            for (t, limits) in row.iter_mut().enumerate() {
                let before = (limits.power, limits.flow, limits.reserve_margin);
                let power = physical.units[g][t].power;
                let (coarse_power, fine_power) = (coarse.unit_power[g][t], fine.unit_power[g][t]);
                move_inward(&mut limits.power, power, coarse_power, fine_power);
                let (flow, admitted) = (&mut limits.flow, fine.unit_flow[g][t]);
                flow.min = flow.min.max(admitted.min).min(flow.max);
                flow.max = flow.max.min(admitted.max).max(flow.min);
                for (margin, missing) in limits
                    .reserve_margin
                    .iter_mut()
                    .zip(fine.reserve_shortfall[g][t])
                {
                    *margin += missing;
                }
                moved |= before != (limits.power, limits.flow, limits.reserve_margin);
            }
        }
        for (i, row) in out.plants.iter_mut().enumerate() {
            for (t, limits) in row.iter_mut().enumerate() {
                let before = limits.power;
                let power = physical.plants[i][t].power;
                let (coarse_power, fine_power) = (coarse.plant_power[i][t], fine.plant_power[i][t]);
                move_inward(&mut limits.power, power, coarse_power, fine_power);
                moved |= before != limits.power;
            }
        }
        for (e, row) in out.tunnels.iter_mut().enumerate() {
            for (t, limits) in row.iter_mut().enumerate() {
                let mut flow = Bounds::new(0., limits.capacity);
                let capacity = Bounds::new(0., physical.tunnels[e][t].capacity);
                let (coarse, fine) = (coarse.tunnel_flow[e][t], fine.tunnel_flow[e][t]);
                move_inward(&mut flow, capacity, coarse, fine);
                moved |= flow.max != limits.capacity;
                limits.capacity = flow.max;
            }
        }
        for (r, limits) in out.reservoirs.iter_mut().enumerate() {
            let physical = &physical.reservoirs[r];
            for t in 0..limits.interval_storage.len() {
                let (coarse, fine) = (coarse.storage[r][t], fine.storage[r][t]);
                for (limit, physical, k) in [
                    (
                        &mut limits.interval_storage[t],
                        physical.interval_storage[t],
                        0,
                    ),
                    (&mut limits.storage[t + 1], physical.storage[t + 1], 1),
                ] {
                    let before = *limit;
                    move_inward(limit, physical, coarse[k], fine[k]);
                    moved |= before != *limit;
                }
            }
        }
        moved.then_some(out)
    }
}
type SeriesMap<'a> = HashMap<Attribute, &'a OperationalSeries>;
fn value(
    map: Option<&SeriesMap<'_>>,
    attribute: Attribute,
    t: f64,
    default: Option<f64>,
    left: bool,
) -> Option<f64> {
    map.and_then(|m| m.get(&attribute))
        .map_or(default, |s| s.at(t, default, left))
}
fn change(
    map: Option<&SeriesMap<'_>>,
    attribute: Attribute,
    a: f64,
    b: f64,
    rate: Option<f64>,
) -> Option<f64> {
    map.and_then(|m| m.get(&attribute))
        .map_or_else(|| rate.map(|r| r * (b - a)), |s| s.integral(a, b, rate))
}
fn forced(map: Option<&SeriesMap<'_>>, time: f64) -> Result<Option<bool>, Error> {
    let on = value(map, Attribute::ForcedOn, time, None, false)
        .and_then(|v| if v < 0. { None } else { Some(v != 0.) });
    let maintenance = value(map, Attribute::Maintenance, time, Some(0.), false).unwrap() != 0.;
    if maintenance && on == Some(true) {
        return Err(Error::Input(
            "forced operation conflicts with maintenance".into(),
        ));
    }
    Ok(if maintenance { Some(false) } else { on })
}
impl OperatingData {
    pub fn new(case: &ScheduleCase, topology: &Topology) -> Result<Self, Error> {
        use Attribute::*;
        let system = &case.system;
        let nt = case.prices.len();
        let mut series: HashMap<&Object, SeriesMap<'_>> = HashMap::new();
        let mut seen = HashSet::new();
        for s in &case.operations {
            if !seen.insert((&s.object, s.attribute))
                || s.times.is_empty()
                || s.times.len() != s.values.len()
                || !s.times.iter().chain(&s.values).all(|v| v.is_finite())
                || !s.times.windows(2).all(|w| w[1] > w[0])
            {
                return Err(Error::Input(
                    "operating series need unique attributes and paired, ordered finite data"
                        .into(),
                ));
            }
            if s.times
                .iter()
                .any(|&t| case.grid[0] < t && t < case.grid[nt] && !case.grid.contains(&t))
            {
                return Err(Error::Input(
                    "control grid must include every operating change inside the horizon".into(),
                ));
            }
            let allowed = match &s.object {
                Object::Unit(name) => {
                    system.units.iter().any(|x| &x.name == name)
                        && matches!(
                            s.attribute,
                            GrossHeadMin
                                | GrossHeadMax
                                | StartupGrossHeadMin
                                | FlowMin
                                | FlowMax
                                | PowerMin
                                | PowerMax
                                | ForcedOn
                                | Maintenance
                                | Power
                                | Discharge
                                | StartupCost
                                | ShutdownCost
                                | PowerRampUp
                                | PowerRampDown
                                | FlowRampUp
                                | FlowRampDown
                                | ReserveAvailable
                        )
                }
                Object::Plant(name) => {
                    system.plants.iter().any(|x| &x.name == name)
                        && matches!(
                            s.attribute,
                            FlowMin
                                | FlowMax
                                | PowerMin
                                | PowerMax
                                | ForcedOn
                                | Maintenance
                                | Power
                                | Discharge
                                | PowerRampUp
                                | PowerRampDown
                                | FlowRampUp
                                | FlowRampDown
                        )
                }
                Object::Reservoir(name) => {
                    system.reservoirs.iter().any(|x| &x.name == name)
                        && matches!(
                            s.attribute,
                            StorageMin
                                | StorageMax
                                | Inflow
                                | VolumeRampUp
                                | VolumeRampDown
                                | LevelRampUp
                                | LevelRampDown
                        )
                }
                Object::Tunnel(name) => {
                    system.tunnels.iter().any(|x| &x.name == name)
                        && matches!(s.attribute, Capacity | Opening)
                }
                Object::TunnelInterlock(name) => {
                    system.tunnel_interlocks.iter().any(|r| &r.name == name)
                        && matches!(s.attribute, MinOpen | MaxOpen)
                }
                Object::FlowRequirement(name) => {
                    case.flow_requirements.iter().any(|r| &r.name == name)
                        && matches!(s.attribute, FlowMin | FlowMax | Inflow)
                }
                Object::ReserveGroup(name) => {
                    case.reserve_groups.iter().any(|group| &group.name == name)
                        && matches!(
                            s.attribute,
                            ReserveUpRequirement
                                | ReserveDownRequirement
                                | ReserveUpPrice
                                | ReserveDownPrice
                                | ReserveUpMax
                                | ReserveDownMax
                        )
                }
                Object::River(name) => {
                    system.rivers.iter().any(|x| {
                        &x.name == name
                            && (!x.law.is_delta()
                                || matches!(
                                    s.attribute,
                                    Capacity | FlowRampUp | FlowRampDown | FlowChangeCost
                                ))
                            && (system.reservoirs.iter().any(|r| r.name == x.source)
                                || !matches!(s.attribute, GateMin | GateMax))
                            && (!matches!(s.attribute, StartupCost | ShutdownCost)
                                || x.operation.minimum_on_flow.is_some())
                    }) && matches!(
                        s.attribute,
                        Capacity
                            | Inflow
                            | GateMin
                            | GateMax
                            | MinRelease
                            | ReleasePenalty
                            | MinArrival
                            | FlowRampUp
                            | FlowRampDown
                            | FlowChangeCost
                            | FlowCost
                            | StartupCost
                            | ShutdownCost
                    )
                }
            };
            if !allowed {
                return Err(Error::Input(format!(
                    "unsupported operating attribute {:?} on {:?}",
                    s.attribute, s.object
                )));
            }
            if let Object::Tunnel(name) = &s.object
                && s.attribute == Opening
            {
                let e = system.tunnels.iter().find(|e| &e.name == name).unwrap();
                let admitted = |v: &f64| {
                    e.gate_positions.contains(v)
                        || e.continuous_opening
                            .is_some_and(|r| r.min <= *v && *v <= r.max)
                };
                if (!e.gate_positions.is_empty() || e.continuous_opening.is_some())
                    && !s.values.iter().all(admitted)
                {
                    return Err(Error::Input(format!(
                        "{name}: opening schedule must select declared gate positions"
                    )));
                }
            }
            let valid = if matches!(s.object, Object::FlowRequirement(_))
                && matches!(s.attribute, FlowMin | FlowMax)
            {
                true
            } else {
                match s.attribute {
                    MinOpen | MaxOpen => s.values.iter().all(|v| *v >= 0. && v.fract() == 0.),
                    ForcedOn => s.values.iter().all(|v| [-1., 0., 1.].contains(v)),
                    ReserveUpPrice | ReserveDownPrice => true,
                    Maintenance | ReserveAvailable => s.values.iter().all(|v| [0., 1.].contains(v)),
                    Opening | GateMin | GateMax => s.values.iter().all(|v| (0. ..=1.).contains(v)),
                    _ => s.values.iter().all(|v| *v >= 0.),
                }
            };
            if !valid {
                return Err(Error::Input(
                    "invalid operating bound, rate or state".into(),
                ));
            }
            let static_range = match &s.object {
                Object::Unit(name) => {
                    let u = system.units.iter().find(|u| &u.name == name).unwrap();
                    match s.attribute {
                        FlowMin => Some((u.flow.min, f64::INFINITY)),
                        FlowMax => Some((0., u.flow.max)),
                        PowerMin => Some((u.power.min, f64::INFINITY)),
                        PowerMax => Some((0., u.power.max)),
                        _ => None,
                    }
                }
                Object::Reservoir(name) => {
                    let r = system.reservoirs.iter().find(|r| &r.name == name).unwrap();
                    match s.attribute {
                        StorageMin => Some((r.storage.min, f64::INFINITY)),
                        StorageMax => Some((0., r.storage.max)),
                        _ => None,
                    }
                }
                Object::Tunnel(name) if s.attribute == Capacity => Some((
                    0.,
                    system
                        .tunnels
                        .iter()
                        .find(|r| &r.name == name)
                        .unwrap()
                        .capacity,
                )),
                Object::TunnelInterlock(name) => Some((
                    0.,
                    system
                        .tunnel_interlocks
                        .iter()
                        .find(|r| &r.name == name)
                        .unwrap()
                        .tunnels
                        .len() as f64,
                )),
                Object::FlowRequirement(_) | Object::ReserveGroup(_) => None,
                Object::River(name) => {
                    let r = system.rivers.iter().find(|r| &r.name == name).unwrap();
                    match s.attribute {
                        MinRelease => Some((0., r.capacity)),
                        MinArrival | ReleasePenalty => Some((0., f64::INFINITY)),
                        Capacity => Some((0., r.capacity)),
                        GateMin => Some((r.gate.min, 1.)),
                        GateMax => Some((0., r.gate.max)),
                        _ => None,
                    }
                }
                Object::Plant(name) => {
                    let p = system.plants.iter().find(|p| &p.name == name).unwrap();
                    match s.attribute {
                        FlowMin => Some((p.flow_min, f64::INFINITY)),
                        PowerMin => Some((p.power_min, f64::INFINITY)),
                        FlowMax => Some((
                            0.,
                            p.flow_max.unwrap_or_else(|| {
                                system
                                    .units
                                    .iter()
                                    .filter(|u| u.plant == *name)
                                    .map(|u| u.flow.max)
                                    .sum()
                            }),
                        )),
                        PowerMax => Some((
                            0.,
                            p.power_max.unwrap_or_else(|| {
                                system
                                    .units
                                    .iter()
                                    .filter(|u| u.plant == *name)
                                    .map(|u| u.power.max)
                                    .sum()
                            }),
                        )),
                        _ => None,
                    }
                }
                _ => None,
            };
            if static_range.is_some_and(|(lo, hi)| s.values.iter().any(|v| *v < lo || *v > hi)) {
                return Err(Error::Input(
                    "operating bounds may only tighten the static domain, including future data"
                        .into(),
                ));
            }
            series.entry(&s.object).or_default().insert(s.attribute, s);
        }
        let mut units = Vec::new();
        for u in &system.units {
            let object = Object::Unit(u.name.clone());
            let m = series.get(&object);
            let mut intervals: Vec<MachineInterval> = Vec::new();
            for t in 0..nt {
                let time = case.grid[t];
                let b = time + (case.grid[t + 1] - time) / 2.;
                let a = if t == 0 {
                    time - u.operation.initial_interval_hours / 2.
                } else {
                    (case.grid[t - 1] + time) / 2.
                };
                let flow = Bounds::new(
                    value(m, FlowMin, time, Some(u.flow.min), false).unwrap(),
                    value(m, FlowMax, time, Some(u.flow.max), false).unwrap(),
                );
                let power = Bounds::new(
                    value(m, PowerMin, time, Some(u.power.min), false).unwrap(),
                    value(m, PowerMax, time, Some(u.power.max), false).unwrap(),
                );
                if flow.min < u.flow.min
                    || flow.max > u.flow.max
                    || flow.min > flow.max
                    || power.min < u.power.min
                    || power.max > u.power.max
                    || power.min > power.max
                {
                    return Err(Error::Input(format!(
                        "{}: operating bounds may only tighten the static domain",
                        u.name
                    )));
                }
                let fixed_power = value(m, Power, time, None, false);
                let fixed_flow = value(m, Discharge, time, None, false);
                let mut state = forced(m, time)?;
                if fixed_power.is_some_and(|p| p > 0.) || fixed_flow.is_some_and(|q| q > 0.) {
                    if state == Some(false) {
                        return Err(Error::Input(format!(
                            "{}: positive output requested while stopped",
                            u.name
                        )));
                    }
                    state = Some(true);
                }
                if let Some(fixed) = case.commitment.get(&u.name) {
                    if state.is_some_and(|on| on != fixed[t]) {
                        return Err(Error::Input(format!(
                            "{}: prescribed state conflicts with operating data",
                            u.name
                        )));
                    }
                    state = Some(fixed[t]);
                }
                if fixed_power.is_some_and(|p| p != 0. && !power.contains(p))
                    || fixed_flow.is_some_and(|q| q != 0. && !flow.contains(q))
                {
                    return Err(Error::Input(format!(
                        "{}: requested output outside operating range",
                        u.name
                    )));
                }
                let stopping_power_min = if t == 0 {
                    value(m, PowerMin, time, Some(u.power.min), true).unwrap()
                } else {
                    intervals[t - 1].power.min
                };
                let gross_head_min = value(m, GrossHeadMin, time, u.gross_head_min, false);
                let gross_head_max = value(m, GrossHeadMax, time, u.gross_head_max, false);
                if matches!((gross_head_min,gross_head_max),(Some(a),Some(b)) if a>b) {
                    return Err(Error::Input(format!(
                        "{}: inconsistent gross head limits",
                        u.name
                    )));
                }
                intervals.push(MachineInterval {
                    gross_head_min,
                    gross_head_max,
                    startup_gross_head_min: value(
                        m,
                        StartupGrossHeadMin,
                        time,
                        u.startup_gross_head_min,
                        false,
                    ),
                    flow,
                    power,
                    forced: state,
                    fixed_power,
                    fixed_flow,
                    startup_cost: value(
                        m,
                        StartupCost,
                        time,
                        Some(u.operation.startup_cost),
                        false,
                    )
                    .unwrap(),
                    shutdown_cost: value(
                        m,
                        ShutdownCost,
                        time,
                        Some(u.operation.shutdown_cost),
                        false,
                    )
                    .unwrap(),
                    stopping_power_min,
                    flow_change: ChangeLimit {
                        up: change(m, FlowRampUp, a, b, u.operation.flow_ramp.up),
                        down: change(m, FlowRampDown, a, b, u.operation.flow_ramp.down),
                    },
                    power_change: ChangeLimit {
                        up: change(m, PowerRampUp, a, b, u.operation.power_ramp.up),
                        down: change(m, PowerRampDown, a, b, u.operation.power_ramp.down),
                    },
                    reserve_margin: [0.; 2],
                });
            }
            units.push(intervals);
        }
        let mut plants = Vec::new();
        let mut plant_initial_flow = Vec::new();
        let mut plant_initial_power = Vec::new();
        for (i, p) in system.plants.iter().enumerate() {
            let object = Object::Plant(p.name.clone());
            let m = series.get(&object);
            let mut intervals = Vec::new();
            let qmax = p.flow_max.unwrap_or_else(|| {
                topology.plant_units[i]
                    .iter()
                    .map(|&g| system.units[g].flow.max)
                    .sum()
            });
            let pmax = p.power_max.unwrap_or_else(|| {
                topology.plant_units[i]
                    .iter()
                    .map(|&g| system.units[g].power.max)
                    .sum()
            });
            let op = &topology.plant_operation[i];
            let history = |power: bool| -> Result<(Option<f64>, f64), Error> {
                let (explicit, up, down, up_attribute, down_attribute) = if power {
                    (
                        p.operation.initial_power,
                        op.power_ramp.up,
                        op.power_ramp.down,
                        PowerRampUp,
                        PowerRampDown,
                    )
                } else {
                    (
                        p.operation.initial_flow,
                        op.flow_ramp.up,
                        op.flow_ramp.down,
                        FlowRampUp,
                        FlowRampDown,
                    )
                };
                if explicit.is_some() {
                    return Ok((explicit, p.operation.initial_interval_hours));
                }
                let enabled = up.is_some()
                    || down.is_some()
                    || m.is_some_and(|m| {
                        m.contains_key(&up_attribute) || m.contains_key(&down_attribute)
                    });
                if !enabled {
                    return Ok((None, p.operation.initial_interval_hours));
                }
                let values: Option<Vec<_>> = topology.plant_units[i]
                    .iter()
                    .map(|&g| {
                        if power {
                            system.units[g].operation.initial_power
                        } else {
                            system.units[g].operation.initial_flow
                        }
                    })
                    .collect();
                let Some(values) = values else {
                    return Ok((None, p.operation.initial_interval_hours));
                };
                let hours = system.units[topology.plant_units[i][0]]
                    .operation
                    .initial_interval_hours;
                if topology.plant_units[i]
                    .iter()
                    .any(|&g| system.units[g].operation.initial_interval_hours != hours)
                {
                    return Err(Error::Input(format!(
                        "{}: supply aggregate history when observation durations differ",
                        p.name
                    )));
                }
                Ok((Some(values.iter().sum()), hours))
            };
            let (initial_q, q_hours) = history(false)?;
            let (initial_p, p_hours) = history(true)?;
            plant_initial_flow.push(initial_q);
            plant_initial_power.push(initial_p);
            for t in 0..nt {
                let time = case.grid[t];
                let b = time + (case.grid[t + 1] - time) / 2.;
                let a = if t == 0 {
                    time - q_hours / 2.
                } else {
                    (case.grid[t - 1] + time) / 2.
                };
                let flow = Bounds::new(
                    value(m, FlowMin, time, Some(p.flow_min), false).unwrap(),
                    value(m, FlowMax, time, Some(qmax), false).unwrap(),
                );
                let power = Bounds::new(
                    value(m, PowerMin, time, Some(p.power_min), false).unwrap(),
                    value(m, PowerMax, time, Some(pmax), false).unwrap(),
                );
                if flow.min < p.flow_min
                    || flow.max > qmax
                    || flow.min > flow.max
                    || power.min < p.power_min
                    || power.max > pmax
                    || power.min > power.max
                {
                    return Err(Error::Input(format!(
                        "{}: invalid plant operating bounds",
                        p.name
                    )));
                }
                let power_a = if t == 0 { time - p_hours / 2. } else { a };
                let fixed_power = value(m, Power, time, None, false);
                let fixed_flow = value(m, Discharge, time, None, false);
                let mut state = forced(m, time)?;
                if fixed_power.is_some_and(|v| v > 0.) || fixed_flow.is_some_and(|v| v > 0.) {
                    if state == Some(false) {
                        return Err(Error::Input(format!(
                            "{}: positive output requested while stopped",
                            p.name
                        )));
                    }
                    state = Some(true);
                }
                if fixed_power.is_some_and(|v| v != 0. && !power.contains(v))
                    || fixed_flow.is_some_and(|v| v != 0. && !flow.contains(v))
                {
                    return Err(Error::Input(format!(
                        "{}: requested output outside plant limits",
                        p.name
                    )));
                }
                let members = &topology.plant_units[i];
                if members
                    .iter()
                    .all(|&g| case.commitment.contains_key(&system.units[g].name))
                {
                    let prescribed = members
                        .iter()
                        .any(|&g| case.commitment[&system.units[g].name][t]);
                    if state.is_some_and(|state| state != prescribed) {
                        return Err(Error::Input(format!(
                            "{}: prescribed states conflict with plant operation",
                            p.name
                        )));
                    }
                }
                intervals.push(PlantInterval {
                    flow,
                    power,
                    forced: state,
                    fixed_power,
                    fixed_flow,
                    flow_change: ChangeLimit {
                        up: change(m, FlowRampUp, a, b, op.flow_ramp.up),
                        down: change(m, FlowRampDown, a, b, op.flow_ramp.down),
                    },
                    power_change: ChangeLimit {
                        up: change(m, PowerRampUp, power_a, b, op.power_ramp.up),
                        down: change(m, PowerRampDown, power_a, b, op.power_ramp.down),
                    },
                });
            }
            plants.push(intervals);
        }
        let mut reservoirs = Vec::new();
        for (r, reservoir) in system.reservoirs.iter().enumerate() {
            let object = Object::Reservoir(reservoir.name.clone());
            let m = series.get(&object);
            let mut storage = Vec::new();
            for &time in &case.grid {
                let min = value(m, StorageMin, time, Some(reservoir.storage.min), false).unwrap();
                let max = value(m, StorageMax, time, Some(reservoir.storage.max), false).unwrap();
                let bound = if time == case.grid[0] {
                    Bounds::new(min, max)
                } else {
                    Bounds::new(
                        min.max(
                            value(m, StorageMin, time, Some(reservoir.storage.min), true).unwrap(),
                        ),
                        max.min(
                            value(m, StorageMax, time, Some(reservoir.storage.max), true).unwrap(),
                        ),
                    )
                };
                if bound.min < reservoir.storage.min
                    || bound.max > reservoir.storage.max
                    || bound.min > bound.max
                {
                    return Err(Error::Input(format!(
                        "{}: invalid storage limits",
                        reservoir.name
                    )));
                }
                storage.push(bound);
            }
            if !storage[0].contains(reservoir.initial_storage) {
                return Err(Error::Input(format!(
                    "{}: initial volume outside operating limits",
                    reservoir.name
                )));
            }
            let mut interval_storage = Vec::new();
            let mut inflow = Vec::new();
            let mut volume_change = Vec::new();
            let mut level_change = Vec::new();
            for t in 0..nt {
                let (a, b) = (case.grid[t], case.grid[t + 1]);
                interval_storage.push(Bounds::new(
                    value(m, StorageMin, a, Some(reservoir.storage.min), false).unwrap(),
                    value(m, StorageMax, a, Some(reservoir.storage.max), false).unwrap(),
                ));
                inflow.push(value(m, Inflow, a, Some(case.inflow(r, t)), false).unwrap());
                volume_change.push(ChangeLimit {
                    up: change(m, VolumeRampUp, a, b, reservoir.operation.volume_ramp.up),
                    down: change(
                        m,
                        VolumeRampDown,
                        a,
                        b,
                        reservoir.operation.volume_ramp.down,
                    ),
                });
                level_change.push(ChangeLimit {
                    up: change(m, LevelRampUp, a, b, reservoir.operation.level_ramp.up),
                    down: change(m, LevelRampDown, a, b, reservoir.operation.level_ramp.down),
                });
            }
            reservoirs.push(ReservoirData {
                storage,
                interval_storage,
                inflow,
                volume_change,
                level_change,
            });
        }
        let mut tunnels = Vec::new();
        for (e, tunnel) in system.tunnels.iter().enumerate() {
            let object = Object::Tunnel(tunnel.name.clone());
            let m = series.get(&object);
            let mut intervals = Vec::new();
            for &time in &case.grid[..nt] {
                let capacity = value(m, Capacity, time, Some(tunnel.capacity), false).unwrap();
                if capacity > tunnel.capacity {
                    return Err(Error::Input(format!(
                        "{}: operating capacity exceeds static domain",
                        tunnel.name
                    )));
                }
                let prescribed = value(m, Opening, time, None, false);
                let permitted =
                    if tunnel.gate_positions.is_empty() && tunnel.continuous_opening.is_none() {
                        vec![value(m, Opening, time, Some(tunnel.opening), false).unwrap()]
                    } else if let Some(opening) = prescribed {
                        vec![opening]
                    } else {
                        tunnel.gate_positions.clone()
                    };
                let mut positions = Vec::new();
                for opening in permitted {
                    let resistance = if opening == 0. {
                        tunnel.loss_factor
                    } else {
                        if let Some(c) = &tunnel.gate_loss_factor_curve {
                            c.value(opening)?;
                        }
                        gate_resistance(tunnel, opening)
                    };
                    if !resistance.is_finite() {
                        return Err(Error::Input(format!(
                            "{}: nonfinite tunnel resistance",
                            tunnel.name
                        )));
                    }
                    positions.push(TunnelPosition {
                        opening,
                        resistance,
                        range: Bounds::new(opening, opening),
                        resistance_max: resistance,
                    });
                }
                if let (Some(range), None) = (tunnel.continuous_opening, prescribed) {
                    // Extremes of R over the range: its ends and interior knots.
                    let (lo, hi) = tunnel
                        .gate_loss_factor_curve
                        .iter()
                        .flat_map(|c| c.coordinates().iter().copied())
                        .filter(|&b| range.min < b && b < range.max)
                        .chain([range.min, range.max])
                        .map(|b| gate_resistance(tunnel, b))
                        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), r| {
                            (lo.min(r), hi.max(r))
                        });
                    positions.push(TunnelPosition {
                        opening: range.max,
                        resistance: lo,
                        range,
                        resistance_max: hi,
                    });
                }
                if let Some(passage) = &tunnel.passage {
                    for position in &positions {
                        passage
                            .validate_openings(position.range)
                            .map_err(|e| Error::Input(format!("{}: {e}", tunnel.name)))?;
                    }
                    // A passage has no resistance of its own. State the least
                    // over all levels; near its sill it has no greatest.
                    let law = topology.passages[e].as_ref().expect("a prepared passage");
                    let highest = highest_head(system, topology.tunnel_nodes[e]);
                    for position in positions.iter_mut().filter(|p| p.opening > 0.) {
                        position.resistance = law.law(position.range.max).least_loss(highest);
                        position.resistance_max = f64::INFINITY;
                    }
                }
                intervals.push(TunnelInterval {
                    capacity,
                    positions,
                });
            }
            tunnels.push(intervals);
        }
        let mut river_gate = Vec::new();
        let mut river_capacity = Vec::new();
        let mut river_inflow = Vec::new();
        let mut river_min_release = Vec::new();
        let mut river_release_penalty = Vec::new();
        let mut river_min_arrival = Vec::new();
        let mut river_flow_change = Vec::new();
        let mut river_change_cost = Vec::new();
        let mut river_flow_cost = Vec::new();
        let mut river_startup_cost = Vec::new();
        let mut river_shutdown_cost = Vec::new();
        for river in &system.rivers {
            river.operation.validate(&case.grid)?;
            let object = Object::River(river.name.clone());
            let m = series.get(&object);
            let mut gates = Vec::new();
            let mut cap = Vec::new();
            let mut inflow = Vec::new();
            let mut minimum = Vec::new();
            let mut penalties = Vec::new();
            let mut arrival = Vec::new();
            let mut ramps = Vec::new();
            let mut costs = Vec::new();
            let mut usage = Vec::new();
            let mut starts = Vec::new();
            let mut stops = Vec::new();
            let prior = river.previous_release();
            if prior.is_some_and(|(q, _)| q < 0.) && !river.law.is_delta() {
                return Err(Error::Input(
                    "directed river initial releases must be nonnegative".into(),
                ));
            }
            if let Some(minimum) = river.operation.minimum_on_flow
                && (river.law.is_delta()
                    || minimum > river.capacity
                    || prior.is_none_or(|(q, _)| q != 0. && q < minimum))
            {
                return Err(Error::Input("river flow commitment requires a positive on minimum within capacity and zero or on-state initial release".into()));
            }
            for (t, &time) in case.grid[..nt].iter().enumerate() {
                let c = value(m, Capacity, time, Some(river.capacity), false).unwrap();
                let q = value(m, Inflow, time, Some(river.inflow), false).unwrap();
                let minimum_release = value(m, MinRelease, time, Some(0.), false).unwrap();
                let penalty = value(m, ReleasePenalty, time, Some(0.), false).unwrap();
                let seconds = (case.grid[t + 1] - time) * 3600.;
                if c > river.capacity
                    || q > c
                    || (minimum_release > c && penalty == 0.)
                    || !(penalty * seconds * river.capacity).is_finite()
                {
                    return Err(Error::Input(format!(
                        "{}: invalid river capacity/inflow",
                        river.name
                    )));
                }
                let lo = value(m, GateMin, time, Some(river.gate.min), false).unwrap();
                let hi = value(m, GateMax, time, Some(river.gate.max), false).unwrap();
                if lo < river.gate.min
                    || hi > river.gate.max
                    || lo > hi
                    || (matches!(river.law, crate::RiverLaw::Weir { .. }) && hi < 1.)
                {
                    return Err(Error::Input(format!(
                        "{}: invalid river gate limits",
                        river.name
                    )));
                }
                gates.push(if matches!(river.law, crate::RiverLaw::Weir { .. }) {
                    Bounds::new(1., 1.)
                } else {
                    Bounds::new(lo, hi)
                });
                minimum.push(minimum_release);
                penalties.push(penalty);
                arrival.push(
                    value(
                        m,
                        MinArrival,
                        time,
                        Some(river.operation.minimum_arrival),
                        false,
                    )
                    .unwrap(),
                );
                let a = if t == 0 {
                    time - prior.map_or(river.operation.initial_interval_hours, |(_, dt)| dt) / 2.
                } else {
                    case.grid[t - 1] + (time - case.grid[t - 1]) / 2.
                };
                let b = time + (case.grid[t + 1] - time) / 2.;
                let ramp = ChangeLimit {
                    up: change(m, FlowRampUp, a, b, river.operation.flow_ramp.up),
                    down: change(m, FlowRampDown, a, b, river.operation.flow_ramp.down),
                };
                if !a.is_finite()
                    || !b.is_finite()
                    || b <= a
                    || ramp.up.into_iter().chain(ramp.down).any(|v| !v.is_finite())
                {
                    return Err(Error::Input(
                        "river ramp observation times and allowances must be finite".into(),
                    ));
                }
                ramps.push(ramp);
                costs.push(
                    value(
                        m,
                        FlowChangeCost,
                        time,
                        Some(river.operation.flow_change_cost),
                        false,
                    )
                    .unwrap(),
                );
                let flow_cost =
                    value(m, FlowCost, time, Some(river.operation.flow_cost), false).unwrap();
                if river.law.is_delta() && flow_cost != 0. {
                    return Err(Error::Input(format!(
                        "{}: a signed channel has no usage cost",
                        river.name
                    )));
                }
                usage.push(flow_cost);
                starts.push(
                    value(
                        m,
                        StartupCost,
                        time,
                        Some(river.operation.startup_cost),
                        false,
                    )
                    .unwrap(),
                );
                stops.push(
                    value(
                        m,
                        ShutdownCost,
                        time,
                        Some(river.operation.shutdown_cost),
                        false,
                    )
                    .unwrap(),
                );
                cap.push(c);
                inflow.push(q);
            }
            river_gate.push(gates);
            river_capacity.push(cap);
            river_inflow.push(inflow);
            river_min_release.push(minimum);
            river_release_penalty.push(penalties);
            river_min_arrival.push(arrival);
            river_flow_change.push(ramps);
            river_change_cost.push(costs);
            river_flow_cost.push(usage);
            river_startup_cost.push(starts);
            river_shutdown_cost.push(stops);
        }
        let mut observed_flow = Vec::new();
        for r in &case.flow_requirements {
            let object = Object::FlowRequirement(r.name.clone());
            let m = series.get(&object);
            let mut intervals = Vec::new();
            for &time in &case.grid[..nt] {
                let bounds = Bounds::new(
                    value(m, FlowMin, time, Some(r.min_flow), false).unwrap(),
                    value(m, FlowMax, time, r.max_flow, false).unwrap_or(f64::INFINITY),
                );
                if bounds.min > bounds.max {
                    return Err(Error::Input(format!(
                        "{}: inconsistent observed flow bounds",
                        r.name
                    )));
                }
                intervals.push(crate::operation::flow_requirements::FlowInterval {
                    inflow: value(m, Inflow, time, Some(r.inflow), false).unwrap(),
                    bounds,
                });
            }
            observed_flow.push(intervals);
        }
        Ok(Self {
            observed_flow,
            machine_domains: system
                .units
                .iter()
                .map(crate::hydraulics::head_limits::required_constraints)
                .collect(),
            units,
            plants,
            plant_initial_flow,
            plant_initial_power,
            reservoirs,
            tunnels,
            river_capacity,
            river_inflow,
            river_min_release,
            river_release_penalty,
            river_min_arrival,
            river_flow_change,
            river_change_cost,
            river_flow_cost,
            river_startup_cost,
            river_shutdown_cost,
            river_gate,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_plan_at_the_moved_power_limit_obeys_the_physical_limit_on_finer_steps() {
        let physical = Bounds::new(3., 17.);
        // Finer steps change power by δ, whether or not the plan was at a limit.
        for (coarse, delta) in [(17., 2e-5), (16.9, 0.3), (3., -4e-5), (3.1, -0.2)] {
            let mut limits = physical;
            let range = |power| Bounds::new(power, power);
            move_inward(&mut limits, physical, range(coarse), range(coarse + delta));
            let plan = coarse.clamp(limits.min, limits.max);
            let fine = plan + delta;
            assert!(physical.min - 1e-12 <= fine && fine <= physical.max + 1e-12);
            assert!(physical.min <= limits.min && limits.max <= physical.max);
        }
        // Prescribed power cannot move.
        let fixed = Bounds::new(10., 10.);
        let mut limits = fixed;
        move_inward(&mut limits, fixed, fixed, Bounds::new(10.1, 10.1));
        assert_eq!((limits.min, limits.max), (10., 10.));
    }

    #[test]
    fn the_opening_inverts_the_resistance_and_stops_at_the_range() {
        let range = Bounds::new(0.1, 1.);
        let plain = crate::Tunnel::new("Gate", "A", "B", 10., 0.02);
        let mut curved = plain.clone();
        let losses = vec![5., 0.4, 0.];
        curved.gate_loss_factor_curve =
            Some(crate::TableCurve::new(vec![0.1, 0.3, 1.], losses).unwrap());
        for tunnel in [&plain, &curved] {
            for opening in [0.1, 0.17, 0.3, 0.62, 1.] {
                let found = opening_at(tunnel, range, gate_resistance(tunnel, opening));
                assert!((found - opening).abs() < 1e-12, "{found} {opening}");
            }
            assert_eq!(opening_at(tunnel, range, 0.), range.max);
            assert_eq!(opening_at(tunnel, range, f64::INFINITY), range.min);
        }
    }
}
