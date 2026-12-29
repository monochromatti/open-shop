//! Equipment limits at hydraulic vertices, with controls held over each
//! operating interval. Instantaneous pressure equations do not advance storage.

use crate::hydraulics::passage::TunnelLaw;
use crate::numerics::accuracy::{HEAD, PHYSICAL};
use crate::{
    Bounds, Error, PreparedProblem, Schedule,
    numerics::LinearForm,
    operation::data::{output_range, output_scales},
    river::Routing,
};
use std::sync::Arc;

mod equations;
pub(crate) use equations::HeldDispatch;

struct LevelCrossing<'a> {
    interval: usize,
    fraction: f64,
    reservoir: usize,
    volume: f64,
    segment: &'a [(f64, LinearForm)],
    alpha: f64,
    speed: f64, // signed storage change on this segment in m³/h
}

/// Time in hours within which a level crossing and another event coincide. Limits
/// that far apart are equally active, so each needs the slopes on both sides.
const COINCIDENCE: f64 = 1e-6;

/// First variation of a pressure observation that moves with a level crossing,
/// used only by pricing. The crossing is where `C = K`.
struct CrossingDerivative {
    reservoir: usize,
    volume: f64,
    /// Rate of storage of each reservoir over that of the crossing one, for an
    /// increase of `C − K`.
    rate_ratios: Vec<f64>,
    chord_offset: LinearForm,
}

/// A level that changes at different rates for a loss and a gain, used only by
/// pricing. With a volume `V` and a change `s`, it moves by
/// `slope dV + drop min(ds, 0)`.
#[derive(Clone)]
struct OneSidedLevel {
    reservoir: usize,
    /// Volume at the instant, m³.
    volume: f64,
    slope: f64,
    drop: f64,
    /// Volume at which the level or an outlet changes slope. Then `s = V`. Without
    /// one, the instant moves with a crossing that changes the rate of storage,
    /// and `s` is the volume of the crossing reservoir.
    knot: Option<f64>,
}

#[derive(Clone)]
pub(crate) struct OperatingPoint {
    pub interval: usize,
    pub fraction: f64,
    time: f64,
    crossing: Option<Arc<CrossingDerivative>>,
    one_sided: Vec<OneSidedLevel>,
    owners: Vec<bool>,
    groups: Vec<bool>,
    plants: Vec<bool>,
    storage: Arc<[(usize, f64, LinearForm)]>,
}
#[derive(Clone)]
pub(crate) struct OperatingPoints {
    points: Vec<Arc<OperatingPoint>>,
    cuts: Arc<[Vec<f64>]>,
}

/// Quantities that depend on the time steps while discharge is held: storage,
/// tunnel flow and head, and what depends on head. Ranges are over each operating
/// interval. Without a running unit, a range of power is empty: its least value
/// exceeds its largest.
pub(crate) struct OperatingRanges {
    /// Storage of each reservoir at the operating times, m³.
    pub storage: Vec<Vec<f64>>,
    /// Storage of each reservoir over each interval with its ends, m³.
    pub interval_storage: Vec<Vec<Bounds>>,
    /// Flow of each tunnel, m³/s.
    pub tunnel_flow: Vec<Vec<Bounds>>,
    /// Head of each junction, m.
    pub junction_head: Vec<Vec<Bounds>>,
    /// Power of each unit, MW.
    pub unit_power: Vec<Vec<Bounds>>,
    /// Discharges that the efficiency table admits at every head, m³/s.
    pub unit_flow: Vec<Vec<Bounds>>,
    /// Power of each plant, MW.
    pub plant_power: Vec<Vec<Bounds>>,
    /// Power that activated reserve lacks, by unit, MW upward and downward.
    pub reserve_shortfall: Vec<Vec<[f64; 2]>>,
}

fn membership_from_owners(
    owners: &[bool],
    layout: &crate::model::time_layout::HydraulicLayout,
    topology: &crate::model::Topology,
    case: &crate::ScheduleCase,
) -> (Vec<bool>, Vec<bool>) {
    // A machine needs its two endpoint pressure systems at an observation;
    // no unrelated pressure system or plant is introduced by that time.
    let mut groups = owners.to_vec();
    let mut plants = vec![false; topology.plant_units.len()];
    for (i, members) in topology.plant_units.iter().enumerate() {
        let (a, b) = topology.unit_nodes[members[0]];
        let (a, b) = (layout.component(a), layout.component(b));
        if owners[a] || owners[b] {
            plants[i] = true;
            groups[a] = true;
            groups[b] = true;
        }
    }
    for (i, members) in topology.plant_units.iter().enumerate() {
        if members
            .iter()
            .any(|&g| case.system.units[g].pump_characteristic.is_some())
        {
            let (a, b) = topology.unit_nodes[members[0]];
            if groups[layout.component(a).min(layout.component(b))] {
                plants[i] = true;
            }
        }
    }
    (groups, plants)
}

/// Rate of storage of reservoir `r` at a time, m³/h.
fn storage_rate(
    p: &PreparedProblem<'_>,
    schedule: &Schedule,
    columns: &[f64],
    r: usize,
    time: f64,
) -> f64 {
    let (mesh, v) = (p.layout.node(r), &schedule.storage[r]);
    let t = mesh.cell_at(time);
    let (start, end) = (mesh.grid[t], mesh.grid[t + 1]);
    let paths = &p.routing.paths;
    (v[t + 1] - v[t]) / mesh.dt[t] + paths.storage_correction_rate(r, start, end, time, columns)
}

fn precompute_level_cuts(case: &crate::ScheduleCase) -> Arc<[Vec<f64>]> {
    case.system
        .reservoirs
        .iter()
        .map(|reservoir| {
            let mut cuts = match &reservoir.level {
                crate::StorageCurve::Table(curve) => curve.coordinates().to_vec(),
                _ => Vec::new(),
            };
            for plant in &case.system.plants {
                if plant.target != reservoir.name {
                    continue;
                }
                let floor = plant
                    .outlet
                    .as_ref()
                    .and_then(crate::Passage::highest_floor);
                let Some(floor) = floor else {
                    continue;
                };
                let (mut lo, mut hi) = (reservoir.storage.min, reservoir.storage.max);
                if !(reservoir.level.trial_level(lo) < floor
                    && floor < reservoir.level.trial_level(hi))
                {
                    continue;
                }
                // Monotonicity is validated at preparation. Bisection stops
                // when no representable storage lies between its endpoints.
                loop {
                    let middle = lo / 2. + hi / 2.;
                    if !(lo < middle && middle < hi) {
                        break;
                    }
                    if reservoir.level.trial_level(middle) < floor {
                        lo = middle;
                    } else {
                        hi = middle;
                    }
                }
                cuts.push(lo / 2. + hi / 2.);
            }
            cuts
        })
        .collect::<Vec<_>>()
        .into()
}

impl OperatingPoint {
    fn new(
        routing: &Routing,
        layout: &crate::model::time_layout::HydraulicLayout,
        mesh: &crate::numerics::time_grid::TimeDiscretization,
        location: (usize, f64),
        owners: Vec<bool>,
        topology: &crate::model::Topology,
        case: &crate::ScheduleCase,
    ) -> Self {
        let (interval, fraction) = location;
        let time = if fraction == 0. {
            mesh.grid[interval]
        } else if fraction == 1. {
            mesh.grid[interval + 1]
        } else {
            mesh.grid[interval] + fraction * mesh.dt[interval]
        };
        let storage: Arc<[(usize, f64, LinearForm)]> = routing
            .storage_shape
            .iter()
            .enumerate()
            .map(|(r, row)| {
                let grid = layout.node(r);
                let t = grid.cell_at(time);
                let f = ((time - grid.grid[t]) / grid.dt[t]).clamp(0., 1.);
                let correction = match row[t].binary_search_by(|(x, _)| x.total_cmp(&f)) {
                    Ok(j) => row[t][j].1.clone(),
                    Err(_) => {
                        routing
                            .paths
                            .storage_correction(r, grid.grid[t], grid.grid[t + 1], time)
                    }
                };
                (t, f, correction)
            })
            .collect::<Vec<_>>()
            .into();
        let (groups, plants) = membership_from_owners(&owners, layout, topology, case);
        Self {
            interval,
            fraction,
            time,
            crossing: None,
            one_sided: Vec::new(),
            storage,
            owners,
            groups,
            plants,
        }
    }
    fn with_owners(
        &self,
        owners: Vec<bool>,
        layout: &crate::model::time_layout::HydraulicLayout,
        topology: &crate::model::Topology,
        case: &crate::ScheduleCase,
    ) -> Self {
        let (groups, plants) = membership_from_owners(&owners, layout, topology, case);
        Self {
            interval: self.interval,
            fraction: self.fraction,
            time: self.time,
            crossing: self.crossing.clone(),
            one_sided: self.one_sided.clone(),
            owners,
            groups,
            plants,
            storage: Arc::clone(&self.storage),
        }
    }
    fn rate_cell(&self, mesh: &crate::numerics::time_grid::TimeDiscretization) -> usize {
        // The end of a control interval uses its left-hand limit.
        if self.fraction == 1. {
            mesh.grid
                .partition_point(|&t| t < self.time)
                .saturating_sub(1)
                .min(mesh.dt.len() - 1)
        } else {
            mesh.cell_at(self.time)
        }
    }
    /// Pressure and flow at this instant, and the power of each unit in MW.
    fn evaluate(
        &self,
        p: &PreparedProblem<'_>,
        pressure: &crate::hydraulics::PressureSystems<'_>,
        controls: &crate::Controls,
        schedule: &Schedule,
        columns: &[f64],
    ) -> Result<(crate::hydraulics::HydraulicState, Vec<f64>), Error> {
        let volume: Vec<_> = schedule
            .storage
            .iter()
            .enumerate()
            .map(|(r, v)| self.volume(r, v, columns))
            .collect();
        let state = pressure.evaluate(controls, self.interval, &volume, &self.groups, None)?;
        let units = p.case().system.units.iter().enumerate();
        let power = units
            .map(|(g, u)| {
                if !self.plants[p.data.topology.unit_plants[g]] {
                    return 0.;
                }
                let head = crate::hydraulics::machine_head(p, g, &state.head, &state.unit_flow);
                u.trial_power(state.unit_flow[g], head)
            })
            .collect();
        Ok((state, power))
    }

    /// Whether the pressure system of a node, tunnel or unit is observed here.
    fn has_node(&self, p: &PreparedProblem<'_>, n: usize) -> bool {
        self.groups[p.layout.component(n)]
    }
    fn has_tunnel(&self, p: &PreparedProblem<'_>, e: usize) -> bool {
        let (a, b) = p.data.topology.tunnel_nodes[e];
        self.groups[p.layout.component(a).min(p.layout.component(b))]
    }
    fn has_unit(&self, p: &PreparedProblem<'_>, g: usize) -> bool {
        self.plants[p.data.topology.unit_plants[g]]
    }
    /// Vertex of its storage path at which the point is, if the node is a reservoir.
    fn storage_vertex(&self, node: usize) -> Option<usize> {
        let (cell, fraction, _) = self.storage.get(node)?;
        match *fraction {
            0. => Some(*cell),
            1. => Some(*cell + 1),
            _ => None,
        }
    }
    /// Vertex whose head the point shares with others. A point that moves with a
    /// level crossing leaves the vertex, so it needs its own head.
    fn shared_vertex(&self, node: usize) -> Option<usize> {
        match self.crossing {
            Some(_) => None,
            None => self.storage_vertex(node),
        }
    }
    fn one_sided_level(&self, node: usize) -> Option<&OneSidedLevel> {
        self.one_sided.iter().find(|level| level.reservoir == node)
    }
    /// Whether the point lies within a step over which dispersed arrivals bend
    /// the storage path. Its extremes then move with the flows, while those of
    /// a straight path stay at the vertices that the balance already limits.
    fn on_curved_storage(&self, p: &PreparedProblem<'_>, r: usize) -> bool {
        let fraction = self.storage[r].1;
        p.routing.has_dispersion && fraction > 0. && fraction < 1.
    }

    fn volume(&self, r: usize, storage: &[f64], columns: &[f64]) -> f64 {
        let (t, f, correction) = &self.storage[r];
        storage[*t] * (1. - f) + storage[*t + 1] * f + correction.value(columns)
    }
}

impl OperatingPoints {
    pub fn new(
        case: &crate::ScheduleCase,
        routing: &Routing,
        mesh: &crate::numerics::time_grid::TimeDiscretization,
        layout: &crate::model::time_layout::HydraulicLayout,
        topology: &crate::model::Topology,
    ) -> Self {
        let mut events = vec![Vec::new(); mesh.dt.len()];
        for c in 0..=layout.components.count {
            let grid = layout.component_mesh(c);
            for &time in &grid.grid {
                let k = mesh.cell_at(time);
                events[k].push((((time - mesh.grid[k]) / mesh.dt[k]).clamp(0., 1.), c));
                // At an operating boundary both control-side limits matter.
                if k > 0 && time == mesh.grid[k] {
                    events[k - 1].push((1., c));
                }
            }
        }
        for (r, row) in routing.storage_shape.iter().enumerate() {
            let grid = layout.node(r);
            for (t, path) in row.iter().enumerate() {
                for (f, _) in path.iter().filter(|(f, _)| *f > 0. && *f < 1.) {
                    let time = grid.grid[t] + f * grid.dt[t];
                    let k = mesh.cell_at(time);
                    events[k].push((
                        ((time - mesh.grid[k]) / mesh.dt[k]).clamp(0., 1.),
                        layout.component(r),
                    ));
                }
            }
        }
        let points = Self::assemble(case, topology, routing, mesh, layout, events);
        let cuts = precompute_level_cuts(case);
        Self { points, cuts }
    }

    fn assemble(
        case: &crate::ScheduleCase,
        topology: &crate::model::Topology,
        routing: &Routing,
        mesh: &crate::numerics::time_grid::TimeDiscretization,
        layout: &crate::model::time_layout::HydraulicLayout,
        mut events: Vec<Vec<(f64, usize)>>,
    ) -> Vec<Arc<OperatingPoint>> {
        let mut points = Vec::new();
        for (t, row) in events.iter_mut().enumerate() {
            row.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
            let mut first = 0;
            while first < row.len() {
                let f = row[first].0;
                let mut owners = vec![false; layout.components.count + 1];
                let mut end = first;
                while end < row.len() && (row[end].0 - f).abs() <= 32. * f64::EPSILON {
                    owners[row[end].1] = true;
                    end += 1;
                }
                points.push(Arc::new(OperatingPoint::new(
                    routing,
                    layout,
                    mesh,
                    (t, f),
                    owners,
                    topology,
                    case,
                )));
                first = end;
            }
        }
        points
    }
    pub fn operating_boundaries(&self, p: &PreparedProblem<'_>) -> Self {
        let points = self
            .points
            .iter()
            .filter(|point| {
                let t = p.mesh.interval[point.interval];
                point.time == p.case().grid[t] || point.time == p.case().grid[t + 1]
            })
            .cloned()
            .collect();
        Self {
            points,
            cuts: Arc::clone(&self.cuts),
        }
    }

    /// Add times at which storage paths cross measured level knots or an
    /// outlet-head floor. These pressure observations do not advance storage.
    pub fn with_level_crossings(
        &self,
        p: &PreparedProblem<'_>,
        storage: &[Vec<f64>],
        columns: &[f64],
    ) -> Option<Self> {
        let mut events = vec![Vec::new(); p.mesh.dt.len()];
        self.level_crossings(p, storage, columns, |event| {
            events[event.interval].push((event.fraction, p.layout.component(event.reservoir)));
        });
        self.with_events(p, events)
    }

    pub fn for_sensitivity(&self, p: &PreparedProblem<'_>, schedule: &Schedule) -> Self {
        let columns = p.routing.physical_columns(schedule);
        let mut result = self.clone();
        let mut crossings = Vec::new();
        self.level_crossings(p, &schedule.storage, &columns, |event| {
            let LevelCrossing {
                interval,
                fraction,
                reservoir: r,
                volume,
                segment,
                alpha,
                speed,
            } = event;
            let mut owners = vec![false; p.layout.components.count + 1];
            owners[p.layout.component(r)] = true;
            let mut point = OperatingPoint::new(
                &p.routing,
                &p.layout,
                &p.mesh,
                (interval, fraction),
                owners,
                &p.data.topology,
                p.case(),
            );
            // Replay still checks pressure at this time. A strict crossing
            // needs admissible volumes on both sides of the knot. Roundoff
            // at a full or empty reservoir cannot define a moving event.
            let bounds = p.case().system.reservoirs[r].storage;
            if volume <= bounds.min || volume >= bounds.max {
                result.points.push(Arc::new(point));
                return;
            }
            // Replay locates the crossing on the sampled storage chord.
            // Pressure uses the actual integrated arrival wave at that time.
            let mut chord_offset = segment[0].1.clone().scaled(1. - alpha);
            chord_offset.add_scaled(&segment[1].1, alpha);
            chord_offset.add_scaled(&point.storage[r].2, -1.);
            // An earlier crossing sees the rates before it, a later one those
            // after it. An increase of C − K delays a falling crossing's time
            // and advances a rising one.
            let mut rate_ratios = Vec::new();
            for (i, reservoir) in p.case().system.reservoirs.iter().enumerate() {
                let ratio = |time| storage_rate(p, schedule, &columns, i, time) / speed;
                let [before, after] = [-COINCIDENCE, COINCIDENCE].map(|dt| ratio(point.time + dt));
                let [loss, gain] = if speed > 0. {
                    [after, before]
                } else {
                    [before, after]
                };
                let same_grid = p.layout.component(i) == p.layout.component(r);
                let smooth = (gain - loss).abs() <= 1e-5 * (gain.abs() + loss.abs());
                if same_grid || smooth || point.storage_vertex(i) == Some(0) {
                    rate_ratios.push(ratio(point.time));
                } else {
                    rate_ratios.push(gain);
                    let volume = point.volume(i, &schedule.storage[i], &columns);
                    let [_, slope] = reservoir.level.slopes_at(volume);
                    point.one_sided.push(OneSidedLevel {
                        reservoir: i,
                        volume,
                        slope,
                        drop: slope * (gain - loss),
                        knot: None,
                    });
                }
            }
            crossings.push((r, volume, point.time));
            point.crossing = Some(Arc::new(CrossingDerivative {
                reservoir: r,
                volume,
                rate_ratios,
                chord_offset,
            }));
            result.points.push(Arc::new(point));
        });
        for (r, knot, time) in crossings {
            for point in &mut result.points {
                let moves = point.crossing.as_ref().is_some_and(|c| c.reservoir == r);
                let coincides = (point.time - time).abs() <= COINCIDENCE;
                if moves || !coincides || !point.has_node(p, r) || point.storage_vertex(r).is_some()
                {
                    continue;
                }
                let volume = point.volume(r, &schedule.storage[r], &columns);
                let [below, above] = p.case().system.reservoirs[r].level.slopes_at(knot);
                Arc::make_mut(point).one_sided.push(OneSidedLevel {
                    reservoir: r,
                    volume,
                    slope: above,
                    drop: below - above,
                    knot: Some(knot),
                });
            }
        }
        result.points.sort_by(|a, b| {
            a.interval
                .cmp(&b.interval)
                .then(a.fraction.total_cmp(&b.fraction))
        });
        result
    }

    fn level_crossings(
        &self,
        p: &PreparedProblem<'_>,
        storage: &[Vec<f64>],
        columns: &[f64],
        mut visit: impl FnMut(LevelCrossing<'_>),
    ) {
        for (r, cuts) in self.cuts.iter().enumerate() {
            if cuts.is_empty() {
                continue;
            }
            let grid = p.layout.node(r);
            for (t, path) in p.routing.storage_shape[r].iter().enumerate() {
                let value = |v: &(f64, LinearForm)| {
                    storage[r][t] * (1. - v.0) + storage[r][t + 1] * v.0 + v.1.value(columns)
                };
                for segment in path.windows(2) {
                    let a = value(&segment[0]);
                    let b = value(&segment[1]);
                    let lo = a.min(b);
                    let hi = a.max(b);
                    for &knot in cuts {
                        if lo < knot && knot < hi {
                            let width = segment[1].0 - segment[0].0;
                            let alpha = (knot - a) / (b - a);
                            let f = segment[0].0 + width * alpha;
                            let time = grid.grid[t] + f * grid.dt[t];
                            let k = p.mesh.cell_at(time);
                            visit(LevelCrossing {
                                interval: k,
                                fraction: ((time - p.mesh.grid[k]) / p.mesh.dt[k]).clamp(0., 1.),
                                reservoir: r,
                                volume: knot,
                                segment,
                                alpha,
                                speed: (b - a) / (width * grid.dt[t]),
                            });
                        }
                    }
                }
            }
        }
    }

    /// Pressure observations at the extrema of the reconstructed water path.
    /// Moving an observation does not insert a hydraulic vertex or change
    /// the transport grid.
    pub fn with_trajectory(
        &self,
        p: &PreparedProblem<'_>,
        schedule: &Schedule,
        columns: &[f64],
        paths: &[crate::river::StoragePath],
    ) -> Option<Self> {
        let crossings = self.with_level_crossings(p, &schedule.storage, columns);
        if paths.is_empty() {
            return crossings;
        }
        let mut events = vec![Vec::new(); p.mesh.dt.len()];
        for (r, path) in paths.iter().enumerate() {
            let grid = &p.layout.node(r).grid;
            for (cell, w) in path.cells.iter().zip(grid.windows(2)) {
                for time in [cell.minimum.0, cell.maximum.0] {
                    if w[0] < time && time < w[1] {
                        let t = p.mesh.cell_at(time);
                        events[t].push((
                            ((time - p.mesh.grid[t]) / p.mesh.dt[t]).clamp(0., 1.),
                            p.layout.component(r),
                        ));
                    }
                }
            }
        }
        let full = crossings.as_ref().unwrap_or(self);
        full.with_events(p, events).or(crossings)
    }

    /// Every operating point of a schedule, with its flows.
    fn on_trajectory(
        p: &PreparedProblem<'_>,
        schedule: &Schedule,
        deadline: crate::deadline::Deadline,
    ) -> Result<(Self, Vec<f64>), Error> {
        let columns = p.routing.physical_columns(schedule);
        let paths = if p.routing.has_dispersion {
            p.routing.storage_paths(&p.layout, schedule, deadline)?
        } else {
            vec![]
        };
        let points = p
            .operating_points
            .with_trajectory(p, schedule, &columns, &paths)
            .unwrap_or_else(|| p.operating_points.clone());
        Ok((points, columns))
    }

    pub fn operating_ranges(
        p: &PreparedProblem<'_>,
        schedule: &Schedule,
        deadline: crate::deadline::Deadline,
    ) -> Result<OperatingRanges, Error> {
        let (full, columns) = Self::on_trajectory(p, schedule, deadline)?;
        let controls = schedule.controls()?;
        let pressure = crate::hydraulics::PressureSystems::new(p);
        let (intervals, topology) = (p.case().intervals(), &p.data.topology);
        let units = &p.case().system.units;
        let empty = Bounds::new(f64::INFINITY, f64::NEG_INFINITY);
        let unbounded = Bounds::new(f64::NEG_INFINITY, f64::INFINITY);
        let lakes = 0..p.case().system.reservoirs.len();
        let mut ranges = OperatingRanges {
            storage: lakes
                .clone()
                .map(|r| {
                    let vertices = &p.layout.node(r).vertices;
                    vertices.iter().map(|&t| schedule.storage[r][t]).collect()
                })
                .collect(),
            interval_storage: vec![vec![empty; intervals]; lakes.len()],
            tunnel_flow: vec![vec![empty; intervals]; topology.tunnel_nodes.len()],
            junction_head: vec![vec![empty; intervals]; topology.junctions.len()],
            unit_power: vec![vec![empty; intervals]; units.len()],
            unit_flow: vec![vec![unbounded; intervals]; units.len()],
            plant_power: vec![vec![empty; intervals]; topology.plant_units.len()],
            reserve_shortfall: p
                .data
                .reserves
                .assess(p, schedule, controls.reserve_capacity.as_ref())?
                .shortfall,
        };
        let include = |range: &mut Bounds, value: f64| {
            range.min = range.min.min(value);
            range.max = range.max.max(value);
        };
        let nr = lakes.len();
        for (e, flow) in schedule.tunnel_flow.iter().enumerate() {
            for (&q, &t) in flow.iter().zip(&p.layout.tunnel(e).interval) {
                include(&mut ranges.tunnel_flow[e][t], q);
            }
        }
        for (j, row) in ranges.junction_head.iter_mut().enumerate() {
            for (&h, &t) in schedule.head[nr + j]
                .iter()
                .zip(&p.layout.node(nr + j).interval)
            {
                include(&mut row[t], h);
            }
        }
        for r in lakes {
            let volume = &schedule.storage[r];
            for (t, path) in p.routing.storage_shape[r].iter().enumerate() {
                let range = &mut ranges.interval_storage[r][p.layout.node(r).interval[t]];
                include(range, volume[t]);
                include(range, volume[t + 1]);
                for (f, correction) in path {
                    let line = (1. - f) * volume[t] + f * volume[t + 1];
                    include(range, line + correction.value(&columns));
                }
            }
        }
        // Discharges that a unit's efficiency table admits at a head.
        let admit = |flow: &mut Bounds, g: usize, head: f64| {
            if units[g].pump_characteristic.is_none()
                && let crate::Efficiency::Table(table) = &units[g].efficiency
            {
                flow.min = flow.min.max(table.envelope_data(head, false).value);
                flow.max = flow.max.min(table.envelope_data(head, true).value);
            }
        };
        // Limits hold for the means over the hydraulic steps, and at every
        // instant.
        for (i, members) in topology.plant_units.iter().enumerate() {
            for (s, &t) in p.layout.plant(i).interval.iter().enumerate() {
                let running = |g: &&usize| controls.commitment[**g][t];
                for &g in members.iter().filter(running) {
                    include(&mut ranges.unit_power[g][t], schedule.unit_power[g][s]);
                    admit(&mut ranges.unit_flow[g][t], g, schedule.unit_head[g][s]);
                }
                if members.iter().any(|g| running(&g)) {
                    include(&mut ranges.plant_power[i][t], schedule.plant_power[i][s]);
                }
            }
        }
        for point in &full.points {
            let t = p.mesh.interval[point.interval];
            let (state, power) = point.evaluate(p, &pressure, &controls, schedule, &columns)?;
            let solved = |node: usize| point.groups[p.layout.component(node)];
            for (e, &(a, b)) in topology.tunnel_nodes.iter().enumerate() {
                if solved(a.min(b)) {
                    include(&mut ranges.tunnel_flow[e][t], state.tunnel_flow[e]);
                }
            }
            for (j, row) in ranges.junction_head.iter_mut().enumerate() {
                if solved(nr + j) {
                    include(&mut row[t], state.head[nr + j]);
                }
            }
            for (i, members) in topology.plant_units.iter().enumerate() {
                let running = |g: &&usize| controls.commitment[**g][t];
                if !point.plants[i] || !members.iter().any(|g| running(&g)) {
                    continue;
                }
                for &g in members.iter().filter(running) {
                    include(&mut ranges.unit_power[g][t], power[g]);
                    let h = crate::hydraulics::machine_head(p, g, &state.head, &state.unit_flow);
                    admit(&mut ranges.unit_flow[g][t], g, h);
                }
                let total = members.iter().map(|&g| power[g]).sum();
                include(&mut ranges.plant_power[i][t], total);
            }
        }
        Ok(ranges)
    }

    // Add the observations at which restrictions were violated. The complete
    // set belongs to reconstruction; the NLP only needs the enforced subset.
    pub fn with_violations(
        &self,
        p: &PreparedProblem<'_>,
        schedule: &Schedule,
        deadline: crate::deadline::Deadline,
    ) -> Result<Option<Self>, Error> {
        let (full, columns) = Self::on_trajectory(p, schedule, deadline)?;
        let residuals = match full.residuals(p, schedule, &columns) {
            Ok(residuals) => residuals,
            // A failed pressure evaluation cannot identify which observations
            // suffice. Retain every one in the next simultaneous solve.
            Err(error) if error.failed_replay() || matches!(error, Error::Input(_)) => {
                vec![f64::INFINITY; full.points.len()]
            }
            Err(error) => return Err(error),
        };
        let mut events = vec![Vec::new(); p.mesh.dt.len()];
        for (point, excess) in full.points.iter().zip(residuals) {
            if excess > PHYSICAL {
                for (c, &owns) in point.owners.iter().enumerate() {
                    if owns {
                        events[point.interval].push((point.fraction, c));
                    }
                }
            }
        }
        Ok(self.with_events(p, events))
    }

    fn with_events(
        &self,
        p: &PreparedProblem<'_>,
        mut events: Vec<Vec<(f64, usize)>>,
    ) -> Option<Self> {
        if events.iter().all(Vec::is_empty) {
            return None;
        }
        let n_owners = p.layout.components.count + 1;
        let eps = 32. * f64::EPSILON;
        let mut merged = Vec::with_capacity(self.points.len() + 16);
        let mut changed = false;
        let mut cursor = 0usize;

        for (t, row) in events.iter_mut().enumerate() {
            let start = cursor;
            while cursor < self.points.len() && self.points[cursor].interval == t {
                cursor += 1;
            }
            let existing = &self.points[start..cursor];
            if row.is_empty() {
                merged.extend(existing.iter().cloned());
                continue;
            }
            row.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
            // Coalesce newly added events in interval `t` into sorted `(fraction, owners)` groups.
            let mut groups: Vec<(f64, Vec<bool>)> = Vec::new();
            let mut first = 0;
            while first < row.len() {
                let f = row[first].0;
                let mut owners = vec![false; n_owners];
                let mut end = first;
                while end < row.len() && (row[end].0 - f).abs() <= eps {
                    owners[row[end].1] = true;
                    end += 1;
                }
                groups.push((f, owners));
                first = end;
            }
            // Merge-walk existing immutable observations against the new event groups.
            let (mut ei, mut gi) = (0usize, 0usize);
            while ei < existing.len() && gi < groups.len() {
                let ep = &existing[ei];
                let (gf, _) = &groups[gi];
                if (ep.fraction - *gf).abs() <= eps {
                    let mut owners = ep.owners.clone();
                    let mut added_owner = false;
                    while gi < groups.len() && (ep.fraction - groups[gi].0).abs() <= eps {
                        for (dst, &src) in owners.iter_mut().zip(&groups[gi].1) {
                            if src && !*dst {
                                *dst = true;
                                added_owner = true;
                            }
                        }
                        gi += 1;
                    }
                    if added_owner {
                        changed = true;
                        merged.push(Arc::new(ep.with_owners(
                            owners,
                            &p.layout,
                            &p.data.topology,
                            p.case(),
                        )));
                    } else {
                        merged.push(Arc::clone(ep));
                    }
                    ei += 1;
                } else if ep.fraction < *gf {
                    merged.push(Arc::clone(ep));
                    ei += 1;
                } else {
                    changed = true;
                    let (f, owners) = std::mem::take(&mut groups[gi]);
                    merged.push(Arc::new(OperatingPoint::new(
                        &p.routing,
                        &p.layout,
                        &p.mesh,
                        (t, f),
                        owners,
                        &p.data.topology,
                        p.case(),
                    )));
                    gi += 1;
                }
            }
            while ei < existing.len() {
                merged.push(Arc::clone(&existing[ei]));
                ei += 1;
            }
            while gi < groups.len() {
                changed = true;
                let (f, owners) = std::mem::take(&mut groups[gi]);
                merged.push(Arc::new(OperatingPoint::new(
                    &p.routing,
                    &p.layout,
                    &p.mesh,
                    (t, f),
                    owners,
                    &p.data.topology,
                    p.case(),
                )));
                gi += 1;
            }
        }
        if !changed {
            return None;
        }
        Some(Self {
            points: merged,
            cuts: Arc::clone(&self.cuts),
        })
    }

    pub fn residual(&self, p: &PreparedProblem<'_>, schedule: &Schedule) -> Result<f64, Error> {
        Ok(self
            .residuals(p, schedule, &p.routing.physical_columns(schedule))?
            .into_iter()
            .fold(0., f64::max))
    }

    fn residuals(
        &self,
        p: &PreparedProblem<'_>,
        schedule: &Schedule,
        columns: &[f64],
    ) -> Result<Vec<f64>, Error> {
        let s = &p.case().system;
        let controls = schedule.controls()?;
        let mut residuals = vec![0_f64; self.points.len()];
        let pressure = crate::hydraulics::PressureSystems::new(p);
        // With held discharge, consecutive observed head spans form a
        // connected interval. The extrema of power, efficiency and admissible
        // flow on their union are exactly the extrema on the full head range.
        // For fixed-speed pumps, the characteristic determines flow from head.
        let mut head_ranges =
            vec![
                vec![(f64::INFINITY, f64::NEG_INFINITY, 0, 0); p.case().intervals()];
                s.units.len()
            ];
        for (i, point) in self.points.iter().enumerate() {
            let mut excess: f64 = 0.;
            let t = point.interval;
            let operating_t = p.mesh.interval[t];
            let (state, power) = point.evaluate(p, &pressure, &controls, schedule, columns)?;
            for (r, reservoir) in s.reservoirs.iter().enumerate() {
                if point.has_node(p, r) && point.on_curved_storage(p, r) {
                    let limits = p.data.operating.reservoirs[r].interval_storage[operating_t];
                    excess = excess.max(limits.excess(
                        point.volume(r, &schedule.storage[r], columns),
                        (reservoir.storage.max - reservoir.storage.min).max(1.),
                    ));
                }
            }
            for (g, u) in s.units.iter().enumerate() {
                if !point.has_unit(p, g) {
                    continue;
                }
                let on = controls.commitment[g][operating_t];
                let limits = &p.data.operating.units[g][operating_t];
                let q = state.unit_flow[g];
                let h = if on {
                    crate::hydraulics::machine_head(p, g, &state.head, &state.unit_flow)
                } else {
                    0.
                };
                excess = excess.max(crate::hydraulics::machine::machine_excess(
                    u, limits, on, q, power[g], h,
                ));
                if on {
                    let range = &mut head_ranges[g][operating_t];
                    if h < range.0 {
                        range.0 = h;
                        range.2 = i;
                    }
                    if h > range.1 {
                        range.1 = h;
                        range.3 = i;
                    }
                    excess = excess.max(u.head.excess(h, HEAD));
                }
            }
            for (j, members) in p.data.topology.plant_units.iter().enumerate() {
                if !point.plants[j] {
                    continue;
                }
                let limits = &p.data.operating.plants[j][p.mesh.interval[t]];
                let on = members.iter().any(|&g| controls.commitment[g][operating_t]);
                let q = members.iter().map(|&g| state.unit_flow[g]).sum();
                let power_sum = members.iter().map(|&g| power[g]).sum();
                let [qs, ps] = output_scales(&s.units, members);
                excess = excess
                    .max(output_range(limits.flow, on).excess(q, qs))
                    .max(output_range(limits.power, on).excess(power_sum, ps));
            }
            for (e, &q) in state.tunnel_flow.iter().enumerate() {
                if !point.has_tunnel(p, e) {
                    continue;
                }
                let interval = &p.data.operating.tunnels[e][operating_t];
                let opening = controls.tunnel_opening[e][operating_t];
                let limits = match TunnelLaw::new(p, e, opening) {
                    Some(_) => interval.flows(),
                    None => crate::Bounds::new(0., 0.),
                };
                excess = excess.max(limits.excess(q, s.tunnels[e].capacity.max(1.)));
            }
            for (j, ranges) in p.data.operating.junctions.iter().enumerate() {
                let node = s.reservoirs.len() + j;
                if point.has_node(p, node) {
                    excess = excess.max(ranges[operating_t].excess(state.head[node], HEAD));
                }
            }
            residuals[i] = excess;
        }
        for (g, u) in s.units.iter().enumerate() {
            let unit = Arc::new(u.clone());
            for (operating_t, &(lo, hi, i, j)) in head_ranges[g].iter().enumerate() {
                if lo > hi {
                    continue;
                }
                // All adjustable discharges are held on the operating grid.
                // The flow argument is unused by a fixed-speed characteristic.
                let q = controls.unit_flow[g][operating_t];
                let limits = &p.data.operating.units[g][operating_t];
                let envelope = crate::hydraulics::head_limits::HeadEnvelope {
                    unit: unit.clone(),
                    power: limits.power,
                    flow: limits.flow,
                };
                let span = envelope.range(q, lo, hi);
                let mut excess = span
                    .efficiency
                    .max(0.)
                    .max(span.flow.max(0.) / u.flow.max.max(1.));
                for h in [span.at_upper, span.at_lower] {
                    let q = u
                        .pump_characteristic
                        .as_ref()
                        .map_or(q, |c| c.trial_discharge(h));
                    let power = u.trial_power(q, h);
                    excess = excess.max(limits.power.excess(power, u.power.max.max(1.)));
                }
                // The interval envelope is determined by these two head
                // extrema. Add both so its full head span is constrained.
                residuals[i] = residuals[i].max(excess);
                residuals[j] = residuals[j].max(excess);
            }
        }
        Ok(residuals)
    }
}
