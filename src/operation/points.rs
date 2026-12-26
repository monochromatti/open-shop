//! Equipment limits at hydraulic vertices, with controls held over each
//! operating interval. Instantaneous pressure equations do not advance storage.

use crate::numerics::accuracy::{HEAD, PHYSICAL};
use crate::{
    Bounds, Error, PreparedProblem, Schedule,
    numerics::LinearForm,
    optimization::constitutive::{Equation, PhysicalFunction, Term},
    optimization::nlp,
    river::Routing,
};
use oximo::prelude::*;
use std::sync::Arc;

struct LevelCrossing<'a> {
    interval: usize,
    fraction: f64,
    reservoir: usize,
    volume: f64,
    segment: &'a [(f64, LinearForm)],
    alpha: f64,
    speed: f64, // signed storage change on this segment in m³/h
}

// First variation of a moving pressure observation, used only by pricing.
struct CrossingDerivative {
    reservoir: usize,
    volume: f64,
    rate_ratios: Vec<f64>,
    chord_offset: LinearForm,
}

#[derive(Clone)]
pub(crate) struct OperatingPoint {
    pub interval: usize,
    pub fraction: f64,
    time: f64,
    crossing: Option<Arc<CrossingDerivative>>,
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
                let Some(floor) = plant.outlet_head_floor else {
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
        let columns = observation_columns(p, schedule);
        let mut result = self.clone();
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
            let rate_ratios = point
                .storage
                .iter()
                .enumerate()
                .map(|(i, (cell, _, _))| {
                    let mesh = p.layout.node(i);
                    let v = &schedule.storage[i];
                    let rate = (v[*cell + 1] - v[*cell]) / mesh.dt[*cell]
                        + p.routing.paths.storage_correction_rate(
                            i,
                            mesh.grid[*cell],
                            mesh.grid[*cell + 1],
                            point.time,
                            &columns,
                        );
                    rate / speed
                })
                .collect();
            point.crossing = Some(Arc::new(CrossingDerivative {
                reservoir: r,
                volume,
                rate_ratios,
                chord_offset,
            }));
            result.points.push(Arc::new(point));
        });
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
        let columns = observation_columns(p, schedule);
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
        let (intervals, topology) = (p.case().prices.len(), &p.data.topology);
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
            junction_head: vec![vec![empty; intervals]; p.case().system.junctions.len()],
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

    #[allow(clippy::too_many_arguments)]
    pub fn constrain(
        &self,
        p: &PreparedProblem<'_>,
        m: &Model,
        storage: &[Vec<Expr<'_>>],
        river_columns: &[Expr<'_>],
        flow: &[Vec<Expr<'_>>],
        tailwater: &[Vec<Expr<'_>>],
        controls: &crate::optimization::start::DiscreteControls,
        gate: &[Vec<Option<Expr<'_>>>],
        start: Option<&crate::optimization::dispatch::DispatchInitial>,
        laws: &mut Vec<Equation>,
    ) -> Result<(), Error> {
        let s = &p.case().system;
        let (nr, nj, nu) = (s.reservoirs.len(), s.junctions.len(), s.units.len());
        let machines: Vec<_> = s.units.iter().cloned().map(Arc::new).collect();
        let levels: Vec<_> = s
            .reservoirs
            .iter()
            .map(|r| Arc::new(r.level.clone()))
            .collect();
        let tailwater_curves = &p.data.topology.tailwater;
        let plant_has_pump: Vec<bool> = p
            .data
            .topology
            .plant_units
            .iter()
            .map(|members| {
                members
                    .iter()
                    .any(|&g| s.units[g].pump_characteristic.is_some())
            })
            .collect();

        let mzero = storage[0][0] * 0.;
        let pumps: Vec<_> = s
            .units
            .iter()
            .enumerate()
            .filter_map(|(g, u)| u.pump_characteristic.as_ref().map(|_| g))
            .collect();
        let pump_index: Vec<_> = (0..nu)
            .map(|g| pumps.iter().position(|&i| i == g))
            .collect();
        let node_active = |point: &OperatingPoint, n: usize| point.groups[p.layout.component(n)];
        let tunnel_active = |point: &OperatingPoint, e: usize| {
            let (a, b) = p.data.topology.tunnel_nodes[e];
            point.groups[p.layout.component(a).min(p.layout.component(b))]
        };
        // At prescribed reservoir volumes, affine level laws are already
        // explicit. A tunnel between two prescribed heads needs no discharge
        // unknown: monotonicity of R Q |Q| makes its capacity a head bound.
        let lifted_head = |n: usize| {
            n >= nr
                || (!matches!(
                    s.reservoirs[n].level,
                    crate::StorageCurve::Polynomial { curvature: 0., .. }
                ) && s.reservoirs[n]
                    .level
                    .trial_level(s.reservoirs[n].storage.min)
                    != s.reservoirs[n]
                        .level
                        .trial_level(s.reservoirs[n].storage.max))
        };
        let lifted_tunnel = |e: usize| {
            let (a, b) = p.data.topology.tunnel_nodes[e];
            (nr..nr + nj).contains(&a) || (nr..nr + nj).contains(&b)
        };
        let plant_active = |point: &OperatingPoint, j: usize| point.plants[j];
        let unit_active =
            |point: &OperatingPoint, g: usize| point.plants[p.data.topology.unit_plants[g]];
        let pump_active = |point: &OperatingPoint, i: usize| unit_active(point, pumps[i]);
        let reservoir_vertex = |point: &OperatingPoint, r: usize| -> Option<usize> {
            let (cell, f, _) = &point.storage[r];
            if *f == 0. {
                Some(*cell)
            } else if *f == 1. {
                Some(*cell + 1)
            } else {
                None
            }
        };
        let layout_rows = |n: usize,
                           active: &dyn Fn(&OperatingPoint, usize) -> bool|
         -> (Vec<Vec<Option<usize>>>, usize) {
            let mut next = 0;
            let rows = self
                .points
                .iter()
                .map(|point| {
                    (0..n)
                        .map(|i| {
                            if active(point, i) {
                                let k = next;
                                next += 1;
                                Some(k)
                            } else {
                                None
                            }
                        })
                        .collect()
                })
                .collect();
            (rows, next)
        };
        // Share one lifted head variable across operating points that observe
        // the exact same reservoir storage vertex (e.g. left and right limits of
        // an operating boundary). Vertex 0 is fixed to initial storage.
        let mut nhp = 0;
        let mut vertex_hp = std::collections::HashMap::<(usize, usize), usize>::new();
        let hp: Vec<Vec<Option<usize>>> = self
            .points
            .iter()
            .map(|point| {
                (0..nr + nj)
                    .map(|n| {
                        if !node_active(point, n) || !lifted_head(n) {
                            return None;
                        }
                        if n < nr
                            && let Some(vertex) = reservoir_vertex(point, n)
                        {
                            if vertex == 0 {
                                return None;
                            }
                            let idx = *vertex_hp.entry((n, vertex)).or_insert_with(|| {
                                let k = nhp;
                                nhp += 1;
                                k
                            });
                            return Some(idx);
                        }
                        let k = nhp;
                        nhp += 1;
                        Some(k)
                    })
                    .collect()
            })
            .collect();
        variable!(m,hp_flat[k in 0..nhp]);
        let mut initialized_hp = vec![false; nhp];
        let (tq, ntq) = layout_rows(s.tunnels.len(), &|point, e| {
            tunnel_active(point, e) && lifted_tunnel(e)
        });
        variable!(m,tq_flat[k in 0..ntq]);
        let (uq, nuq) = layout_rows(pumps.len(), &pump_active);
        variable!(m,uq_flat[k in 0..nuq]);
        // If individual limits imply the plant total, instantaneous power
        // need not be a variable at these observations.
        let aggregate_power: Vec<Vec<bool>> = p
            .data
            .topology
            .plant_units
            .iter()
            .enumerate()
            .map(|(j, members)| {
                (0..p.case().prices.len())
                    .map(|t| {
                        let limits = &p.data.operating.plants[j][t];
                        let on = members.iter().any(|&g| controls.unit_on[g][t]);
                        let sum_min: f64 = members
                            .iter()
                            .filter(|&&g| controls.unit_on[g][t])
                            .map(|&g| p.data.operating.units[g][t].power.min)
                            .sum();
                        let sum_max: f64 = members
                            .iter()
                            .filter(|&&g| controls.unit_on[g][t])
                            .map(|&g| p.data.operating.units[g][t].power.max)
                            .sum();
                        (on && limits.power.min > sum_min) || limits.power.max < sum_max
                    })
                    .collect()
            })
            .collect();
        let (uh, uses) = layout_rows(nu, &|point, g| {
            unit_active(point, g) && controls.unit_on[g][p.mesh.interval[point.interval]]
        });
        variable!(m,uh_flat[k in 0..uses]);
        let (up, nup) = layout_rows(nu, &|point, g| {
            unit_active(point, g)
                && controls.unit_on[g][p.mesh.interval[point.interval]]
                && aggregate_power[p.data.topology.unit_plants[g]][p.mesh.interval[point.interval]]
        });
        variable!(m,up_flat[k in 0..nup]);
        let (tw, ntw) = layout_rows(s.plants.len(), &|point, j| {
            plant_active(point, j) && tailwater_curves[j].is_some() && plant_has_pump[j]
        });
        variable!(m,tw_flat[k in 0..ntw]);
        let initial_controls = start
            .map(|v| -> Result<crate::Controls, Error> {
                let mut initial = v.controls.clone();
                initial.commitment.clone_from(&controls.unit_on);
                for (g, row) in initial.unit_flow.iter_mut().enumerate() {
                    for (t, q) in row.iter_mut().enumerate() {
                        if !controls.unit_on[g][t] {
                            *q = 0.;
                        }
                    }
                }
                initial.tunnel_opening = p
                    .data
                    .operating
                    .tunnels
                    .iter()
                    .enumerate()
                    .map(|(e, row)| {
                        row.iter()
                            .enumerate()
                            .map(|(t, v)| {
                                let law = &v.positions[controls.gate_position[e][t]];
                                let a = initial.tunnel_opening[e][t];
                                if law.contains(a) { a } else { law.opening }
                            })
                            .collect()
                    })
                    .collect();
                Ok(initial)
            })
            .transpose()?;
        let initial_columns = start.map(|v| {
            let mut columns: Vec<_> = v
                .flow
                .iter()
                .flatten()
                .copied()
                .chain(v.tunnel_flow.iter().flatten().copied())
                .chain(
                    p.routing
                        .outlets
                        .iter()
                        .flat_map(|&e| v.river_withdrawal[e].iter().copied()),
                )
                .collect();
            p.routing.complete_columns(&mut columns);
            columns
        });
        let pressure = crate::hydraulics::PressureSystems::new(p);
        for (k, point) in self.points.iter().enumerate() {
            let t = point.interval;
            let operating_t = p.mesh.interval[t];
            let initial = if let (Some(start), Some(controls), Some(columns)) =
                (start, initial_controls.as_ref(), initial_columns.as_ref())
            {
                let volume: Vec<_> = start
                    .storage
                    .iter()
                    .enumerate()
                    .map(|(r, v)| point.volume(r, v, columns))
                    .collect();
                let reference = crate::hydraulics::HydraulicState {
                    storage: volume.clone(),
                    head: start
                        .head
                        .iter()
                        .enumerate()
                        .map(|(n, row)| row[point.rate_cell(p.layout.node(n))])
                        .collect(),
                    tunnel_flow: start
                        .tunnel_flow
                        .iter()
                        .enumerate()
                        .map(|(e, row)| row[point.rate_cell(p.layout.tunnel(e))])
                        .collect(),
                    river_withdrawal: p
                        .routing
                        .outlets
                        .iter()
                        .map(|&e| {
                            start.river_withdrawal[e][point.rate_cell(p.layout.outlet(e).unwrap())]
                        })
                        .collect(),
                    unit_flow: start
                        .flow
                        .iter()
                        .enumerate()
                        .map(|(g, row)| row[point.rate_cell(p.layout.unit_flow(g))])
                        .collect(),
                    iterations: 0,
                };
                match pressure.evaluate(controls, t, &volume, &point.groups, Some(&reference)) {
                    Ok(state) => Some(state),
                    Err(error) if error.failed_attempt() => None,
                    Err(error) => return Err(error),
                }
            } else {
                None
            };
            let fixed_volume = |r: usize| {
                let (cell, f, correction) = &point.storage[r];
                storage[r][*cell] * (1. - *f)
                    + storage[r][*cell + 1] * *f
                    + nlp::linear_expression(correction, river_columns, mzero)
            };
            let mut head = vec![mzero; nr + nj];
            for (r, reservoir) in s.reservoirs.iter().enumerate() {
                if !node_active(point, r) {
                    continue;
                }
                if point.on_curved_storage(p, r) {
                    let bounds = p.data.operating.reservoirs[r].interval_storage[operating_t];
                    let range = reservoir.storage.max - reservoir.storage.min;
                    let share = (fixed_volume(r) - reservoir.storage.min) / range;
                    constraint!(m, share >= (bounds.min - reservoir.storage.min) / range);
                    constraint!(m, share <= (bounds.max - reservoir.storage.min) / range);
                }
                let lo = reservoir.level.trial_level(reservoir.storage.min);
                let hi = reservoir.level.trial_level(reservoir.storage.max);
                if reservoir_vertex(point, r) == Some(0) {
                    head[r] = mzero + reservoir.level.trial_level(reservoir.initial_storage);
                    continue;
                }
                // At a transverse level crossing V_c(t) = K, implicit
                // differentiation gives dt = -dV_c / V'_c. Every reservoir
                // observed at that instant acquires the term V'_r dt.
                let volume = match &point.crossing {
                    Some(c) => {
                        let chord = fixed_volume(c.reservoir)
                            + nlp::linear_expression(&c.chord_offset, river_columns, mzero);
                        fixed_volume(r) - (chord - c.volume) * c.rate_ratios[r]
                    }
                    None => fixed_volume(r),
                };
                if let crate::StorageCurve::Polynomial {
                    reference_volume,
                    elevation,
                    slope,
                    curvature: 0.,
                } = reservoir.level
                {
                    head[r] = mzero + elevation + (volume - reference_volume) * slope;
                    continue;
                }
                if lo == hi {
                    head[r] = mzero + lo;
                    continue;
                }
                let idx = hp[k][r].unwrap();
                if !initialized_hp[idx] {
                    initialized_hp[idx] = true;
                    m.set_bounds(hp_flat[[idx]], lo, hi)?;
                    let v0 = start.map_or(reservoir.initial_storage, |v| {
                        let (cell, f, _) = &point.storage[r];
                        v.storage[r][*cell] * (1. - *f) + v.storage[r][*cell + 1] * *f
                    });
                    m.set_initial(
                        hp_flat[[idx]],
                        initial
                            .as_ref()
                            .map_or_else(|| reservoir.level.trial_level(v0), |v| v.head[r])
                            .clamp(lo, hi),
                    )?;
                    let v = nlp::linear_form(m, volume)?;
                    laws.push(Equation {
                        linear: LinearForm::variable(hp_flat[[idx]].var_id().unwrap().index(), -1.),
                        terms: vec![Term {
                            function: PhysicalFunction::StorageMean(levels[r].clone()),
                            inputs: [v.clone(), v, Default::default()],
                            weight: 1.,
                        }],
                        bounds: Bounds::new(0., 0.),
                    });
                }
                head[r] = Expr::from(hp_flat[[idx]]);
            }
            for (j, limits) in p.data.operating.junctions.iter().enumerate() {
                if !node_active(point, nr + j) {
                    continue;
                }
                let limits = limits[operating_t];
                m.set_bounds(hp_flat[[hp[k][nr + j].unwrap()]], limits.min, limits.max)?;
                m.set_initial(
                    hp_flat[[hp[k][nr + j].unwrap()]],
                    initial
                        .as_ref()
                        .map_or_else(
                            || {
                                start.map_or((limits.min + limits.max) / 2., |v| {
                                    v.head[nr + j][point.rate_cell(p.layout.node(nr + j))]
                                })
                            },
                            |v| v.head[nr + j],
                        )
                        .clamp(limits.min, limits.max),
                )?;
                head[nr + j] = hp_flat[[hp[k][nr + j].unwrap()]].into();
            }
            head.extend(s.boundaries.iter().map(|b| mzero + b.head));
            let mut unit_flow = vec![mzero; nu];
            for (g, u) in s.units.iter().enumerate() {
                let Some(j) = pump_index[g] else {
                    // An adjustable machine has one held flow control, shared
                    // by all pressure observations in its operating interval.
                    unit_flow[g] =
                        flow[g][point.rate_cell(p.layout.plant(p.data.topology.unit_plants[g]))];
                    continue;
                };
                if !pump_active(point, j) {
                    continue;
                }
                let on = controls.unit_on[g][operating_t];
                let limits = &p.data.operating.units[g][operating_t];
                let scale = u.flow.max.max(1.);
                m.set_bounds(
                    uq_flat[[uq[k][j].unwrap()]],
                    if on { limits.flow.min / scale } else { 0. },
                    if on { limits.flow.max / scale } else { 0. },
                )?;
                let q0 = initial.as_ref().map_or_else(
                    || {
                        start.map_or((limits.flow.min + limits.flow.max) / 2., |v| {
                            v.flow[g][point.rate_cell(p.layout.unit_flow(g))]
                        })
                    },
                    |v| v.unit_flow[g],
                );
                m.set_initial(
                    uq_flat[[uq[k][j].unwrap()]],
                    if on {
                        q0.clamp(limits.flow.min, limits.flow.max) / scale
                    } else {
                        0.
                    },
                )?;
                unit_flow[g] = Expr::from(uq_flat[[uq[k][j].unwrap()]] * scale);
            }
            for (e, &(a, b)) in p.data.topology.tunnel_nodes.iter().enumerate() {
                if !tunnel_active(point, e) {
                    continue;
                }
                let interval = &p.data.operating.tunnels[e][operating_t];
                let law = &interval.positions[controls.gate_position[e][operating_t]];
                if !lifted_tunnel(e) {
                    // A mouth can free the end heads from the friction drop.
                    let mouths =
                        s.tunnels[e].source_mouth.is_some() || s.tunnels[e].target_mouth.is_some();
                    if law.opening > 0. && !mouths {
                        let drop = law.resistance_max * interval.capacity.powi(2);
                        let lower = if p.data.topology.tunnel_outfalls[e].is_some() {
                            0.
                        } else {
                            -drop
                        };
                        let difference = head[a] - head[b];
                        if lower.is_finite() {
                            constraint!(m, difference >= lower);
                        }
                        if drop.is_finite() {
                            constraint!(m, difference <= drop);
                        }
                    }
                    continue;
                }
                let scale = s.tunnels[e].capacity.max(1.);
                let cap = if law.opening == 0. {
                    0.
                } else {
                    interval.capacity / scale
                };
                m.set_bounds(
                    tq_flat[[tq[k][e].unwrap()]],
                    if p.data.topology.tunnel_outfalls[e].is_some() {
                        0.
                    } else {
                        -cap
                    },
                    cap,
                )?;
                m.set_initial(
                    tq_flat[[tq[k][e].unwrap()]],
                    initial
                        .as_ref()
                        .map_or_else(
                            || {
                                start.map_or(0., |v| {
                                    v.tunnel_flow[e][point.rate_cell(p.layout.tunnel(e))]
                                })
                            },
                            |v| v.tunnel_flow[e],
                        )
                        .clamp(
                            if p.data.topology.tunnel_outfalls[e].is_some() {
                                0.
                            } else {
                                -cap * scale
                            },
                            cap * scale,
                        )
                        / scale,
                )?;
                let flow = LinearForm::variable(
                    tq_flat[[tq[k][e].unwrap()]].var_id().unwrap().index(),
                    scale,
                );
                if let Some(opening) = gate[e][operating_t] {
                    laws.push(Equation::gate_pressure(
                        nlp::linear_form(m, head[a] - head[b])?,
                        flow,
                        nlp::linear_form(m, opening)?,
                        Arc::new(s.tunnels[e].clone()),
                    ));
                } else if law.opening > 0.
                    && (s.tunnels[e].source_mouth.is_some() || s.tunnels[e].target_mouth.is_some())
                {
                    laws.push(Equation::mouth_pressure(
                        nlp::linear_form(m, head[a])?,
                        nlp::linear_form(m, head[b])?,
                        flow,
                        Arc::new(s.tunnels[e].clone()),
                        law.resistance,
                    ));
                } else if law.opening > 0. {
                    laws.push(Equation::tunnel_pressure(
                        nlp::linear_form(m, head[a] - head[b])?,
                        flow,
                        law.resistance,
                    ));
                }
            }
            for node in nr..nr + nj {
                if !node_active(point, node) {
                    continue;
                }
                let mut net = mzero;
                let mut scale: f64 = 1.;
                for &(g, sign) in &p.data.topology.incidence[node] {
                    net = net + unit_flow[g] * sign;
                    scale = scale.max(s.units[g].flow.max);
                }
                for &(e, sign) in &p.data.topology.tunnel_incidence[node] {
                    let qscale = s.tunnels[e].capacity.max(1.);
                    net = net + tq_flat[[tq[k][e].unwrap()]] * (sign * qscale);
                    scale = scale.max(qscale);
                }
                constraint!(m, net / scale == 0.);
            }
            let mut power = vec![mzero; nu];
            let mut point_tw = vec![mzero; s.plants.len()];
            for j in 0..s.plants.len() {
                if !plant_active(point, j) {
                    continue;
                }
                if let Some(idx) = tw[k][j] {
                    let curve = tailwater_curves[j].as_ref().unwrap();
                    let members = &p.data.topology.plant_units[j];
                    let receiving = p.data.topology.unit_nodes[members[0]].1;
                    let q = members.iter().fold(mzero, |a, &g| a + unit_flow[g]);
                    laws.push(Equation {
                        linear: LinearForm::variable(tw_flat[[idx]].var_id().unwrap().index(), -1.),
                        terms: vec![Term {
                            function: PhysicalFunction::LevelFlow(curve.clone()),
                            inputs: [
                                nlp::linear_form(m, q)?,
                                nlp::linear_form(m, head[receiving])?,
                                Default::default(),
                            ],
                            weight: 1.,
                        }],
                        bounds: Bounds::new(0., 0.),
                    });
                    let q0 = p.data.topology.plant_units[j]
                        .iter()
                        .map(|&g| {
                            start.map_or((s.units[g].flow.min + s.units[g].flow.max) / 2., |v| {
                                v.flow[g][point.rate_cell(p.layout.unit_flow(g))]
                            })
                        })
                        .sum();
                    let z0 = initial
                        .as_ref()
                        .map_or(curve.reference_levels()[0], |v| v.head[receiving]);
                    let largest = members.iter().map(|&g| s.units[g].flow.max).sum();
                    let range = curve.range(0., largest);
                    m.set_bounds(tw_flat[[idx]], range.min, range.max)?;
                    m.set_initial(tw_flat[[idx]], curve.extended_value(q0, z0))?;
                    point_tw[j] = tw_flat[[idx]].into();
                } else if tailwater_curves[j].is_some() {
                    point_tw[j] = tailwater[j][point.rate_cell(p.layout.plant(j))];
                }
            }
            for (g, u) in s.units.iter().enumerate() {
                if !unit_active(point, g) || !controls.unit_on[g][operating_t] {
                    continue;
                }
                let limits = &p.data.operating.units[g][operating_t];
                let scale = u.power.max.max(1.);
                let plant = p.data.topology.unit_plants[g];
                let spec = &s.plants[plant];
                let (a, b) = p.data.topology.unit_nodes[g];
                let q = unit_flow[g];
                let uh_var = uh_flat[[uh[k][g].unwrap()]];
                m.set_bounds(uh_var, u.head.min, u.head.max)?;
                let h0 = initial
                    .as_ref()
                    .map_or((u.head.min + u.head.max) / 2., |v| {
                        crate::hydraulics::machine_head(p, g, &v.head, &v.unit_flow)
                    })
                    .clamp(u.head.min, u.head.max);
                let q0 = initial.as_ref().map_or_else(
                    || {
                        start.map_or((u.flow.min + u.flow.max) / 2., |v| {
                            v.flow[g][point.rate_cell(p.layout.unit_flow(g))]
                        })
                    },
                    |v| v.unit_flow[g],
                );
                m.set_initial(uh_var, h0)?;
                let guess = u.trial_power(q0, h0);
                let p0 = if guess.is_finite() {
                    guess.clamp(limits.power.min, limits.power.max)
                } else {
                    (limits.power.min + limits.power.max) / 2.
                };

                if u.head.min < 0. {
                    constraint!(m, q * uh_var / u.flow.max.max(1.) >= 0.);
                }
                let q = nlp::linear_form(m, q)?;
                let h = LinearForm::variable(uh_var.var_id().unwrap().index(), 1.);
                laws.push(Equation::machine_head(
                    u,
                    spec.outlet_head_floor,
                    h.clone(),
                    nlp::linear_form(m, head[a] - point_tw[plant])?,
                    nlp::linear_form(m, head[b])?,
                    &q,
                ));
                let machine = machines[g].clone();
                if let Some(index) = up[k][g] {
                    let power_var = up_flat[[index]];
                    m.set_bounds(
                        power_var,
                        limits.power.min / scale,
                        limits.power.max / scale,
                    )?;
                    m.set_initial(power_var, p0 / scale)?;
                    laws.extend(Equation::production(
                        machine,
                        q,
                        h,
                        LinearForm::variable(power_var.var_id().unwrap().index(), scale),
                        u.flow.max.max(1.),
                        scale,
                        p.data.operating.machine_domains[g],
                    ));
                    power[g] = (power_var * scale).into();
                } else {
                    laws.extend(Equation::power_limits(
                        machine,
                        q,
                        h,
                        limits,
                        p.data.operating.machine_domains[g],
                    ));
                }
            }
            for (j, members) in p.data.topology.plant_units.iter().enumerate() {
                if !plant_active(point, j) {
                    continue;
                }
                let limits = &p.data.operating.plants[j][p.mesh.interval[t]];
                let on = members.iter().any(|&g| controls.unit_on[g][operating_t]);
                let total_q = members.iter().fold(mzero, |v, &g| v + unit_flow[g]);
                let total_p = members.iter().fold(mzero, |v, &g| v + power[g]);
                let qs = members
                    .iter()
                    .map(|&g| s.units[g].flow.max)
                    .sum::<f64>()
                    .max(1.);
                let ps = members
                    .iter()
                    .map(|&g| s.units[g].power.max)
                    .sum::<f64>()
                    .max(1.);
                if members
                    .iter()
                    .any(|&g| s.units[g].pump_characteristic.is_some())
                {
                    constraint!(
                        m,
                        total_q / qs >= if on { limits.flow.min / qs } else { 0. }
                    );
                    constraint!(m, total_q / qs <= limits.flow.max / qs);
                }
                if aggregate_power[j][operating_t] {
                    constraint!(
                        m,
                        total_p / ps >= if on { limits.power.min / ps } else { 0. }
                    );
                    constraint!(m, total_p / ps <= limits.power.max / ps);
                }
            }
        }
        for (g, u) in s.units.iter().enumerate() {
            let plant = p.data.topology.unit_plants[g];
            let indices: Vec<_> = self
                .points
                .iter()
                .enumerate()
                .filter_map(|(i, point)| point.plants[plant].then_some(i))
                .collect();
            for pair in indices.windows(2) {
                let (k, l) = (pair[0], pair[1]);
                let operating_t = p.mesh.interval[self.points[k].interval];
                if p.mesh.interval[self.points[l].interval] != operating_t
                    || !controls.unit_on[g][operating_t]
                {
                    continue;
                }
                let limits = &p.data.operating.units[g][operating_t];
                let envelope = Arc::new(crate::hydraulics::head_limits::HeadEnvelope {
                    unit: machines[g].clone(),
                    power: limits.power,
                    flow: limits.flow,
                });
                use crate::hydraulics::head_limits::HeadLimit::*;
                for (index, (component, scale)) in [
                    (UpperPower, u.power.max.max(1.)),
                    (LowerPower, u.power.max.max(1.)),
                    (Efficiency, 1.),
                    (Flow, u.flow.max.max(1.)),
                ]
                .into_iter()
                .enumerate()
                {
                    if !p.data.operating.machine_domains[g].head_span_required[index] {
                        continue;
                    }
                    laws.push(Equation {
                        linear: Default::default(),
                        terms: vec![Term {
                            function: PhysicalFunction::HeadSpan(envelope.clone(), component),
                            inputs: [
                                nlp::linear_form(
                                    m,
                                    flow[g][self.points[k]
                                        .rate_cell(p.layout.plant(p.data.topology.unit_plants[g]))],
                                )?,
                                LinearForm::variable(
                                    uh_flat[[uh[k][g].unwrap()]].var_id().unwrap().index(),
                                    1.,
                                ),
                                LinearForm::variable(
                                    uh_flat[[uh[l][g].unwrap()]].var_id().unwrap().index(),
                                    1.,
                                ),
                            ],
                            weight: 1. / scale,
                        }],
                        bounds: Bounds::new(f64::NEG_INFINITY, 0.),
                    });
                }
            }
        }
        Ok(())
    }

    pub fn residual(&self, p: &PreparedProblem<'_>, schedule: &Schedule) -> Result<f64, Error> {
        Ok(self
            .residuals(p, schedule, &observation_columns(p, schedule))?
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
        let violation = |x: f64, lo: f64, hi: f64, scale: f64| {
            if x.is_finite() {
                ((lo - x).max(x - hi)).max(0.) / scale
            } else {
                f64::INFINITY
            }
        };
        // With held discharge, consecutive observed head spans form a
        // connected interval. The extrema of power, efficiency and admissible
        // flow on their union are exactly the extrema on the full head range.
        // For fixed-speed pumps, the characteristic determines flow from head.
        let mut head_ranges =
            vec![
                vec![(f64::INFINITY, f64::NEG_INFINITY, 0, 0); p.case().prices.len()];
                s.units.len()
            ];
        for (i, point) in self.points.iter().enumerate() {
            let mut excess: f64 = 0.;
            let t = point.interval;
            let operating_t = p.mesh.interval[t];
            let (state, power) = point.evaluate(p, &pressure, &controls, schedule, columns)?;
            for (r, reservoir) in s.reservoirs.iter().enumerate() {
                if point.groups[p.layout.component(r)] && point.on_curved_storage(p, r) {
                    let limits = p.data.operating.reservoirs[r].interval_storage[operating_t];
                    excess = excess.max(violation(
                        point.volume(r, &schedule.storage[r], columns),
                        limits.min,
                        limits.max,
                        (reservoir.storage.max - reservoir.storage.min).max(1.),
                    ));
                }
            }
            for (g, u) in s.units.iter().enumerate() {
                if !point.plants[p.data.topology.unit_plants[g]] {
                    continue;
                }
                let on = controls.commitment[g][operating_t];
                let limits = &p.data.operating.units[g][operating_t];
                let q = state.unit_flow[g];
                excess = excess
                    .max(violation(
                        q,
                        if on { limits.flow.min } else { 0. },
                        if on { limits.flow.max } else { 0. },
                        u.flow.max.max(1.),
                    ))
                    .max(violation(
                        power[g],
                        if on { limits.power.min } else { 0. },
                        if on { limits.power.max } else { 0. },
                        u.power.max.max(1.),
                    ));
                if on {
                    let h = crate::hydraulics::machine_head(p, g, &state.head, &state.unit_flow);
                    let range = &mut head_ranges[g][operating_t];
                    if h < range.0 {
                        range.0 = h;
                        range.2 = i;
                    }
                    if h > range.1 {
                        range.1 = h;
                        range.3 = i;
                    }
                    excess = excess
                        .max((-q * h).max(0.) / (u.flow.max.max(1.) * HEAD))
                        .max(violation(h, u.head.min, u.head.max, HEAD))
                        .max(violation(
                            crate::hydraulics::machine::hydraulic_efficiency(u, q, h),
                            u.minimum_efficiency,
                            1.,
                            1.,
                        ));
                    if u.pump_characteristic.is_none()
                        && let crate::Efficiency::Table(table) = &u.efficiency
                    {
                        excess = excess.max(violation(
                            q,
                            table.envelope_data(h, false).value,
                            table.envelope_data(h, true).value,
                            u.flow.max.max(1.),
                        ));
                    }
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
                let qs = members
                    .iter()
                    .map(|&g| s.units[g].flow.max)
                    .sum::<f64>()
                    .max(1.);
                let ps = members
                    .iter()
                    .map(|&g| s.units[g].power.max)
                    .sum::<f64>()
                    .max(1.);
                excess = excess
                    .max(violation(
                        q,
                        if on { limits.flow.min } else { 0. },
                        limits.flow.max,
                        qs,
                    ))
                    .max(violation(
                        power_sum,
                        if on { limits.power.min } else { 0. },
                        limits.power.max,
                        ps,
                    ));
            }
            for (e, &q) in state.tunnel_flow.iter().enumerate() {
                let (a, b) = p.data.topology.tunnel_nodes[e];
                if !point.groups[p.layout.component(a).min(p.layout.component(b))] {
                    continue;
                }
                let cap = if controls.tunnel_opening[e][operating_t] == 0. {
                    0.
                } else {
                    p.data.operating.tunnels[e][operating_t].capacity
                };
                excess = excess.max(violation(
                    q,
                    if p.data.topology.tunnel_outfalls[e].is_some() {
                        0.
                    } else {
                        -cap
                    },
                    cap,
                    s.tunnels[e].capacity.max(1.),
                ));
            }
            for (j, limits) in p.data.operating.junctions.iter().enumerate() {
                let limits = limits[operating_t];
                if !point.groups[p.layout.component(s.reservoirs.len() + j)] {
                    continue;
                }
                excess = excess.max(violation(
                    state.head[s.reservoirs.len() + j],
                    limits.min,
                    limits.max,
                    HEAD,
                ));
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
                    excess = excess.max(violation(
                        power,
                        limits.power.min,
                        limits.power.max,
                        u.power.max.max(1.),
                    ));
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

fn observation_columns(p: &PreparedProblem<'_>, schedule: &Schedule) -> Vec<f64> {
    let mut columns: Vec<_> = schedule
        .unit_flow
        .iter()
        .flatten()
        .copied()
        .chain(schedule.tunnel_flow.iter().flatten().copied())
        .chain(
            p.routing
                .outlets
                .iter()
                .flat_map(|&e| schedule.river_withdrawal[e].iter().copied()),
        )
        .collect();
    p.routing.complete_columns(&mut columns);
    columns
}
