//! Hydraulic time partitions derived from pressure-system connectivity.

use crate::{
    Error,
    numerics::time_grid::{TimeDiscretization, check_grid},
};

/// The connected systems of instantaneous, unknown hydraulic discharges.
/// Prescribed boundary heads and held adjustable unit discharges do not
/// couple pressure unknowns. Their water volumes and energy still couple
/// the optimization equations.
#[derive(Clone, Debug)]
pub(crate) struct PressureComponents {
    /// Reservoirs, then pressure junctions. Prescribed boundaries have no component.
    pub node: Vec<usize>,
    pub count: usize,
    /// Upstream-before-downstream order (the prescribed-head-only block is first).
    pub order: Vec<usize>,
}

impl PressureComponents {
    pub fn new(case: &crate::ScheduleCase, topology: &crate::model::Topology) -> Self {
        let system = &case.system;
        let n = topology.nodes.balanced().len();
        let mut parent: Vec<_> = (0..n).collect();
        fn root(parent: &mut [usize], mut a: usize) -> usize {
            while parent[a] != a {
                parent[a] = parent[parent[a]];
                a = parent[a];
            }
            a
        }
        let mut join = |a: usize, b: usize| {
            if a < n && b < n {
                let a = root(&mut parent, a);
                let b = root(&mut parent, b);
                parent[b] = a;
            }
        };
        for tunnel in &topology.tunnels {
            if let Some(link) = tunnel.link() {
                let [a, b] = link.ends;
                join(a, b);
            }
        }
        for (g, unit) in system.units.iter().enumerate() {
            if unit.pump_characteristic.is_some() {
                let [a, b] = topology.plant_of(g).ends;
                join(a, b);
            }
        }
        // River feedback between pressure components can put different time
        // cells in the same implicit system. Use a shared partition for such
        // components, rather than impose a one-way approximation on a cycle.
        let roots: Vec<_> = (0..n).map(|i| root(&mut parent, i)).collect();
        let mut edges = vec![Vec::new(); n];
        for (i, river) in topology.rivers.iter().enumerate() {
            let mut sources = Vec::new();
            sources.extend(river.source.map(|r| roots[r]));
            for &e in &river.tunnels {
                sources.extend(topology.tunnels[e].nodes().find_map(|n| roots.get(n)));
            }
            for &g in &river.units {
                if system.units[g].pump_characteristic.is_some() {
                    let [a, b] = topology.plant_of(g).ends;
                    sources.extend(roots.get(a).or_else(|| roots.get(b)));
                }
            }
            let mut stack = vec![i];
            let mut visited = vec![false; topology.rivers.len()];
            while let Some(j) = stack.pop() {
                if std::mem::replace(&mut visited[j], true) {
                    continue;
                }
                if let Some(r) = topology.rivers[j].target {
                    for &source in &sources {
                        edges[source].push(roots[r]);
                    }
                }
                let downstream = topology.rivers.iter().enumerate();
                let downstream = downstream.filter(|(_, river)| river.upstream.contains(&j));
                stack.extend(downstream.map(|(k, _)| k));
            }
        }
        // Strongly connected components of the pressure/river graph. Two
        // depth-first passes identify feedback in linear graph space and time.
        let mut reverse = vec![Vec::new(); n];
        for (i, adjacent) in edges.iter().enumerate() {
            for &j in adjacent {
                reverse[j].push(i);
            }
        }
        let mut visited = vec![false; n];
        let mut finished = Vec::with_capacity(n);
        for i in 0..n {
            if std::mem::replace(&mut visited[i], true) {
                continue;
            }
            let mut stack = vec![(i, 0)];
            while let Some((j, k)) = stack.last_mut() {
                if let Some(&next) = edges[*j].get(*k) {
                    *k += 1;
                    if !std::mem::replace(&mut visited[next], true) {
                        stack.push((next, 0));
                    }
                } else {
                    finished.push(*j);
                    stack.pop();
                }
            }
        }
        visited.fill(false);
        for i in finished.into_iter().rev() {
            if std::mem::replace(&mut visited[i], true) {
                continue;
            }
            let mut stack = vec![i];
            while let Some(j) = stack.pop() {
                let a = root(&mut parent, i);
                let b = root(&mut parent, j);
                parent[b] = a;
                for &next in &reverse[j] {
                    if !std::mem::replace(&mut visited[next], true) {
                        stack.push(next);
                    }
                }
            }
        }
        let mut ids = vec![None; n];
        let mut count = 0;
        let node: Vec<_> = (0..n)
            .map(|i| {
                let r = root(&mut parent, i);
                *ids[r].get_or_insert_with(|| {
                    let c = count;
                    count += 1;
                    c
                })
            })
            .collect();
        let mut successors = vec![std::collections::BTreeSet::new(); count];
        let mut indegree = vec![0; count];
        for (i, adjacent) in edges.iter().enumerate() {
            for &j in adjacent {
                if node[i] != node[j] && successors[node[i]].insert(node[j]) {
                    indegree[node[j]] += 1;
                }
            }
        }
        let mut ready: Vec<_> = (0..count).filter(|&i| indegree[i] == 0).collect();
        let mut order = vec![count];
        while let Some(i) = ready.pop() {
            order.push(i);
            for &j in &successors[i] {
                indegree[j] -= 1;
                if indegree[j] == 0 {
                    ready.push(j);
                }
            }
        }
        debug_assert_eq!(order.len(), count + 1);
        Self { node, count, order }
    }

    /// The component of a node. A boundary has none.
    pub fn component(&self, node: usize) -> Option<usize> {
        self.node.get(node).copied()
    }
    /// The component of an object that meets these nodes. All that lies between
    /// boundaries, whose levels are prescribed, forms one more group.
    pub fn group(&self, nodes: impl IntoIterator<Item = usize>) -> usize {
        let component = nodes.into_iter().find_map(|n| self.component(n));
        component.unwrap_or(self.count)
    }
    pub fn groups(&self) -> usize {
        self.count + 1
    }
}

/// Numerical resolution of a schedule, chosen apart from its decisions.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct TimeSteps {
    /// Edges of the hydraulic steps of each pressure component, hours.
    pub components: Vec<Vec<f64>>,
    /// Transport subdivisions per junction cell or reservoir operating interval.
    pub transport_substeps: usize,
}

/// Native time edges (hours) for the rows of a physical schedule. Multiple
/// objects can share one partition without duplicating its vertices. Two
/// schedules of a case use the same numerical model if these are equal.
#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct ScheduleTime {
    transport_substeps: usize,
    partitions: Vec<Vec<f64>>,
    base: usize,
    components: Vec<usize>,
    nodes: Vec<usize>,
    unit_flow: Vec<usize>,
    unit_power: Vec<usize>,
    plants: Vec<usize>,
    tunnels: Vec<usize>,
    river_withdrawal: Vec<usize>,
    river_arrival: Vec<usize>,
}
impl ScheduleTime {
    pub(crate) fn validate(&self, operating: &[f64]) -> Result<(), Error> {
        if self.transport_substeps == 0
            || self.partitions.is_empty()
            || self.base >= self.partitions.len()
            || [
                &self.components,
                &self.nodes,
                &self.unit_flow,
                &self.unit_power,
                &self.plants,
                &self.tunnels,
                &self.river_withdrawal,
                &self.river_arrival,
            ]
            .into_iter()
            .flatten()
            .any(|&i| i >= self.partitions.len())
        {
            return Err(Error::Input(
                "invalid schedule time partition references".into(),
            ));
        }
        check_grid(operating)?;
        for grid in &self.partitions {
            check_grid(grid)?;
            if grid.first() != operating.first()
                || grid.last() != operating.last()
                || operating.iter().any(|t| {
                    grid.binary_search_by(|v| v.partial_cmp(t).unwrap())
                        .is_err()
                })
            {
                return Err(Error::Input(
                    "each schedule time partition must retain the operating boundaries".into(),
                ));
            }
        }
        Ok(())
    }
    pub(crate) fn validate_schedule(&self, s: &crate::Schedule) -> Result<(), Error> {
        self.validate(&s.operating_grid)?;
        if s.grid != self.observation_grid() {
            return Err(Error::Input(
                "the schedule grid must be the union of its time partitions".into(),
            ));
        }
        let rows = [
            (&s.storage, &self.nodes, true),
            (&s.head, &self.nodes, false),
            (&s.unit_flow, &self.unit_flow, false),
            (&s.unit_power, &self.unit_power, false),
            (&s.unit_head, &self.unit_power, false),
            (&s.plant_flow, &self.plants, false),
            (&s.plant_power, &self.plants, false),
            (&s.tunnel_flow, &self.tunnels, false),
            (&s.tunnel_opening, &self.tunnels, false),
            (&s.river_withdrawal, &self.river_withdrawal, false),
            (&s.river_release, &self.river_arrival, false),
            (&s.river_arrival_volume, &self.river_arrival, false),
            (&s.river_storage, &self.river_arrival, true),
        ];
        for (i, (values, axis, vertices)) in rows.iter().enumerate() {
            // Storage rows are a prefix of the node rows (pressure junctions
            // and prescribed-head boundaries do not carry storage).
            if (i == 0 && values.len() > axis.len())
                || (i != 0 && values.len() != axis.len())
                || values
                    .iter()
                    .zip(axis.iter())
                    .any(|(row, &k)| row.len() + usize::from(!vertices) != self.partitions[k].len())
            {
                return Err(Error::Input(
                    "schedule values must match their native time partitions".into(),
                ));
            }
        }
        if s.commitment.len() != self.unit_flow.len()
            || s.commitment
                .iter()
                .zip(&self.unit_flow)
                .any(|(row, &k)| row.len() + 1 != self.partitions[k].len())
        {
            return Err(Error::Input(
                "unit states must match their native time partitions".into(),
            ));
        }
        Ok(())
    }
    fn observation_grid(&self) -> Vec<f64> {
        union(self.partitions.iter().map(Vec::as_slice))
    }
    pub(crate) fn advance(&mut self, time: f64) {
        let mut distinct: Vec<Vec<f64>> = Vec::new();
        let mut indices = Vec::with_capacity(self.partitions.len());
        for mut grid in std::mem::take(&mut self.partitions) {
            grid.retain(|&t| t >= time);
            let k = if let Some(k) = distinct.iter().position(|g| *g == grid) {
                k
            } else {
                let k = distinct.len();
                distinct.push(grid);
                k
            };
            indices.push(k);
        }
        self.partitions = distinct;
        self.base = indices[self.base];
        for row in [
            &mut self.components,
            &mut self.nodes,
            &mut self.unit_flow,
            &mut self.unit_power,
            &mut self.plants,
            &mut self.tunnels,
            &mut self.river_withdrawal,
            &mut self.river_arrival,
        ] {
            for k in row {
                *k = indices[*k];
            }
        }
    }
    pub(crate) fn steps(&self) -> TimeSteps {
        let grid = |&k: &usize| self.partitions[k].clone();
        TimeSteps {
            components: self.components.iter().map(grid).collect(),
            transport_substeps: self.transport_substeps,
        }
    }
    /// Transport subdivisions per junction cell or reservoir operating interval.
    pub fn transport_substeps(&self) -> usize {
        self.transport_substeps
    }
    pub fn node(&self, n: usize) -> &[f64] {
        &self.partitions[self.nodes[n]]
    }
    pub fn unit_flow(&self, g: usize) -> &[f64] {
        &self.partitions[self.unit_flow[g]]
    }
    pub fn unit_power(&self, g: usize) -> &[f64] {
        &self.partitions[self.unit_power[g]]
    }
    pub fn plant(&self, p: usize) -> &[f64] {
        &self.partitions[self.plants[p]]
    }
    pub fn tunnel(&self, e: usize) -> &[f64] {
        &self.partitions[self.tunnels[e]]
    }
    pub fn river_withdrawal(&self, e: usize) -> &[f64] {
        &self.partitions[self.river_withdrawal[e]]
    }
    pub fn river_arrival(&self, e: usize) -> &[f64] {
        &self.partitions[self.river_arrival[e]]
    }
}

/// Every time in the given grids.
fn union<'g>(grids: impl Iterator<Item = &'g [f64]>) -> Vec<f64> {
    let mut times: Vec<_> = grids.flatten().copied().collect();
    times.sort_unstable_by(f64::total_cmp);
    times.dedup();
    times
}

/// Time partitions used by the physical quantities in a watercourse.
/// Each partition includes the operating boundaries; its interior vertices
/// are numerical states, not additional operating decisions.
#[derive(Clone)]
pub(crate) struct HydraulicLayout {
    pub operating: TimeDiscretization,
    pub components: PressureComponents,
    pub grids: Vec<TimeDiscretization>,
    component_grid: Vec<usize>,
    node_grid: Vec<usize>,
    unit_grid: Vec<usize>,
    plant_grid: Vec<usize>,
    tunnel_grid: Vec<usize>,
    withdrawal_grid: Vec<Option<usize>>,
    river_grid: Vec<usize>,
    river_emission: Vec<usize>,
    /// Grid for the local inflow at a river junction. The release partition
    /// also includes the time axes of its actual incoming flows.
    river_base: usize,
}

impl HydraulicLayout {
    /// A common time partition is the equal-rate case of the local layout.
    pub fn common(
        case: &crate::ScheduleCase,
        topology: &crate::model::Topology,
        hydraulic: &TimeDiscretization,
    ) -> Result<Self, Error> {
        let components = PressureComponents::new(case, topology);
        let count = components.count;
        Self::from_grids(
            case,
            topology,
            components,
            vec![hydraulic.clone()],
            vec![0; count],
            0,
        )
    }

    /// Rebuild exactly the interval model that produced a serialized schedule.
    pub fn from_time(
        case: &crate::ScheduleCase,
        topology: &crate::model::Topology,
        time: &ScheduleTime,
    ) -> Result<Self, Error> {
        time.validate(&case.grid)?;
        let components = PressureComponents::new(case, topology);
        if time.components.len() != components.count {
            return Err(Error::Input(
                "hydraulic components differ from the schedule".into(),
            ));
        }
        let grids = time
            .partitions
            .iter()
            .map(|g| TimeDiscretization::new(&case.grid, g))
            .collect::<Result<Vec<_>, _>>()?;
        let layout = Self::from_grids(
            case,
            topology,
            components,
            grids,
            time.components.clone(),
            time.base,
        )?;
        if &layout.schedule_time(topology, time.transport_substeps) != time {
            return Err(Error::Input(
                "time partitions do not match the watercourse".into(),
            ));
        }
        Ok(layout)
    }
    /// Local pressure steps. Adjustable unit discharge remains held on the
    /// operating grid; characteristic-controlled discharge follows pressure.
    pub fn local(
        case: &crate::ScheduleCase,
        topology: &crate::model::Topology,
        component_grids: &[Vec<f64>],
    ) -> Result<Self, Error> {
        let components = PressureComponents::new(case, topology);
        if component_grids.len() != components.count {
            return Err(Error::Input(
                "one hydraulic partition is required per pressure component".into(),
            ));
        }
        let mut grids = vec![TimeDiscretization::new(&case.grid, &case.grid)?];
        let mut component_grid = Vec::with_capacity(components.count);
        for grid in component_grids {
            let index = if let Some(k) = grids.iter().position(|m| m.grid == *grid) {
                k
            } else {
                let k = grids.len();
                grids.push(TimeDiscretization::new(&case.grid, grid)?);
                k
            };
            component_grid.push(index);
        }
        Self::from_grids(case, topology, components, grids, component_grid, 0)
    }

    fn from_grids(
        case: &crate::ScheduleCase,
        topology: &crate::model::Topology,
        components: PressureComponents,
        mut grids: Vec<TimeDiscretization>,
        component_grid: Vec<usize>,
        base: usize,
    ) -> Result<Self, Error> {
        let s = &case.system;
        // A boundary has a prescribed head and belongs to no component.
        let node_grid: Vec<_> = (0..topology.nodes.len())
            .map(|n| components.node.get(n).map_or(base, |&c| component_grid[c]))
            .collect();
        // At least one unknown-head endpoint determines the partition.
        // If both are unknown, the pressure graph places them together.
        let group_grid = |group: usize| component_grid.get(group).copied().unwrap_or(base);
        let unit_grid: Vec<_> = s
            .units
            .iter()
            .enumerate()
            .map(|(g, u)| {
                let [a, b] = topology.plant_of(g).ends;
                if u.pump_characteristic.is_some() {
                    group_grid(components.group([a, b]))
                } else {
                    base
                }
            })
            .collect();
        let tunnel_grid: Vec<_> = topology
            .tunnels
            .iter()
            .map(|tunnel| group_grid(components.group(tunnel.nodes())))
            .collect();
        // The intersection cells of two partitions are obtained by joining
        // their vertices. Intern the result so repeated partitions share data.
        let intern = |grids: &mut Vec<TimeDiscretization>,
                      mut indices: Vec<usize>|
         -> Result<usize, Error> {
            indices.sort_unstable();
            indices.dedup();
            if indices.len() == 1 {
                return Ok(indices[0]);
            }
            let grid = union(indices.iter().map(|&k| &grids[k].grid[..]));
            if let Some(k) = grids.iter().position(|m| m.grid == grid) {
                Ok(k)
            } else {
                let k = grids.len();
                grids.push(TimeDiscretization::new(&case.grid, &grid)?);
                Ok(k)
            }
        };
        let mut plant_grid = Vec::with_capacity(s.plants.len());
        for plant in &topology.plants {
            let [a, b] = plant.ends;
            plant_grid.push(intern(&mut grids, vec![node_grid[a], node_grid[b]])?);
        }
        let withdrawal_grid: Vec<_> = (topology.rivers.iter())
            .map(|river| river.source.map(|r| node_grid[r]))
            .collect();
        // Emitting partitions propagate only through river junctions. A
        // reservoir terminates that propagation and starts a new release.
        let mut river_emission = vec![base; topology.rivers.len()];
        for &i in &topology.river_order {
            let river = &topology.rivers[i];
            let mut sources = vec![base];
            sources.extend(withdrawal_grid[i]);
            sources.extend(river.units.iter().map(|&g| unit_grid[g]));
            sources.extend(river.tunnels.iter().map(|&e| tunnel_grid[e]));
            sources.extend(river.upstream.iter().map(|&j| river_emission[j]));
            river_emission[i] = intern(&mut grids, sources)?;
        }
        // Terminal river observations follow their own emission resolution,
        // rather than losing the fine arrival waveform at unrelated times.
        let river_grid = (topology.rivers.iter().zip(&river_emission))
            .map(|(river, &emission)| river.target.map_or(emission, |r| node_grid[r]))
            .collect();
        Ok(Self {
            operating: TimeDiscretization::new(&case.grid, &case.grid)?,
            components,
            grids,
            component_grid,
            node_grid,
            unit_grid,
            plant_grid,
            tunnel_grid,
            withdrawal_grid,
            river_grid,
            river_emission,
            river_base: base,
        })
    }

    /// The steps at which all quantities change, for observations in common.
    pub fn common_mesh(&self) -> Result<TimeDiscretization, Error> {
        let grid = union(self.grids.iter().map(|m| &m.grid[..]));
        TimeDiscretization::new(&self.operating.grid, &grid)
    }

    pub fn schedule_time(
        &self,
        topology: &crate::model::Topology,
        transport_substeps: usize,
    ) -> ScheduleTime {
        ScheduleTime {
            transport_substeps,
            partitions: self.grids.iter().map(|m| m.grid.clone()).collect(),
            base: self.river_base,
            components: self.component_grid.clone(),
            nodes: self.node_grid.clone(),
            unit_flow: self.unit_grid.clone(),
            unit_power: topology
                .unit_plants
                .iter()
                .map(|&p| self.plant_grid[p])
                .collect(),
            plants: self.plant_grid.clone(),
            tunnels: self.tunnel_grid.clone(),
            river_withdrawal: self
                .withdrawal_grid
                .iter()
                .map(|g| g.unwrap_or(self.river_base))
                .collect(),
            river_arrival: self.river_grid.clone(),
        }
    }
    pub fn group_mesh(&self, group: usize) -> &TimeDiscretization {
        let grid = self.component_grid.get(group);
        &self.grids[*grid.unwrap_or(&self.river_base)]
    }

    pub fn node(&self, node: usize) -> &TimeDiscretization {
        &self.grids[self.node_grid[node]]
    }
    pub fn unit_flow(&self, unit: usize) -> &TimeDiscretization {
        &self.grids[self.unit_grid[unit]]
    }
    pub fn plant(&self, plant: usize) -> &TimeDiscretization {
        &self.grids[self.plant_grid[plant]]
    }
    pub fn tunnel(&self, tunnel: usize) -> &TimeDiscretization {
        &self.grids[self.tunnel_grid[tunnel]]
    }
    pub fn withdrawal(&self, river: usize) -> Option<&TimeDiscretization> {
        self.withdrawal_grid[river].map(|g| &self.grids[g])
    }
    pub fn river_emission(&self, river: usize) -> &TimeDiscretization {
        &self.grids[self.river_emission[river]]
    }
    pub fn river_arrival(&self, river: usize) -> &TimeDiscretization {
        &self.grids[self.river_grid[river]]
    }
    pub fn river_base(&self) -> &TimeDiscretization {
        &self.grids[self.river_base]
    }
}
