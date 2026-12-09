//! Hydraulic cells inside unchanged operating intervals.
//!
//! Rates are projected by duration-weighted means and storage states by their
//! original time vertices. Holding a control
//! and projecting it back is the identity.
use crate::Error;
use std::ops::{Add, Mul, Range};

pub(crate) fn check_grid(grid: &[f64]) -> Result<(), Error> {
    if grid.len() < 2
        || !grid.iter().all(|t| t.is_finite())
        || !grid
            .windows(2)
            .all(|w| w[1] > w[0] && (3600. * (w[1] - w[0])).is_finite())
    {
        Err(Error::Input(
            "time grids must have finite ordered edges and durations".into(),
        ))
    } else {
        Ok(())
    }
}

#[derive(Clone)]
pub(crate) struct TimeDiscretization {
    pub grid: Vec<f64>,
    pub interval: Vec<usize>,
    pub vertices: Vec<usize>,
    pub cells: Vec<Range<usize>>,
    pub dt: Vec<f64>,
    pub duration: Vec<f64>,
}
impl TimeDiscretization {
    pub fn new(operating: &[f64], hydraulic: &[f64]) -> Result<Self, Error> {
        check_grid(operating)?;
        check_grid(hydraulic)?;
        if operating.first() != hydraulic.first() || operating.last() != hydraulic.last() {
            return Err(Error::Input(
                "hydraulic and operating grids must span the same horizon".into(),
            ));
        }
        let vertices = operating
            .iter()
            .map(|&time| {
                let k = hydraulic.partition_point(|&t| t < time);
                if hydraulic.get(k) != Some(&time) {
                    Err(Error::Input(
                        "hydraulic grid must retain every operating boundary".into(),
                    ))
                } else {
                    Ok(k)
                }
            })
            .collect::<Result<Vec<_>, _>>()?;
        let cells: Vec<_> = vertices.windows(2).map(|v| v[0]..v[1]).collect();
        let mut interval = vec![0; hydraulic.len() - 1];
        for (j, cells) in cells.iter().enumerate() {
            interval[cells.clone()].fill(j);
        }
        Ok(Self {
            grid: hydraulic.to_vec(),
            interval,
            vertices,
            cells,
            dt: hydraulic.windows(2).map(|w| w[1] - w[0]).collect(),
            duration: operating.windows(2).map(|w| w[1] - w[0]).collect(),
        })
    }
    /// Merge pairs of neighboring numerical cells without removing any
    /// operating boundary. Controls retain exactly their original intervals.
    pub fn coarsened_grid(&self) -> Vec<f64> {
        let mut grid = vec![self.grid[0]];
        for cells in &self.cells {
            grid.extend(
                (cells.start + 2..cells.end)
                    .step_by(2)
                    .map(|i| self.grid[i]),
            );
            grid.push(self.grid[cells.end]);
        }
        grid
    }

    pub fn cell_at(&self, time: f64) -> usize {
        self.grid
            .partition_point(|&t| t <= time)
            .saturating_sub(1)
            .min(self.dt.len() - 1)
    }
    pub fn mean_row<D: Copy + Add<Output = D> + Mul<f64, Output = D>>(
        &self,
        row: &[D],
        zero: D,
    ) -> Result<Vec<D>, Error> {
        if row.len() != self.dt.len() {
            return Err(Error::Input(
                "rate columns must match hydraulic cells".into(),
            ));
        }
        Ok(self
            .cells
            .iter()
            .enumerate()
            .map(|(j, cells)| {
                cells.clone().fold(zero, |sum, k| {
                    sum + row[k] * (self.dt[k] / self.duration[j])
                })
            })
            .collect())
    }
    pub fn means<D: Copy + Add<Output = D> + Mul<f64, Output = D>>(
        &self,
        rates: &[Vec<D>],
        zero: D,
    ) -> Result<Vec<Vec<D>>, Error> {
        rates.iter().map(|row| self.mean_row(row, zero)).collect()
    }
    /// Duration-weighted projection between partitions of the same horizon.
    pub fn project_rates(&self, row: &[f64], target: &Self) -> Result<Vec<f64>, Error> {
        if row.len() != self.dt.len()
            || self.grid.first() != target.grid.first()
            || self.grid.last() != target.grid.last()
        {
            return Err(Error::Input("incompatible rate partitions".into()));
        }
        if self.grid == target.grid {
            return Ok(row.to_vec());
        }
        let mut k = 0;
        Ok(target
            .grid
            .windows(2)
            .map(|w| {
                let mut a = w[0];
                let mut volume = 0.;
                while a < w[1] {
                    while self.grid[k + 1] <= a && k + 1 < self.dt.len() {
                        k += 1;
                    }
                    let b = w[1].min(self.grid[k + 1]);
                    volume += row[k] * (b - a);
                    a = b;
                }
                volume / (w[1] - w[0])
            })
            .collect())
    }
    /// Linear interpolation of states; common vertices are retained exactly.
    pub fn project_states(&self, row: &[f64], target: &Self) -> Result<Vec<f64>, Error> {
        if row.len() != self.grid.len()
            || self.grid.first() != target.grid.first()
            || self.grid.last() != target.grid.last()
        {
            return Err(Error::Input("incompatible state partitions".into()));
        }
        if self.grid == target.grid {
            return Ok(row.to_vec());
        }
        Ok(target
            .grid
            .iter()
            .map(|&time| {
                let k = self.cell_at(time);
                let f = (time - self.grid[k]) / self.dt[k];
                row[k] * (1. - f) + row[k + 1] * f
            })
            .collect())
    }
    pub fn states<D: Clone>(&self, states: &[Vec<D>]) -> Result<Vec<Vec<D>>, Error> {
        if states.iter().any(|row| row.len() != self.grid.len()) {
            return Err(Error::Input(
                "state columns must match hydraulic vertices".into(),
            ));
        }
        Ok(states
            .iter()
            .map(|row| self.vertices.iter().map(|&k| row[k].clone()).collect())
            .collect())
    }
    pub fn hold_row<D: Clone>(&self, controls: &[D]) -> Result<Vec<D>, Error> {
        if controls.len() != self.duration.len() {
            return Err(Error::Input(
                "control columns must match operating intervals".into(),
            ));
        }
        Ok(self.interval.iter().map(|&j| controls[j].clone()).collect())
    }

    pub fn hold<D: Clone>(&self, controls: &[Vec<D>]) -> Result<Vec<Vec<D>>, Error> {
        controls.iter().map(|row| self.hold_row(row)).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn held_rates_preserve_original_discharge_means_and_water_volume() {
        let m = TimeDiscretization::new(&[0., 0.75, 2.], &[0., 0.25, 0.5, 0.75, 1.25, 2.]).unwrap();
        let controls = vec![vec![12., 30.], vec![7., 9.]];
        let fine = m.hold(&controls).unwrap();
        let means = m.means(&fine, 0.).unwrap();
        for (row, original) in means.iter().zip(&controls) {
            for (q, expected) in row.iter().zip(original) {
                assert!((q - expected).abs() < 1e-12);
            }
        }
        for (row, original) in fine.iter().zip(&controls) {
            let fine_volume: f64 = row.iter().zip(&m.dt).map(|(q, dt)| 3600. * q * dt).sum();
            let original_volume: f64 = original
                .iter()
                .zip(&m.duration)
                .map(|(q, dt)| 3600. * q * dt)
                .sum();
            assert!((fine_volume - original_volume).abs() < 1e-8);
        }
    }
    #[test]
    fn time_averages_preserve_energy_and_state_projection_retains_operating_edges() {
        let m = TimeDiscretization::new(&[0., 1., 3.], &[0., 0.25, 1., 2., 3.]).unwrap();
        let power = vec![vec![4., 8., 12., 20.]];
        let average = m.means(&power, 0.).unwrap();
        assert!((average[0][0] - 7.).abs() < 1e-12 && (average[0][1] - 16.).abs() < 1e-12);
        let storage = vec![m.grid.iter().map(|t| 1e6 - 3600. * 10. * t).collect()];
        let states = m.states(&storage).unwrap();
        assert!((states[0][0] - states[0][1] - 36000.).abs() < 1e-8);
        assert!((states[0][1] - states[0][2] - 72000.).abs() < 1e-8);
    }
    #[test]
    fn invalid_partitions_and_incompatible_quantity_axes_are_rejected() {
        for grid in [
            vec![0., 2.],
            vec![0., 1., 1., 2.],
            vec![0., f64::NAN, 2.],
            vec![0., 1., 3.],
        ] {
            assert!(TimeDiscretization::new(&[0., 1., 2.], &grid).is_err());
        }
        let m = TimeDiscretization::new(&[0., 2.], &[0., 1., 2.]).unwrap();
        assert!(m.means(&[vec![1.]], 0.).is_err());
        assert!(m.states(&[vec![1., 2.]]).is_err());
        assert!(m.hold(&[vec![1., 2.]]).is_err());
    }
}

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
        let n = system.reservoirs.len() + system.junctions.len();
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
        for &(a, b) in &topology.tunnel_nodes {
            join(a, b);
        }
        for (g, unit) in system.units.iter().enumerate() {
            if unit.pump_characteristic.is_some() {
                let (a, b) = topology.unit_nodes[g];
                join(a, b);
            }
        }
        for river in &system.rivers {
            if river.law.is_delta() {
                let reservoir = |name: &str| system.reservoirs.iter().position(|r| r.name == name);
                if let (Some(a), Some(b)) = (reservoir(&river.source), reservoir(&river.target)) {
                    join(a, b);
                }
            }
        }
        // River feedback between pressure components can put different time
        // cells in the same implicit system. Use a shared partition for such
        // components, rather than impose a one-way approximation on a cycle.
        let roots: Vec<_> = (0..n).map(|i| root(&mut parent, i)).collect();
        let mut edges = vec![Vec::new(); n];
        let reservoirs: std::collections::HashMap<_, _> = system
            .reservoirs
            .iter()
            .enumerate()
            .map(|(i, r)| (r.name.as_str(), roots[i]))
            .collect();
        for (i, river) in system.rivers.iter().enumerate() {
            let mut sources: Vec<_> = reservoirs
                .get(river.source.as_str())
                .copied()
                .into_iter()
                .collect();
            for (e, &outfall) in topology.tunnel_outfalls.iter().enumerate() {
                if outfall == Some(i) {
                    let (a, b) = topology.tunnel_nodes[e];
                    if let Some(&c) = roots.get(a).or_else(|| roots.get(b)) {
                        sources.push(c);
                    }
                }
            }
            for (g, &outfall) in topology.unit_outfalls.iter().enumerate() {
                if outfall == Some(i) && system.units[g].pump_characteristic.is_some() {
                    let (a, b) = topology.unit_nodes[g];
                    if let Some(&c) = roots.get(a).or_else(|| roots.get(b)) {
                        sources.push(c);
                    }
                }
            }
            let mut stack = vec![i];
            let mut visited = vec![false; system.rivers.len()];
            while let Some(j) = stack.pop() {
                if std::mem::replace(&mut visited[j], true) {
                    continue;
                }
                let target = &system.rivers[j].target;
                if let Some(&c) = reservoirs.get(target.as_str()) {
                    for &source in &sources {
                        edges[source].push(c);
                    }
                } else {
                    stack.extend(
                        system
                            .rivers
                            .iter()
                            .enumerate()
                            .filter_map(|(k, r)| (r.source == *target).then_some(k)),
                    );
                }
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
}

/// Native time edges (hours) for the rows of a physical schedule. Multiple
/// objects can share one partition without duplicating its vertices.
#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct ScheduleTime {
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
        if self.partitions.is_empty()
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
            (&s.river_opening, &self.river_withdrawal, false),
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
    pub(crate) fn observation_grid(&self) -> Vec<f64> {
        let mut grid: Vec<_> = self.partitions.iter().flatten().copied().collect();
        grid.sort_unstable_by(f64::total_cmp);
        grid.dedup();
        grid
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
    pub(crate) fn on_common_grid(&self, grid: &[f64]) -> Self {
        let mut time = self.clone();
        time.partitions = vec![grid.to_vec()];
        time.base = 0;
        for row in [
            &mut time.components,
            &mut time.nodes,
            &mut time.unit_flow,
            &mut time.unit_power,
            &mut time.plants,
            &mut time.tunnels,
            &mut time.river_withdrawal,
            &mut time.river_arrival,
        ] {
            row.fill(0);
        }
        time
    }
    pub(crate) fn common(&self, grid: &[f64]) -> bool {
        self.partitions.iter().all(|g| g == grid)
    }
    pub(crate) fn component_grids(&self) -> Vec<Vec<f64>> {
        self.components
            .iter()
            .map(|&k| self.partitions[k].clone())
            .collect()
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

/// Time partitions used by the physical quantities in a watercourse.
/// Each partition includes the operating boundaries; its interior vertices
/// are numerical states, not additional operating decisions.
pub(crate) struct HydraulicLayout {
    pub operating: TimeDiscretization,
    pub components: PressureComponents,
    pub grids: Vec<TimeDiscretization>,
    component_grid: Vec<usize>,
    node_grid: Vec<usize>,
    unit_grid: Vec<usize>,
    plant_grid: Vec<usize>,
    tunnel_grid: Vec<usize>,
    outlet_grid: Vec<Option<usize>>,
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
        if &layout.schedule_time(topology) != time {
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
        let node_grid: Vec<_> = components
            .node
            .iter()
            .map(|&c| component_grid[c])
            .chain(std::iter::repeat_n(base, s.boundaries.len()))
            .collect();
        let pressure_grid = |a: usize, b: usize| {
            // At least one unknown-head endpoint determines the partition.
            // If both are unknown, the pressure graph places them together.
            if a < components.node.len() {
                node_grid[a]
            } else {
                node_grid[b]
            }
        };
        let unit_grid: Vec<_> = s
            .units
            .iter()
            .enumerate()
            .map(|(g, u)| {
                let (a, b) = topology.unit_nodes[g];
                if u.pump_characteristic.is_some() {
                    pressure_grid(a, b)
                } else {
                    base
                }
            })
            .collect();
        let tunnel_grid: Vec<_> = topology
            .tunnel_nodes
            .iter()
            .map(|&(a, b)| pressure_grid(a, b))
            .collect();
        // The intersection cells of two partitions are obtained by joining
        // their vertices. Intern the result so repeated partitions share data.
        let union = |grids: &mut Vec<TimeDiscretization>,
                     mut indices: Vec<usize>|
         -> Result<usize, Error> {
            indices.sort_unstable();
            indices.dedup();
            if indices.len() == 1 {
                return Ok(indices[0]);
            }
            let mut grid: Vec<_> = indices
                .iter()
                .flat_map(|&k| grids[k].grid.iter().copied())
                .collect();
            grid.sort_unstable_by(f64::total_cmp);
            grid.dedup();
            if let Some(k) = grids.iter().position(|m| m.grid == grid) {
                Ok(k)
            } else {
                let k = grids.len();
                grids.push(TimeDiscretization::new(&case.grid, &grid)?);
                Ok(k)
            }
        };
        let mut plant_grid = Vec::with_capacity(s.plants.len());
        for members in &topology.plant_units {
            let (a, b) = topology.unit_nodes[members[0]];
            plant_grid.push(union(&mut grids, vec![node_grid[a], node_grid[b]])?);
        }
        let reservoir_grid = |name: &str| {
            s.reservoirs
                .iter()
                .position(|r| r.name == name)
                .map(|r| node_grid[r])
        };
        let outlet_grid: Vec<_> = s.rivers.iter().map(|r| reservoir_grid(&r.source)).collect();
        // Emitting partitions propagate only through river junctions. A
        // reservoir terminates that propagation and starts a new release.
        // Terminal river observations follow their own emission resolution,
        // rather than losing the fine arrival waveform at unrelated times.
        let upstream: Vec<Vec<usize>> = s
            .rivers
            .iter()
            .enumerate()
            .map(|(i, r)| {
                if outlet_grid[i].is_some() {
                    vec![]
                } else {
                    s.rivers
                        .iter()
                        .enumerate()
                        .filter_map(|(j, u)| (u.target == r.source).then_some(j))
                        .collect()
                }
            })
            .collect();
        let mut emission = vec![None; s.rivers.len()];
        let mut remaining = s.rivers.len();
        while remaining > 0 {
            let before = remaining;
            for i in 0..s.rivers.len() {
                if emission[i].is_some() || upstream[i].iter().any(|&j| emission[j].is_none()) {
                    continue;
                }
                let mut sources = vec![base];
                sources.extend(outlet_grid[i]);
                sources.extend(
                    topology
                        .unit_outfalls
                        .iter()
                        .enumerate()
                        .filter_map(|(g, &e)| (e == Some(i)).then_some(unit_grid[g])),
                );
                sources.extend(
                    topology
                        .tunnel_outfalls
                        .iter()
                        .enumerate()
                        .filter_map(|(e, &r)| (r == Some(i)).then_some(tunnel_grid[e])),
                );
                sources.extend(upstream[i].iter().map(|&j| emission[j].unwrap()));
                emission[i] = Some(union(&mut grids, sources)?);
                remaining -= 1;
            }
            if remaining == before {
                return Err(Error::Input(
                    "river cycles require an intervening reservoir".into(),
                ));
            }
        }
        let river_emission: Vec<_> = emission.into_iter().map(Option::unwrap).collect();
        let river_grid = s
            .rivers
            .iter()
            .enumerate()
            .map(|(i, r)| reservoir_grid(&r.target).unwrap_or(river_emission[i]))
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
            outlet_grid,
            river_grid,
            river_emission,
            river_base: base,
        })
    }

    pub fn schedule_time(&self, topology: &crate::model::Topology) -> ScheduleTime {
        ScheduleTime {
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
                .outlet_grid
                .iter()
                .map(|g| g.unwrap_or(self.river_base))
                .collect(),
            river_arrival: self.river_grid.clone(),
        }
    }
    pub fn component_mesh(&self, c: usize) -> &TimeDiscretization {
        &self.grids[self
            .component_grid
            .get(c)
            .copied()
            .unwrap_or(self.river_base)]
    }
    pub fn component(&self, node: usize) -> usize {
        self.components
            .node
            .get(node)
            .copied()
            .unwrap_or(self.components.count)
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
    pub fn outlet(&self, reach: usize) -> Option<&TimeDiscretization> {
        self.outlet_grid[reach].map(|g| &self.grids[g])
    }
    pub fn river_emission(&self, reach: usize) -> &TimeDiscretization {
        &self.grids[self.river_emission[reach]]
    }
    pub fn river_arrival(&self, reach: usize) -> &TimeDiscretization {
        &self.grids[self.river_grid[reach]]
    }
    pub fn river_base(&self) -> &TimeDiscretization {
        &self.grids[self.river_base]
    }
}
