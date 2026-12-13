//! Conservative transport through river networks.
//!
//! The same integral of a transported release supplies junctions, reservoir
//! balances, in-transit volumes and operating observations. Fixed delays shift
//! the original release edges. Only a continuous dispersed arrival needs
//! projection to constant interval releases when it enters another reach.

pub(crate) mod history;
pub(crate) mod laws;
pub(crate) mod operation;
pub(crate) mod transport;

use crate::{
    Error, ScheduleCase, deadline::Deadline, model::Topology, model::time_layout::HydraulicLayout,
    numerics::time_grid::TimeDiscretization, river::transport::Observation,
};
use std::collections::{BTreeMap, HashMap};

use crate::numerics::LinearForm;

#[derive(Clone, Debug)]
pub(crate) struct ReleaseSeries {
    pub grid: Vec<f64>,
    pub rates: Vec<LinearForm>,
}

impl ReleaseSeries {
    /// Adjacent intervals carrying the very same affine discharge form
    /// describe one constant release; artificial knots must not travel.
    fn append(&mut self, end: f64, rate: LinearForm) {
        if self.rates.last() == Some(&rate) {
            *self.grid.last_mut().unwrap() = end;
        } else {
            self.rates.push(rate);
            self.grid.push(end);
        }
    }
    #[cfg(test)]
    fn at(&self, time: f64) -> LinearForm {
        let k = self.grid.partition_point(|&t| t <= time);
        if k == 0 || k >= self.grid.len() {
            LinearForm::default()
        } else {
            self.rates[k - 1].clone()
        }
    }
    /// Integral in (m³/s)·hours. Conversion to m³ is explicit at call sites.
    pub fn integral(&self, start: f64, end: f64) -> LinearForm {
        let mut volume = LinearForm::default();
        let first = self
            .grid
            .partition_point(|&time| time <= start)
            .saturating_sub(1);
        for (k, pair) in self
            .grid
            .windows(2)
            .enumerate()
            .skip(first)
            .take_while(|(_, t)| t[0] < end)
        {
            let overlap = end.min(pair[1]) - start.max(pair[0]);
            if overlap > 0. {
                volume.add_scaled(&self.rates[k], overlap);
            }
        }
        volume
    }
}

pub(crate) enum TransferEquation {
    /// An affine intermediate river flow (m³/s) shared across downstream reaches or transfers.
    Linear { flow: LinearForm },
    /// A reference-flow share of a dispersed release, in upstream-to-downstream order.
    Fraction {
        flow: LinearForm,
        fraction: std::sync::Arc<transport::ReleaseFraction>,
        /// The following reference flux is the remaining release.
        partition_end: bool,
    },
}
/// Flat columns of physical discharge, in object order. Each range
/// belongs to that object's own interval partition.
pub(crate) struct DischargeColumns {
    pub units: Vec<std::ops::Range<usize>>,
    pub tunnels: Vec<std::ops::Range<usize>>,
    pub outlets: Vec<std::ops::Range<usize>>,
    pub len: usize,
}
impl DischargeColumns {
    fn new(case: &ScheduleCase, layout: &HydraulicLayout, outlets: &[usize]) -> Self {
        let mut next = 0;
        let mut range = |mesh: &TimeDiscretization| {
            let start = next;
            next += mesh.dt.len();
            start..next
        };
        let units = (0..case.system.units.len())
            .map(|g| range(layout.unit_flow(g)))
            .collect();
        let tunnels = (0..case.system.tunnels.len())
            .map(|e| range(layout.tunnel(e)))
            .collect();
        let outlets = outlets
            .iter()
            .map(|&e| range(layout.outlet(e).unwrap()))
            .collect();
        Self {
            units,
            tunnels,
            outlets,
            len: next,
        }
    }
}

pub(crate) struct Routing {
    /// Transport subdivisions at junctions and per operating interval at reservoirs.
    pub transport_substeps: usize,
    pub has_dispersion: bool,
    pub primary_columns: usize,
    pub columns: DischargeColumns,
    /// Derived river-flow and released-transfer equations, in upstream-to-downstream order.
    pub transfers: Vec<TransferEquation>,
    /// Reservoir-source reach indices, in decision-variable order.
    pub outlets: Vec<usize>,
    /// Columns are unit flows, tunnel flows, then reservoir river releases;
    /// each block is interval-major. Shared reference fluxes follow these inputs.
    pub releases: Vec<ReleaseSeries>,
    /// Mean downstream arrival rate, reach by hydraulic cell, m³/s.
    pub arrivals: Vec<Vec<LinearForm>>,
    pub arrival_limits: Vec<crate::operation::flow_requirements::FlowRow>,
    /// River inventory at each hydraulic vertex, m³.
    pub inventory: Vec<Vec<LinearForm>>,
    /// River contributions to reservoir balances, m³/s.
    pub reservoir_net: Vec<Vec<LinearForm>>,
    /// Interior storage relative to straight interpolation of interval endpoints.
    /// The correction is a volume (m³), and vanishes at both endpoints.
    pub storage_shape: Vec<Vec<Vec<(f64, LinearForm)>>>,
}

/// A prepared release and its reference-flow partition. All observations
/// integrate the same water, including releases before the planning horizon.
struct TransportedRelease<'a> {
    transport: &'a crate::RiverTransport,
    history: &'a ReleaseSeries,
    release: ReleaseSeries,
    flux: Vec<Vec<LinearForm>>,
    past_flux: Vec<Vec<LinearForm>>,
}

impl<'a> TransportedRelease<'a> {
    fn new(
        transport: &'a crate::RiverTransport,
        history: &'a ReleaseSeries,
        mut release: ReleaseSeries,
        primary_columns: usize,
        transfers: &mut Vec<TransferEquation>,
    ) -> Self {
        let flux = reference_fluxes(transport, &mut release, primary_columns, transfers);
        let mut past_release = history.clone();
        let past_flux = reference_fluxes(transport, &mut past_release, primary_columns, transfers);
        Self {
            transport,
            history,
            release,
            flux,
            past_flux,
        }
    }
    fn observe(&self, observation: Observation) -> LinearForm {
        let mut value =
            transport_series(self.transport, self.history, &self.past_flux, observation);
        value.add_scaled(
            &transport_series(self.transport, &self.release, &self.flux, observation),
            1.,
        );
        value
    }

    /// Knots of the piecewise-affine arrival hydrograph.
    fn arrival_knots(&self, grid: &mut Vec<f64>, start: f64, end: f64) {
        let mut shifted = |delay: f64| {
            grid.extend(
                self.release
                    .grid
                    .iter()
                    .chain(&self.history.grid)
                    .map(|&t| t + delay)
                    .filter(|&t| start < t && t < end),
            );
        };
        match self.transport {
            crate::RiverTransport::Fixed { delay } => shifted(*delay),
            crate::RiverTransport::Distributed { curves } => {
                for curve in curves {
                    for &delay in curve.edges() {
                        shifted(delay);
                    }
                }
            }
        }
    }

    /// Preserve the discontinuities of constant-delay arrivals. Continuous
    /// arrivals are integrated exactly over these cells before being represented
    /// by their mean. The quadrature grid resolves their variation.
    fn partition(&self, grid: &mut Vec<f64>, quadrature: &[f64], start: f64, end: f64) {
        if self.transport.fixed_delay().is_some() {
            self.arrival_knots(grid, start, end);
        } else {
            grid.extend_from_slice(quadrature);
        }
    }
}

fn order_times(grid: &mut Vec<f64>) {
    grid.sort_unstable_by(f64::total_cmp);
    grid.dedup();
}

fn quadrature_times(
    grid: &[f64],
    subdivisions: usize,
    deadline: Deadline,
) -> Result<Vec<f64>, Error> {
    let mut quadrature = Vec::new();
    quadrature
        .try_reserve(
            (grid.len() - 1)
                .checked_mul(subdivisions)
                .and_then(|n| n.checked_add(1))
                .ok_or_else(|| Error::Model("transport quadrature size overflow".into()))?,
        )
        .map_err(|_| Error::Model("transport quadrature exceeds available memory".into()))?;
    for w in grid.windows(2) {
        deadline.check()?;
        for k in 0..subdivisions {
            if k % 256 == 0 {
                deadline.check()?;
            }
            quadrature.push(w[0] + (w[1] - w[0]) * (k as f64 / subdivisions as f64));
        }
    }
    quadrature.push(*grid.last().unwrap());
    order_times(&mut quadrature);
    Ok(quadrature)
}
/// Exact volume ranges of the represented arrival waves, and the error of
/// the linear interpolant used to integrate head. The knots/extrema also
/// provide physical storage history for continuation.
pub(crate) struct StoragePath {
    pub cells: Vec<StorageCell>,
    /// Arrival events and stationary points, in time order (hours, m³).
    pub vertices: Vec<(f64, f64)>,
}

/// Extrema of one hydraulic cell, each given as (hours, m³).
pub(crate) struct StorageCell {
    pub minimum: (f64, f64),
    pub maximum: (f64, f64),
    pub interpolation_error: (f64, f64),
}

impl Routing {
    #[cfg(test)]
    pub fn new(
        case: &ScheduleCase,
        topology: &Topology,
        operating: &crate::operation::data::OperatingData,
        hydraulic: &TimeDiscretization,
        transport_substeps: usize,
    ) -> Result<Self, Error> {
        Self::new_before(
            case,
            topology,
            operating,
            hydraulic,
            transport_substeps,
            Deadline::default(),
        )
    }

    #[cfg(test)]
    pub fn new_before(
        case: &ScheduleCase,
        topology: &Topology,
        operating: &crate::operation::data::OperatingData,
        hydraulic: &TimeDiscretization,
        transport_substeps: usize,
        deadline: Deadline,
    ) -> Result<Self, Error> {
        let layout = HydraulicLayout::common(case, topology, hydraulic)?;
        Self::on_layout(
            case,
            topology,
            operating,
            &layout,
            transport_substeps,
            deadline,
        )
    }

    pub fn on_layout(
        case: &ScheduleCase,
        topology: &Topology,
        operating: &crate::operation::data::OperatingData,
        layout: &HydraulicLayout,
        transport_substeps: usize,
        deadline: Deadline,
    ) -> Result<Self, Error> {
        deadline.check()?;
        let s = &case.system;
        let (start, end) = (case.grid[0], *case.grid.last().unwrap());
        let reservoirs: HashMap<_, _> = s
            .reservoirs
            .iter()
            .enumerate()
            .map(|(i, r)| (r.name.as_str(), i))
            .collect();
        let mut names = HashMap::new();
        let mut outlets = Vec::new();
        let mut outlet_index = vec![None; s.rivers.len()];
        let mut upstream = vec![Vec::new(); s.rivers.len()];
        let mut outgoing: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
        let mut history = Vec::new();
        for (i, r) in s.rivers.iter().enumerate() {
            if r.name.is_empty()
                || names.insert(r.name.as_str(), i).is_some()
                || r.source.is_empty()
                || r.target.is_empty()
                || r.source == r.target
                || s.reservoirs.iter().any(|n| n.name == r.name)
                || s.boundaries.iter().any(|n| n.name == r.name)
                || s.junctions
                    .iter()
                    .any(|n| n.name == r.source || n.name == r.target || n.name == r.name)
                || s.boundaries.iter().any(|n| n.name == r.source)
                || !r.capacity.is_finite()
                || r.capacity <= 0.
                || !r.allocation.is_finite()
                || !(0. ..=1.).contains(&r.allocation)
                || !r.inflow.is_finite()
                || r.inflow < 0.
                || !r.water_value.is_finite()
            {
                return Err(Error::Input(format!(
                    "{}: invalid river endpoints, capacity, delay or allocation",
                    r.name
                )));
            }
            r.law.validate(r, s)?;
            r.transport.validate(r.capacity, end)?;
            let empty = r.history_grid.is_empty() && r.history_release.is_empty();
            if !empty
                && (r.history_grid.len() != r.history_release.len() + 1
                    || r.history_grid.len() < 2
                    || !r.history_grid.iter().all(|t| t.is_finite() && *t <= start)
                    || !r.history_grid.windows(2).all(|w| w[1] > w[0])
                    || !r.history_release.iter().all(|q| q.is_finite() && *q >= 0.))
            {
                return Err(Error::Input(format!(
                    "{}: invalid historical river releases",
                    r.name
                )));
            }
            if let crate::RiverTransport::Distributed { curves } = &r.transport
                && curves.len() > 1
                && r.history_release
                    .iter()
                    .any(|q| *q > curves.last().unwrap().reference_flow())
            {
                return Err(Error::Input(format!(
                    "{}: historical release exceeds delay reference domain",
                    r.name
                )));
            }
            let mut series = ReleaseSeries {
                grid: r.history_grid.first().copied().into_iter().collect(),
                rates: Vec::new(),
            };
            for (w, &q) in r.history_grid.windows(2).zip(&r.history_release) {
                series.append(
                    w[1],
                    LinearForm {
                        constant: q,
                        ..Default::default()
                    },
                );
            }
            history.push(series);
            if reservoirs.contains_key(r.source.as_str()) {
                if r.allocation != 1. {
                    return Err(Error::Input(format!(
                        "{}: allocation applies only at river junctions",
                        r.name
                    )));
                }
                outlet_index[i] = Some(outlets.len());
                outlets.push(i);
            } else {
                outgoing.entry(&r.source).or_default().push(i);
                upstream[i] = s
                    .rivers
                    .iter()
                    .enumerate()
                    .filter_map(|(j, u)| (u.target == r.source).then_some(j))
                    .collect();
            }
        }
        for (name, edges) in &outgoing {
            if (edges.iter().map(|&i| s.rivers[i].allocation).sum::<f64>() - 1.).abs() > 1e-12 {
                return Err(Error::Input(format!(
                    "{name}: outgoing river allocations must sum to one"
                )));
            }
        }
        for r in &s.rivers {
            if !reservoirs.contains_key(r.target.as_str())
                && !s.boundaries.iter().any(|b| b.name == r.target)
                && !outgoing.contains_key(r.target.as_str())
            {
                return Err(Error::Input(format!(
                    "{}: river target {} has no outgoing reach",
                    r.name, r.target
                )));
            }
        }
        for (i, r) in s.rivers.iter().enumerate() {
            if outlet_index[i].is_none()
                && upstream[i].is_empty()
                && operating.river_inflow[i].iter().all(|q| *q == 0.)
                && !topology.unit_outfalls.contains(&Some(i))
                && !topology.tunnel_outfalls.contains(&Some(i))
            {
                return Err(Error::Input(format!(
                    "{}: river source {} has no incoming reach, outfall or inflow",
                    r.name, r.source
                )));
            }
        }
        let mut order = Vec::new();
        let mut visited = vec![false; s.rivers.len()];
        while order.len() < s.rivers.len() {
            let before = order.len();
            for i in 0..s.rivers.len() {
                if !visited[i] && upstream[i].iter().all(|&j| visited[j]) {
                    order.push(i);
                    visited[i] = true;
                }
            }
            if order.len() == before {
                return Err(Error::Input(
                    "river cycles require an intervening reservoir".into(),
                ));
            }
        }
        let columns = DischargeColumns::new(case, layout, &outlets);
        let primary_columns = columns.len;
        let mut transfers = Vec::new();
        // Only dispersed waves need additional temporal samples. Fixed-delay
        // signals retain their own exact shifted boundaries.
        if transport_substeps == 0 {
            return Err(Error::Input(
                "positive transport quadrature subdivisions required".into(),
            ));
        }
        let has_dispersion = s.rivers.iter().any(|r| r.transport.fixed_delay().is_none());
        let transport_substeps = if !has_dispersion {
            1
        } else {
            transport_substeps
        };
        let mut transported: Vec<Option<TransportedRelease<'_>>> =
            (0..s.rivers.len()).map(|_| None).collect();
        let mut arrivals = vec![Vec::new(); s.rivers.len()];
        let mut inventory = vec![Vec::new(); s.rivers.len()];
        let mut arrival_limits = Vec::new();
        let mut dispersed_arrivals: HashMap<(usize, u64, u64), LinearForm> = HashMap::new();
        for i in order {
            deadline.check()?;
            let river = &s.rivers[i];
            let base = &layout.river_emission(i).grid;
            let quadrature = if upstream[i]
                .iter()
                .any(|&j| s.rivers[j].transport.fixed_delay().is_none())
            {
                quadrature_times(base, transport_substeps, deadline)?
            } else {
                Vec::new()
            };
            let mut grid = base.clone();
            for &j in &upstream[i] {
                transported[j]
                    .as_ref()
                    .unwrap()
                    .partition(&mut grid, &quadrature, start, end);
            }
            order_times(&mut grid);
            let mut release = ReleaseSeries {
                grid: vec![start],
                rates: Vec::new(),
            };
            for w in grid.windows(2) {
                let j = layout.operating.cell_at(w[0]);
                let mut q = LinearForm {
                    constant: operating.river_inflow[i][j],
                    ..Default::default()
                };
                if let Some(k) = outlet_index[i] {
                    let t = layout.outlet(i).unwrap().cell_at(w[0]);
                    q.coefficients.insert(columns.outlets[k].start + t, 1.);
                }
                for &j in &upstream[i] {
                    let reach = transported[j].as_ref().unwrap();
                    if reach.transport.fixed_delay().is_some() {
                        // No discontinuity lies inside this interval.
                        q.add_scaled(
                            &reach.observe(Observation::Point(w[0], crate::TimeSide::Right)),
                            river.allocation,
                        );
                    } else {
                        let key = (j, w[0].to_bits(), w[1].to_bits());
                        let rate = dispersed_arrivals.entry(key).or_insert_with(|| {
                            let mean = reach
                                .observe(Observation::Arrival(w[0], w[1]))
                                .scaled(1. / (w[1] - w[0]));
                            // Compose affine transport directly in physical flows.
                            // Beyond a flow-dependent partition, keep shared
                            // expressions sparse for the nonlinear equations.
                            let uses_transfer =
                                mean.coefficients.range(primary_columns..).next().is_some();
                            if uses_transfer && mean.coefficients.len() > 2 {
                                let index = primary_columns + transfers.len();
                                transfers.push(TransferEquation::Linear { flow: mean });
                                LinearForm::variable(index, 1.)
                            } else {
                                mean
                            }
                        });
                        q.add_scaled(rate, river.allocation);
                    }
                }
                for (u, outfall) in topology.unit_outfalls.iter().enumerate() {
                    if *outfall == Some(i) {
                        // A held discharge has one source column per control
                        // interval. Fixed-speed pumps instead follow local head.
                        let mesh = layout.unit_flow(u);
                        let t = if s.units[u].pump_characteristic.is_some() {
                            mesh.cell_at(w[0])
                        } else {
                            mesh.cells[j].start
                        };
                        *q.coefficients
                            .entry(columns.units[u].start + t)
                            .or_default() += 1.;
                    }
                }
                for (e, outfall) in topology.tunnel_outfalls.iter().enumerate() {
                    if *outfall == Some(i) {
                        let t = layout.tunnel(e).cell_at(w[0]);
                        *q.coefficients
                            .entry(columns.tunnels[e].start + t)
                            .or_default() += 1.;
                    }
                }
                release.append(w[1], q);
            }
            let reach = TransportedRelease::new(
                &river.transport,
                &history[i],
                release,
                primary_columns,
                &mut transfers,
            );
            arrival_limits.extend(operation::arrival_limits(
                case,
                operating,
                i,
                (&reach.release, &reach.flux),
                (&history[i], &reach.past_flux),
            ));
            let receiving = layout.river_arrival(i);
            arrivals[i] = receiving
                .grid
                .windows(2)
                .map(|w| {
                    reach
                        .observe(Observation::Arrival(w[0], w[1]))
                        .scaled(1. / (w[1] - w[0]))
                })
                .collect();
            inventory[i] = receiving
                .grid
                .iter()
                .map(|&t| reach.observe(Observation::Transit(t)).scaled(3600.))
                .collect();
            transported[i] = Some(reach);
        }
        let mut reservoir_net: Vec<_> = (0..s.reservoirs.len())
            .map(|r| vec![LinearForm::default(); layout.node(r).dt.len()])
            .collect();
        let mut storage_shape = vec![Vec::new(); s.reservoirs.len()];
        for (r, reservoir) in s.reservoirs.iter().enumerate() {
            deadline.check()?;
            let incoming: Vec<_> = s
                .rivers
                .iter()
                .enumerate()
                .filter_map(|(i, e)| (e.target == reservoir.name).then_some(i))
                .collect();
            let hydraulic = layout.node(r);
            let mut times = hydraulic.grid.clone();
            let quadrature = if incoming
                .iter()
                .any(|&i| s.rivers[i].transport.fixed_delay().is_none())
            {
                // The receiving mesh already contains local hydraulic
                // refinements, including storage extrema. Superpose the
                // operating quadrature instead of multiplying both grids.
                // An affine arrival rate gives quadratic storage. Its largest
                // deviation from the endpoint chord is at the midpoint, so
                // retain that observation even on the initial one-cell grid.
                // Replay still checks all knots and actual storage extrema.
                quadrature_times(&case.grid, transport_substeps.max(2), deadline)?
            } else {
                Vec::new()
            };
            for &i in &incoming {
                for (row, arrival) in reservoir_net[r].iter_mut().zip(&arrivals[i]) {
                    row.add_scaled(arrival, 1.);
                }
                let reach = transported[i].as_ref().unwrap();
                reach.partition(&mut times, &quadrature, start, end);
            }
            order_times(&mut times);
            for (i, e) in s.rivers.iter().enumerate() {
                if e.source == reservoir.name {
                    let k = outlet_index[i].unwrap();
                    for (t, row) in reservoir_net[r].iter_mut().enumerate() {
                        *row.coefficients
                            .entry(columns.outlets[k].start + t)
                            .or_default() -= 1.;
                    }
                }
            }
            for (t, w) in hydraulic.grid.windows(2).enumerate() {
                deadline.check()?;
                let first = times.partition_point(|&v| v <= w[0]);
                let last = times.partition_point(|&v| v < w[1]);
                let mut vertices = vec![(0., LinearForm::default())];
                let mut previous = w[0];
                let mut correction = LinearForm::default();
                for &time in &times[first..last] {
                    for &i in &incoming {
                        let volume = transported[i]
                            .as_ref()
                            .unwrap()
                            .observe(Observation::Arrival(previous, time));
                        correction.add_scaled(&volume, 3600.);
                        correction.add_scaled(&arrivals[i][t], -3600. * (time - previous));
                    }
                    vertices.push(((time - w[0]) / (w[1] - w[0]), correction.clone()));
                    previous = time;
                }
                vertices.push((1., LinearForm::default()));
                storage_shape[r].push(vertices);
            }
        }
        let releases = transported
            .into_iter()
            .map(|r| r.unwrap().release)
            .collect();
        Ok(Self {
            transport_substeps,
            has_dispersion,
            primary_columns,
            columns,
            transfers,
            outlets,
            releases,
            arrivals,
            arrival_limits,
            inventory,
            reservoir_net,
            storage_shape,
        })
    }

    /// The same water balance gives the exact quadratic volume on every
    /// arrival-event interval. Evaluate its extrema and the interpolation
    /// error without introducing pressure states at all response knots.
    pub(crate) fn storage_paths(
        &self,
        case: &ScheduleCase,
        layout: &HydraulicLayout,
        schedule: &crate::Schedule,
        deadline: Deadline,
    ) -> Result<Vec<StoragePath>, Error> {
        let s = &case.system;
        let columns = self.physical_columns(schedule);
        let constant_series = |grid: &[f64], rates: Vec<f64>| {
            let mut series = ReleaseSeries {
                grid: grid.first().copied().into_iter().collect(),
                rates: Vec::new(),
            };
            for (&end, rate) in grid.iter().skip(1).zip(rates) {
                series.append(
                    end,
                    LinearForm {
                        constant: rate,
                        ..Default::default()
                    },
                );
            }
            series
        };
        let history: Vec<_> = s
            .rivers
            .iter()
            .map(|r| constant_series(&r.history_grid, r.history_release.clone()))
            .collect();
        let mut transfers = Vec::new();
        let mut waves = Vec::new();
        for (i, r) in s.rivers.iter().enumerate() {
            deadline.check()?;
            let release = constant_series(
                &self.releases[i].grid,
                self.releases[i]
                    .rates
                    .iter()
                    .map(|q| q.value(&columns))
                    .collect(),
            );
            waves.push(TransportedRelease::new(
                &r.transport,
                &history[i],
                release,
                0,
                &mut transfers,
            ));
        }
        debug_assert!(transfers.is_empty());
        let (start, end) = (case.grid[0], *case.grid.last().unwrap());
        let mut paths = Vec::new();
        for (r, reservoir) in s.reservoirs.iter().enumerate() {
            let mesh = layout.node(r);
            deadline.check()?;
            let incoming: Vec<_> = s
                .rivers
                .iter()
                .enumerate()
                .filter_map(|(i, e)| (e.target == reservoir.name).then_some(i))
                .collect();
            let dispersed = incoming
                .iter()
                .any(|&i| s.rivers[i].transport.fixed_delay().is_none());
            let mut events = Vec::new();
            if dispersed {
                for &i in &incoming {
                    waves[i].arrival_knots(&mut events, start, end);
                }
                order_times(&mut events);
            }
            let arrival = |a: f64, b: f64| {
                3600.
                    * incoming
                        .iter()
                        .map(|&i| waves[i].observe(Observation::Arrival(a, b)).constant)
                        .sum::<f64>()
            };
            let mut path = StoragePath {
                cells: Vec::with_capacity(mesh.dt.len()),
                vertices: vec![(start, schedule.storage[r][0])],
            };
            for (t, w) in mesh.grid.windows(2).enumerate() {
                deadline.check()?;
                let dt = w[1] - w[0];
                let volume = |f: f64, c: &LinearForm| {
                    (1. - f) * schedule.storage[r][t]
                        + f * schedule.storage[r][t + 1]
                        + c.value(&columns)
                };
                let mut cell = StorageCell {
                    minimum: (w[0], schedule.storage[r][t]),
                    maximum: (w[0], schedule.storage[r][t]),
                    interpolation_error: (w[0], 0.),
                };
                let finite = |value: f64| {
                    if value.is_finite() {
                        Ok(value)
                    } else {
                        Err(Error::Solver(format!(
                            "{}: nonfinite storage path",
                            reservoir.name
                        )))
                    }
                };
                let mut record_error = |time: f64, value: f64| {
                    if value.abs() > cell.interpolation_error.1 {
                        cell.interpolation_error = (time, value.abs());
                    }
                };
                let mut push = |time: f64, value: f64| {
                    if value < cell.minimum.1 {
                        cell.minimum = (time, value);
                    }
                    if value > cell.maximum.1 {
                        cell.maximum = (time, value);
                    }
                    if time > path.vertices.last().unwrap().0 {
                        path.vertices.push((time, value));
                    }
                };
                for segment in self.storage_shape[r][t].windows(2) {
                    let a = if segment[0].0 == 0. {
                        w[0]
                    } else {
                        w[0] + segment[0].0 * dt
                    };
                    let b = if segment[1].0 == 1. {
                        w[1]
                    } else {
                        w[0] + segment[1].0 * dt
                    };
                    if a >= b {
                        continue;
                    }
                    let va = finite(volume(segment[0].0, &segment[0].1))?;
                    let vb = finite(volume(segment[1].0, &segment[1].1))?;
                    if !dispersed {
                        push(b, vb);
                        continue;
                    }
                    let total = finite(arrival(a, b))?;
                    // All other water fluxes are held on the hydraulic cell;
                    // subtracting the interval mean cancels their linear path.
                    let difference = |time: f64| {
                        if time == a || time == b {
                            0.
                        } else {
                            arrival(a, time) - (time - a) / (b - a) * total
                        }
                    };
                    let linear = |time: f64| (vb - va) * (time - a) / (b - a);
                    let first = events.partition_point(|&v| v <= a);
                    let last = events.partition_point(|&v| v < b);
                    let mut left = a;
                    let mut d0: f64 = 0.;
                    for (k, right) in events[first..last]
                        .iter()
                        .copied()
                        .chain(std::iter::once(b))
                        .enumerate()
                    {
                        if k % 256 == 0 {
                            deadline.check()?;
                        }
                        let d1 = finite(difference(right))?;
                        let mid = left + (right - left) * 0.5;
                        record_error(right, d1);
                        if left < mid && mid < right {
                            let dm = finite(difference(mid))?;
                            if let Some((f, v)) = quadratic_extremum(d0, dm, d1)? {
                                record_error(left + f * (right - left), v);
                            }
                            if let Some((f, v)) = quadratic_extremum(
                                finite(d0 + linear(left))?,
                                finite(dm + linear(mid))?,
                                finite(d1 + linear(right))?,
                            )? {
                                push(left + f * (right - left), finite(va + v)?);
                            }
                        }
                        push(right, finite(va + linear(right) + d1)?);
                        left = right;
                        d0 = d1;
                    }
                }
                path.cells.push(cell);
            }
            paths.push(path);
        }
        Ok(paths)
    }

    pub fn physical_columns(&self, schedule: &crate::Schedule) -> Vec<f64> {
        let mut columns = schedule
            .unit_flow
            .iter()
            .flatten()
            .copied()
            .chain(schedule.tunnel_flow.iter().flatten().copied())
            .chain(
                self.outlets
                    .iter()
                    .flat_map(|&r| schedule.river_withdrawal[r].iter().copied()),
            )
            .collect();
        self.complete_columns(&mut columns);
        columns
    }

    /// Complete physical routing values in dependency order. This is also used
    /// to validate a solver result independently of its lifted transfer variables.
    pub fn complete_columns(&self, columns: &mut Vec<f64>) {
        debug_assert_eq!(columns.len(), self.primary_columns);
        for e in &self.transfers {
            let value = match e {
                TransferEquation::Linear { flow } => flow.value(columns),
                TransferEquation::Fraction { flow, fraction, .. } => {
                    fraction.data(flow.value(columns)).value
                }
            };
            columns.push(value);
        }
    }
}

/// Interior stationary point of a quadratic on [0,1], from its three values.
fn quadratic_extremum(start: f64, middle: f64, end: f64) -> Result<Option<(f64, f64)>, Error> {
    let a = 2. * (end + start - 2. * middle);
    let b = end - start - a;
    if !a.is_finite() || !b.is_finite() || !(2. * a).is_finite() {
        return Err(Error::Solver("nonfinite storage-path polynomial".into()));
    }
    if a == 0. {
        return Ok(None);
    }
    let t = -b / (2. * a);
    if t <= 0. || t >= 1. {
        return Ok(None);
    }
    let value = start + t * (b + t * a);
    if !value.is_finite() {
        return Err(Error::Solver("nonfinite storage-path extremum".into()));
    }
    Ok(Some((t, value)))
}

/// Partition each release into reference-distribution fluxes. Only J−1
/// nonlinear fluxes are needed: the last equals total release minus the others.
/// Every arrival and inventory observation reuses this partition, so its size
/// grows with releases and reference curves rather than arrival/release pairs.
fn reference_fluxes(
    transport: &crate::RiverTransport,
    series: &mut ReleaseSeries,
    primary_columns: usize,
    transfers: &mut Vec<TransferEquation>,
) -> Vec<Vec<LinearForm>> {
    let references = match transport {
        crate::RiverTransport::Fixed { .. } => vec![0.],
        crate::RiverTransport::Distributed { curves } => curves
            .iter()
            .map(crate::DelayCurve::reference_flow)
            .collect(),
    };
    series
        .rates
        .iter_mut()
        .map(|q| {
            // Factor a multi-term release into one shared linear column before
            // nonlinear reference partitioning so each transfer term stays scalar
            // and the remainder flux does not re-expand upstream terms.
            if references.len() > 1 && q.coefficients.len() > 2 {
                let index = primary_columns + transfers.len();
                transfers.push(TransferEquation::Linear { flow: q.clone() });
                *q = LinearForm::variable(index, 1.);
            }
            let mut columns = Vec::new();
            let mut remainder = q.clone();
            for j in 0..references.len() - 1 {
                let mut coefficients = vec![0.; references.len()];
                coefficients[j] = 1.;
                let fraction = transport::ReleaseFraction {
                    references: references.clone(),
                    coefficients,
                };
                let column = if q.coefficients.is_empty() {
                    LinearForm {
                        constant: fraction.data(q.constant).value,
                        ..Default::default()
                    }
                } else {
                    let index = primary_columns + transfers.len();
                    transfers.push(TransferEquation::Fraction {
                        flow: q.clone(),
                        fraction: std::sync::Arc::new(fraction),
                        partition_end: j == references.len() - 2,
                    });
                    LinearForm::variable(index, 1.)
                };
                remainder.add_scaled(&column, -1.);
                columns.push(column);
            }
            columns.push(remainder);
            columns
        })
        .collect()
}

/// Integral in (m³/s)·hours, retaining each release's original reference blend.
pub(crate) fn transport_series(
    transport: &crate::RiverTransport,
    series: &ReleaseSeries,
    flux: &[Vec<LinearForm>],
    observation: transport::Observation,
) -> LinearForm {
    let mut total = LinearForm::default();
    if series.rates.is_empty() {
        return total;
    }
    use transport::Observation;
    let curves = match transport {
        crate::RiverTransport::Fixed { delay } => {
            return match observation {
                Observation::Arrival(a, b) => {
                    // Integrate overlap in arrival time, without dividing by and
                    // multiplying by the release duration.
                    let first = series.grid[1..].partition_point(|&e| e + delay <= a);
                    for (w, q) in series
                        .grid
                        .windows(2)
                        .zip(&series.rates)
                        .skip(first)
                        .take_while(|(w, _)| w[0] + delay < b)
                    {
                        total.add_scaled(q, (b.min(w[1] + delay) - a.max(w[0] + delay)).max(0.));
                    }
                    total
                }
                Observation::Transit(t) => series.integral(t - delay, t),
                Observation::Point(t, side) => {
                    let k = series.grid.partition_point(|&v| match side {
                        crate::TimeSide::Left => v + delay < t,
                        crate::TimeSide::Right => v + delay <= t,
                    });
                    if k == 0 || k >= series.grid.len() {
                        total
                    } else {
                        series.rates[k - 1].clone()
                    }
                }
            };
        }
        crate::RiverTransport::Distributed { curves } => curves,
    };
    let (start, end) = match observation {
        Observation::Arrival(a, b) => (a, b),
        Observation::Point(t, _) | Observation::Transit(t) => (t, t),
    };
    // Only releases in the finite delay window can contribute.
    let maximum = curves
        .iter()
        .map(|c| c.edges()[c.edges().len() - 1])
        .fold(0., f64::max);
    let first = series.grid[1..].partition_point(|&e| (e - start) + maximum < 0.);
    let last = series.grid[..series.rates.len()].partition_point(|&s| s <= end);
    // Each flux column is already the portion assigned to its delay
    // curve. Apply that curve directly without rebuilding the blend.
    for (w, release) in series.grid.windows(2).zip(flux).take(last).skip(first) {
        let duration = if matches!(observation, Observation::Point(_, _)) {
            1.
        } else {
            w[1] - w[0]
        };
        for (column, curve) in release.iter().zip(curves) {
            total.add_scaled(
                column,
                curve.coefficient(observation, w[0], w[1]) * duration,
            );
        }
    }
    total
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Boundary, Bounds, HydroSystem, Reservoir, River, StorageCurve};

    fn reach(name: &str, source: &str, target: &str, delay: f64) -> River {
        River {
            operation: Default::default(),
            law: Default::default(),
            gate: Bounds::new(0., 1.),
            name: name.into(),
            source: source.into(),
            target: target.into(),
            transport: crate::RiverTransport::Fixed { delay },
            capacity: 100.,
            allocation: 1.,
            inflow: 0.,
            water_value: 0.,
            history_grid: Vec::new(),
            history_release: Vec::new(),
        }
    }
    fn case(rivers: Vec<River>) -> ScheduleCase {
        ScheduleCase {
            soft_constraints: vec![],
            reserve_groups: vec![],
            flow_requirements: vec![],
            transport_substeps: 1,
            operations: Default::default(),
            system: HydroSystem {
                reservoirs: vec![Reservoir {
                    operation: Default::default(),
                    name: "Lake".into(),
                    storage: Bounds::new(0., 1e6),
                    initial_storage: 5e5,
                    level: StorageCurve::Polynomial {
                        reference_volume: 0.,
                        elevation: 100.,
                        slope: 0.,
                        curvature: 0.,
                    },
                    water_value: 0.,
                }],
                boundaries: vec![Boundary {
                    name: "Sea".into(),
                    head: 0.,
                }],
                rivers,
                ..Default::default()
            },
            grid: vec![0., 0.5, 1.5, 2.5],
            prices: vec![0.; 3],
            inflows: BTreeMap::new(),
            commitment: BTreeMap::new(),
        }
    }

    fn prepare_routing(case: &ScheduleCase) -> Result<Routing, Error> {
        let topology = case.topology()?;
        let operating = crate::operation::data::OperatingData::new(case, &topology)?;
        let mesh = TimeDiscretization::new(&case.grid, &case.grid)?;
        Routing::new(case, &topology, &operating, &mesh, case.transport_substeps)
    }

    #[test]
    fn small_regulating_basins_refine_without_refining_the_upstream_reservoir() {
        let mut incoming = reach("Supply", "Lake", "Upper", 0.);
        incoming.transport = crate::RiverTransport::Distributed {
            curves: vec![
                crate::DelayCurve::new(0., vec![0.2, 0.5, 0.9], vec![0.4, 0.6]).unwrap(),
                crate::DelayCurve::new(100., vec![0.1, 0.3, 0.6], vec![0.7, 0.3]).unwrap(),
            ],
        };
        incoming.history_grid = vec![-2., 0.];
        incoming.history_release = vec![8.];
        let mut outlet = reach("Outlet", "Lower", "Sea", 0.2);
        outlet.capacity = 20.;
        outlet.law = crate::RiverLaw::Orifice {
            coefficient: 80_f64.sqrt(),
            crest: 19.8,
            allow_dry: true,
        };
        let mut c = case(vec![incoming, outlet]);
        c.grid = vec![0., 1., 2., 3., 4.];
        c.prices = vec![0.; 4];
        let basin = |name: &str, elevation, storage| Reservoir {
            name: name.into(),
            storage: Bounds::new(0., 2400.),
            initial_storage: storage,
            operation: Default::default(),
            water_value: 0.,
            level: StorageCurve::Polynomial {
                reference_volume: 0.,
                elevation,
                slope: 1. / 1200.,
                curvature: 0.,
            },
        };
        c.system
            .reservoirs
            .extend([basin("Upper", 20., 873.6), basin("Lower", 19.8, 960.)]);
        c.system.tunnels.push(crate::Tunnel::new(
            "Connection",
            "Upper",
            "Lower",
            20.,
            0.002,
        ));
        c.inflows.insert("Upper".into(), vec![0., 0.5, 0., 0.5]);
        c.inflows.insert("Lake".into(), vec![8., 8.5, 9., 8.]);
        let controls = crate::Controls {
            head_guess: None,
            reserve_capacity: None,
            commitment: vec![],
            unit_flow: vec![],
            river_opening: vec![vec![0.08, 0.085, 0.09, 0.08], vec![1.; 4]],
            tunnel_opening: vec![vec![1.; 4]],
        };
        let mut p = crate::SchedulingProblem::new(&c).unwrap();
        let coarse = p
            .problem
            .reconstruct_before(&controls, Deadline::default())
            .unwrap();
        let resolved = p
            .problem
            .resolve_controls(
                coarse,
                &controls,
                &crate::TimeAccuracy::default(),
                Deadline::after(std::time::Instant::now(), 5.),
            )
            .unwrap();
        assert!(
            resolved.validation.feasible,
            "{:?} {:?}",
            resolved.validation, resolved.time_error
        );
        assert!(resolved.time_error.as_ref().unwrap().converged());
        assert!(resolved.time.node(1).len() > resolved.time.node(0).len());
        // Verify physical conservation over the entire watercourse, including
        // both the incoming historical water and the outlet's water in transit.
        let initial: f64 = c
            .system
            .reservoirs
            .iter()
            .map(|r| r.initial_storage)
            .sum::<f64>()
            + resolved.river_storage.iter().map(|row| row[0]).sum::<f64>();
        let inflow: f64 = c.inflows.values().flatten().sum::<f64>() * 3600.;
        let final_water: f64 = resolved
            .storage
            .iter()
            .map(|row| *row.last().unwrap())
            .sum::<f64>()
            + resolved
                .river_storage
                .iter()
                .map(|row| *row.last().unwrap())
                .sum::<f64>()
            + resolved.river_arrival_volume[1].iter().sum::<f64>();
        assert!((initial + inflow - final_water).abs() < 1e-4);
        // Persist the actual local partitions and restore them after a process
        // restart; the executed water becomes the next case's exact history.
        p.set_schedule(&resolved, &crate::TimeAccuracy::default())
            .unwrap();
        let bytes = serde_json::to_vec(&p).unwrap();
        let mut restored: crate::SchedulingProblem<'static> =
            serde_json::from_slice(&bytes).unwrap();
        let saved = restored.schedule().unwrap();
        for r in 0..c.system.reservoirs.len() {
            let expected = resolved.time.node(r);
            let actual = saved.time.node(r);
            assert_eq!(actual.len(), expected.len());
            assert!(
                actual
                    .iter()
                    .zip(expected)
                    .all(|(a, b)| (a - b).abs() < 1e-12)
            );
            assert!(
                saved.storage[r]
                    .iter()
                    .zip(&resolved.storage[r])
                    .all(|(a, b)| (a - b).abs() < 1e-5)
            );
        }
        assert!(saved.validation.feasible && saved.time_error.as_ref().unwrap().converged());
        let k = resolved.time.node(1).iter().position(|&t| t == 2.).unwrap();
        let initial = resolved.storage[1][k];
        restored.advance(2.).unwrap();
        assert!((restored.case().system.reservoirs[1].initial_storage - initial).abs() < 1e-5);
    }

    #[test]
    fn local_pressure_steps_conserve_water_across_unequal_river_partitions() {
        // A regulating reservoir with a level-dependent outlet feeds a slow
        // reservoir through two branches. Both a fixed and a flow-dependent
        // delay contribute to its balance. The receiver does not inherit the
        // emitter's finer pressure grid.
        let mut a = reach("A", "Lake", "Lower", 0.25);
        a.law = crate::RiverLaw::Orifice {
            coefficient: 3.,
            crest: 95.,
            allow_dry: true,
        };
        a.history_grid = vec![-1., 0.];
        a.history_release = vec![4.];
        let mut b = reach("B", "Lake", "Lower", 0.);
        b.transport = crate::RiverTransport::Distributed {
            curves: vec![
                crate::DelayCurve::new(0., vec![0.1, 0.4, 0.8], vec![0.6, 0.4]).unwrap(),
                crate::DelayCurve::new(100., vec![0.05, 0.25, 0.65], vec![0.7, 0.3]).unwrap(),
            ],
        };
        let mut c = case(vec![a, b]);
        c.system.reservoirs[0].storage = Bounds::new(0., 1e5);
        c.system.reservoirs[0].initial_storage = 5e4;
        c.system.reservoirs[0].level = StorageCurve::Polynomial {
            reference_volume: 0.,
            elevation: 90.,
            slope: 0.0002,
            curvature: 0.,
        };
        let mut lower = c.system.reservoirs[0].clone();
        lower.name = "Lower".into();
        lower.storage = Bounds::new(0., 1e7);
        lower.initial_storage = 4e6;
        lower.level = StorageCurve::Polynomial {
            reference_volume: 0.,
            elevation: 25.,
            slope: 1e-6,
            curvature: 0.,
        };
        c.system.reservoirs.push(lower);
        c.inflows.insert("Lake".into(), vec![8., 12., 9.]);
        let p = crate::PreparedProblem::new(&c).unwrap();
        let controls = crate::Controls {
            head_guess: None,
            reserve_capacity: None,
            commitment: vec![],
            unit_flow: vec![],
            tunnel_opening: vec![],
            river_opening: vec![vec![0.8, 0.5, 0.9], vec![0.02, 0.04, 0.07]],
        };
        let fine = crate::numerics::time_grid::bisect(&crate::numerics::time_grid::bisect(&c.grid));
        for grids in [
            vec![fine.clone(), c.grid.clone()],
            vec![c.grid.clone(), fine.clone()],
        ] {
            let layout = HydraulicLayout::local(&c, &p.data.topology, &grids).unwrap();
            let routing = Routing::on_layout(
                &c,
                &p.data.topology,
                &p.data.operating,
                &layout,
                2,
                Deadline::default(),
            )
            .unwrap();
            let mut local = p
                .reconstruct_layout(&controls, &layout, &routing, Deadline::default())
                .unwrap();
            routing.complete_columns(&mut local.columns);
            let receiver = layout.node(1);
            for (k, w) in receiver.grid.windows(2).enumerate() {
                let mut volume = 0.;
                for (i, river) in c.system.rivers.iter().enumerate() {
                    let source = layout.node(0);
                    let range = routing.columns.outlets[i].clone();
                    let series = river
                        .history_grid
                        .windows(2)
                        .map(|w| (w[0], w[1]))
                        .zip(river.history_release.iter().copied())
                        .chain(
                            source
                                .grid
                                .windows(2)
                                .map(|w| (w[0], w[1]))
                                .zip(local.columns[range].iter().copied()),
                        );
                    let expected: f64 = series
                        .map(|(release, q)| {
                            river
                                .transport
                                .arrival_volume(release, q, (w[0], w[1]))
                                .unwrap()
                        })
                        .sum();
                    assert!(
                        (routing.arrivals[i][k].value(&local.columns) * 3600. * receiver.dt[k]
                            - expected)
                            .abs()
                            < 1e-7
                    );
                    volume += expected;
                }
                assert!((local.storage[1][k + 1] - local.storage[1][k] - volume).abs() < 1e-5);
            }
            // Compare against a common-grid reconstruction with exactly the
            // same emitting steps. The receiving reservoir has no outgoing
            // law, so its operating-boundary storage is invariant to its mesh.
            let source = layout.node(0);
            let common = p.reconstruct_on_mesh(&controls, &source.grid, 2).unwrap();
            for (k, &t) in receiver.vertices.iter().enumerate() {
                assert!((local.storage[1][t] - common.storage[1][source.vertices[k]]).abs() < 1e-5);
            }
            for (a, b) in local.storage[0].iter().zip(&common.storage[0]) {
                assert!((a - b).abs() < 1e-5);
            }
        }
    }

    #[test]
    fn delayed_pulse_and_history_conserve_water_on_unequal_intervals() {
        let mut river = reach("River", "Lake", "Sea", 0.75);
        river.history_grid = vec![-1., 0.];
        river.history_release = vec![2.];
        let case = case(vec![river]);
        let routing = prepare_routing(&case).unwrap();
        let flow = [4., 8., 0.];
        let arrivals: Vec<_> = routing.arrivals[0]
            .iter()
            .enumerate()
            .map(|(t, a)| a.value(&flow) * 3600. * (case.grid[t + 1] - case.grid[t]))
            .collect();
        for (&actual, expected) in arrivals.iter().zip([3600., 16200., 21600.]) {
            assert!((actual - expected).abs() < 1e-9);
        }
        let initial = routing.inventory[0][0].value(&flow);
        let terminal = routing.inventory[0][3].value(&flow);
        assert!((initial - 5400.).abs() < 1e-9);
        assert!((initial + 36000. - arrivals.iter().sum::<f64>() - terminal).abs() < 1e-9);
    }

    #[test]
    fn splitting_and_merging_preserves_pulses_and_total_volume() {
        let mut left = reach("Left", "Fork", "Sea", 0.25);
        left.allocation = 0.4;
        let mut right = reach("Right", "Fork", "Sea", 0.5);
        right.allocation = 0.6;
        // Deliberately provide reaches out of topological order.
        let case = case(vec![
            left,
            reach("A", "Lake", "Merge", 0.25),
            right,
            reach("Combined", "Merge", "Fork", 0.),
            reach("B", "Lake", "Merge", 0.75),
        ]);
        let routing = prepare_routing(&case).unwrap();
        let flow = [4., 0., 8., 0., 6., 0.];
        let merged = &routing.releases[3];
        for (time, expected) in [(0.6, 4.), (0.9, 0.), (1.4, 6.), (2., 14.)] {
            assert!((merged.at(time).value(&flow) - expected).abs() < 1e-12);
        }
        let sea_arrivals: [f64; 2] = [0, 2].map(|r| {
            routing.arrivals[r]
                .iter()
                .enumerate()
                .map(|(t, a)| a.value(&flow) * 3600. * (case.grid[t + 1] - case.grid[t]))
                .sum()
        });
        let remaining: f64 = routing.inventory.iter().map(|r| r[3].value(&flow)).sum();
        assert!(
            (3600. * (4. * 0.5 + 8. + 6.) - sea_arrivals.iter().sum::<f64>() - remaining).abs()
                < 1e-8
        );
    }

    #[test]
    fn dispersed_reach_preserves_fixed_delay_junction_events_and_history() {
        let mut a = reach("A", "Lake", "Merge", 0.25);
        a.history_grid = vec![-1., 0.];
        a.history_release = vec![2.];
        let mut b = reach("B", "Lake", "Merge", 0.75);
        b.history_grid = vec![-1., 0.];
        b.history_release = vec![3.];
        let mut downstream = reach("Dispersed", "Merge", "Sea", 0.);
        downstream.transport = crate::RiverTransport::Distributed {
            curves: vec![
                crate::DelayCurve::new(0., vec![0.1, 0.4, 0.8], vec![0.6, 0.4]).unwrap(),
                crate::DelayCurve::new(100., vec![0.05, 0.25, 0.65], vec![0.7, 0.3]).unwrap(),
            ],
        };
        downstream.history_grid = vec![-0.5, 0.];
        downstream.history_release = vec![5.];
        let mut c = case(vec![a, b, downstream]);
        // The joined waveform is stated independently of the implementation's
        // release partition, including the water arriving from pre-horizon history.
        let intervals = [
            (-0.5, 0., 5.),
            (0., 0.25, 5.),
            (0.25, 0.75, 7.),
            (0.75, 1.25, 8.),
            (1.25, 1.75, 14.),
            (1.75, 2.25, 6.),
            (2.25, 2.5, 0.),
        ];
        for subdivisions in [1, 3, 8] {
            c.transport_substeps = subdivisions;
            let routing = prepare_routing(&c).unwrap();
            let mut x = vec![4., 8., 0., 0., 6., 0.];
            routing.complete_columns(&mut x);
            let transport = &c.system.rivers[2].transport;
            for (t, w) in c.grid.windows(2).enumerate() {
                let arrived: f64 = intervals
                    .iter()
                    .map(|&(a, b, q)| transport.arrival_volume((a, b), q, (w[0], w[1])).unwrap())
                    .sum();
                assert!(
                    (routing.arrivals[2][t].value(&x) * 3600. * (w[1] - w[0]) - arrived).abs()
                        < 1e-8
                );
            }
            for (t, &time) in c.grid.iter().enumerate() {
                let remaining: f64 = intervals
                    .iter()
                    .map(|&(a, b, q)| transport.remaining_volume((a, b), q, time).unwrap())
                    .sum();
                assert!((routing.inventory[2][t].value(&x) - remaining).abs() < 1e-8);
            }
        }
    }

    #[test]
    fn dispersed_arrivals_preserve_volume_on_unequal_local_cells() {
        let mut river = reach("Supply", "Spring", "Lake", 0.);
        river.inflow = 10.;
        river.transport = crate::RiverTransport::Distributed {
            curves: vec![crate::DelayCurve::new(0., vec![0., 1.], vec![1.]).unwrap()],
        };
        let c = case(vec![river]);
        let topology = c.topology().unwrap();
        let operating = crate::operation::data::OperatingData::new(&c, &topology).unwrap();
        let mesh = TimeDiscretization::new(&c.grid, &[0., 0.2, 0.5, 0.9, 1.5, 2.5]).unwrap();
        // Convolution of the step inflow with a uniform one-hour delay.
        let volume = |t: f64| 18000. * t.min(1.).powi(2) + 36000. * (t - 1.).max(0.);
        for n in [1, 2, 4, 8] {
            let routing = Routing::new(&c, &topology, &operating, &mesh, n).unwrap();
            let mut cumulative = 0.;
            for (t, w) in mesh.grid.windows(2).enumerate() {
                let dv = 3600. * mesh.dt[t] * routing.reservoir_net[0][t].value(&[]);
                for (fraction, correction) in &routing.storage_shape[0][t] {
                    let time = w[0] + fraction * mesh.dt[t];
                    let actual = cumulative + fraction * dv + correction.value(&[]);
                    assert!((actual - volume(time)).abs() < 1e-8);
                }
                cumulative += dv;
                let transit = routing.inventory[0][t + 1].value(&[]);
                assert!((cumulative + transit - 36000. * w[1]).abs() < 1e-8);
            }
        }
    }

    #[test]
    fn successive_uniform_delays_converge_to_the_analytic_convolution() {
        let dispersed = |mut r: River| {
            r.transport = crate::RiverTransport::Distributed {
                curves: vec![crate::DelayCurve::new(0., vec![0., 1.], vec![1.]).unwrap()],
            };
            r
        };
        let mut c = case(vec![
            dispersed(reach("A", "Lake", "Junction", 0.)),
            dispersed(reach("B", "Junction", "Sea", 0.)),
        ]);
        let widths = [0.5, 1., 1.];
        let cumulative = |time: f64| {
            let volume: f64 = (0..8usize)
                .map(|mask| {
                    let shift: f64 = widths
                        .iter()
                        .enumerate()
                        .filter(|(i, _)| mask & (1 << i) != 0)
                        .map(|(_, w)| w)
                        .sum();
                    let sign = if mask.count_ones() % 2 == 0 { 1. } else { -1. };
                    sign * (time - shift).max(0.).powi(3)
                })
                .sum::<f64>()
                / (6. * widths.iter().product::<f64>());
            volume * 18000.
        };
        let mut prior = f64::INFINITY;
        for n in [2, 4, 8, 16, 32] {
            c.transport_substeps = n;
            let routing = prepare_routing(&c).unwrap();
            let mut x = vec![10., 0., 0.];
            routing.complete_columns(&mut x);
            let mut volume = 0.;
            let mut error = 0.0_f64;
            for (t, w) in c.grid.windows(2).enumerate() {
                volume += routing.arrivals[1][t].value(&x) * 3600. * (w[1] - w[0]);
                error = error.max((volume - cumulative(w[1])).abs());
            }
            let inventory: f64 = routing
                .inventory
                .iter()
                .map(|r| r.last().unwrap().value(&x))
                .sum();
            assert!((volume + inventory - 18000.).abs() < 1e-8);
            assert!(error < prior, "{n}: {error} >= {prior}");
            prior = error;
        }
        assert!(prior < 5., "{prior}");
    }

    #[test]
    fn invalid_splits_and_river_cycles_are_rejected() {
        let mut a = reach("A", "Fork", "Sea", 1.);
        a.allocation = 0.4;
        let case = case(vec![a]);
        assert!(matches!(prepare_routing(&case), Err(Error::Input(_))));
        let case = super::tests::case(vec![
            reach("A", "One", "Two", 1.),
            reach("B", "Two", "One", 1.),
        ]);
        assert!(matches!(prepare_routing(&case), Err(Error::Input(_))));
    }

    #[test]
    fn a_returning_reach_does_not_erase_other_reservoir_fluxes() {
        let case = case(vec![
            reach("Return", "Bend", "Lake", 0.),
            reach("Outlet", "Lake", "Bend", 0.),
        ]);
        let routing = prepare_routing(&case).unwrap();
        for row in &routing.reservoir_net[0] {
            assert!(row.value(&[4., 7., 2.]).abs() < 1e-12);
        }
    }
    #[test]
    fn hydraulic_refinement_preserves_delayed_history_and_terminal_transit() {
        let mut river = reach("River", "Lake", "Sea", 0.75);
        river.history_grid = vec![-1., 0.];
        river.history_release = vec![2.];
        let c = case(vec![river]);
        let topology = c.topology().unwrap();
        let operating = crate::operation::data::OperatingData::new(&c, &topology).unwrap();
        let mut refined = Vec::new();
        for w in c.grid.windows(2) {
            refined.extend([w[0], w[0] + (w[1] - w[0]) * 0.5]);
        }
        refined.push(*c.grid.last().unwrap());
        let original = TimeDiscretization::new(&c.grid, &c.grid).unwrap();
        let fine = TimeDiscretization::new(&c.grid, &refined).unwrap();
        let calculate = |mesh: &TimeDiscretization| {
            let routing =
                Routing::new(&c, &topology, &operating, mesh, c.transport_substeps).unwrap();
            let mut values: Vec<_> = mesh
                .hold(&[vec![4., 8., 0.]])
                .unwrap()
                .into_iter()
                .flatten()
                .collect();
            routing.complete_columns(&mut values);
            let volume: f64 = routing.arrivals[0]
                .iter()
                .zip(&mesh.dt)
                .map(|(q, dt)| q.value(&values) * 3600. * dt)
                .sum();
            (volume, routing.inventory[0].last().unwrap().value(&values))
        };
        let (arrived, transit) = calculate(&original);
        let (fine_arrived, fine_transit) = calculate(&fine);
        assert!((arrived - fine_arrived).abs() < 1e-8);
        assert!((transit - fine_transit).abs() < 1e-8);
        assert!((5400. + 36000. - fine_arrived - fine_transit).abs() < 1e-8);
    }

    #[test]
    fn split_merge_transport_retains_volume_when_only_hydraulic_cells_are_refined() {
        for distributed in [false, true] {
            let mut left = reach("Left", "Fork", "Sea", 0.25);
            left.allocation = 0.4;
            let mut right = reach("Right", "Fork", "Sea", 0.5);
            right.allocation = 0.6;
            let mut c = case(vec![
                reach("A", "Lake", "Merge", 0.25),
                reach("B", "Lake", "Merge", 0.75),
                reach("Combined", "Merge", "Fork", 0.25),
                left,
                right,
            ]);
            if distributed {
                for r in &mut c.system.rivers {
                    r.transport = crate::RiverTransport::Distributed {
                        curves: vec![
                            crate::DelayCurve::new(0., vec![0., 0.25, 0.75], vec![0.3, 0.7])
                                .unwrap(),
                            crate::DelayCurve::new(
                                r.capacity,
                                vec![0., 0.125, 0.5],
                                vec![0.6, 0.4],
                            )
                            .unwrap(),
                        ],
                    };
                }
            }
            let topology = c.topology().unwrap();
            let operating = crate::operation::data::OperatingData::new(&c, &topology).unwrap();
            let source = vec![vec![4., 8., 0.], vec![3., 0., 6.]];
            let mut refined = Vec::new();
            for w in c.grid.windows(2) {
                refined.extend([w[0], w[0] + (w[1] - w[0]) * 0.5]);
            }
            refined.push(*c.grid.last().unwrap());
            let calculate = |grid: &[f64]| {
                let mesh = TimeDiscretization::new(&c.grid, grid).unwrap();
                let substeps = if grid == c.grid { 4 } else { 2 };
                let routing = Routing::new(&c, &topology, &operating, &mesh, substeps).unwrap();
                let mut columns: Vec<_> =
                    mesh.hold(&source).unwrap().into_iter().flatten().collect();
                routing.complete_columns(&mut columns);
                let rates: Vec<Vec<_>> = routing
                    .arrivals
                    .iter()
                    .map(|row| row.iter().map(|q| q.value(&columns)).collect())
                    .collect();
                let rates = mesh.means(&rates, 0.).unwrap();
                let arrived: f64 = [3, 4]
                    .into_iter()
                    .flat_map(|r| {
                        rates[r]
                            .iter()
                            .zip(&mesh.duration)
                            .map(|(q, dt)| 3600. * q * dt)
                    })
                    .sum();
                let transit: f64 = routing
                    .inventory
                    .iter()
                    .map(|row| row.last().unwrap().value(&columns))
                    .sum();
                (arrived, transit)
            };
            let (arrived, transit) = calculate(&c.grid);
            let (fine_arrived, fine_transit) = calculate(&refined);
            let released: f64 = source
                .iter()
                .flat_map(|row| {
                    row.iter()
                        .zip(c.grid.windows(2))
                        .map(|(q, w)| 3600. * q * (w[1] - w[0]))
                })
                .sum();
            assert!((arrived + transit - released).abs() < 1e-7);
            assert!((fine_arrived + fine_transit - released).abs() < 1e-7);
            assert!((arrived - fine_arrived).abs() < 1e-7);
            assert!((transit - fine_transit).abs() < 1e-7);
        }
    }
}
