//! Conservative transport through river networks.
//!
//! The same integral of a transported release supplies junctions, reservoir
//! balances, in-transit volumes and operating observations. Affine reaches
//! retain the arrival waveform through junctions. A flow-dependent reach
//! alone projects a varying inlet to held rates for its nonlinear blend.

mod head;
pub(crate) use head::HeadRule;
pub(crate) mod history;
mod paths;
pub(crate) use paths::extrema;
pub(crate) mod transport;
pub(crate) mod wave;

use crate::{
    Error, ScheduleCase, deadline::Deadline, model::Topology, model::time_layout::HydraulicLayout,
    numerics::time_grid::TimeDiscretization,
};
use std::{
    collections::{BTreeMap, HashMap},
    ops::Range,
};

use crate::numerics::{LinearForm, accuracy::PHYSICAL};

#[derive(Clone, Debug)]
pub(crate) struct ReleaseSeries {
    pub grid: Vec<f64>,
    pub rates: Vec<LinearForm>,
}

impl ReleaseSeries {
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

/// Flat columns of physical discharge: the flows of units, the flows of tunnels
/// and the withdrawals into rivers. Each object has one column for every step
/// of its own partition, and a river that starts at a junction has none.
pub(crate) struct DischargeColumns {
    pub units: Vec<Range<usize>>,
    pub tunnels: Vec<Range<usize>>,
    pub withdrawals: Vec<Range<usize>>,
    pub len: usize,
}

impl DischargeColumns {
    /// Columns for objects with the given numbers of steps.
    pub fn new(
        units: impl IntoIterator<Item = usize>,
        tunnels: impl IntoIterator<Item = usize>,
        withdrawals: impl IntoIterator<Item = usize>,
    ) -> Self {
        let mut len = 0;
        let mut range = |steps: usize| {
            let start = len;
            len += steps;
            start..len
        };
        Self {
            units: units.into_iter().map(&mut range).collect(),
            tunnels: tunnels.into_iter().map(&mut range).collect(),
            withdrawals: withdrawals.into_iter().map(&mut range).collect(),
            len,
        }
    }

    pub fn unit(&self, g: usize, step: usize) -> usize {
        column(&self.units[g], step)
    }
    pub fn tunnel(&self, e: usize, step: usize) -> usize {
        column(&self.tunnels[e], step)
    }
    pub fn withdrawal(&self, r: usize, step: usize) -> usize {
        column(&self.withdrawals[r], step)
    }

    /// Unit and step of a column, if it is the flow of a unit.
    pub fn unit_at(&self, column: usize) -> Option<(usize, usize)> {
        let g = self.units.iter().position(|r| r.contains(&column))?;
        Some((g, column - self.units[g].start))
    }
    pub fn is_withdrawal(&self, column: usize) -> bool {
        self.withdrawals.iter().any(|r| r.contains(&column))
    }

    /// Column values in m³/s from the rows of every unit, tunnel and river.
    pub fn values(
        &self,
        flow: &[Vec<f64>],
        tunnel: &[Vec<f64>],
        withdrawal: &[Vec<f64>],
    ) -> Vec<f64> {
        let mut values = Vec::with_capacity(self.len);
        for (ranges, rows) in [
            (&self.units, flow),
            (&self.tunnels, tunnel),
            (&self.withdrawals, withdrawal),
        ] {
            assert_eq!(ranges.len(), rows.len());
            for (range, row) in ranges.iter().zip(rows).filter(|(r, _)| !r.is_empty()) {
                assert_eq!(range.len(), row.len());
                values.extend_from_slice(row);
            }
        }
        values
    }
}

fn column(steps: &Range<usize>, step: usize) -> usize {
    assert!(step < steps.len());
    steps.start + step
}

pub(crate) struct Routing {
    /// Transport subdivisions at junctions and per operating interval at reservoirs.
    pub transport_substeps: usize,
    pub has_dispersion: bool,
    pub has_projection: bool,
    /// The discharges on which every river flow depends.
    pub columns: DischargeColumns,
    /// Derived river-flow and released-transfer equations, in upstream-to-downstream
    /// order. Each adds one column after the discharges.
    pub transfers: Vec<TransferEquation>,
    pub releases: Vec<ReleaseSeries>,
    /// Mean downstream arrival rate, reach by hydraulic cell, m³/s.
    pub arrivals: Vec<Vec<LinearForm>>,

    /// River inventory at each hydraulic vertex, m³.
    pub inventory: Vec<Vec<LinearForm>>,
    /// River contributions to reservoir balances, m³/s.
    pub reservoir_net: Vec<Vec<LinearForm>>,
    /// Interior storage relative to straight interpolation of interval endpoints.
    /// The correction is a volume (m³), and vanishes at both endpoints.
    pub storage_shape: Vec<Vec<Vec<(f64, LinearForm)>>>,
    pub head_rules: Vec<Vec<HeadRule>>,
    pub(crate) paths: paths::RiverPaths,
}

pub(crate) fn order_times(grid: &mut Vec<f64>) {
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
        let mut upstream = vec![Vec::new(); s.rivers.len()];
        let mut outgoing: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
        let junctions = s.junctions();
        for (i, r) in s.rivers.iter().enumerate() {
            if r.name.is_empty()
                || names.insert(r.name.as_str(), i).is_some()
                || r.source.is_empty()
                || r.target.is_empty()
                || r.source == r.target
                || s.reservoirs.iter().any(|n| n.name == r.name)
                || s.boundaries.iter().any(|n| n.name == r.name)
                || [&r.source, &r.target]
                    .iter()
                    .any(|n| junctions.contains(&n.as_str()))
                || s.boundaries.iter().any(|n| n.name == r.source)
                || !r.capacity.is_finite()
                || r.capacity <= 0.
                || !r.allocation.is_finite()
                || !(0. ..=1.).contains(&r.allocation)
                || !r.water_value.is_finite()
            {
                return Err(Error::Input(format!(
                    "{}: invalid river endpoints, capacity, delay or allocation",
                    r.name
                )));
            }
            r.transport.validate(r.capacity, end)?;
            // Releases may be negative by the rounding error of their polynomials.
            r.history.validate(&r.name, start)?;
            let tolerance = PHYSICAL * r.capacity.max(1.);
            if r.history
                .values
                .iter()
                .any(|row| extrema(row).any(|(_, rate)| rate < -tolerance))
            {
                return Err(Error::Input(format!(
                    "{}: past releases must be nonnegative",
                    r.name
                )));
            }
            if let crate::RiverTransport::Distributed { curves } = &r.transport
                && curves.len() > 1
                && r.history
                    .values
                    .iter()
                    .any(|row| row.len() > 1 || row[0] > curves.last().unwrap().reference_flow())
            {
                return Err(Error::Input(format!(
                    "{}: a delay that depends on flow needs past releases held within its flow range",
                    r.name
                )));
            }
            if reservoirs.contains_key(r.source.as_str()) {
                if r.allocation != 1. {
                    return Err(Error::Input(format!(
                        "{}: allocation applies only at river junctions",
                        r.name
                    )));
                }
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
            if topology.river_sources[i].is_none()
                && upstream[i].is_empty()
                && operating.river_inflow[i].iter().all(|q| *q == 0.)
                && !topology.unit_outfalls.contains(&Some(i))
                && !topology.tunnels.iter().any(|t| t.outfall == Some(i))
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
        let steps = |mesh: &TimeDiscretization| mesh.dt.len();
        let columns = DischargeColumns::new(
            (0..s.units.len()).map(|g| steps(layout.unit_flow(g))),
            (0..s.tunnels.len()).map(|e| steps(layout.tunnel(e))),
            (0..s.rivers.len()).map(|r| layout.outlet(r).map_or(0, steps)),
        );
        paths::build(
            case,
            topology,
            operating,
            layout,
            columns,
            &upstream,
            &order,
            transport_substeps,
            deadline,
        )
    }

    /// The water balance gives a polynomial volume on each arrival-event
    /// interval. Evaluate its extrema and the interpolation
    /// error without introducing pressure states at all response knots.
    pub(crate) fn storage_paths(
        &self,
        layout: &HydraulicLayout,
        schedule: &crate::Schedule,
        deadline: Deadline,
    ) -> Result<Vec<StoragePath>, Error> {
        let columns = self.physical_columns(schedule);
        self.paths
            .storage_paths(layout, self, schedule, &columns, deadline)
    }

    pub(crate) fn record_release_history(
        &self,
        r: usize,
        time: f64,
        columns: &[f64],
        river: &mut crate::River,
    ) -> Result<(), Error> {
        let wave = &self.paths.release[r];
        let prefix = wave.window(wave.knots()[0], time)?.values(columns)?;
        river.history = crate::History {
            times: prefix.knots().to_vec(),
            values: prefix
                .bernstein_values(&[])
                .into_iter()
                .map(|row| match row.iter().all(|q| *q == row[0]) {
                    true => vec![row[0].max(0.)],
                    false => row,
                })
                .collect(),
        };
        Ok(())
    }

    pub fn physical_columns(&self, schedule: &crate::Schedule) -> Vec<f64> {
        self.with_transfers(self.columns.values(
            &schedule.unit_flow,
            &schedule.tunnel_flow,
            &schedule.river_withdrawal,
        ))
    }

    /// The discharges followed by the transfers that depend on them. This is
    /// also used to validate a solver result independently of its lifted
    /// transfer variables.
    pub fn with_transfers(&self, mut columns: Vec<f64>) -> Vec<f64> {
        assert_eq!(columns.len(), self.columns.len);
        for e in &self.transfers {
            let value = match e {
                TransferEquation::Linear { flow } => flow.value(&columns),
                TransferEquation::Fraction { flow, fraction, .. } => {
                    fraction.data(flow.value(&columns)).value
                }
            };
            columns.push(value);
        }
        columns
    }
}

/// Interior stationary point of a quadratic on [0,1], from its three values.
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::numerics::time_grid::bisect;
    use crate::{Boundary, Bounds, HydroSystem, Reservoir, River, Series, StorageCurve};

    fn reach(name: &str, source: &str, target: &str, delay: f64) -> River {
        River {
            minimum_flow: 0.,
            switching: Default::default(),
            name: name.into(),
            source: source.into(),
            target: target.into(),
            transport: crate::RiverTransport::Fixed { delay },
            capacity: 100.,
            allocation: 1.,
            inflow: 0.0.into(),
            water_value: 0.,
            history: Default::default(),
        }
    }
    fn case(rivers: Vec<River>) -> ScheduleCase {
        ScheduleCase::new(
            HydroSystem {
                reservoirs: vec![Reservoir {
                    inflow: Default::default(),
                    history: Default::default(),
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
                    head: 0.0.into(),
                }],
                rivers,
                ..Default::default()
            },
            vec![0., 0.5, 1.5, 2.5],
            vec![0.; 3],
        )
    }

    fn prepare_routing(case: &ScheduleCase) -> Result<Routing, Error> {
        let topology = case.topology()?;
        let operating = crate::operation::data::OperatingData::new(case, &topology)?;
        let mesh = TimeDiscretization::new(&case.grid, &case.grid)?;
        Routing::new(case, &topology, &operating, &mesh, case.transport_substeps)
    }

    #[test]
    fn basins_with_steps_of_their_own_conserve_water_and_survive_a_restart() {
        let mut incoming = reach("Supply", "Lake", "Upper", 0.);
        incoming.transport = crate::RiverTransport::Distributed {
            curves: vec![
                crate::DelayCurve::new(0., vec![0.2, 0.5, 0.9], vec![0.4, 0.6]).unwrap(),
                crate::DelayCurve::new(100., vec![0.1, 0.3, 0.6], vec![0.7, 0.3]).unwrap(),
            ],
        };
        incoming.history = crate::History::steps(vec![-2., 0.], vec![8.]);
        let mut outlet = reach("Outlet", "Lower", "Sea", 0.2);
        outlet.capacity = 20.;
        outlet.source = "Below the outlet".into();
        let passage = crate::Element::reach_with_loss(
            19.8,
            crate::Section::rectangle(1., 1e-3).unwrap(),
            1. / 80.,
        );
        let opening = crate::Tunnel::new("Opening", "Lower", "Outlet", 20., passage);
        let mut c = case(vec![incoming, outlet]);
        c.grid = vec![0., 1., 2., 3., 4.];
        c.prices = Series::on_grid(&c.grid, vec![0.; 4]);
        let basin = |name: &str, elevation, storage| Reservoir {
            inflow: Default::default(),
            name: name.into(),
            storage: Bounds::new(0., 2400.),
            initial_storage: storage,
            history: Default::default(),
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
            crate::Element::loss(0.002),
        ));
        c.system.tunnels.push(opening);
        let inflow = [vec![8., 8.5, 9., 8.], vec![0., 0.5, 0., 0.5]];
        for (lake, rates) in c.system.reservoirs.iter_mut().zip(&inflow) {
            lake.inflow = Series::on_grid(&c.grid, rates.clone());
        }
        let controls = crate::Controls {
            river_withdrawal: vec![vec![8., 8.5, 9., 8.], vec![0.; 4]],
            tunnel_opening: vec![vec![1.; 4]; 2],
            ..Default::default()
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
            resolved.is_verified(),
            "{:?} {:?}",
            resolved.validation,
            resolved.replay
        );
        // The basins need finer steps than the lake above them.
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
        let inflow: f64 = inflow.iter().flatten().sum::<f64>() * 3600.;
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
        a.source = "Below A".into();
        let passage = crate::Element::reach_with_loss(
            95.,
            crate::Section::rectangle(1., 1e-3).unwrap(),
            1. / 9.,
        );
        let opening = crate::Tunnel::new("Opening", "Lake", "A", 100., passage);
        a.history = crate::History::steps(vec![-1., 0.], vec![4.]);
        let mut b = reach("B", "Lake", "Lower", 0.);
        b.transport = crate::RiverTransport::Distributed {
            curves: vec![
                crate::DelayCurve::new(0., vec![0.1, 0.4, 0.8], vec![0.6, 0.4]).unwrap(),
                crate::DelayCurve::new(100., vec![0.05, 0.25, 0.65], vec![0.7, 0.3]).unwrap(),
            ],
        };
        let mut c = case(vec![a, b]);
        c.system.tunnels.push(opening);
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
        c.system.reservoirs[0].inflow = Series::on_grid(&c.grid, vec![8., 12., 9.]);
        let p = crate::PreparedProblem::new(&c).unwrap();
        let controls = crate::Controls {
            tunnel_opening: vec![vec![1.; 3]],
            river_withdrawal: vec![vec![0.; 3], vec![2., 4., 7.]],
            ..Default::default()
        };
        let fine = bisect(&bisect(&c.grid));
        for grids in [
            vec![fine.clone(), c.grid.clone()],
            vec![c.grid.clone(), fine.clone()],
        ] {
            let steps = crate::model::time_layout::TimeSteps {
                components: grids,
                transport_substeps: 2,
            };
            let refined = p.on_steps(&steps, Deadline::default()).unwrap();
            let (layout, routing) = (&refined.layout, &refined.routing);
            let local = refined.integrate(&controls, Deadline::default()).unwrap();
            let values = routing.with_transfers(local.columns);
            let receiver = layout.node(1);
            for (k, w) in receiver.grid.windows(2).enumerate() {
                let mut volume = 0.;
                for (i, river) in c.system.rivers.iter().enumerate() {
                    let source = layout.node(0);
                    let columns = &routing.columns;
                    let range = [&columns.tunnels[0], &columns.withdrawals[1]][i].clone();
                    let series = river
                        .history
                        .times
                        .windows(2)
                        .map(|w| (w[0], w[1]))
                        .zip(river.history.values.iter().map(|q| q[0]))
                        .chain(
                            source
                                .grid
                                .windows(2)
                                .map(|w| (w[0], w[1]))
                                .zip(values[range].iter().copied()),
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
                        (routing.arrivals[i][k].value(&values) * 3600. * receiver.dt[k] - expected)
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
        river.history = crate::History::steps(vec![-1., 0.], vec![2.]);
        let case = case(vec![river]);
        let topology = case.topology().unwrap();
        let operating = crate::operation::data::OperatingData::new(&case, &topology).unwrap();
        for steps in [case.grid.clone(), bisect(&case.grid)] {
            let mesh = TimeDiscretization::new(&case.grid, &steps).unwrap();
            let routing = Routing::new(&case, &topology, &operating, &mesh, 1).unwrap();
            let flow = mesh.hold(&[vec![4., 8., 0.]]).unwrap().concat();
            let rates = routing.arrivals[0].iter().map(|a| a.value(&flow)).collect();
            let rates = mesh.means(&[rates], 0.).unwrap();
            for (t, expected) in [3600., 16200., 21600.].into_iter().enumerate() {
                let hours = case.grid[t + 1] - case.grid[t];
                assert!((rates[0][t] * 3600. * hours - expected).abs() < 1e-8);
            }
            let transit = |k: usize| routing.inventory[0][k].value(&flow);
            assert!((transit(0) - 5400.).abs() < 1e-9);
            assert!(transit(steps.len() - 1).abs() < 1e-8);
        }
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
        a.history = crate::History::steps(vec![-1., 0.], vec![2.]);
        let mut b = reach("B", "Lake", "Merge", 0.75);
        b.history = crate::History::steps(vec![-1., 0.], vec![3.]);
        let mut downstream = reach("Dispersed", "Merge", "Sea", 0.);
        downstream.transport = crate::RiverTransport::Distributed {
            curves: vec![
                crate::DelayCurve::new(0., vec![0.1, 0.4, 0.8], vec![0.6, 0.4]).unwrap(),
                crate::DelayCurve::new(100., vec![0.05, 0.25, 0.65], vec![0.7, 0.3]).unwrap(),
            ],
        };
        downstream.history = crate::History::steps(vec![-0.5, 0.], vec![5.]);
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
            let x = routing.with_transfers(vec![4., 8., 0., 0., 6., 0.]);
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
        river.inflow = 10.0.into();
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
    fn successive_uniform_delays_match_the_analytic_convolution_on_any_projection_setting() {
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
        for n in [1, 4, 32] {
            c.transport_substeps = n;
            let routing = prepare_routing(&c).unwrap();
            let x = routing.with_transfers(vec![10., 0., 0.]);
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
            assert!(error < 1e-8, "{n}: {error}");
        }
    }

    #[test]
    fn invalid_splits_and_river_cycles_are_rejected() {
        let split = |share: f64| {
            let mut left = reach("Left", "Fork", "Sea", 1.);
            left.allocation = 0.4;
            let mut right = reach("Right", "Fork", "Sea", 1.);
            right.allocation = share;
            case(vec![reach("Supply", "Lake", "Fork", 1.), left, right])
        };
        assert!(prepare_routing(&split(0.6)).is_ok());
        assert!(matches!(prepare_routing(&split(0.5)), Err(Error::Input(_))));
        let cycle = case(vec![
            reach("A", "One", "Two", 1.),
            reach("B", "Two", "One", 1.),
        ]);
        assert!(matches!(prepare_routing(&cycle), Err(Error::Input(_))));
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
            let refined = bisect(&c.grid);
            let calculate = |grid: &[f64]| {
                let mesh = TimeDiscretization::new(&c.grid, grid).unwrap();
                // Projection counts are tied to operating intervals, not
                // to the number of pressure states that report the arrivals.
                let routing = Routing::new(&c, &topology, &operating, &mesh, 4).unwrap();
                let source = mesh.hold(&source).unwrap();
                let columns = routing.with_transfers(source.into_iter().flatten().collect());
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
