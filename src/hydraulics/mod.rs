//! Implicit hydraulic time steps and stationary pressure systems.
//!
//! Adjustable machine flows and gate openings are controls. Storage, pressure
//! junction heads, tunnel flows, reservoir outlets and fixed-speed pump flows
//! follow from conservation and the constitutive laws. No operating bound is
//! imposed by clipping a physical state.

pub(crate) mod head_limits;
pub(crate) mod machine;
pub(crate) mod physics;
pub(crate) mod turbine;

use crate::numerics::accuracy::{EQUATION, HEAD, LINEAR};
use crate::{
    Controls, Error, PreparedProblem, Schedule, deadline::Deadline,
    model::time_layout::HydraulicLayout, numerics::time_grid::TimeDiscretization, river::Routing,
};
use nalgebra::{Const, DMatrix, DVector, U1};
use num_dual::{DualNum, DualSVec64};

/// Interval heads integrated over the represented storage paths.
pub(crate) fn hydraulic_heads(
    case: &crate::ScheduleCase,
    routing: &Routing,
    layout: &HydraulicLayout,
    storage: &[Vec<f64>],
    columns: &[f64],
    junction_head: Vec<Vec<f64>>,
) -> Vec<Vec<f64>> {
    case.system
        .reservoirs
        .iter()
        .enumerate()
        .map(|(r, reservoir)| {
            storage[r]
                .windows(2)
                .enumerate()
                .map(|(t, v)| {
                    let path = &routing.storage_shape[r][t];
                    let volume = |i: usize| {
                        let (f, c) = &path[i];
                        (1. - f) * v[0] + f * v[1] + c.value(columns)
                    };
                    routing.head_rules[r][t]
                        .terms(path)
                        .map(|(a, b, weight)| {
                            weight * reservoir.level.trial_mean_level(volume(a), volume(b))
                        })
                        .sum()
                })
                .collect()
        })
        .chain(junction_head)
        .chain(case.system.boundaries.iter().enumerate().map(|(i, b)| {
            vec![
                b.head;
                layout
                    .node(case.system.reservoirs.len() + case.system.junctions.len() + i)
                    .dt
                    .len()
            ]
        }))
        .collect()
}

pub(crate) struct HydraulicState {
    pub storage: Vec<f64>,
    pub head: Vec<f64>,
    pub tunnel_flow: Vec<f64>,
    pub river_withdrawal: Vec<f64>,
    pub unit_flow: Vec<f64>,
    pub iterations: usize,
}

struct Workspace<D> {
    head: Vec<D>,
    flow: Vec<D>,
    transfers: Vec<D>,
}
impl<D: DualNum<Primitive = f64> + Copy> Workspace<D> {
    fn new(p: &PreparedProblem<'_>) -> Self {
        Self {
            head: vec![
                D::from(0.);
                p.data.topology.incidence.len() + p.case().system.boundaries.len()
            ],
            flow: vec![D::from(0.); p.case().system.units.len()],
            transfers: Vec::new(),
        }
    }
}

/// Objects sharing a pressure time partition. The indices are in watercourse
/// order, whereas Newton coordinates are contiguous within this block.
struct StepDomain<'a> {
    mesh: &'a TimeDiscretization,
    routing: &'a Routing,
    reservoirs: Vec<usize>,
    junctions: Vec<usize>,
    tunnels: Vec<usize>,
    outlets: Vec<usize>,
    pumps: Vec<usize>,
}

impl<'a> StepDomain<'a> {
    fn local(
        p: &PreparedProblem<'_>,
        layout: &'a HydraulicLayout,
        routing: &'a Routing,
        group: usize,
    ) -> Self {
        let s = &p.case().system;
        let nr = s.reservoirs.len();
        let reservoirs: Vec<_> = (0..nr).filter(|&r| layout.component(r) == group).collect();
        let junctions: Vec<_> = (0..s.junctions.len())
            .filter(|&j| layout.component(nr + j) == group)
            .collect();
        let mesh = reservoirs
            .first()
            .map(|&r| layout.node(r))
            .or_else(|| junctions.first().map(|&j| layout.node(nr + j)))
            .unwrap_or_else(|| layout.river_base());
        let connection_group = |(a, b)| layout.component(a).min(layout.component(b));
        let tunnels = p
            .data
            .topology
            .tunnel_nodes
            .iter()
            .enumerate()
            .filter_map(|(e, &nodes)| (connection_group(nodes) == group).then_some(e))
            .collect();
        let outlets = routing
            .outlets
            .iter()
            .enumerate()
            .filter_map(|(k, &e)| {
                let source = s
                    .reservoirs
                    .iter()
                    .position(|r| r.name == s.rivers[e].source)
                    .unwrap();
                (layout.component(source) == group).then_some(k)
            })
            .collect();
        let pumps = s
            .units
            .iter()
            .enumerate()
            .filter_map(|(g, u)| {
                (u.pump_characteristic.is_some()
                    && connection_group(p.data.topology.unit_nodes[g]) == group)
                    .then_some(g)
            })
            .collect();
        Self {
            mesh,
            routing,
            reservoirs,
            junctions,
            tunnels,
            outlets,
            pumps,
        }
    }
}

/// Data and coordinate scaling for one hydraulic step. A zero duration solves
/// the stationary pressure problem at prescribed storage, without a water step.
struct HydraulicStep<'a, 'b> {
    p: &'a PreparedProblem<'b>,
    controls: &'a Controls,
    domain: &'a StepDomain<'a>,
    interval: usize,
    previous: &'a [f64],
    duration: f64,
    routing: StepRouting<'a>,
    pumps: Vec<usize>,
    resistance: Vec<Option<f64>>,
    scales: Vec<f64>,
    rows: Vec<f64>,
    nonnegative: Vec<usize>,
}

/// Restrict the river equations to this step's unknown discharges. The
/// remaining primary discharges are fixed during Newton's method.
#[derive(Default)]
struct Affine {
    constant: f64,
    coefficients: Vec<(usize, f64)>,
}

impl Affine {
    fn value<D: DualNum<Primitive = f64> + Copy>(&self, x: &[D], transfers: &[D]) -> D {
        self.coefficients
            .iter()
            .fold(D::from(self.constant), |sum, &(i, a)| {
                sum + if i < x.len() {
                    x[i]
                } else {
                    transfers[i - x.len()]
                } * a
            })
    }
}

#[derive(Default)]
struct StepRouting<'a> {
    transfers: Vec<(Option<&'a crate::river::transport::ReleaseFraction>, Affine)>,
    net: Vec<Affine>,
    path: Vec<Vec<(f64, Affine)>>,
}

impl<'a> StepRouting<'a> {
    fn new(
        domain: &'a StepDomain<'_>,
        interval: usize,
        primary: &[f64],
        unknowns: &[(usize, usize, f64)],
        dimension: usize,
    ) -> Self {
        // Dependencies of each transfer precede it in the full routing graph.
        // Visit only the ancestors of this step's balance and storage path.
        let mut transfer = std::collections::BTreeMap::new();
        let mut transfers = Vec::new();
        let mut restrict = |form| {
            restrict_flow(
                form,
                domain.routing,
                primary,
                unknowns,
                dimension,
                &mut transfer,
                &mut transfers,
            )
        };
        let net = domain
            .reservoirs
            .iter()
            .map(|&r| restrict(&domain.routing.reservoir_net[r][interval]))
            .collect();
        let path = domain
            .reservoirs
            .iter()
            .map(|&r| {
                domain.routing.storage_shape[r][interval]
                    .iter()
                    .map(|(t, form)| (*t, restrict(form)))
                    .collect()
            })
            .collect();
        Self {
            transfers,
            net,
            path,
        }
    }
}

/// Substitute fixed columns and retain the nonlinear transport chain in
/// topological order. A transfer with no live inputs is evaluated just once.
fn restrict_flow<'a>(
    form: &crate::numerics::LinearForm,
    routing: &'a crate::river::Routing,
    primary: &[f64],
    unknowns: &[(usize, usize, f64)],
    dimension: usize,
    resolved: &mut std::collections::BTreeMap<usize, (usize, f64)>,
    transfers: &mut Vec<(Option<&'a crate::river::transport::ReleaseFraction>, Affine)>,
) -> Affine {
    let mut local = Affine {
        constant: form.constant,
        ..Default::default()
    };
    for (&i, &a) in &form.coefficients {
        if i < routing.primary_columns {
            if let Ok(k) = unknowns.binary_search_by_key(&i, |&(column, _, _)| column) {
                let (_, j, scale) = unknowns[k];
                local.coefficients.push((j, a * scale));
            } else {
                local.constant += a * primary[i];
            }
        } else {
            let (j, value) = if let Some(&known) = resolved.get(&i) {
                known
            } else {
                let column = match &routing.transfers[i - routing.primary_columns] {
                    crate::river::TransferEquation::Linear { flow } => {
                        let q = restrict_flow(
                            flow, routing, primary, unknowns, dimension, resolved, transfers,
                        );
                        if q.coefficients.is_empty() {
                            (usize::MAX, q.constant)
                        } else {
                            let j = dimension + transfers.len();
                            transfers.push((None, q));
                            (j, 0.)
                        }
                    }
                    crate::river::TransferEquation::Fraction { flow, fraction, .. } => {
                        let q = restrict_flow(
                            flow, routing, primary, unknowns, dimension, resolved, transfers,
                        );
                        if q.coefficients.is_empty() {
                            (usize::MAX, fraction.data(q.constant).value)
                        } else {
                            let j = dimension + transfers.len();
                            transfers.push((Some(&**fraction), q));
                            (j, 0.)
                        }
                    }
                };
                resolved.insert(i, column);
                column
            };
            if j == usize::MAX {
                local.constant += a * value;
            } else {
                local.coefficients.push((j, a));
            }
        }
    }
    local
}

impl HydraulicStep<'_, '_> {
    fn storage_count(&self) -> usize {
        if self.duration == 0. {
            0
        } else {
            self.domain.reservoirs.len()
        }
    }
    fn residual<D: DualNum<Primitive = f64> + Copy>(
        &self,
        x: &[D],
        w: &mut Workspace<D>,
        f: &mut [D],
    ) {
        let p = self.p;
        let domain = self.domain;
        let (s, topology, routing) = (&p.case().system, &p.data.topology, domain.routing);
        let (nr, nj) = (s.reservoirs.len(), s.junctions.len());
        let nv = self.storage_count();
        let tunnel = nv + domain.junctions.len();
        let outlet = tunnel + domain.tunnels.len();
        let pump = outlet + domain.outlets.len();
        let t = self.interval;
        let j = domain.mesh.interval[t];
        for (g, q) in w.flow.iter_mut().enumerate() {
            *q = D::from(self.controls.unit_flow[g][j]);
        }
        for (k, &g) in self.pumps.iter().enumerate() {
            w.flow[g] = x[pump + k] * self.scales[pump + k];
        }
        w.transfers.clear();
        for (fraction, flow) in &self.routing.transfers {
            let q = flow.value(x, &w.transfers);
            let value = match fraction {
                Some(fraction) => {
                    let d = fraction.data(q.re());
                    (q - q.re()) * d.gradient[0] + d.value
                }
                None => q,
            };
            w.transfers.push(value);
        }
        for (i, &r) in domain.reservoirs.iter().enumerate() {
            let reservoir = &s.reservoirs[r];
            if nv == 0 {
                // The coincident-endpoint mean has the level's full derivative.
                w.head[r] = D::from(reservoir.level.trial_level(self.previous[r]));
            } else {
                let after = x[i] * self.scales[i] + reservoir.storage.min;
                let path = &self.routing.path[i];
                let mut mean = D::from(0.);
                for (left, right, weight) in routing.head_rules[r][t].terms(path) {
                    let volume = |(fraction, correction): &(f64, Affine)| {
                        after * *fraction
                            + self.previous[r] * (1. - fraction)
                            + correction.value(x, &w.transfers)
                    };
                    let a = volume(&path[left]);
                    let b = volume(&path[right]);
                    let d = reservoir.level.mean_data(a.re(), b.re());
                    let h = (a - a.re()) * d.gradient[0] + (b - b.re()) * d.gradient[1] + d.value;
                    mean += h * weight;
                }
                w.head[r] = mean;
            }
        }
        for (i, &j) in domain.junctions.iter().enumerate() {
            w.head[nr + j] = x[nv + i] * self.scales[nv + i];
        }
        for (j, b) in s.boundaries.iter().enumerate() {
            w.head[nr + nj + j] = D::from(b.head);
        }
        for (row, node) in domain
            .reservoirs
            .iter()
            .take(nv)
            .copied()
            .chain(domain.junctions.iter().map(|&j| nr + j))
            .enumerate()
        {
            let mut net = D::from(if node < nr {
                p.data.operating.reservoirs[node].inflow[j]
            } else {
                0.
            });
            for &(g, sign) in &topology.incidence[node] {
                net += w.flow[g] * sign;
            }
            for &(e, sign) in &topology.tunnel_incidence[node] {
                let i = tunnel
                    + domain
                        .tunnels
                        .binary_search(&e)
                        .expect("connected tunnel belongs to the pressure block");
                net += x[i] * (sign * self.scales[i]);
            }
            if node < nr {
                net += self.routing.net[row].value(x, &w.transfers);
                let change = x[row] * self.scales[row] + s.reservoirs[node].storage.min
                    - self.previous[node];
                f[row] = (change / self.duration - net) / self.rows[row];
            } else {
                f[row] = -net / self.rows[row];
            }
        }
        for (k, &e) in domain.tunnels.iter().enumerate() {
            let (a, b) = topology.tunnel_nodes[e];
            let q = x[tunnel + k] * self.scales[tunnel + k];
            f[tunnel + k] = if let Some(r) = self.resistance[k] {
                let drive = physics::mouth_drive(&s.tunnels[e], r, w.head[a], w.head[b]);
                (drive - q * q.abs() * r) / self.rows[tunnel + k]
            } else {
                q / self.rows[tunnel + k]
            };
        }
        for (k, &o) in domain.outlets.iter().enumerate() {
            let e = routing.outlets[o];
            let river = &s.rivers[e];
            let source = s
                .reservoirs
                .iter()
                .position(|r| r.name == river.source)
                .unwrap();
            let h = w.head[source];
            let g = self.controls.river_opening[e][j];
            let rate = match &river.law {
                crate::RiverLaw::Controlled => D::from(
                    g * (p.data.operating.river_capacity[e][j]
                        - p.data.operating.river_inflow[e][j]),
                ),
                crate::RiverLaw::Level { curve } => machine::table_value(curve, h) * g,
                crate::RiverLaw::GatedLevel { rating } => {
                    rating.columns().extended_value(h, D::from(g))
                }
                crate::RiverLaw::Delta { curve, reference } => {
                    let target = s
                        .reservoirs
                        .iter()
                        .position(|r| r.name == river.target)
                        .unwrap();
                    let href = match reference {
                        crate::ReferenceLevel::Upstream => h,
                        crate::ReferenceLevel::Downstream => w.head[target],
                    };
                    curve.extended_value(h - w.head[target], href)
                }
                crate::RiverLaw::Orifice {
                    coefficient, crest, ..
                } => {
                    if h.re() <= *crest {
                        D::from(0.)
                    } else {
                        (h - *crest).sqrt() * (coefficient * g)
                    }
                }
                crate::RiverLaw::Weir {
                    coefficient, crest, ..
                } => {
                    if h.re() <= *crest {
                        D::from(0.)
                    } else {
                        let d = h - *crest;
                        d * d.sqrt() * *coefficient
                    }
                }
            };
            f[outlet + k] =
                (x[outlet + k] * self.scales[outlet + k] - rate) / self.rows[outlet + k];
        }
        for (k, &g) in self.pumps.iter().enumerate() {
            let unit = &s.units[g];
            let h = machine_head(p, g, &w.head, &w.flow);
            let d = unit
                .pump_characteristic
                .as_ref()
                .unwrap()
                .discharge_data(h.re());
            let expected = (h - h.re()) * d.gradient[1] + d.value;
            f[pump + k] = (w.flow[g] - expected) / self.rows[pump + k];
        }
    }

    fn converged(&self, x: &[f64], f: &[f64], tolerance: f64) -> bool {
        f.iter().enumerate().all(|(i, r)| {
            let rounding = if i < self.storage_count() {
                let r = self.domain.reservoirs[i];
                let v = x[i] * self.scales[i] + self.p.case().system.reservoirs[r].storage.min;
                let v = v.abs().max(self.previous[r].abs());
                2. * (v.next_up() - v) / self.duration
            } else {
                0.
            };
            r.is_finite() && (r * self.rows[i]).abs() <= tolerance + rounding
        })
    }
}

pub(crate) fn machine_head<D: DualNum<Primitive = f64> + Copy>(
    p: &PreparedProblem<'_>,
    g: usize,
    head: &[D],
    flow: &[D],
) -> D {
    let topology = &p.data.topology;
    let s = &p.case().system;
    let unit = &s.units[g];
    let plant = topology.unit_plants[g];
    let spec = &s.plants[plant];
    let (a, b) = topology.unit_nodes[g];
    let target = if spec
        .outlet_head_floor
        .is_some_and(|floor| head[b].re() < floor)
    {
        D::from(spec.outlet_head_floor.unwrap())
    } else {
        head[b]
    };
    let total = topology.plant_units[plant]
        .iter()
        .fold(D::from(0.), |v, &g| v + flow[g]);
    let tail = topology.tailwater[plant]
        .as_ref()
        .map_or(D::from(0.), |c| c.extended_value(total, head[b]));
    (head[a] - target - tail - flow[g] * flow[g] * unit.loss_factor) * unit.mode.power_sign()
}

fn newton(step: &HydraulicStep<'_, '_>, x: &mut [f64]) -> Result<usize, Error> {
    let n = x.len();
    if n == 0 {
        return Ok(0);
    }
    let mut w = Workspace::new(step.p);
    let mut dw = Workspace::<DualSVec64<8>>::new(step.p);
    let mut dual = vec![DualSVec64::<8>::from_re(0.); n];
    let mut df = dual.clone();
    let mut f = vec![0.; n];
    let mut trial_f = f.clone();
    let mut trial = f.clone();
    let mut jacobian = DMatrix::zeros(n, n);
    for iteration in 0..=100 {
        step.residual(x, &mut w, &mut f);
        if step.converged(x, &f, LINEAR) {
            return Ok(iteration);
        }
        for start in (0..n).step_by(8) {
            for (i, v) in dual.iter_mut().enumerate() {
                *v = DualSVec64::from_re(x[i]);
                if i >= start && i < start + 8 {
                    *v = v.derivative(i - start);
                }
            }
            step.residual(&dual, &mut dw, &mut df);
            for (i, v) in df.iter().enumerate() {
                let d = v.eps.unwrap_generic(Const::<8>, U1);
                for j in start..(start + 8).min(n) {
                    jacobian[(i, j)] = d[j - start];
                }
            }
        }
        let rhs = DVector::from_iterator(n, f.iter().map(|r| -r));
        let direction = jacobian
            .clone()
            .full_piv_lu()
            .solve(&rhs)
            .or_else(|| {
                let svd = jacobian.clone().svd(true, true);
                let threshold = f64::EPSILON * n as f64 * svd.singular_values.amax();
                svd.solve(&rhs, threshold).ok()
            })
            .ok_or_else(|| Error::Numerical("singular hydraulic Jacobian".into()))?;
        let merit: f64 = f.iter().map(|r| r * r).sum();
        let mut alpha = 1.;
        let mut accepted = false;
        for _ in 0..45 {
            for i in 0..n {
                trial[i] = x[i] + alpha * direction[i];
            }
            for &i in &step.nonnegative {
                trial[i] = trial[i].max(0.);
            }
            step.residual(&trial, &mut w, &mut trial_f);
            let next: f64 = trial_f.iter().map(|r| r * r).sum();
            if next.is_finite() && (next < merit || step.converged(&trial, &trial_f, LINEAR)) {
                x.copy_from_slice(&trial);
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted || iteration == 100 {
            if step.converged(x, &f, EQUATION) {
                return Ok(iteration);
            }
            break;
        }
    }
    step.residual(x, &mut w, &mut f);
    let residual = f
        .iter()
        .zip(&step.rows)
        .map(|(f, scale)| (f * scale).abs())
        .fold(0., f64::max);
    Err(Error::Numerical(format!(
        "hydraulic reconstruction did not converge in interval {} (maximum equation residual {residual})",
        step.interval
    )))
}

/// A passive pressure component without a fixed-head node admits one constant
/// head shift. Choose that reference within the intersection of absolute head
/// bounds. No head difference, water equation or machine work is changed.
fn pressure_references(
    p: &PreparedProblem<'_>,
    controls: &Controls,
    mesh: &TimeDiscretization,
    interval: usize,
    head: &mut [f64],
    reference: Option<&HydraulicState>,
) {
    let s = &p.case().system;
    let j = mesh.interval[interval];
    let nr = s.reservoirs.len();
    let nj = s.junctions.len();
    let mut component: Vec<_> = (0..head.len()).collect();
    for (e, &(a, b)) in p.data.topology.tunnel_nodes.iter().enumerate() {
        if controls.tunnel_opening[e][j] == 0. {
            continue;
        }
        let (a, b) = (component[a], component[b]);
        for root in &mut component {
            if *root == b {
                *root = a;
            }
        }
    }
    let mut anchored = vec![false; head.len()];
    for node in (0..nr).chain(nr + nj..head.len()) {
        anchored[component[node]] = true;
    }
    for (g, &(a, b)) in p.data.topology.unit_nodes.iter().enumerate() {
        if !controls.commitment[g][j] {
            continue;
        }
        let plant = &s.plants[p.data.topology.unit_plants[g]];
        let (a, b) = (component[a], component[b]);
        if a != b || plant.outlet_head_floor.is_some() {
            anchored[a] = true;
            anchored[b] = true;
        }
    }
    for (root, &is_anchored) in anchored.iter().enumerate() {
        if is_anchored {
            continue;
        }
        let nodes: Vec<_> = (nr..nr + nj).filter(|&j| component[j] == root).collect();
        let Some(&first) = nodes.first() else {
            continue;
        };
        let lo = nodes
            .iter()
            .map(|&j| s.junctions[j - nr].head.min - head[j])
            .fold(f64::NEG_INFINITY, f64::max);
        let hi = nodes
            .iter()
            .map(|&j| s.junctions[j - nr].head.max - head[j])
            .fold(f64::INFINITY, f64::min);
        if lo > hi {
            continue;
        }
        let desired = controls
            .head_guess
            .as_ref()
            .map(|guess| guess.mean_head(first, mesh.grid[interval], mesh.grid[interval + 1]))
            .or_else(|| reference.map(|v| v.head[first]));
        let shift = desired.map_or(lo / 2. + hi / 2., |h| (h - head[first]).clamp(lo, hi));
        for j in nodes {
            head[j] += shift;
        }
    }
}

/// Stationary pressure equations at prescribed storage. Only junction
/// heads and fixed-speed pump flows (and the tunnels incident to junctions)
/// need implicit equations. All other tunnel discharges follow directly
/// from the invertible quadratic head-loss law.
pub(crate) struct PressureSystems<'a> {
    p: &'a PreparedProblem<'a>,
    domains: Vec<PressureDomain<'a>>,
}

struct PressureDomain<'a> {
    implicit: StepDomain<'a>,
    explicit_tunnels: Vec<usize>,
}

impl<'a> PressureSystems<'a> {
    pub(crate) fn new(p: &'a PreparedProblem<'a>) -> Self {
        let s = &p.case().system;
        let nr = s.reservoirs.len();
        let junction = nr..nr + s.junctions.len();
        let domains = (0..=p.layout.components.count)
            .map(|group| {
                let mut domain = StepDomain::local(p, &p.layout, &p.routing, group);
                domain.mesh = &p.mesh;
                domain.outlets.clear();
                let mut explicit = Vec::new();
                domain.tunnels.retain(|&e| {
                    let (a, b) = p.data.topology.tunnel_nodes[e];
                    if junction.contains(&a) || junction.contains(&b) {
                        true
                    } else {
                        explicit.push(e);
                        false
                    }
                });
                PressureDomain {
                    implicit: domain,
                    explicit_tunnels: explicit,
                }
            })
            .collect();
        Self { p, domains }
    }

    pub(crate) fn evaluate(
        &self,
        controls: &Controls,
        interval: usize,
        storage: &[f64],
        groups: &[bool],
        reference: Option<&HydraulicState>,
    ) -> Result<HydraulicState, Error> {
        let p = self.p;
        let s = &p.case().system;
        let nr = s.reservoirs.len();
        let nj = s.junctions.len();
        let j = p.mesh.interval[interval];
        let mut state = HydraulicState {
            storage: storage.to_vec(),
            head: s
                .reservoirs
                .iter()
                .zip(storage)
                .map(|(r, v)| r.level.trial_level(*v))
                .chain(std::iter::repeat_n(0., nj))
                .chain(s.boundaries.iter().map(|b| b.head))
                .collect(),
            tunnel_flow: vec![0.; s.tunnels.len()],
            river_withdrawal: vec![0.; p.routing.outlets.len()],
            unit_flow: controls.unit_flow.iter().map(|q| q[j]).collect(),
            iterations: 0,
        };
        for (group, &active) in groups.iter().enumerate() {
            if !active {
                continue;
            }
            let pressure = &self.domains[group];
            let domain = &pressure.implicit;
            for &e in &pressure.explicit_tunnels {
                let opening = controls.tunnel_opening[e][j];
                if opening > 0. {
                    let resistance =
                        crate::operation::data::gate_resistance(&s.tunnels[e], opening);
                    let (a, b) = p.data.topology.tunnel_nodes[e];
                    let dh = physics::mouth_drive(
                        &s.tunnels[e],
                        resistance,
                        state.head[a],
                        state.head[b],
                    );
                    // Invert R Q |Q| = Δh without clipping capacity or
                    // direction; operating-limit residuals test those bounds.
                    state.tunnel_flow[e] = dh.signum() * (dh.abs().sqrt() / resistance.sqrt());
                }
            }
            if domain.junctions.is_empty()
                && domain.pumps.iter().all(|&g| !controls.commitment[g][j])
            {
                continue;
            }
            let local = hydraulic_step_in_domain(
                p,
                controls,
                domain,
                interval,
                storage,
                0.,
                &[],
                reference,
            )?;
            for &i in &domain.junctions {
                state.head[nr + i] = local.head[nr + i];
            }
            for &e in &domain.tunnels {
                state.tunnel_flow[e] = local.tunnel_flow[e];
            }
            for &g in &domain.pumps {
                state.unit_flow[g] = local.unit_flow[g];
            }
            state.iterations += local.iterations;
        }
        Ok(state)
    }
}

#[allow(clippy::too_many_arguments)]
fn hydraulic_step_in_domain(
    p: &PreparedProblem<'_>,
    controls: &Controls,
    domain: &StepDomain<'_>,
    interval: usize,
    previous: &[f64],
    duration: f64,
    columns: &[f64],
    reference: Option<&HydraulicState>,
) -> Result<HydraulicState, Error> {
    let s = &p.case().system;
    let j = domain.mesh.interval[interval];
    let topology = &p.data.topology;
    let nr = if duration == 0. {
        0
    } else {
        domain.reservoirs.len()
    };
    let nj = domain.junctions.len();
    let ne = domain.tunnels.len();
    let pumps: Vec<_> = domain
        .pumps
        .iter()
        .copied()
        .filter(|&g| controls.commitment[g][j])
        .collect();
    let known_head: Vec<_> = s
        .reservoirs
        .iter()
        .enumerate()
        .map(|(r, v)| v.level.trial_level(previous[r]))
        .chain(s.boundaries.iter().map(|b| b.head))
        .collect();
    let mean = known_head.iter().sum::<f64>() / known_head.len().max(1) as f64;
    let head: Vec<_> = known_head[..s.reservoirs.len()]
        .iter()
        .copied()
        .chain(s.junctions.iter().enumerate().map(|(j, junction)| {
            // Bounds initialize the numerical guess; Newton still solves
            // the original equations and can reveal a bound violation.
            controls
                .head_guess
                .as_ref()
                .map(|guess| {
                    guess.mean_head(
                        s.reservoirs.len() + j,
                        domain.mesh.grid[interval],
                        domain.mesh.grid[interval + 1],
                    )
                })
                .or_else(|| reference.map(|v| v.head[s.reservoirs.len() + j]))
                .unwrap_or(mean)
                .clamp(junction.head.min, junction.head.max)
        }))
        .chain(s.boundaries.iter().map(|b| b.head))
        .collect();
    let resistance: Vec<_> = domain
        .tunnels
        .iter()
        .map(|&e| {
            let a = controls.tunnel_opening[e][j];
            (a > 0.).then(|| crate::operation::data::gate_resistance(&s.tunnels[e], a))
        })
        .collect();
    let mut x = Vec::new();
    let mut scales = Vec::new();
    let mut rows = Vec::new();
    for &r in domain.reservoirs.iter().take(nr) {
        let v = &s.reservoirs[r];
        let scale = v.storage.max - v.storage.min;
        scales.push(scale);
        x.push((previous[r] - v.storage.min) / scale);
    }
    for &j in &domain.junctions {
        let range = s.junctions[j].head.max - s.junctions[j].head.min;
        let scale = if range > 0. { range } else { 1. };
        scales.push(scale);
        x.push(head[s.reservoirs.len() + j] / scale);
    }
    for node in domain
        .reservoirs
        .iter()
        .take(nr)
        .copied()
        .chain(domain.junctions.iter().map(|&j| s.reservoirs.len() + j))
    {
        let scale = topology.incidence[node]
            .iter()
            .map(|&(g, _)| s.units[g].flow.max)
            .chain(
                topology.tunnel_incidence[node]
                    .iter()
                    .map(|&(e, _)| s.tunnels[e].capacity),
            )
            .fold(1., f64::max);
        rows.push(scale);
    }
    let mut nonnegative = Vec::new();
    for (k, &e) in domain.tunnels.iter().enumerate() {
        let (a, b) = topology.tunnel_nodes[e];
        let scale = s.tunnels[e].capacity.max(1.);
        let q = resistance[k].map_or(0., |r| {
            let dh = physics::mouth_drive(&s.tunnels[e], r, head[a], head[b]);
            // An ideal link takes its flow from conservation; start at rest.
            let physical = if r > 0. {
                dh.signum() * (dh.abs() / r).sqrt()
            } else {
                0.
            };
            reference.map_or(physical, |v| {
                let q = v.tunnel_flow[e];
                if q.signum() == dh.signum() && q != 0. {
                    q
                } else {
                    physical
                }
            })
        });
        x.push(q / scale);
        scales.push(scale);
        rows.push(if resistance[k].is_some() { HEAD } else { scale });
        if topology.tunnel_outfalls[e].is_some() {
            nonnegative.push(nr + nj + k);
        }
    }
    for (k, &o) in domain.outlets.iter().enumerate() {
        let e = domain.routing.outlets[o];
        let river = &s.rivers[e];
        let source = s
            .reservoirs
            .iter()
            .position(|r| r.name == river.source)
            .unwrap();
        let scale = river.capacity.max(1.);
        let q = if let crate::RiverLaw::Delta { curve, reference } = &river.law {
            let target = s
                .reservoirs
                .iter()
                .position(|r| r.name == river.target)
                .unwrap();
            let href = match reference {
                crate::ReferenceLevel::Upstream => head[source],
                crate::ReferenceLevel::Downstream => head[target],
            };
            curve.extended_value(head[source] - head[target], href)
        } else {
            river.law.trial_outlet_flow(
                head[source],
                controls.river_opening[e][j],
                p.data.operating.river_capacity[e][j],
                p.data.operating.river_inflow[e][j],
            )
        };
        x.push(q / scale);
        scales.push(scale);
        rows.push(scale);
        if !river.law.is_delta() {
            nonnegative.push(nr + nj + ne + k);
        }
    }
    for (k, &g) in pumps.iter().enumerate() {
        let scale = s.units[g].flow.max.max(1.);
        let q = reference.map_or(controls.unit_flow[g][j], |v| v.unit_flow[g]);
        x.push(q.max(0.) / scale);
        scales.push(scale);
        rows.push(scale);
        nonnegative.push(nr + nj + ne + domain.outlets.len() + k);
    }
    let outlet = nr + nj + ne;
    let pump = outlet + domain.outlets.len();
    let indices = &domain.routing.columns;
    let unknowns: Vec<_> = pumps
        .iter()
        .enumerate()
        .map(|(k, &g)| (indices.units[g].start + interval, pump + k))
        .chain(
            domain
                .tunnels
                .iter()
                .enumerate()
                .map(|(k, &e)| (indices.tunnels[e].start + interval, nr + nj + k)),
        )
        .chain(
            domain
                .outlets
                .iter()
                .enumerate()
                .map(|(k, &o)| (indices.outlets[o].start + interval, outlet + k)),
        )
        .map(|(column, index)| (column, index, scales[index]))
        .collect();
    let routing = if duration == 0. {
        StepRouting::default()
    } else {
        StepRouting::new(domain, interval, columns, &unknowns, x.len())
    };
    let step = HydraulicStep {
        p,
        controls,
        domain,
        interval,
        previous,
        duration,
        routing,
        pumps,
        resistance,
        scales,
        rows,
        nonnegative,
    };
    let iterations = newton(&step, &mut x)?;
    let mut w = Workspace::new(p);
    step.residual(&x, &mut w, &mut vec![0.; x.len()]);
    pressure_references(p, controls, domain.mesh, interval, &mut w.head, reference);
    let mut storage = previous.to_vec();
    for (k, &r) in domain.reservoirs.iter().take(nr).enumerate() {
        storage[r] = s.reservoirs[r].storage.min + x[k] * step.scales[k];
    }
    let mut tunnel_flow = vec![0.; s.tunnels.len()];
    for (k, &e) in domain.tunnels.iter().enumerate() {
        tunnel_flow[e] = x[nr + nj + k] * step.scales[nr + nj + k];
    }
    let mut river_withdrawal = vec![0.; domain.routing.outlets.len()];
    for (k, &o) in domain.outlets.iter().enumerate() {
        river_withdrawal[o] = x[outlet + k] * step.scales[outlet + k];
    }
    Ok(HydraulicState {
        storage,
        head: w.head,
        tunnel_flow,
        river_withdrawal,
        unit_flow: w.flow,
        iterations,
    })
}

/// Physical states on their native time partitions. The flat discharges
/// share the column axes of the conservative routing equations.
pub(crate) struct HydraulicTrajectory {
    pub storage: Vec<Vec<f64>>,
    pub head: Vec<Vec<f64>>,
    pub columns: Vec<f64>,
    pub iterations: usize,
}

impl PreparedProblem<'_> {
    /// Local integration defect: restart each coarse cell at the independently
    /// refined solution and hold the external release history at its projected
    /// fine-grid value. Earlier integration errors cannot enter this test.
    pub(crate) fn local_time_defects(
        &self,
        fine: &Schedule,
        accuracy: &crate::TimeAccuracy,
        deadline: Deadline,
    ) -> Result<Vec<Vec<f64>>, Error> {
        let s = &self.case().system;
        let controls = fine.controls()?;
        let mut defects: Vec<_> = (0..self.layout.components.count)
            .map(|c| vec![0.; self.layout.component_mesh(c).dt.len()])
            .collect();
        // The finer replay holds releases by operating interval, where common
        // steps divide them.
        let mean = |row: &[f64], grid: &[f64], target: &TimeDiscretization| {
            TimeDiscretization::new(&self.case().grid, grid)?.project_rates(row, target)
        };
        let mut columns = Vec::new();
        for (g, row) in fine.unit_flow.iter().enumerate() {
            columns.extend(mean(row, fine.time.unit_flow(g), self.layout.unit_flow(g))?);
        }
        for (e, row) in fine.tunnel_flow.iter().enumerate() {
            columns.extend(mean(row, fine.time.tunnel(e), self.layout.tunnel(e))?);
        }
        for &e in &self.routing.outlets {
            let (row, grid) = (&fine.river_withdrawal[e], fine.time.river_withdrawal(e));
            columns.extend(mean(row, grid, self.layout.outlet(e).unwrap())?);
        }
        let mut previous: Vec<_> = s.reservoirs.iter().map(|r| r.initial_storage).collect();
        let fine_grids = fine.time.component_grids();
        for (group, row) in defects.iter_mut().enumerate() {
            let domain = StepDomain::local(self, &self.layout, &self.routing, group);
            if domain.reservoirs.is_empty()
                && domain.junctions.is_empty()
                && domain.tunnels.is_empty()
            {
                continue;
            }
            let mapping = TimeDiscretization::new(&domain.mesh.grid, &fine_grids[group])?;
            for (t, &dt) in domain.mesh.dt.iter().enumerate() {
                deadline.check()?;
                let a = mapping.vertices[t];
                let b = mapping.vertices[t + 1];
                for &r in &domain.reservoirs {
                    previous[r] = fine.storage[r][a];
                }
                let local = hydraulic_step_in_domain(
                    self,
                    &controls,
                    &domain,
                    t,
                    &previous,
                    dt * 3600.,
                    &columns,
                    None,
                );
                let state = match local {
                    Ok(state) => state,
                    Err(error) if error.failed_attempt() => {
                        row[t] = f64::INFINITY;
                        continue;
                    }
                    Err(e) => return Err(e),
                };
                let mut d: f64 = 0.;
                for &r in &domain.reservoirs {
                    let reservoir = &s.reservoirs[r];
                    let limit = accuracy.absolute_storage.min(
                        1e-3 + accuracy.relative_storage
                            * (reservoir.storage.max - reservoir.storage.min),
                    );
                    let v = fine.storage[r][b];
                    d = d.max((state.storage[r] - v).abs() / limit).max(
                        (reservoir.level.trial_level(v)
                            - reservoir.level.trial_level(state.storage[r]))
                        .abs()
                            / accuracy.level,
                    );
                }
                for &e in &domain.tunnels {
                    d = d.max(
                        (state.tunnel_flow[e] - columns[self.routing.columns.tunnels[e].start + t])
                            .abs()
                            * dt
                            * 3600.
                            / accuracy.absolute_storage,
                    );
                }
                for &g in &domain.pumps {
                    d = d.max(
                        (state.unit_flow[g] - columns[self.routing.columns.units[g].start + t])
                            .abs()
                            * dt
                            * 3600.
                            / accuracy.absolute_storage,
                    );
                }
                for &o in &domain.outlets {
                    let e = self.routing.outlets[o];
                    let difference: f64 = (a..b)
                        .map(|k| {
                            (fine.river_withdrawal[e][k] - state.river_withdrawal[o]).abs()
                                * mapping.dt[k]
                        })
                        .sum();
                    d = d.max(difference * 3600. / accuracy.absolute_storage);
                }
                row[t] = d;
            }
        }
        Ok(defects)
    }

    /// Integrate each connected pressure system on its own cells. Directed
    /// river dependencies are solved upstream first; any river feedback has
    /// already been included in a shared implicit pressure system.
    pub(crate) fn reconstruct_layout(
        &self,
        controls: &Controls,
        layout: &HydraulicLayout,
        routing: &Routing,
        deadline: Deadline,
    ) -> Result<HydraulicTrajectory, Error> {
        controls.validate(self)?;
        let s = &self.case().system;
        let nr = s.reservoirs.len();
        let nj = s.junctions.len();
        let mut states = HydraulicTrajectory {
            storage: s
                .reservoirs
                .iter()
                .enumerate()
                .map(|(r, v)| vec![v.initial_storage; layout.node(r).grid.len()])
                .collect(),
            head: (0..nr + nj + s.boundaries.len())
                .map(|n| vec![0.; layout.node(n).dt.len()])
                .collect(),
            columns: vec![0.; routing.primary_columns],
            iterations: 0,
        };
        for (g, row) in controls.unit_flow.iter().enumerate() {
            let rates = layout.unit_flow(g).hold_row(row)?;
            states.columns[routing.columns.units[g].clone()].copy_from_slice(&rates);
        }
        for (j, b) in s.boundaries.iter().enumerate() {
            states.head[nr + nj + j].fill(b.head);
        }
        let mut previous: Vec<_> = s.reservoirs.iter().map(|r| r.initial_storage).collect();
        for &group in &layout.components.order {
            let domain = StepDomain::local(self, layout, routing, group);
            if domain.reservoirs.is_empty()
                && domain.junctions.is_empty()
                && domain.tunnels.is_empty()
                && domain.outlets.is_empty()
                && domain.pumps.is_empty()
            {
                continue;
            }
            let mut reference = None;
            for (t, &dt) in domain.mesh.dt.iter().enumerate() {
                deadline.check()?;
                let state = hydraulic_step_in_domain(
                    self,
                    controls,
                    &domain,
                    t,
                    &previous,
                    3600. * dt,
                    &states.columns,
                    reference.as_ref(),
                )
                .map_err(|error| match error {
                    Error::Numerical(message) if !domain.reservoirs.is_empty() => {
                        Error::HydraulicStep {
                            component: group,
                            start: domain.mesh.grid[t],
                            end: domain.mesh.grid[t + 1],
                            message,
                        }
                    }
                    other => other,
                })?;
                for &r in &domain.reservoirs {
                    previous[r] = state.storage[r];
                    states.storage[r][t + 1] = state.storage[r];
                    states.head[r][t] = state.head[r];
                }
                for &j in &domain.junctions {
                    states.head[nr + j][t] = state.head[nr + j];
                }
                for &g in &domain.pumps {
                    states.columns[routing.columns.units[g].start + t] = state.unit_flow[g];
                }
                for &e in &domain.tunnels {
                    states.columns[routing.columns.tunnels[e].start + t] = state.tunnel_flow[e];
                }
                for &o in &domain.outlets {
                    states.columns[routing.columns.outlets[o].start + t] =
                        state.river_withdrawal[o];
                }
                states.iterations += state.iterations;
                reference = Some(state);
            }
        }
        Ok(states)
    }
}
