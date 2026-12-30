//! Implicit hydraulic time steps and stationary pressure systems.
//!
//! Adjustable machine flows and gate openings are controls. Storage, pressure
//! junction heads, tunnel flows, reservoir outlets and fixed-speed pump flows
//! follow from conservation and the constitutive laws. No operating bound is
//! imposed by clipping a physical state.

pub(crate) mod gate;
pub(crate) mod head_limits;
pub(crate) mod machine;
pub(crate) mod passage;
pub(crate) mod physics;
pub(crate) mod turbine;

use crate::numerics::accuracy::{EQUATION, HEAD, LINEAR};
use crate::{
    Controls, Error, PreparedProblem, Schedule,
    deadline::Deadline,
    model::{Node, time_layout::HydraulicLayout},
    numerics::time_grid::{TimeDiscretization, map_rows},
    river::{Routing, TransferEquation},
};
use nalgebra::{Const, DMatrix, DVector, U1};
use num_dual::{DualNum, DualSVec64};
use passage::TunnelLaw;

/// Interval heads integrated over the represented storage paths.
pub(crate) fn hydraulic_heads(
    case: &crate::ScheduleCase,
    operating: &crate::operation::data::OperatingData,
    routing: &Routing,
    layout: &HydraulicLayout,
    storage: &[Vec<f64>],
    columns: &[f64],
    junction_head: &[Vec<f64>],
) -> Vec<Vec<f64>> {
    let nodes = case.system.nodes();
    let heads = |node| match node {
        Node::Reservoir(r) => {
            let level = &case.system.reservoirs[r].level;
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
                        .map(|(a, b, weight)| weight * level.trial_mean_level(volume(a), volume(b)))
                        .sum()
                })
                .collect()
        }
        Node::Junction(j) => junction_head[j].clone(),
        Node::Boundary(b) => {
            let cells = layout.node(nodes.boundary(b)).interval.iter();
            cells.map(|&j| operating.boundaries[b][j]).collect()
        }
    };
    nodes.iter().map(heads).collect()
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
            head: vec![D::from(0.); p.data.topology.nodes.len()],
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
    /// Rivers that take water from a reservoir of the group.
    rivers: Vec<usize>,
    pumps: Vec<usize>,
}

impl<'a> StepDomain<'a> {
    fn new(p: &'a PreparedProblem<'_>, group: usize) -> Self {
        let (layout, routing) = (&p.layout, &p.routing);
        let s = &p.case().system;
        let topology = &p.data.topology;
        let inside = |n: usize| layout.components.group([n]) == group;
        let reservoirs = (0..s.reservoirs.len()).filter(|&r| inside(r)).collect();
        let junctions = (0..topology.junctions.len())
            .filter(|&j| inside(topology.nodes.junction(j)))
            .collect();
        let tunnels = (0..topology.tunnels.len())
            .filter(|&e| layout.components.group(topology.tunnels[e].nodes()) == group)
            .collect();
        let rivers = (0..s.rivers.len())
            .filter(|&r| topology.rivers[r].source.is_some_and(inside))
            .collect();
        let pumps = (0..s.units.len())
            .filter(|&g| s.units[g].pump_characteristic.is_some())
            .filter(|&g| layout.components.group(topology.plant_of(g).ends) == group)
            .collect();
        Self {
            mesh: layout.group_mesh(group),
            routing,
            reservoirs,
            junctions,
            tunnels,
            rivers,
            pumps,
        }
    }
}

/// Time over which a step changes the storage.
#[derive(Clone, Copy)]
struct Elapsed<'a> {
    seconds: f64,
    /// Discharges by column of the routing equations. Those the step solves for
    /// are ignored.
    columns: &'a [f64],
}

/// Data and coordinate scaling for one hydraulic step.
struct HydraulicStep<'a, 'b> {
    p: &'a PreparedProblem<'b>,
    controls: &'a Controls,
    domain: &'a StepDomain<'a>,
    interval: usize,
    previous: &'a [f64],
    at: Offsets,
    /// None in the stationary problem, which holds the storage.
    balance: Option<StorageBalance<'a>>,
    /// Rivers whose withdrawals enter the balance.
    rivers: &'a [usize],
    pumps: Vec<usize>,
    /// Law of each tunnel in the domain, or none if it is closed.
    laws: Vec<Option<TunnelLaw<'a>>>,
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

/// How the storage of the reservoirs changes during a step.
struct StorageBalance<'a> {
    seconds: f64,
    transfers: Vec<(Option<&'a crate::river::transport::ReleaseFraction>, Affine)>,
    net: Vec<Affine>,
    path: Vec<Vec<(f64, Affine)>>,
}

impl<'a> StorageBalance<'a> {
    fn new(
        domain: &'a StepDomain<'_>,
        interval: usize,
        elapsed: Elapsed<'_>,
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
                elapsed.columns,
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
            seconds: elapsed.seconds,
            transfers,
            net,
            path,
        }
    }
}

/// A transfer of the step: its value if it depends on no unknown discharge,
/// otherwise its position after the unknowns.
#[derive(Clone, Copy)]
enum Transfer {
    Known(f64),
    Unknown(usize),
}

/// Substitute fixed columns and retain the nonlinear transport chain in
/// topological order. The unknowns are sorted by column. A transfer with no live inputs is evaluated just once.
fn restrict_flow<'a>(
    form: &crate::numerics::LinearForm,
    routing: &'a crate::river::Routing,
    primary: &[f64],
    unknowns: &[(usize, usize, f64)],
    dimension: usize,
    resolved: &mut std::collections::BTreeMap<usize, Transfer>,
    transfers: &mut Vec<(Option<&'a crate::river::transport::ReleaseFraction>, Affine)>,
) -> Affine {
    let mut local = Affine {
        constant: form.constant,
        ..Default::default()
    };
    for (&i, &a) in &form.coefficients {
        if i < routing.columns.len {
            if let Ok(k) = unknowns.binary_search_by_key(&i, |&(column, _, _)| column) {
                let (_, j, scale) = unknowns[k];
                local.coefficients.push((j, a * scale));
            } else {
                local.constant += a * primary[i];
            }
        } else {
            let transfer = if let Some(&known) = resolved.get(&i) {
                known
            } else {
                let (flow, fraction) = match &routing.transfers[i - routing.columns.len] {
                    TransferEquation::Linear { flow } => (flow, None),
                    TransferEquation::Fraction { flow, fraction, .. } => (flow, Some(&**fraction)),
                };
                let q = restrict_flow(
                    flow, routing, primary, unknowns, dimension, resolved, transfers,
                );
                let transfer = if q.coefficients.is_empty() {
                    Transfer::Known(fraction.map_or(q.constant, |f| f.data(q.constant).value))
                } else {
                    transfers.push((fraction, q));
                    Transfer::Unknown(dimension + transfers.len() - 1)
                };
                resolved.insert(i, transfer);
                transfer
            };
            match transfer {
                Transfer::Known(value) => local.constant += a * value,
                Transfer::Unknown(j) => local.coefficients.push((j, a)),
            }
        }
    }
    local
}

/// Position of the first unknown of each kind. The volumes come first.
#[derive(Clone, Copy)]
struct Offsets {
    heads: usize,
    tunnels: usize,
    rivers: usize,
    pumps: usize,
}

impl Offsets {
    fn new(volumes: &[usize], domain: &StepDomain<'_>, rivers: &[usize]) -> Self {
        let heads = volumes.len();
        let tunnels = heads + domain.junctions.len();
        let withdrawals = tunnels + domain.tunnels.len();
        Self {
            heads,
            tunnels,
            rivers: withdrawals,
            pumps: withdrawals + rivers.len(),
        }
    }
}

impl HydraulicStep<'_, '_> {
    fn residual<D: DualNum<Primitive = f64> + Copy>(
        &self,
        x: &[D],
        w: &mut Workspace<D>,
        f: &mut [D],
    ) {
        let p = self.p;
        let domain = self.domain;
        let (s, topology) = (&p.case().system, &p.data.topology);
        let nodes = topology.nodes;
        let at = self.at;
        let t = self.interval;
        let j = domain.mesh.interval[t];
        for (g, q) in w.flow.iter_mut().enumerate() {
            *q = D::from(self.controls.unit_flow[g][j]);
        }
        for (k, &g) in self.pumps.iter().enumerate() {
            w.flow[g] = x[at.pumps + k] * self.scales[at.pumps + k];
        }
        w.transfers.clear();
        for (fraction, flow) in self.balance.iter().flat_map(|b| &b.transfers) {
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
            w.head[r] = if let Some(balance) = &self.balance {
                let after = x[i] * self.scales[i] + reservoir.storage.min;
                let path = &balance.path[i];
                let mut mean = D::from(0.);
                for (left, right, weight) in domain.routing.head_rules[r][t].terms(path) {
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
                mean
            } else {
                // The coincident-endpoint mean has the level's full derivative.
                D::from(reservoir.level.trial_level(self.previous[r]))
            };
        }
        for (i, &j) in domain.junctions.iter().enumerate() {
            w.head[nodes.junction(j)] = x[at.heads + i] * self.scales[at.heads + i];
        }
        for (b, heads) in p.data.operating.boundaries.iter().enumerate() {
            w.head[nodes.boundary(b)] = D::from(heads[j]);
        }
        // Water entering a node through units and tunnels, besides `inflow`.
        let net_flow = |node: usize, inflow: f64| {
            let mut net = D::from(inflow);
            for &(g, sign) in &topology.unit_incidence[node] {
                net += w.flow[g] * sign;
            }
            for &(e, sign) in &topology.tunnel_incidence[node] {
                let i = at.tunnels
                    + domain
                        .tunnels
                        .binary_search(&e)
                        .expect("connected tunnel belongs to the pressure block");
                net += x[i] * (sign * self.scales[i]);
            }
            net
        };
        if let Some(balance) = &self.balance {
            for (i, &r) in domain.reservoirs.iter().enumerate() {
                let net = net_flow(r, p.data.operating.reservoirs[r].inflow[j])
                    + balance.net[i].value(x, &w.transfers);
                let change = x[i] * self.scales[i] + s.reservoirs[r].storage.min - self.previous[r];
                f[i] = (change / balance.seconds - net) / self.rows[i];
            }
        }
        for (i, &j) in (at.heads..).zip(&domain.junctions) {
            f[i] = -net_flow(nodes.junction(j), 0.) / self.rows[i];
        }
        for k in 0..domain.tunnels.len() {
            let q = x[at.tunnels + k] * self.scales[at.tunnels + k];
            f[at.tunnels + k] = if let Some(law) = &self.laws[k] {
                law.residual(|n| w.head[n], q) / self.rows[at.tunnels + k]
            } else {
                q / self.rows[at.tunnels + k]
            };
        }
        for (k, &r) in self.rivers.iter().enumerate() {
            let rate = self.controls.river_withdrawal[r][j];
            let i = at.rivers + k;
            f[i] = (x[i] * self.scales[i] - rate) / self.rows[i];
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
            f[at.pumps + k] = (w.flow[g] - expected) / self.rows[at.pumps + k];
        }
    }

    fn converged(&self, x: &[f64], f: &[f64], tolerance: f64) -> bool {
        f.iter().enumerate().all(|(i, r)| {
            let volume = self.balance.as_ref().zip(self.domain.reservoirs.get(i));
            let rounding = if let Some((balance, &r)) = volume {
                let v = x[i] * self.scales[i] + self.p.case().system.reservoirs[r].storage.min;
                let v = v.abs().max(self.previous[r].abs());
                2. * (v.next_up() - v) / balance.seconds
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
    let [a, b] = topology.plant_of(g).ends;
    let total = topology.plants[plant]
        .units
        .iter()
        .fold(D::from(0.), |v, &g| v + flow[g]);
    let outlet = topology.plants[plant].outlet_level(total, head[b]);
    (head[a] - outlet - flow[g] * flow[g] * unit.loss_factor) * unit.mode.power_sign()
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
    let topology = &p.data.topology;
    let j = mesh.interval[interval];
    let nodes = topology.nodes;
    let range = |n: usize| p.data.operating.junctions[n - nodes.junction(0)][j];
    let mut component: Vec<_> = (0..head.len()).collect();
    for (tunnel, opening) in topology.tunnels.iter().zip(&controls.tunnel_opening) {
        if opening[j] == 0. {
            continue;
        }
        let Some(link) = tunnel.link() else { continue };
        let [a, b] = link.ends.map(|n| component[n]);
        for root in &mut component {
            if *root == b {
                *root = a;
            }
        }
    }
    let mut anchored = vec![false; head.len()];
    for node in nodes.surfaces() {
        anchored[component[node]] = true;
    }
    for (g, on) in controls.commitment.iter().enumerate() {
        if !on[j] {
            continue;
        }
        let plant = topology.plant_of(g);
        let [a, b] = plant.ends.map(|n| component[n]);
        if a != b
            || plant
                .outlet
                .as_ref()
                .is_some_and(|o| o.depends_on_elevation())
        {
            anchored[a] = true;
            anchored[b] = true;
        }
    }
    for (tunnel, opening) in topology.tunnels.iter().zip(&controls.tunnel_opening) {
        if (tunnel.law(opening[j])).is_some_and(|law| law.depends_on_elevation()) {
            for n in tunnel.nodes() {
                anchored[component[n]] = true;
            }
        }
    }
    for (root, &is_anchored) in anchored.iter().enumerate() {
        if is_anchored {
            continue;
        }
        let joined: Vec<_> = (nodes.junctions())
            .filter(|&n| component[n] == root)
            .collect();
        let Some(&first) = joined.first() else {
            continue;
        };
        let lo = joined.iter().map(|&n| range(n).min - head[n]);
        let lo = lo.fold(f64::NEG_INFINITY, f64::max);
        let hi = joined.iter().map(|&n| range(n).max - head[n]);
        let hi = hi.fold(f64::INFINITY, f64::min);
        if lo > hi {
            continue;
        }
        let desired = controls
            .head_guess
            .as_ref()
            .map(|guess| guess.mean_head(first, mesh.grid[interval], mesh.grid[interval + 1]))
            .or_else(|| reference.map(|v| v.head[first]));
        let shift = desired.map_or(lo / 2. + hi / 2., |h| (h - head[first]).clamp(lo, hi));
        for n in joined {
            head[n] += shift;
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
        let topology = &p.data.topology;
        let junctions = topology.nodes.junctions();
        let domains = (0..p.layout.components.groups())
            .map(|group| {
                let mut domain = StepDomain::new(p, group);
                domain.mesh = &p.mesh;
                let (implicit, explicit_tunnels) = (domain.tunnels.iter())
                    .partition(|&&e| topology.tunnels[e].nodes().any(|n| junctions.contains(&n)));
                domain.tunnels = implicit;
                PressureDomain {
                    implicit: domain,
                    explicit_tunnels,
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
        let topology = &p.data.topology;
        let j = p.mesh.interval[interval];
        let mut state = HydraulicState {
            storage: storage.to_vec(),
            // A junction's head follows below, or stays zero in a system
            // that is not evaluated.
            head: (topology.nodes.iter())
                .map(|node| match node {
                    Node::Reservoir(r) => s.reservoirs[r].level.trial_level(storage[r]),
                    Node::Junction(_) => 0.,
                    Node::Boundary(b) => p.data.operating.boundaries[b][j],
                })
                .collect(),
            tunnel_flow: vec![0.; s.tunnels.len()],
            river_withdrawal: vec![0.; s.rivers.len()],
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
                let tunnel = &topology.tunnels[e];
                if let Some(law) = tunnel.law(controls.tunnel_opening[e][j]) {
                    // Invert the head loss without clipping capacity or
                    // direction; operating-limit residuals test those bounds.
                    state.tunnel_flow[e] = law.discharge(|n| state.head[n]);
                }
            }
            if domain.junctions.is_empty()
                && domain.pumps.iter().all(|&g| !controls.commitment[g][j])
            {
                continue;
            }
            let local =
                hydraulic_step_in_domain(p, controls, domain, interval, storage, None, reference)?;
            for n in domain.junctions.iter().map(|&j| topology.nodes.junction(j)) {
                state.head[n] = local.head[n];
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

/// The state over an elapsed time, or the stationary pressures at the previous
/// storage.
fn hydraulic_step_in_domain(
    p: &PreparedProblem<'_>,
    controls: &Controls,
    domain: &StepDomain<'_>,
    interval: usize,
    previous: &[f64],
    elapsed: Option<Elapsed<'_>>,
    reference: Option<&HydraulicState>,
) -> Result<HydraulicState, Error> {
    let s = &p.case().system;
    let j = domain.mesh.interval[interval];
    let topology = &p.data.topology;
    let (volumes, rivers): (&[usize], &[usize]) = match elapsed {
        Some(_) => (&domain.reservoirs, &domain.rivers),
        None => (&[], &[]),
    };
    let at = Offsets::new(volumes, domain, rivers);
    let pumps: Vec<_> = domain
        .pumps
        .iter()
        .copied()
        .filter(|&g| controls.commitment[g][j])
        .collect();
    let nodes = topology.nodes;
    let junctions = &p.data.operating.junctions;
    let level = |r: usize| s.reservoirs[r].level.trial_level(previous[r]);
    let outside = |b: usize| p.data.operating.boundaries[b][j];
    let surfaces = (nodes.iter()).filter_map(|node| match node {
        Node::Reservoir(r) => Some(level(r)),
        Node::Junction(_) => None,
        Node::Boundary(b) => Some(outside(b)),
    });
    let mean = surfaces.sum::<f64>() / nodes.surfaces().count() as f64;
    let head = nodes.iter().map(|node| match node {
        Node::Reservoir(r) => level(r),
        // Bounds initialize the numerical guess; Newton still solves the
        // original equations and can reveal a bound violation.
        Node::Junction(i) => {
            let ranges = &junctions[i];
            controls
                .head_guess
                .as_ref()
                .map(|guess| {
                    guess.mean_head(
                        topology.nodes.junction(i),
                        domain.mesh.grid[interval],
                        domain.mesh.grid[interval + 1],
                    )
                })
                .or_else(|| reference.map(|v| v.head[topology.nodes.junction(i)]))
                .unwrap_or(mean)
                .clamp(ranges[j].min, ranges[j].max)
        }
        Node::Boundary(b) => outside(b),
    });
    let head: Vec<_> = head.collect();
    let laws: Vec<_> = domain
        .tunnels
        .iter()
        .map(|&e| topology.tunnels[e].law(controls.tunnel_opening[e][j]))
        .collect();
    let mut x = Vec::new();
    let mut scales = Vec::new();
    let mut rows = Vec::new();
    for &r in volumes {
        let v = &s.reservoirs[r];
        let scale = v.storage.max - v.storage.min;
        scales.push(scale);
        x.push((previous[r] - v.storage.min) / scale);
    }
    for &i in &domain.junctions {
        let range = junctions[i][j].max - junctions[i][j].min;
        let scale = if range > 0. { range } else { 1. };
        scales.push(scale);
        x.push(head[topology.nodes.junction(i)] / scale);
    }
    let junction_nodes = (domain.junctions.iter()).map(|&j| topology.nodes.junction(j));
    for node in volumes.iter().copied().chain(junction_nodes) {
        let scale = topology.unit_incidence[node]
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
        let tunnel = &topology.tunnels[e];
        let scale = s.tunnels[e].capacity.max(1.);
        let q = laws[k].as_ref().map_or(0., |law| {
            let dh = law.residual(|n| head[n], 0.);
            let physical = law.discharge(|n| head[n]);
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
        rows.push(match &laws[k] {
            None | Some(TunnelLaw::Fall(..)) => scale,
            Some(_) => HEAD,
        });
        if tunnel.river().is_some() {
            nonnegative.push(at.tunnels + k);
        }
    }
    for (k, &r) in rivers.iter().enumerate() {
        let scale = s.rivers[r].capacity.max(1.);
        let q = controls.river_withdrawal[r][j];
        x.push(q / scale);
        scales.push(scale);
        rows.push(scale);
        nonnegative.push(at.rivers + k);
    }
    for (k, &g) in pumps.iter().enumerate() {
        let scale = s.units[g].flow.max.max(1.);
        let q = reference.map_or(controls.unit_flow[g][j], |v| v.unit_flow[g]);
        x.push(q.max(0.) / scale);
        scales.push(scale);
        rows.push(scale);
        nonnegative.push(at.pumps + k);
    }
    let balance = elapsed.map(|elapsed| {
        let discharges = &domain.routing.columns;
        let pumps = pumps.iter().map(|&g| discharges.unit(g, interval));
        let tunnels = domain.tunnels.iter();
        let tunnels = tunnels.map(|&e| discharges.tunnel(e, interval));
        let rivers = rivers.iter();
        let rivers = rivers.map(|&r| discharges.withdrawal(r, interval));
        let mut unknowns: Vec<_> = (pumps.zip(at.pumps..))
            .chain(tunnels.zip(at.tunnels..))
            .chain(rivers.zip(at.rivers..))
            .map(|(column, index)| (column, index, scales[index]))
            .collect();
        unknowns.sort_unstable_by_key(|&(column, ..)| column);
        StorageBalance::new(domain, interval, elapsed, &unknowns, x.len())
    });
    let step = HydraulicStep {
        p,
        controls,
        domain,
        interval,
        previous,
        at,
        balance,
        rivers,
        pumps,
        laws,
        scales,
        rows,
        nonnegative,
    };
    let iterations = newton(&step, &mut x)?;
    let mut w = Workspace::new(p);
    step.residual(&x, &mut w, &mut vec![0.; x.len()]);
    pressure_references(p, controls, domain.mesh, interval, &mut w.head, reference);
    let mut storage = previous.to_vec();
    for (k, &r) in volumes.iter().enumerate() {
        storage[r] = s.reservoirs[r].storage.min + x[k] * step.scales[k];
    }
    let mut tunnel_flow = vec![0.; s.tunnels.len()];
    for (k, &e) in domain.tunnels.iter().enumerate() {
        tunnel_flow[e] = x[at.tunnels + k] * step.scales[at.tunnels + k];
    }
    let mut river_withdrawal = vec![0.; s.rivers.len()];
    for (k, &r) in rivers.iter().enumerate() {
        river_withdrawal[r] = x[at.rivers + k] * step.scales[at.rivers + k];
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

/// Physical states on their native time partitions, from which the rest of a
/// schedule follows. The flat discharges share the column axes of the
/// conservative routing equations.
pub(crate) struct HydraulicTrajectory {
    pub storage: Vec<Vec<f64>>,
    pub junction_head: Vec<Vec<f64>>,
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
            .map(|c| vec![0.; self.layout.group_mesh(c).dt.len()])
            .collect();
        // The finer replay holds releases by operating interval, where common
        // steps divide them.
        let mean = |row: &[f64], grid: &[f64], target: &TimeDiscretization| {
            TimeDiscretization::new(&self.case().grid, grid)?.project_rates(row, target)
        };
        let discharges = &self.routing.columns;
        let columns = discharges.values(
            &map_rows(&fine.unit_flow, |g, row| {
                mean(row, fine.time.unit_flow(g), self.layout.unit_flow(g))
            })?,
            &map_rows(&fine.tunnel_flow, |e, row| {
                mean(row, fine.time.tunnel(e), self.layout.tunnel(e))
            })?,
            &map_rows(&fine.river_withdrawal, |r, row| {
                let grid = fine.time.river_withdrawal(r);
                (self.layout.withdrawal(r)).map_or(Ok(vec![]), |mesh| mean(row, grid, mesh))
            })?,
        );
        let mut previous: Vec<_> = s.reservoirs.iter().map(|r| r.initial_storage).collect();
        let fine_grids = fine.time.steps().components;
        for (group, row) in defects.iter_mut().enumerate() {
            let domain = StepDomain::new(self, group);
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
                    Some(Elapsed {
                        seconds: dt * 3600.,
                        columns: &columns,
                    }),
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
                // The timing of water that enters a river matters, not only its
                // mean over the step.
                let course = |fine: &[f64], coarse: f64| -> f64 {
                    let cells = (a..b).map(|k| (fine[k] - coarse).abs() * mapping.dt[k]);
                    cells.sum::<f64>() * 3600. / accuracy.absolute_storage
                };
                for &e in &domain.tunnels {
                    let q = state.tunnel_flow[e];
                    d = d.max(if self.data.topology.tunnels[e].river().is_some() {
                        course(&fine.tunnel_flow[e], q)
                    } else {
                        let mean = columns[discharges.tunnel(e, t)];
                        (q - mean).abs() * dt * 3600. / accuracy.absolute_storage
                    });
                }
                for &g in &domain.pumps {
                    d = d.max(
                        (state.unit_flow[g] - columns[discharges.unit(g, t)]).abs() * dt * 3600.
                            / accuracy.absolute_storage,
                    );
                }
                for &r in &domain.rivers {
                    d = d.max(course(&fine.river_withdrawal[r], state.river_withdrawal[r]));
                }
                row[t] = d;
            }
        }
        Ok(defects)
    }

    /// Integrate each connected pressure system on its own cells. Directed
    /// river dependencies are solved upstream first; any river feedback has
    /// already been included in a shared implicit pressure system.
    pub(crate) fn integrate(
        &self,
        controls: &Controls,
        deadline: Deadline,
    ) -> Result<HydraulicTrajectory, Error> {
        controls.validate(self)?;
        let (layout, routing) = (&self.layout, &self.routing);
        let s = &self.case().system;
        let nodes = self.data.topology.nodes;
        let mut states = HydraulicTrajectory {
            storage: s
                .reservoirs
                .iter()
                .enumerate()
                .map(|(r, v)| vec![v.initial_storage; layout.node(r).grid.len()])
                .collect(),
            junction_head: (nodes.junctions())
                .map(|n| vec![0.; layout.node(n).dt.len()])
                .collect(),
            columns: vec![0.; routing.columns.len],
            iterations: 0,
        };
        for (g, row) in controls.unit_flow.iter().enumerate() {
            let rates = layout.unit_flow(g).hold_row(row)?;
            states.columns[routing.columns.units[g].clone()].copy_from_slice(&rates);
        }
        let mut previous: Vec<_> = s.reservoirs.iter().map(|r| r.initial_storage).collect();
        for &group in &layout.components.order {
            let domain = StepDomain::new(self, group);
            if domain.reservoirs.is_empty()
                && domain.junctions.is_empty()
                && domain.tunnels.is_empty()
                && domain.rivers.is_empty()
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
                    Some(Elapsed {
                        seconds: 3600. * dt,
                        columns: &states.columns,
                    }),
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
                }
                for &j in &domain.junctions {
                    states.junction_head[j][t] = state.head[nodes.junction(j)];
                }
                for &g in &domain.pumps {
                    states.columns[routing.columns.unit(g, t)] = state.unit_flow[g];
                }
                for &e in &domain.tunnels {
                    states.columns[routing.columns.tunnel(e, t)] = state.tunnel_flow[e];
                }
                for &r in &domain.rivers {
                    states.columns[routing.columns.withdrawal(r, t)] = state.river_withdrawal[r];
                }
                states.iterations += state.iterations;
                reference = Some(state);
            }
        }
        Ok(states)
    }
}
