//! Independent hydraulic reconstruction by damped Newton iteration.
//!
//! Adjustable machine flows and gate openings are controls. Storage, pressure
//! junction heads, tunnel flows, reservoir outlets and fixed-speed pump flows
//! follow from conservation and the constitutive laws. No operating bound is
//! imposed by clipping a physical state.

use crate::{Error, Schedule, SchedulingProblem, deadline::Deadline};
use nalgebra::{Const, DMatrix, DVector, U1};
use num_dual::{DualNum, DualSVec64};
use serde::{Deserialize, Serialize};

/// Initial interval-mean node heads, metres, on an explicit time grid.
/// Reservoir and boundary heads are calculated from their physical data.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HeadGuess {
    pub grid: Vec<f64>,
    pub head: Vec<Vec<f64>>,
}
impl HeadGuess {
    fn validate(&self, p: &SchedulingProblem<'_>) -> Result<(), Error> {
        crate::time_discretization::check_grid(&self.grid)?;
        let system = &p.case().system;
        let nodes = system.reservoirs.len() + system.junctions.len() + system.boundaries.len();
        if self.grid.first() != p.case().grid.first()
            || self.grid.last() != p.case().grid.last()
            || self.head.len() != nodes
            || self
                .head
                .iter()
                .any(|row| row.len() + 1 != self.grid.len() || row.iter().any(|h| !h.is_finite()))
        {
            return Err(Error::Input(
                "head guesses must span the horizon with finite node-by-interval values".into(),
            ));
        }
        Ok(())
    }
    fn mean_head(&self, node: usize, begin: f64, end: f64) -> f64 {
        let first = self.grid.partition_point(|&t| t <= begin).saturating_sub(1);
        (first..self.grid.len() - 1)
            .take_while(|&k| self.grid[k] < end)
            .map(|k| {
                self.head[node][k]
                    * ((self.grid[k + 1].min(end) - self.grid[k].max(begin)) / (end - begin))
            })
            .sum()
    }
}

/// Physical controls and numerical starting values, with objects as rows and
/// operating intervals as columns.
/// Adjustable unit discharge is in m³/s. For a running fixed-speed pump its
/// discharge entry is only an initial guess; the characteristic determines flow.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Controls {
    /// Optional time-dependent head guesses, metres; None uses the hydraulic
    /// initialization. Only junction entries are used. These choose a pressure
    /// solution when the equations leave it undetermined, and never replace a
    /// pressure or conservation equation.
    #[serde(default)]
    pub head_guess: Option<HeadGuess>,
    /// Reserved MW, held on the operating grid. Omit for zero allocations.
    #[serde(default)]
    pub reserve_capacity: Option<crate::ReserveCapacity>,
    pub commitment: Vec<Vec<bool>>,
    pub unit_flow: Vec<Vec<f64>>,
    pub river_opening: Vec<Vec<f64>>,
    pub tunnel_opening: Vec<Vec<f64>>,
}

impl Schedule {
    /// Copy physical controls and head guesses for independent reconstruction.
    /// The guesses preserve an optimized pressure allocation between machines
    /// when discharges alone do not determine the intermediate pressure.
    pub fn controls(&self) -> Result<Controls, Error> {
        let mesh =
            crate::time_discretization::TimeDiscretization::new(&self.operating_grid, &self.grid)?;
        let held = |values: &[Vec<f64>]| -> Result<Vec<Vec<f64>>, Error> {
            if values
                .iter()
                .any(|row| row.len() != mesh.dt.len() || row.iter().any(|x| !x.is_finite()))
            {
                return Err(Error::Input(
                    "gate values must match hydraulic cells and be finite".into(),
                ));
            }
            let original: Vec<_> = values
                .iter()
                .map(|row| mesh.cells.iter().map(|cells| row[cells.start]).collect())
                .collect();
            if mesh.hold(&original)? != values {
                return Err(Error::Input(
                    "gate settings must be held over their operating intervals".into(),
                ));
            }
            Ok(original)
        };
        if self.commitment.len() != self.unit_flow.len()
            || self.commitment.iter().any(|row| row.len() != mesh.dt.len())
        {
            return Err(Error::Input(
                "unit controls must match hydraulic cells".into(),
            ));
        }
        let commitment: Vec<_> = self
            .commitment
            .iter()
            .map(|row| mesh.cells.iter().map(|cells| row[cells.start]).collect())
            .collect();
        if mesh.hold(&commitment)? != self.commitment {
            return Err(Error::Input(
                "unit states must be held over their operating intervals".into(),
            ));
        }
        Ok(Controls {
            reserve_capacity: self.reserves.as_ref().map(|r| r.capacity.clone()),
            head_guess: Some(HeadGuess {
                grid: self.grid.clone(),
                head: self.head.clone(),
            }),
            commitment,
            unit_flow: mesh.means(&self.unit_flow, 0.)?,
            river_opening: held(&self.river_opening)?,
            tunnel_opening: held(&self.tunnel_opening)?,
        })
    }
}

impl Controls {
    /// Hold existing decisions and reserve offers on a finer operating grid.
    pub fn on_grid(&self, original: &[f64], refined: &[f64]) -> Result<Self, Error> {
        let mesh = crate::time_discretization::TimeDiscretization::new(original, refined)?;
        let mut controls = Self {
            head_guess: self.head_guess.clone(),
            reserve_capacity: self.reserve_capacity.clone(),
            commitment: mesh.hold(&self.commitment)?,
            unit_flow: mesh.hold(&self.unit_flow)?,
            river_opening: mesh.hold(&self.river_opening)?,
            tunnel_opening: mesh.hold(&self.tunnel_opening)?,
        };
        if let Some(capacity) = &mut controls.reserve_capacity {
            for group in capacity.up.iter_mut().chain(&mut capacity.down) {
                *group = mesh.hold(group)?;
            }
        }
        Ok(controls)
    }

    fn validate(&self, p: &SchedulingProblem<'_>) -> Result<(), Error> {
        let s = &p.case().system;
        let nt = p.case().prices.len();
        if self.commitment.len() != s.units.len()
            || self.commitment.iter().any(|r| r.len() != nt)
            || [
                (&self.unit_flow, s.units.len()),
                (&self.river_opening, s.rivers.len()),
                (&self.tunnel_opening, s.tunnels.len()),
            ]
            .iter()
            .any(|(a, n)| {
                a.len() != *n
                    || a.iter()
                        .any(|r| r.len() != nt || r.iter().any(|x| !x.is_finite()))
            })
        {
            return Err(Error::Input(
                "control arrays must have the case's object and interval axes and finite values"
                    .into(),
            ));
        }
        if let Some(guess) = &self.head_guess {
            guess.validate(p)?;
        }
        for (g, row) in self.unit_flow.iter().enumerate() {
            for (t, &q) in row.iter().enumerate() {
                if q < 0. || (!self.commitment[g][t] && q != 0.) {
                    return Err(Error::Input(
                        "unit discharges must be nonnegative and zero when stopped".into(),
                    ));
                }
            }
        }
        if self
            .river_opening
            .iter()
            .flatten()
            .any(|a| !(0. ..=1.).contains(a))
        {
            return Err(Error::Input("river gate openings must be in [0,1]".into()));
        }
        for (e, row) in self.tunnel_opening.iter().enumerate() {
            for (t, a) in row.iter().enumerate() {
                if !p.operating.tunnels[e][t]
                    .positions
                    .iter()
                    .any(|v| v.opening == *a)
                {
                    return Err(Error::Input(
                        "tunnel opening is not an allowed position in this interval".into(),
                    ));
                }
            }
        }
        Ok(())
    }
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
    fn new(p: &SchedulingProblem<'_>) -> Self {
        Self {
            head: vec![D::from(0.); p.topology.incidence.len() + p.case().system.boundaries.len()],
            flow: vec![D::from(0.); p.case().system.units.len()],
            transfers: Vec::new(),
        }
    }
}

/// Data and coordinate scaling for one hydraulic step. A zero duration solves
/// the stationary pressure problem at prescribed storage, without a water step.
struct HydraulicStep<'a, 'b> {
    p: &'a SchedulingProblem<'b>,
    controls: &'a Controls,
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
    transfers: Vec<(&'a crate::river_transport::ReleaseFraction, Affine)>,
    net: Vec<Affine>,
    path: Vec<Vec<(f64, Affine)>>,
}

impl<'a> StepRouting<'a> {
    fn new(
        p: &'a SchedulingProblem<'_>,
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
                &p.routing,
                primary,
                unknowns,
                dimension,
                &mut transfer,
                &mut transfers,
            )
        };
        let net = p
            .routing
            .reservoir_net
            .iter()
            .map(|row| restrict(&row[interval]))
            .collect();
        let path = p
            .routing
            .storage_shape
            .iter()
            .map(|row| {
                row[interval]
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
    form: &crate::river::LinearForm,
    routing: &'a crate::river::Routing,
    primary: &[f64],
    unknowns: &[(usize, usize, f64)],
    dimension: usize,
    resolved: &mut std::collections::BTreeMap<usize, (usize, f64)>,
    transfers: &mut Vec<(&'a crate::river_transport::ReleaseFraction, Affine)>,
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
                let transfer = &routing.transfers[i - routing.primary_columns];
                let q = restrict_flow(
                    &transfer.flow,
                    routing,
                    primary,
                    unknowns,
                    dimension,
                    resolved,
                    transfers,
                );
                let column = if q.coefficients.is_empty() {
                    (usize::MAX, transfer.fraction.data(q.constant).value)
                } else {
                    let j = dimension + transfers.len();
                    transfers.push((&*transfer.fraction, q));
                    (j, 0.)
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
            self.previous.len()
        }
    }
    fn residual<D: DualNum<Primitive = f64> + Copy>(
        &self,
        x: &[D],
        w: &mut Workspace<D>,
        f: &mut [D],
    ) {
        let p = self.p;
        let (s, topology, routing) = (&p.case().system, &p.topology, &p.routing);
        let (nr, nj) = (s.reservoirs.len(), s.junctions.len());
        let nv = self.storage_count();
        let tunnel = nv + nj;
        let outlet = tunnel + s.tunnels.len();
        let pump = outlet + routing.outlets.len();
        let t = self.interval;
        let j = p.mesh.interval[t];
        for (g, q) in w.flow.iter_mut().enumerate() {
            *q = D::from(self.controls.unit_flow[g][j]);
        }
        for (k, &g) in self.pumps.iter().enumerate() {
            w.flow[g] = x[pump + k] * self.scales[pump + k];
        }
        w.transfers.clear();
        for (fraction, flow) in &self.routing.transfers {
            let q = flow.value(x, &w.transfers);
            let d = fraction.data(q.re());
            w.transfers.push((q - q.re()) * d.gradient[0] + d.value);
        }
        for (r, reservoir) in s.reservoirs.iter().enumerate() {
            if nv == 0 {
                // The coincident-endpoint mean has the level's full derivative.
                w.head[r] = D::from(reservoir.level.trial_level(self.previous[r]));
            } else {
                let after = x[r] * self.scales[r] + reservoir.storage.min;
                let path = &self.routing.path[r];
                let mut mean = D::from(0.);
                for vertices in path.windows(2) {
                    let volume = |(fraction, correction): &(f64, Affine)| {
                        after * *fraction
                            + self.previous[r] * (1. - fraction)
                            + correction.value(x, &w.transfers)
                    };
                    let a = volume(&vertices[0]);
                    let b = volume(&vertices[1]);
                    let d = reservoir.level.mean_data(a.re(), b.re());
                    let h = (a - a.re()) * d.gradient[0] + (b - b.re()) * d.gradient[1] + d.value;
                    mean += h * (vertices[1].0 - vertices[0].0);
                }
                w.head[r] = mean;
            }
        }
        for j in 0..nj {
            w.head[nr + j] = x[nv + j] * self.scales[nv + j];
        }
        for (j, b) in s.boundaries.iter().enumerate() {
            w.head[nr + nj + j] = D::from(b.head);
        }
        for node in 0..nr + nj {
            if nv == 0 && node < nr {
                continue;
            }
            let mut net = D::from(if node < nr {
                p.operating.reservoirs[node].inflow[j]
            } else {
                0.
            });
            for &(g, sign) in &topology.incidence[node] {
                net += w.flow[g] * sign;
            }
            for &(e, sign) in &topology.tunnel_incidence[node] {
                net += x[tunnel + e] * (sign * self.scales[tunnel + e]);
            }
            let row = if node < nr { node } else { nv + node - nr };
            if node < nr {
                net += self.routing.net[node].value(x, &w.transfers);
                let change = x[node] * self.scales[node] + s.reservoirs[node].storage.min
                    - self.previous[node];
                f[row] = (change / self.duration - net) / self.rows[row];
            } else {
                f[row] = -net / self.rows[row];
            }
        }
        for (e, &(a, b)) in topology.tunnel_nodes.iter().enumerate() {
            let q = x[tunnel + e] * self.scales[tunnel + e];
            f[tunnel + e] = if let Some(r) = self.resistance[e] {
                (w.head[a] - w.head[b] - q * q.abs() * r) / self.rows[tunnel + e]
            } else {
                q / self.rows[tunnel + e]
            };
        }
        for (k, &e) in routing.outlets.iter().enumerate() {
            let river = &s.rivers[e];
            let source = s
                .reservoirs
                .iter()
                .position(|r| r.name == river.source)
                .unwrap();
            let h = w.head[source];
            let g = self.controls.river_opening[e][j];
            let rate = match &river.law {
                crate::RiverLaw::Controlled => {
                    D::from(g * (p.operating.river_capacity[e][j] - p.operating.river_inflow[e][j]))
                }
                crate::RiverLaw::Level { curve } => crate::machine::table_value(curve, h) * g,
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
                let v = x[i] * self.scales[i] + self.p.case().system.reservoirs[i].storage.min;
                let v = v.abs().max(self.previous[i].abs());
                2. * (v.next_up() - v) / self.duration
            } else {
                0.
            };
            r.is_finite() && (r * self.rows[i]).abs() <= tolerance + rounding
        })
    }
}

pub(crate) fn machine_head<D: DualNum<Primitive = f64> + Copy>(
    p: &SchedulingProblem<'_>,
    g: usize,
    head: &[D],
    flow: &[D],
) -> D {
    let topology = &p.topology;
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
    let tail = spec
        .tailwater_curve
        .as_ref()
        .map_or(D::from(0.), |c| crate::machine::table_value(c, total));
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
        if step.converged(x, &f, 1e-8) {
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
            .ok_or_else(|| Error::Solver("singular hydraulic Jacobian".into()))?;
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
            if next.is_finite() && (next < merit || step.converged(&trial, &trial_f, 1e-8)) {
                x.copy_from_slice(&trial);
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted || iteration == 100 {
            break;
        }
    }
    step.residual(x, &mut w, &mut f);
    let residual = f
        .iter()
        .zip(&step.rows)
        .map(|(f, scale)| (f * scale).abs())
        .fold(0., f64::max);
    Err(Error::Solver(format!(
        "hydraulic reconstruction did not converge in interval {} (maximum equation residual {residual})",
        step.interval
    )))
}

/// A passive pressure component without a fixed-head node admits one constant
/// head shift. Choose that reference within the intersection of absolute head
/// bounds. No head difference, water equation or machine work is changed.
fn pressure_references(
    p: &SchedulingProblem<'_>,
    controls: &Controls,
    interval: usize,
    head: &mut [f64],
    reference: Option<&HydraulicState>,
) {
    let s = &p.case().system;
    let j = p.mesh.interval[interval];
    let nr = s.reservoirs.len();
    let nj = s.junctions.len();
    let mut component: Vec<_> = (0..head.len()).collect();
    for (e, &(a, b)) in p.topology.tunnel_nodes.iter().enumerate() {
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
    for (g, &(a, b)) in p.topology.unit_nodes.iter().enumerate() {
        if !controls.commitment[g][j] {
            continue;
        }
        let plant = &s.plants[p.topology.unit_plants[g]];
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
            .map(|guess| guess.mean_head(first, p.mesh.grid[interval], p.mesh.grid[interval + 1]))
            .or_else(|| reference.map(|v| v.head[first]));
        let shift = desired.map_or(lo / 2. + hi / 2., |h| (h - head[first]).clamp(lo, hi));
        for j in nodes {
            head[j] += shift;
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn hydraulic_step(
    p: &SchedulingProblem<'_>,
    controls: &Controls,
    interval: usize,
    previous: &[f64],
    duration: f64,
    columns: &[f64],
    reference: Option<&HydraulicState>,
) -> Result<HydraulicState, Error> {
    let s = &p.case().system;
    let j = p.mesh.interval[interval];
    let topology = &p.topology;
    let nr = if duration == 0. {
        0
    } else {
        s.reservoirs.len()
    };
    let nj = s.junctions.len();
    let ne = s.tunnels.len();
    let pumps: Vec<_> = s
        .units
        .iter()
        .enumerate()
        .filter_map(|(g, u)| {
            (u.pump_characteristic.is_some() && controls.commitment[g][j]).then_some(g)
        })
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
                        p.mesh.grid[interval],
                        p.mesh.grid[interval + 1],
                    )
                })
                .or_else(|| reference.map(|v| v.head[s.reservoirs.len() + j]))
                .unwrap_or(mean)
                .clamp(junction.head.min, junction.head.max)
        }))
        .chain(s.boundaries.iter().map(|b| b.head))
        .collect();
    let resistance: Vec<_> = p
        .operating
        .tunnels
        .iter()
        .enumerate()
        .map(|(e, row)| {
            let a = controls.tunnel_opening[e][j];
            (a > 0.).then(|| {
                row[j]
                    .positions
                    .iter()
                    .find(|v| v.opening == a)
                    .unwrap()
                    .resistance
            })
        })
        .collect();
    let mut x = Vec::new();
    let mut scales = Vec::new();
    let mut rows = Vec::new();
    for (r, v) in s.reservoirs.iter().enumerate().take(nr) {
        let scale = v.storage.max - v.storage.min;
        scales.push(scale);
        x.push((previous[r] - v.storage.min) / scale);
    }
    for j in 0..nj {
        scales.push(100.);
        x.push(head[s.reservoirs.len() + j] / 100.);
    }
    for node in (0..nr).chain(s.reservoirs.len()..s.reservoirs.len() + nj) {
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
    for (e, &(a, b)) in topology.tunnel_nodes.iter().enumerate() {
        let scale = s.tunnels[e].capacity.max(1.);
        let q = resistance[e].map_or(0., |r| {
            let dh = head[a] - head[b];
            let physical = dh.signum() * (dh.abs() / r).sqrt();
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
        rows.push(if resistance[e].is_some() { 100. } else { scale });
        if topology.tunnel_outfalls[e].is_some() {
            nonnegative.push(nr + nj + e);
        }
    }
    for (k, &e) in p.routing.outlets.iter().enumerate() {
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
                p.operating.river_capacity[e][j],
                p.operating.river_inflow[e][j],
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
        nonnegative.push(nr + nj + ne + p.routing.outlets.len() + k);
    }
    let nt = p.mesh.dt.len();
    let outlet = nr + nj + ne;
    let pump = outlet + p.routing.outlets.len();
    let unknowns: Vec<_> = pumps
        .iter()
        .enumerate()
        .map(|(k, &g)| (g, pump + k))
        .chain((0..ne).map(|e| (s.units.len() + e, nr + nj + e)))
        .chain((0..p.routing.outlets.len()).map(|k| (s.units.len() + ne + k, outlet + k)))
        .map(|(column, index)| (column * nt + interval, index, scales[index]))
        .collect();
    let routing = if duration == 0. {
        StepRouting::default()
    } else {
        StepRouting::new(p, interval, columns, &unknowns, x.len())
    };
    let step = HydraulicStep {
        p,
        controls,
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
    pressure_references(p, controls, interval, &mut w.head, reference);
    Ok(HydraulicState {
        storage: if nr == 0 {
            previous.to_vec()
        } else {
            (0..nr)
                .map(|r| s.reservoirs[r].storage.min + x[r] * step.scales[r])
                .collect()
        },
        head: w.head,
        tunnel_flow: (0..ne)
            .map(|e| x[nr + nj + e] * step.scales[nr + nj + e])
            .collect(),
        river_withdrawal: (0..p.routing.outlets.len())
            .map(|k| x[nr + nj + ne + k] * step.scales[nr + nj + ne + k])
            .collect(),
        unit_flow: w.flow,
        iterations,
    })
}

impl SchedulingProblem<'_> {
    pub(crate) fn reconstruct_on_mesh(
        &self,
        controls: &Controls,
        grid: &[f64],
        transport_substeps: usize,
    ) -> Result<Schedule, Error> {
        self.reconstruct_on_mesh_before(controls, grid, transport_substeps, Deadline::default())
    }

    pub(crate) fn reconstruct_on_mesh_before(
        &self,
        controls: &Controls,
        grid: &[f64],
        transport_substeps: usize,
        deadline: Deadline,
    ) -> Result<Schedule, Error> {
        if self.mesh.grid == grid && self.routing.transport_substeps == transport_substeps {
            self.reconstruct_before(controls, deadline)
        } else {
            self.on_mesh_before(grid, transport_substeps, deadline)?
                .reconstruct_before(controls, deadline)
        }
    }

    /// Recover controls from a trajectory on this problem's mesh. Adjustable
    /// discharge is held, while fixed-speed pump discharge is a state.
    pub(crate) fn held_controls(
        &self,
        schedule: &Schedule,
        mesh: &crate::time_discretization::TimeDiscretization,
    ) -> Result<Controls, Error> {
        let controls = schedule.controls()?;
        if schedule.grid != mesh.grid
            || schedule.operating_grid != self.case().grid
            || schedule.unit_flow.len() != self.case().system.units.len()
        {
            return Err(Error::Input(
                "schedule and model time or unit axes differ".into(),
            ));
        }
        for (unit, row) in self.case().system.units.iter().zip(&schedule.unit_flow) {
            if unit.pump_characteristic.is_none()
                && mesh.cells.iter().any(|cells| {
                    let q = row[cells.start];
                    row[cells.clone()].iter().any(|v| *v != q)
                })
            {
                return Err(Error::Input(format!(
                    "{}: adjustable discharge must be held on each operating interval",
                    unit.name
                )));
            }
        }
        Ok(controls)
    }

    /// Reconstruct physical states from controls without an optimization solver.
    /// The returned validation reports operating violations; reconstruction does
    /// not clip storage, heads, capacities or controls to make a schedule feasible.
    pub fn reconstruct(&self, controls: &Controls) -> Result<Schedule, Error> {
        let deadline = Deadline::default();
        let mut schedule = self.reconstruct_before(controls, deadline)?;
        if self.routing.has_dispersion {
            let paths = self
                .routing
                .storage_paths(self.case(), &self.mesh, &schedule, deadline)?;
            let residual = self.storage_path_residual(&paths, &mut Vec::new());
            schedule.validation.operating_limits =
                schedule.validation.operating_limits.max(residual);
            schedule.validation.feasible &= residual <= 1e-7;
        }
        Ok(schedule)
    }

    pub(crate) fn reconstruct_before(
        &self,
        controls: &Controls,
        deadline: Deadline,
    ) -> Result<Schedule, Error> {
        deadline.check()?;
        controls.validate(self)?;
        let s = &self.case().system;
        let nt = self.mesh.dt.len();
        let mut schedule = Schedule {
            grid: self.mesh.grid.clone(),
            transport_substeps: self.routing.transport_substeps,
            operating_grid: self.case().grid.clone(),
            storage: s
                .reservoirs
                .iter()
                .map(|r| vec![r.initial_storage; nt + 1])
                .collect(),
            unit_flow: self.mesh.hold(&controls.unit_flow)?,
            tunnel_opening: self.mesh.hold(&controls.tunnel_opening)?,
            river_opening: self.mesh.hold(&controls.river_opening)?,
            commitment: self.mesh.hold(&controls.commitment)?,
            tunnel_flow: vec![vec![0.; nt]; s.tunnels.len()],
            river_withdrawal: vec![vec![0.; nt]; s.rivers.len()],
            gate_adjustment_cost: 0.,
            reserves: None,
            observed_flow: vec![],
            observed_volume: vec![],
            river_release: vec![],
            river_arrival_volume: vec![],
            river_storage: vec![],
            unit_power: vec![],
            unit_head: vec![],
            plant_flow: vec![],
            plant_power: vec![],
            head: vec![],
            soft_slacks: vec![],
            soft_penalty_cost: 0.,
            release_shortfall_volume: vec![],
            release_penalty_cost: 0.,
            objective: 0.,
            solver_status: None,
            iterations: 0,
            validation: Default::default(),
            time_error: None,
        };
        let mut columns: Vec<_> = schedule.unit_flow.iter().flatten().copied().collect();
        columns.resize(self.routing.primary_columns, 0.);
        let mut previous: Vec<_> = s.reservoirs.iter().map(|r| r.initial_storage).collect();
        let mut reference = None;
        let mut junctions = vec![vec![0.; nt]; s.junctions.len()];
        for t in 0..nt {
            deadline.check()?;
            let state = hydraulic_step(
                self,
                controls,
                t,
                &previous,
                3600. * self.mesh.dt[t],
                &columns,
                reference.as_ref(),
            )?;
            for (r, row) in schedule.storage.iter_mut().enumerate() {
                row[t + 1] = state.storage[r];
            }
            for (g, row) in schedule.unit_flow.iter_mut().enumerate() {
                row[t] = state.unit_flow[g];
                columns[g * nt + t] = row[t];
            }
            for (e, row) in schedule.tunnel_flow.iter_mut().enumerate() {
                row[t] = state.tunnel_flow[e];
                columns[(s.units.len() + e) * nt + t] = row[t];
            }
            for (k, &e) in self.routing.outlets.iter().enumerate() {
                schedule.river_withdrawal[e][t] = state.river_withdrawal[k];
                columns[(s.units.len() + s.tunnels.len() + k) * nt + t] = state.river_withdrawal[k];
            }
            for (j, row) in junctions.iter_mut().enumerate() {
                row[t] = state.head[s.reservoirs.len() + j];
            }
            schedule.iterations += state.iterations;
            previous.clone_from(&state.storage);
            reference = Some(state);
        }
        deadline.check()?;
        let mut physical = crate::trajectory::evaluate(
            self,
            schedule,
            junctions,
            controls.reserve_capacity.as_ref(),
            1e-7,
        )?;
        deadline.check()?;
        self.routing.complete_columns(&mut columns);
        let points = self
            .operating_points
            .with_level_crossings(self, &physical.storage, &columns);
        let excess = points.residual(self, &physical)?;
        physical.validation.operating_limits = physical.validation.operating_limits.max(excess);
        physical.validation.feasible &= excess <= 1e-7;
        deadline.check()?;
        Ok(physical)
    }
}
