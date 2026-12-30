//! Energy conserved through each pressure network, as rows of the linear master.
//!
//! Tunnels join reservoirs and junctions into pressure networks. Measure
//! heads above one datum `D` per network. A flow `Q` at head `h` carries the
//! energy flux `Q h` (m³/s · m). For a hydraulic step of duration `T`:
//!
//! ```text
//!   reservoir   Ψ(V) = ∫ (level(v) − D) dv   gives   dΨ/dt = h (inflow − outflow), so
//!               Σ leaving energy ≤ (Ψ(V[t]) − Ψ(V[t+1])) / T + arriving energy
//!   tunnel      delivered = entering − loss,   loss ≥ R |Q|³,
//!               Q = 0 unless a machine behind it runs, and then |Q| ≥ least flow
//!   passage     the same with its least loss, and planes around its
//!               discharge between two levels                  (passages.rs)
//!   junction    Σ drawn by units and leaving tunnels ≤ Σ delivered
//!   unit        x + y = q h_source,   y ≥ q (h_outlet − lowest outlet head)
//!               P ≤ α x + a q + c · on                              (surface.rs)
//! ```
//!
//! The generated power of all units on a network is thus limited by one
//! account of stored energy, inflow and friction, instead of by separate
//! head ranges in every step. The level increases with volume, so `Ψ` is
//! convex: tangents bound it below, and a chord over the reachable volumes
//! bounds it above. Products of a flow and a head use the planes through
//! the corners of their ranges (McCormick). A machine is off or draws at least
//! its least flow, and its state brings those planes closer. Every row holds
//! for all feasible schedules.
//!
//! The tangents to the loss and the unit planes are added where a solution
//! of the master violates the physical law (cuts.rs).

use super::{
    curves::upper_envelope,
    cuts::{EnergyRows, Store, TunnelStep, UnitRows, UnitStep},
    gates::{Branch, Gates, Position},
    hydraulics::Network,
    local::{Affine, Drop, HeadTerms, Level, Product, Side},
    passages::{End, PassageStep},
    relaxation::{storage_residual_bounds, tunnel_residual_bounds},
    surface::{PowerSurface, Reach},
};
use crate::hydraulics::physics::WATER_WEIGHT;
use crate::model::PreparedTunnel;
use crate::numerics::accuracy::{EQUATION, LINEAR, PHYSICAL};
use crate::{
    Bounds, Error, PreparedProblem, StorageCurve, UnitMode,
    numerics::LinearForm,
    optimization::{master::Master, nlp::linear_expression},
};
use oximo::{
    expr::{LinearTerms, extract_linear},
    prelude::*,
};
use std::{cell::RefCell, sync::Arc};

/// A head above the datum: linear upper and lower estimates and its range.
#[derive(Clone, Copy)]
struct Head<'m> {
    above: Expr<'m>,
    below: Expr<'m>,
    range: Bounds,
    /// Index of a curved level law and what is added to it.
    level: Option<(usize, f64)>,
}

fn highest_price(problem: &PreparedProblem<'_>) -> f64 {
    problem
        .data
        .operating
        .prices
        .iter()
        .copied()
        .fold(0., f64::max)
}

fn id(x: Expr<'_>) -> VarId {
    x.var_id().unwrap()
}

/// One more column, for a quantity that only some steps need.
pub(super) fn column<'m>(model: &'m Model, range: Bounds) -> Result<Expr<'m>, Error> {
    let next = model.num_variables();
    variable!(model, auxiliary[k in next..=next]);
    model.set_bounds(auxiliary[[next]], range.min, range.max)?;
    Ok(auxiliary[[next]].into())
}

/// Lines around `h_a − h_b = R Q |Q|` for one gate position. A position not
/// chosen carries no water and leaves the head difference free.
fn head_law<'m>(
    model: &'m Model,
    branch: &Branch<'m>,
    source: Head<'m>,
    target: Head<'m>,
    zero: Expr<'m>,
    scale: f64,
) {
    let chosen = branch
        .chosen
        .map_or(zero + 1., |w| model.variable_handle(w).into());
    let drop = Bounds::new(
        source.range.min - target.range.max,
        source.range.max - target.range.min,
    );
    let largest = branch.range.min.abs().max(branch.range.max.abs());
    for fraction in [0., 0.5, 1.] {
        let slope = 2. * branch.resistance_max * largest * fraction;
        let low = tunnel_residual_bounds(branch.range, branch.resistance, slope);
        let high = tunnel_residual_bounds(branch.range, branch.resistance_max, slope);
        let residual = Bounds::new(low.min.min(high.min), low.max.max(high.max));
        let line = branch.flow * (branch.flow_scale * slope);
        let bound = |law: f64, free: f64| chosen * (law - free) + free;
        let (most, least) = (source.above - target.below, source.below - target.above);
        constraint!(
            model,
            (most - line) / scale >= bound(residual.min, drop.min) / scale - EQUATION
        );
        constraint!(
            model,
            (least - line) / scale <= bound(residual.max, drop.max) / scale + EQUATION
        );
    }
}

/// Corner planes above `y ≤ q h`.
fn product_ceiling<'m>(
    model: &'m Model,
    y: impl Into<Expr<'m>>,
    q: Expr<'m>,
    flow: Bounds,
    h: Head<'m>,
    s: f64,
    law: usize,
) {
    let y = y.into();
    for (k, (corner, limit)) in [(h.range.min, flow.max), (h.range.max, flow.min)]
        .into_iter()
        .enumerate()
    {
        let head = if limit >= 0. { h.above } else { h.below };
        constraint!(
            model,
            name = format!("p{law}_{k}"),
            y / s <= (q * corner + (head - corner) * limit) / s
        );
    }
}

/// Corner planes below `y ≥ q h`.
fn product_floor<'m>(
    model: &'m Model,
    y: impl Into<Expr<'m>>,
    q: Expr<'m>,
    flow: Bounds,
    h: Head<'m>,
    s: f64,
    law: usize,
) {
    let y = y.into();
    for (k, (corner, limit)) in [(h.range.min, flow.min), (h.range.max, flow.max)]
        .into_iter()
        .enumerate()
    {
        let head = if limit >= 0. { h.below } else { h.above };
        constraint!(
            model,
            name = format!("p{law}_{k}"),
            y / s >= (q * corner + (head - corner) * limit) / s
        );
    }
}

/// Lines `(volume, level, slope)` above the level curve on a volume range:
/// the upper hull of a table, tangents to a concave parabola, else the chord.
pub(super) fn level_lines(curve: &StorageCurve, range: Bounds) -> Vec<(f64, f64, f64)> {
    let level = |v: f64| curve.trial_level(v);
    if range.max <= range.min {
        return vec![(range.min, level(range.min), 0.)];
    }
    if let StorageCurve::Polynomial {
        reference_volume,
        slope,
        curvature,
        ..
    } = curve
        && *curvature < 0.
    {
        return [0., 0.5, 1.]
            .map(|f| {
                let v = range.min + f * (range.max - range.min);
                (v, level(v), slope + 2. * curvature * (v - reference_volume))
            })
            .to_vec();
    }
    let knots = match curve {
        StorageCurve::Table(table) => table.coordinates(),
        StorageCurve::Polynomial { .. } => &[],
    };
    let inner = knots.iter().filter(|&&v| range.min < v && v < range.max);
    let volumes = [range.min].into_iter().chain(inner.copied());
    upper_envelope(volumes.chain([range.max]).map(|v| (v, level(v))))
        .windows(2)
        .map(|w| (w[0].0, w[0].1, (w[1].1 - w[0].1) / (w[1].0 - w[0].0)))
        .collect()
}

/// Largest slope of the level curve on a volume range.
fn steepest(curve: &StorageCurve, range: Bounds) -> f64 {
    match curve {
        StorageCurve::Polynomial {
            reference_volume,
            slope,
            curvature,
            ..
        } => [range.min, range.max]
            .map(|v| (slope + 2. * curvature * (v - reference_volume)).abs())
            .into_iter()
            .fold(0., f64::max),
        StorageCurve::Table(table) => table
            .coordinates()
            .windows(2)
            .zip(table.values().windows(2))
            .map(|(v, h)| ((h[1] - h[0]) / (v[1] - v[0])).abs())
            .fold(0., f64::max),
    }
}

/// Group nodes joined by tunnels. A tunnel that discharges into a river joins
/// nothing, because its water leaves the network there.
fn pressure_networks(problem: &PreparedProblem<'_>) -> Vec<usize> {
    let topology = &problem.data.topology;
    let mut group: Vec<usize> = (0..topology.nodes.len()).collect();
    for tunnel in &topology.tunnels {
        if let Some(link) = tunnel.receiving_link() {
            let [a, b] = link.ends.map(|n| group[n]);
            let (keep, drop) = (a.min(b), a.max(b));
            for g in &mut group {
                if *g == drop {
                    *g = keep;
                }
            }
        }
    }
    group
}

impl<'m> Network<'_, 'm> {
    /// Mean volume of reservoir `r` over step `t`, by the rule that also
    /// averages its level.
    pub(super) fn mean_volume(
        &self,
        problem: &PreparedProblem<'_>,
        r: usize,
        t: usize,
    ) -> Expr<'m> {
        let path = &problem.routing.storage_shape[r][t];
        let terms: Vec<_> = problem.routing.head_rules[r][t].terms(path).collect();
        self.path_mean(problem, r, t, &terms)
    }

    /// Mean volume over the parts of the volume path in `terms`, each with
    /// its end points and weight.
    fn path_mean(
        &self,
        problem: &PreparedProblem<'_>,
        r: usize,
        t: usize,
        terms: &[(usize, usize, f64)],
    ) -> Expr<'m> {
        let storage = problem.case().system.reservoirs[r].storage;
        let path = &problem.routing.storage_shape[r][t];
        let correction = |k: usize| linear_expression(&path[k].1, self.columns, self.zero);
        let whole: f64 = terms.iter().map(|&(_, _, weight)| weight).sum();
        terms
            .iter()
            .fold(self.zero + storage.min, |sum, &(left, right, weight)| {
                let f = (path[left].0 + path[right].0) / 2.;
                let straight = self.storage[r][t] * (1. - f) + self.storage[r][t + 1] * f;
                let curved = (correction(left) + correction(right)) / 2.;
                sum + (straight * (storage.max - storage.min) + curved) * (weight / whole)
            })
    }

    /// Add the rows of the module and return the laws to separate from.
    pub(super) fn conserve_energy(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        master: &Master<'m>,
        gates: &mut Gates<'m>,
        domains: &[Vec<Bounds>],
    ) -> Result<EnergyRows, Error> {
        let account = Account::new(self, problem, model, master, domains);
        let system = &problem.case().system;
        let topology = &problem.data.topology;
        let mesh = &problem.mesh;
        let (nu, nt) = (system.units.len(), mesh.dt.len());
        let ne = system.tunnels.len();
        let junctions = topology.nodes.junctions();

        variable!(model, unit_energy[g in 0..nu, t in 0..nt]);
        variable!(model, outlet_energy[g in 0..nu, t in 0..nt] >= 0.);
        variable!(model, tunnel_energy[e in 0..ne, t in 0..nt]);
        variable!(model, tunnel_loss[e in 0..ne, t in 0..nt] >= 0.);
        let (stored, stores) = account.stored_energy()?;
        let mut units: Vec<_> = (0..nu).map(|g| account.power_law(g)).collect();
        let mut tunnels = Vec::new();
        let mut passages = Vec::new();
        for (t, &j) in mesh.interval.iter().enumerate() {
            let mut step = account.step(t, j)?;
            for (g, rows) in units.iter_mut().enumerate() {
                let (x, y) = (unit_energy[[g, t]], outlet_energy[[g, t]]);
                account.draw(&mut step, g, x.into(), y.into(), rows)?;
            }
            for e in 0..ne {
                let (x, loss) = (tunnel_energy[[e, t]], tunnel_loss[[e, t]]);
                let branches = &mut gates.branches[e][t];
                passages.extend(account.passage(&step, e, branches, &gates.positions[e][j])?);
                tunnels.extend(account.convey(&mut step, e, x.into(), loss.into(), branches)?);
            }
            for g in 0..nu {
                account.deliver(&mut step, g);
            }
            for &junction in &step.leaving[junctions.clone()] {
                constraint!(model, junction / account.s <= 0.);
            }
            for (r, stored) in stored.iter().enumerate() {
                let arriving = account.arriving_energy(r, t)?;
                let released = (stored[t] - stored[t + 1]) / (3600. * mesh.dt[t]);
                constraint!(
                    model,
                    step.leaving[r] / account.s <= released + arriving / account.s
                );
            }
        }
        let mut stations: Vec<_> = topology.plants.iter().map(|p| p.units.clone()).collect();
        for members in &mut stations {
            members.retain(|&g| units[g].is_some());
        }
        stations.retain(|members| (2..=6).contains(&members.len()));
        Ok(EnergyRows {
            units,
            stations,
            tunnels,
            passages,
            stores,
            hours: mesh.dt.clone(),
            price: highest_price(problem),
            flow_scale: master.flow_scale,
            energy_scale: account.s,
            products: account.products.take(),
            drops: account.drops.take(),
            prices: (mesh.interval.iter())
                .map(|&j| problem.data.operating.prices[j].max(0.))
                .collect(),
        })
    }
}

/// The energy account of every pressure network. Energy columns are fluxes in
/// units of `s`.
struct Account<'a, 'm> {
    network: &'a Network<'a, 'm>,
    problem: &'a PreparedProblem<'a>,
    model: &'m Model,
    master: &'a Master<'m>,
    /// Reachable heads by hydraulic step and node.
    domains: &'a [Vec<Bounds>],
    /// Pressure network of each node.
    group: Vec<usize>,
    /// Datum of each node's network.
    datum: Vec<f64>,
    /// Units that take or give all water of each tunnel.
    behind: Vec<Option<Machines>>,
    s: f64,
    /// Every product of a flow and a head, for closer planes in the tree.
    products: RefCell<Vec<Product>>,
    drops: RefCell<Vec<Drop>>,
    levels: RefCell<Vec<Arc<Level>>>,
}

/// The account of one hydraulic step.
struct Step<'m> {
    t: usize,
    /// Operating interval.
    j: usize,
    /// Head of each node.
    head: Vec<Head<'m>>,
    /// Energy leaving each node less energy arriving through tunnels.
    leaving: Vec<Expr<'m>>,
}

impl<'a, 'm> Account<'a, 'm> {
    fn new(
        network: &'a Network<'a, 'm>,
        problem: &'a PreparedProblem<'a>,
        model: &'m Model,
        master: &'a Master<'m>,
        domains: &'a [Vec<Bounds>],
    ) -> Self {
        let group = pressure_networks(problem);
        let nodes = group.len();
        let lowest = |n: usize| domains.iter().map(move |row| row[n].min);
        // The datum is the lowest head of a node with its own supply.
        let mut datum = vec![f64::INFINITY; nodes];
        for n in problem.data.topology.nodes.surfaces() {
            datum[group[n]] = lowest(n).fold(datum[group[n]], f64::min);
        }
        for (n, datum) in datum.iter_mut().enumerate() {
            if !datum.is_finite() {
                *datum = lowest(n).fold(0., f64::min);
            }
        }
        Self {
            network,
            problem,
            model,
            master,
            domains,
            datum: group.iter().map(|&k| datum[k]).collect(),
            group,
            behind: (0..problem.case().system.tunnels.len())
                .map(|e| machines_behind(problem, e))
                .collect(),
            s: master.flow_scale * network.head_unit,
            products: RefCell::default(),
            drops: RefCell::default(),
            levels: RefCell::default(),
        }
    }

    fn is_junction(&self, node: usize) -> bool {
        let nodes = self.problem.data.topology.nodes;
        nodes.junctions().contains(&node)
    }

    fn step(&self, t: usize, j: usize) -> Result<Step<'m>, Error> {
        let nr = self.problem.case().system.reservoirs.len();
        let zero = self.network.zero;
        let head = |n: usize| -> Result<Head<'m>, Error> {
            if n < nr {
                let path = &self.problem.routing.storage_shape[n][t];
                let terms: Vec<_> = self.problem.routing.head_rules[n][t].terms(path).collect();
                return self.lake_head(n, t, &terms);
            }
            let (reach, datum) = (self.domains[t][n], self.datum[n]);
            let range = Bounds::new(reach.min - datum, reach.max - datum);
            if self.is_junction(n) && range.max > range.min {
                // One head for all that meet here.
                let unit = self.network.head_unit;
                let h = column(self.model, Bounds::new(range.min / unit, range.max / unit))?;
                return Ok(Head {
                    above: h * unit,
                    below: h * unit,
                    range,
                    level: None,
                });
            }
            Ok(Head {
                above: zero + range.max,
                below: zero + range.min,
                range,
                level: None,
            })
        };
        Ok(Step {
            t,
            j,
            head: (0..self.group.len()).map(head).collect::<Result<_, _>>()?,
            leaving: vec![zero; self.group.len()],
        })
    }

    fn affine(&self, x: Expr<'m>) -> Affine {
        extract_linear(&self.model.arena(), x.id)
            .expect("rows of the account are linear")
            .into()
    }

    fn head_terms(&self, h: Head<'m>) -> Arc<HeadTerms> {
        Arc::new(HeadTerms {
            above: self.affine(h.above),
            below: self.affine(h.below),
            range: h.range,
            level: h
                .level
                .map(|(i, offset)| (Arc::clone(&self.levels.borrow()[i]), offset)),
        })
    }

    /// Hold `y` on one side of `q h` with corner planes, and record the law for
    /// closer planes in the tree.
    #[allow(clippy::too_many_arguments)]
    fn product(&self, t: usize, y: Expr<'m>, q: Expr<'m>, reach: Bounds, h: Head<'m>, side: Side) {
        let mut products = self.products.borrow_mut();
        let law = products.len();
        match side {
            Side::Below => product_ceiling(self.model, y, q, reach, h, self.s, law),
            Side::Above => product_floor(self.model, y, q, reach, h, self.s, law),
        }
        products.push(Product {
            t,
            flux: self.affine(y),
            flow: self.affine(q),
            head: self.head_terms(h),
            reach,
            side,
        });
    }

    /// Planes on both sides of `y = q h` for a flow that is zero at `u = 0` and at
    /// least `a` at `u = 1`. With `w = h_max − h_min`,
    ///
    /// ```text
    ///   (q − a u)(h_max − h) ≥ 0,   u (h_max − h) ≥ h_max − h − (1 − u) w
    ///   (q − a u)(h − h_min) ≥ 0,   u (h − h_min) ≥ h − h_min − (1 − u) w
    /// ```
    fn product_running(&self, y: Expr<'m>, q: Expr<'m>, (u, a): (Expr<'m>, f64), h: Head<'m>) {
        let (s, w) = (self.s, h.range.max - h.range.min);
        if a <= 0. || a * w / s < PHYSICAL {
            return;
        }
        let idle = -u * w + w;
        let least = (h.above - h.range.max + idle) * a;
        constraint!(self.model, y / s <= (q * h.range.max + least) / s);
        let least = (h.below - h.range.min - idle) * a;
        constraint!(self.model, y / s >= (q * h.range.min + least) / s);
    }

    /// The power law of a generating unit over all heads and discharges it
    /// can reach.
    fn power_law(&self, g: usize) -> Option<UnitRows> {
        let problem = self.problem;
        let unit = &problem.case().system.units[g];
        if unit.mode != UnitMode::Generate {
            return None;
        }
        let [a, b] = problem.data.topology.plant_of(g).ends;
        let mut head = Bounds::new(f64::INFINITY, 0.);
        let mut flow = Bounds::new(f64::INFINITY, 0.);
        for (reach, &j) in self.domains.iter().zip(&problem.mesh.interval) {
            let n = problem.unit_head_from_nodes(g, j, reach[a], reach[b]);
            head = Bounds::new(head.min.min(n.min), head.max.max(n.max));
            let q = problem.unit_discharge_bounds(g, j);
            if q.min <= q.max && q.max > 0. {
                flow = Bounds::new(flow.min.min(q.min), flow.max.max(q.max));
            }
        }
        (flow.max > 0.).then(|| UnitRows {
            surface: PowerSurface::new(unit, flow, head),
            power_scale: unit.power.max.max(1.),
            outlet: Vec::with_capacity(problem.mesh.dt.len()),
            steps: Vec::with_capacity(problem.mesh.dt.len()),
        })
    }

    /// Energy drawn by unit `g`: `x` above its lowest outlet and `y` below.
    /// Without a power law, `x` is the whole flux at the source.
    fn draw(
        &self,
        step: &mut Step<'m>,
        g: usize,
        drawn: Expr<'m>,
        outlet: Expr<'m>,
        rows: &mut Option<UnitRows>,
    ) -> Result<(), Error> {
        let (problem, model, s) = (self.problem, self.model, self.s);
        let (t, j) = (step.t, step.j);
        let topology = &problem.data.topology;
        let [source, target] = topology.plant_of(g).ends;
        let limits = &problem.data.operating.units[g][j];
        let flow = Bounds::new(0., limits.flow.max.max(0.));
        let q = self.network.flow[g][t];
        let (x, y) = (drawn * s, outlet * s);
        let from = step.head[source];
        let Some(rows) = rows else {
            model.fix(outlet, 0.)?;
            self.product(t, x, q, flow, from, Side::Above);
            let top = flow.max * from.range.max.max(0.) / s;
            let low = (flow.max * from.range.min / s).min(0.);
            model.set_bounds(drawn, low, top)?;
            step.leaving[source] = step.leaving[source] + x;
            return Ok(());
        };
        // Heads are received above the least level behind the machines. A loss
        // there adds to the head that they may lack.
        let reservoirs = topology.nodes.reservoirs();
        let units = &problem.data.operating.units;
        let p = topology.unit_plants[g];
        let plant_flow: f64 = topology.plants[p]
            .units
            .iter()
            .map(|&g| units[g][j].flow.max)
            .sum();
        let receiving = self.domains[t][target];
        let behind = topology.plants[p].outlet_levels(Bounds::new(0., plant_flow), receiving);
        let lowest = behind.min;
        let rise = (receiving.max - lowest).max(0.);
        model.set_bounds(outlet, 0., flow.max * rise / s)?;
        if rise > 0. {
            let shift = self.datum[target] - lowest;
            constraint!(
                model,
                y / s >= (q * rise + (step.head[target].below + (shift - rise)) * flow.max) / s
            );
            if reservoirs.contains(&target) {
                let to = step.head[target];
                let head = Head {
                    above: to.above + shift,
                    below: to.below + shift,
                    range: Bounds::new((to.range.min + shift).max(0.), rise),
                    level: to.level.map(|(i, offset)| (i, offset + shift)),
                };
                self.product(t, y, q, flow, head, Side::Above);
            }
        }
        let low = from.range.min - rise;
        model.set_bounds(
            drawn,
            (flow.max * low / s).min(0.),
            (flow.max * from.range.max / s).max(0.),
        )?;
        constraint!(model, x / s <= q * (from.range.max / s));
        constraint!(model, x / s >= q * (low / s));
        let (resistance, root) = supply_resistance(problem, source, j);
        self.product(t, x + y, q, flow, from, Side::Below);
        self.product(t, x + y, q, flow, from, Side::Above);
        let least = problem.unit_discharge_bounds(g, j).min;
        let on = self.master.on[[g, j]].into();
        self.product_running(x + y, q, (on, least), from);
        let supply = if reservoirs.contains(&source) {
            None
        } else if reservoirs.contains(&root) {
            Some(root)
        } else {
            self.sole_supply(source)
        };
        if let Some(r) = supply {
            // No water can enter this intake at a head above its supply lake.
            let low = step.head[r].range.min;
            constraint!(
                model,
                (x + y) / s <= (q * low + (step.head[r].above - low) * flow.max) / s
            );
        }
        step.leaving[source] = step.leaving[source] + x + y;

        let discharge = problem.unit_discharge_bounds(g, j);
        let runs = discharge.max > 0. && discharge.min <= discharge.max;
        rows.outlet.push(lowest - self.datum[source]);
        rows.steps.push(runs.then(|| {
            let highest = self.domains[t][root].max - self.datum[source];
            UnitStep {
                power: id(self.master.power[[g, t]].into()),
                flow: id(self.master.flow[[g, t]].into()),
                on: id(self.master.on[[g, j]].into()),
                energy: id(drawn),
                reach: Reach {
                    flow: discharge,
                    head: Bounds::new(from.range.min - (behind.max - lowest), highest),
                    resistance,
                    others: 0.,
                    cap: from.range.max,
                },
                limit: limits.power.max,
                source: self.head_terms(from),
                root: self.head_terms(step.head[root]),
                below: behind.max - lowest,
            }
        }));
        Ok(())
    }

    /// Energy entering tunnel `e` at its source and lost to friction in it.
    /// Returns the friction law of each open gate position.
    fn convey(
        &self,
        step: &mut Step<'m>,
        e: usize,
        entering: Expr<'m>,
        lost: Expr<'m>,
        branches: &mut [Branch<'m>],
    ) -> Result<Vec<TunnelStep>, Error> {
        let (problem, model, s) = (self.problem, self.model, self.s);
        let (t, zero) = (step.t, self.network.zero);
        let topology = &problem.data.topology;
        let tunnel = &topology.tunnels[e];
        let a = tunnel.source();
        if tunnel.link().is_none() && !self.is_junction(a) {
            // A free fall leaves a reservoir like a commanded release.
            model.fix(entering, 0.)?;
            model.fix(lost, 0.)?;
            return Ok(Vec::new());
        }
        let from = step.head[a];
        let q = self.network.tunnel[e][t];
        let rated = self.master.tunnel_bounds(problem, e, t);
        let positions = &problem.data.operating.tunnels[e][step.j].positions;
        let flow = if branches.is_empty() {
            Bounds::new(0., 0.)
        } else {
            let mut lo = branches
                .iter()
                .map(|b| b.range.min)
                .fold(f64::INFINITY, f64::min);
            let mut hi = branches
                .iter()
                .map(|b| b.range.max)
                .fold(f64::NEG_INFINITY, f64::max);
            if positions.iter().any(|p| !p.conducts) {
                lo = lo.min(0.);
                hi = hi.max(0.);
            }
            let (lo, hi) = (lo.max(rated.min), hi.min(rated.max));
            if lo <= hi { Bounds::new(lo, hi) } else { rated }
        };
        let (x, loss) = (entering * s, lost * s);
        let most = flow.min.abs().max(flow.max.abs());
        let reach = |h: Bounds| most * h.min.abs().max(h.max.abs()) / s;
        let span = reach(from.range);
        model.set_bounds(entering, -span, span)?;
        self.product(t, x, q, flow, from, Side::Above);
        let Some(link) = tunnel.receiving_link() else {
            // The water leaves for a river.
            model.fix(lost, 0.)?;
            step.leaving[a] = step.leaving[a] + x;
            return Ok(Vec::new());
        };
        let b = link.ends[1];
        let to = step.head[b];
        self.product(t, x, q, flow, from, Side::Below);
        self.product(t, x - loss, q, flow, to, Side::Below);
        self.product(t, x - loss, q, flow, to, Side::Above);
        let running = self.machines_run(e, step.j)?;
        if let Some(running) = running {
            self.product_running(x, q, running, from);
            self.product_running(x - loss, q, running, to);
        }
        step.leaving[a] = step.leaving[a] + x;
        step.leaving[b] = step.leaving[b] - x + loss;

        // R|q|³ is convex: no loss exceeds its chord at the largest R.
        let open = positions.iter().filter(|p| p.conducts);
        let largest = open.map(|p| p.resistance_max).fold(0., f64::max);
        // Near its sill a passage has no largest R, but the ends limit the loss.
        let cube = |q: f64| largest * q.abs().powi(3);
        let drop = (from.range.max - to.range.min).max(to.range.max - from.range.min);
        let greatest = if largest.is_finite() {
            cube(most)
        } else {
            most * drop.max(0.)
        };
        model.set_bounds(lost, 0., greatest / s)?;
        if flow.max > flow.min && largest.is_finite() {
            let slope = (cube(flow.max) - cube(flow.min)) / (flow.max - flow.min);
            let offset = cube(flow.min) - slope * flow.min;
            constraint!(model, loss / s <= (q * slope + offset) / s);
        }
        let several = branches.len() > 1;
        let mut sum = zero;
        let mut laws = Vec::new();
        for branch in branches {
            // At levels known from storage, discharge and level difference
            // determine each other at a given position.
            branch.entering = Some((
                id(self.master.tunnel[[e, t]].into()),
                id(entering),
                self.datum[a],
            ));
            if largest.is_finite() {
                head_law(model, branch, from, to, zero, self.network.head_unit);
                if branch.range.max > branch.range.min {
                    self.drops.borrow_mut().push(Drop {
                        t,
                        flow: self.affine(branch.flow * branch.flow_scale),
                        source: self.head_terms(from),
                        target: self.head_terms(to),
                        resistance: Bounds::new(branch.resistance, branch.resistance_max),
                        range: branch.range,
                        chosen: branch.chosen,
                    });
                }
            }
            let share = if several {
                column(model, Bounds::new(0., greatest / s))?
            } else {
                lost
            };
            sum = sum + share;
            branch.loss = Some(id(share));
            if branch.resistance > 0. {
                laws.push(TunnelStep {
                    t,
                    flow: id(branch.flow),
                    loss: id(share),
                    running: match branch.chosen {
                        Some(chosen) => Some(chosen),
                        None => running.map(|r| id(r.0)),
                    },
                    resistance: branch.resistance,
                    range: flow,
                });
            }
        }
        if several {
            constraint!(model, sum == lost);
        }
        Ok(laws)
    }

    /// A column that is one while any machine behind tunnel `e` runs, and the
    /// least flow of the tunnel then. `None` if the tunnel can also carry other
    /// water. The column never exceeds the number of running plants, so it falls
    /// to zero with them.
    fn machines_run(&self, e: usize, j: usize) -> Result<Option<(Expr<'m>, f64)>, Error> {
        let Some(machines) = &self.behind[e] else {
            return Ok(None);
        };
        let units = &machines.units;
        let unit_plants = &self.problem.data.topology.unit_plants;
        let mut plants: Vec<usize> = units.iter().map(|&g| unit_plants[g]).collect();
        plants.dedup();
        let running = match (&units[..], &plants[..]) {
            (&[g], _) => self.master.on[[g, j]].into(),
            (_, &[p]) => self.master.plant_on[[p, j]].into(),
            _ => {
                let running = column(self.model, Bounds::new(0., 1.))?;
                let plants = plants.iter().map(|&p| self.master.plant_on[[p, j]]);
                let sum = plants.fold(self.network.zero, |sum, on| sum + on);
                constraint!(self.model, running <= sum);
                running
            }
        };
        let least = |&g: &usize| self.problem.unit_discharge_bounds(g, j).min;
        let least = if machines.along {
            units.iter().map(least).fold(f64::INFINITY, f64::min)
        } else {
            0.
        };
        Ok(Some((running, least)))
    }

    /// The open positions of a passage between the heads of this step.
    fn passage(
        &self,
        step: &Step<'m>,
        e: usize,
        branches: &mut [Branch<'m>],
        positions: &[Position],
    ) -> Result<Vec<PassageStep>, Error> {
        let topology = &self.problem.data.topology;
        let tunnel = &topology.tunnels[e];
        let Some(passage) = tunnel.passage() else {
            return Ok(vec![]);
        };
        let source = self.end(step, tunnel.source())?;
        let (target, falls) = match tunnel {
            PreparedTunnel::Link(link) => (self.end(step, link.ends[1])?, false),
            PreparedTunnel::Fall(_) => (End::at(passage.outlet_floor()), true),
        };
        let highest = source.range.max.max(target.range.max);
        let wet = |branch: &&mut Branch<'m>| !falls || branch.range.max > 0.;
        let result = branches.iter_mut().filter(wet).map(|branch| {
            let openings = positions[branch.position].range;
            if !falls {
                // No level in the passage exceeds those at its ends.
                branch.resistance = passage.law(openings.max).least_loss(highest);
            }
            PassageStep {
                t: step.t,
                flow: id(branch.flow),
                chosen: branch.chosen,
                range: branch.range,
                openings,
                source: source.clone(),
                target: target.clone(),
                falls,
                passage: std::sync::Arc::clone(passage),
            }
        });
        Ok(result.collect())
    }

    /// Head of node `n` with its linear estimates.
    fn end(&self, step: &Step<'m>, n: usize) -> Result<End, Error> {
        let linear = |x: Expr<'m>| {
            extract_linear(&self.model.arena(), x.id)
                .map(LinearTerms::into_owned)
                .ok_or_else(|| Error::Model("a head estimate must be linear".into()))
        };
        let mut range = self.domains[step.t][n];
        if let Some(level) = self.network.mean_level.get(n) {
            range = Bounds::new(
                range.min.max(level[step.t].min),
                range.max.min(level[step.t].max),
            );
            // The level cannot fall fast enough for the capacity of a tunnel.
            if range.min > range.max {
                let name = &self.problem.case().system.reservoirs[n].name;
                return Err(Error::Infeasible(format!(
                    "no reachable level of {name} in hydraulic step {}",
                    step.t
                )));
            }
        }
        Ok(End {
            above: linear(step.head[n].above)?,
            below: linear(step.head[n].below)?,
            datum: self.datum[n],
            range,
        })
    }

    /// Water that unit `g` delivers to a junction arrives with its head.
    fn deliver(&self, step: &mut Step<'m>, g: usize) {
        let topology = &self.problem.data.topology;
        let target = topology.plant_of(g).ends[1];
        if self.is_junction(target) && topology.unit_incidence[target].contains(&(g, 1.)) {
            let highest = step.head[target].range.max.max(0.);
            step.leaving[target] = step.leaving[target] - self.network.flow[g][step.t] * highest;
        }
    }

    /// Mean head of reservoir `r` over part of a step: the average of the
    /// level over a straight volume path lies below any line above a curve.
    fn lake_head(
        &self,
        r: usize,
        t: usize,
        terms: &[(usize, usize, f64)],
    ) -> Result<Head<'m>, Error> {
        let mean_volume = self.network.path_mean(self.problem, r, t, terms);
        let (network, datum) = (self.network, self.datum[r]);
        let lake = &self.problem.case().system.reservoirs[r];
        let range = network.storage_domain[r][t];
        let lines = level_lines(&lake.level, range);
        let expression = |&(v, h, slope): &(f64, f64, f64)| (mean_volume - v) * slope + (h - datum);
        let above = if let [line] = lines.as_slice() {
            expression(line)
        } else {
            let level = |v| (lake.level.trial_level(v) - datum) / network.head_unit;
            let ceiling = column(self.model, Bounds::new(level(range.min), level(range.max)))?;
            for line in &lines {
                constraint!(self.model, ceiling <= expression(line) / network.head_unit);
            }
            ceiling * network.head_unit
        };
        let (lo, hi) = (
            lake.level.trial_level(range.min),
            lake.level.trial_level(range.max),
        );
        let slope = if range.max > range.min {
            (hi - lo) / (range.max - range.min)
        } else {
            0.
        };
        let error = storage_residual_bounds(&lake.level, range, range.min, lo, slope);
        let straight =
            matches!(&lake.level, StorageCurve::Polynomial { curvature, .. } if *curvature == 0.);
        let level = (!straight && range.max > range.min).then(|| {
            let path = &self.problem.routing.storage_shape[r][t];
            let storage = lake.storage;
            let mut corners: Vec<usize> = terms.iter().flat_map(|&(a, b, _)| [a, b]).collect();
            corners.sort_unstable();
            corners.dedup();
            let volume = |k: usize| {
                let (f, correction) = &path[k];
                let straight = network.storage[r][t] * (1. - f) + network.storage[r][t + 1] * *f;
                self.affine(
                    straight * (storage.max - storage.min)
                        + storage.min
                        + linear_expression(correction, network.columns, network.zero),
                )
            };
            let mut levels = self.levels.borrow_mut();
            levels.push(Arc::new(Level {
                curve: lake.level.clone(),
                path: corners.into_iter().map(volume).collect(),
                mean: self.affine(mean_volume),
                range,
                datum,
            }));
            (levels.len() - 1, 0.)
        });
        Ok(Head {
            above,
            below: (mean_volume - range.min) * slope + (lo + error.min - datum),
            range: Bounds::new(lo - datum, hi - datum),
            level,
        })
    }

    /// `Ψ(V[t]) / s` for each reservoir and hydraulic vertex, enclosed by its
    /// chord and tangents over the reachable volumes.
    fn stored_energy(&self) -> Result<(Vec<Vec<Expr<'m>>>, Vec<Store>), Error> {
        let (problem, model, s) = (self.problem, self.model, self.s);
        let system = &problem.case().system;
        let nt = problem.mesh.dt.len();
        let price = highest_price(problem);
        let mut stores = Vec::new();
        variable!(model, energy_content[r in 0..system.reservoirs.len(), t in 0..=nt]);
        for (r, lake) in system.reservoirs.iter().enumerate() {
            let volume = lake.storage;
            let start = lake.initial_storage;
            let content =
                |v: f64| (v - start) * (lake.level.trial_mean_level(start, v) - self.datum[r]);
            // One unit of the scaled row is one scaled energy flux for an hour.
            let unit = 3600. * s;
            for t in 0..=nt {
                let range = self.network.vertex_domain[r][t];
                let e = energy_content[[r, t]];
                let pad = LINEAR
                    * content(range.max)
                        .abs()
                        .max(content(range.min).abs())
                        .max(unit);
                model.set_bounds(
                    e,
                    (content(range.min) - pad) / unit,
                    (content(range.max) + pad) / unit,
                )?;
                if range.max <= range.min {
                    continue;
                }
                stores.push(Store {
                    volume: id(self.master.storage[[r, t]].into()),
                    energy: id(e.into()),
                    curve: lake.level.clone(),
                    storage: volume,
                    start,
                    datum: self.datum[r],
                    unit,
                    // One m³ falling one metre yields `WATER_WEIGHT / 3600` MWh.
                    price: price * WATER_WEIGHT * s,
                    gain: {
                        let prices = &problem.data.operating.prices;
                        let at = |t: usize| prices[problem.mesh.interval[t]].max(0.);
                        let before = if t > 0 { at(t - 1) } else { 0. };
                        let after = if t < nt { at(t) } else { 0. };
                        (after - before).abs().max(0.02 * price) * WATER_WEIGHT * s
                    },
                });
                let v = self.network.storage[r][t] * (volume.max - volume.min) + volume.min;
                let chord = (content(range.max) - content(range.min)) / (range.max - range.min);
                constraint!(
                    model,
                    name = format!("s{}_0", stores.len() - 1),
                    e <= ((v - range.min) * chord + (content(range.min) + pad)) / unit
                );
                for k in 0..=6 {
                    let at = range.min + (range.max - range.min) * f64::from(k) / 6.;
                    let slope = lake.level.trial_level(at) - self.datum[r];
                    constraint!(model, e >= ((v - at) * slope + (content(at) - pad)) / unit);
                }
            }
        }
        let stored = (0..system.reservoirs.len())
            .map(|r| {
                (0..=nt)
                    .map(|t| (energy_content[[r, t]] * 3600.).into())
                    .collect()
            })
            .collect();
        Ok((stored, stores))
    }

    /// Mean of `arrival × head` over a step, above the datum. Withdrawals
    /// count as negative arrivals. The volume path is straight between
    /// arrival events, so each piece has a constant rate and its own head.
    fn arriving_energy(&self, r: usize, t: usize) -> Result<Expr<'m>, Error> {
        let (network, problem, s) = (self.network, self.problem, self.s);
        let ranges = &self.master.column_bounds;
        let routing = &problem.routing;
        let mesh = &problem.mesh;
        let topology = &problem.data.topology;
        let lake = &problem.case().system.reservoirs[r];
        let inflow = problem.data.operating.reservoirs[r].inflow[mesh.interval[t]];
        let (mut arrivals, mut withdrawals) = (LinearForm::default(), LinearForm::default());
        arrivals.constant = inflow + routing.reservoir_net[r][t].constant;
        for (&k, &a) in &routing.reservoir_net[r][t].coefficients {
            let form = if routing.discharges.is_withdrawal(k) {
                &mut withdrawals
            } else {
                &mut arrivals
            };
            form.add_scaled(&LinearForm::variable(k, a), 1.);
        }
        for &(e, sign) in &topology.tunnel_incidence[r] {
            if topology.tunnels[e].link().is_none() {
                withdrawals.add_scaled(
                    &LinearForm::variable(routing.discharges.tunnel(e, t), sign),
                    1.,
                );
            }
        }
        for &(g, sign) in &topology.unit_incidence[r] {
            if sign > 0. {
                arrivals.add_scaled(
                    &LinearForm::variable(routing.discharges.unit(g, t), sign),
                    1.,
                );
            }
        }
        let path = &routing.storage_shape[r][t];
        let seconds = 3600. * mesh.dt[t];
        let rule = &routing.head_rules[r][t];
        let terms: Vec<_> = rule.terms(path).collect();
        // Rate, its range at every instant, mean head and share of the step.
        let mut pieces: Vec<(LinearForm, Bounds, Head<'m>, f64)> = Vec::new();
        let mut total = network.zero;
        if matches!(rule, crate::river::HeadRule::Chords) {
            for term in &terms {
                let &(left, right, weight) = term;
                let head = self.lake_head(r, t, &[*term])?;
                let mut rate = arrivals.clone();
                let width = path[right].0 - path[left].0;
                rate.add_scaled(&path[right].1, 1. / (seconds * width));
                rate.add_scaled(&path[left].1, -1. / (seconds * width));
                let bounds = rate.bounds(ranges);
                pieces.push((rate, bounds, head, weight));
            }
        } else {
            // The arrival varies within the step, and the unit head is a
            // quadrature of the level rather than its exact mean. The two
            // differ by at most the level change during the step.
            let j = mesh.interval[t];
            let units = &problem.data.operating.units;
            let mut rate = Bounds::new(inflow, inflow);
            for (i, river) in topology.rivers.iter().enumerate() {
                if river.target == Some(r) {
                    let c = problem.data.operating.river_capacity[i][j];
                    rate = rate.add_scaled(1., Bounds::new(0., c));
                }
            }
            let mut pressurized = 0.;
            for &(g, sign) in &topology.unit_incidence[r] {
                let q = units[g][j].flow.max.max(0.);
                if sign > 0. {
                    rate.max += q;
                } else {
                    pressurized += q;
                }
            }
            for &(e, _) in &topology.tunnel_incidence[r] {
                if topology.tunnels[e].link().is_none() {
                    continue;
                }
                let b = self.master.tunnel_bounds(problem, e, t);
                pressurized += b.min.abs().max(b.max.abs());
            }
            let released = withdrawals.bounds(ranges);
            let domain = network.storage_domain[r][t];
            let swing = (pressurized
                + rate.min.abs().max(rate.max.abs())
                + released.min.abs().max(released.max.abs()))
                * seconds;
            let error = steepest(&lake.level, domain) * swing.min(domain.max - domain.min);
            let mut head = self.lake_head(r, t, &terms)?;
            head.level = None;
            head.above = head.above + error;
            head.below = head.below - error;
            total = total + pressurized * error;
            pieces.push((arrivals, rate, head, 1.));
        }
        let released = withdrawals.bounds(ranges);
        for (form, bounds, head, weight) in
            pieces.into_iter().flat_map(|(rate, bounds, head, weight)| {
                [
                    (rate, bounds, head, weight),
                    (withdrawals.clone(), released, head, weight),
                ]
            })
        {
            if form.coefficients.is_empty() {
                let h = if form.constant >= 0. {
                    head.above
                } else {
                    head.below
                };
                total = total + h * (form.constant * weight);
                continue;
            }
            let most = bounds.min.abs().max(bounds.max.abs());
            let pad = LINEAR * most.max(1.);
            let bounds = Bounds::new(bounds.min - pad, bounds.max + pad);
            let q = linear_expression(&form, network.columns, network.zero);
            let high = head.range.min.abs().max(head.range.max.abs());
            let span = (most + pad) * high / s;
            let arriving = column(self.model, Bounds::new(-span, span))?;
            self.product(t, arriving * s, q, bounds, head, Side::Below);
            total = total + arriving * (s * weight);
        }
        Ok(total)
    }

    /// The only reservoir or boundary of a junction's network, when no unit
    /// or separated tunnel delivers into the network's junctions.
    fn sole_supply(&self, node: usize) -> Option<usize> {
        let (problem, group) = (self.problem, &self.group);
        let topology = &problem.data.topology;
        let junctions = topology.nodes.junctions();
        let mut supply = None;
        for n in (0..group.len()).filter(|&n| group[n] == group[node]) {
            if junctions.contains(&n) {
                if topology.unit_incidence[n]
                    .iter()
                    .any(|&(_, sign)| sign > 0.)
                    || topology.tunnel_incidence[n]
                        .iter()
                        .any(|&(e, _)| topology.tunnels[e].receiving_link().is_none())
                {
                    return None;
                }
            } else if supply.replace(n).is_some() {
                return None;
            }
        }
        supply
    }
}

/// Units behind a tunnel, without which no water flows in it.
struct Machines {
    units: Vec<usize>,
    /// Whether all of them move water from the tunnel's source to its target.
    along: bool,
}

/// The units on the side of tunnel `e` that no other water can reach, so that
/// the tunnel stands still with them. `None` if both sides have other water.
fn machines_behind(problem: &PreparedProblem<'_>, e: usize) -> Option<Machines> {
    let topology = &problem.data.topology;
    let [a, b] = topology.tunnels[e].receiving_link()?.ends;
    // `draw` is the sign of a unit that moves water away from `start` along
    // the tunnel's direction.
    let enclosed = |start: usize, draw: f64| -> Option<Machines> {
        let mut nodes = vec![start];
        let mut units = Vec::new();
        let mut along = true;
        let mut next = 0;
        while let Some(&n) = nodes.get(next) {
            next += 1;
            if !topology.nodes.junctions().contains(&n) {
                return None;
            }
            for &(g, sign) in &topology.unit_incidence[n] {
                units.push(g);
                along &= sign == draw;
            }
            for &(k, _) in topology.tunnel_incidence[n].iter().filter(|f| f.0 != e) {
                let far = topology.tunnels[k].receiving_link()?.across(n);
                if !nodes.contains(&far) {
                    nodes.push(far);
                }
            }
        }
        units.sort_unstable();
        units.dedup();
        (!units.is_empty()).then_some(Machines { units, along })
    };
    enclosed(b, -1.).or_else(|| enclosed(a, 1.))
}

/// Resistance met by all water drawn at `node`, and the node it leads to.
/// Pipes between the same two nodes share the flow at least loss when
/// `R_eq = (Σ 1/√R)⁻²`; the walk stops where supplies meet.
fn supply_resistance(problem: &PreparedProblem<'_>, node: usize, j: usize) -> (f64, usize) {
    let topology = &problem.data.topology;
    let junction = |n: usize| topology.nodes.junctions().contains(&n);
    // The far end of a tunnel, unless a river takes its water.
    let across = |e: usize, n: usize| Some(topology.tunnels[e].receiving_link()?.across(n));
    // Whether water can come through tunnel `e` from its far end.
    let supplies = |e: usize, n: usize, far: usize| {
        let mut seen = vec![n];
        let mut pending = vec![far];
        while let Some(v) = pending.pop() {
            if !junction(v) || topology.unit_incidence[v].iter().any(|&(_, s)| s > 0.) {
                return true;
            }
            seen.push(v);
            for &(k, _) in &topology.tunnel_incidence[v] {
                let Some(w) = across(k, v) else {
                    return true;
                };
                if k != e && !seen.contains(&w) {
                    pending.push(w);
                } else if k != e && w == n {
                    // A loop back to this node.
                    return true;
                }
            }
        }
        false
    };
    let mut total = 0.;
    let mut at = node;
    let mut visited = vec![node];
    while junction(at) {
        if topology.unit_incidence[at].iter().any(|&(_, s)| s > 0.) {
            break;
        }
        let connected = topology.tunnel_incidence[at].iter();
        let connected = connected.map(|&(e, _)| Some((e, across(e, at)?)));
        let Some(mut feeds) = connected.collect::<Option<Vec<_>>>() else {
            break;
        };
        feeds.retain(|&(e, far)| {
            supplies(e, at, far) && !(visited.len() > 1 && visited.contains(&far))
        });
        let Some(&(_, next)) = feeds.first() else {
            break;
        };
        if feeds.iter().any(|&(_, far)| far != next) || visited.contains(&next) {
            break;
        }
        let conductance: f64 = feeds
            .iter()
            .map(|&(e, _)| {
                problem.data.operating.tunnels[e][j]
                    .positions
                    .iter()
                    .filter(|p| p.opening > 0.)
                    .map(|p| p.resistance)
                    .fold(f64::INFINITY, f64::min)
                    .sqrt()
                    .recip()
            })
            .sum();
        if conductance > 0. && conductance.is_finite() {
            total += conductance.powi(-2);
        }
        visited.push(next);
        at = next;
    }
    (total, at)
}
