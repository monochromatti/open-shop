//! Energy conserved through each pressure network, as rows of the linear master.
//!
//! Tunnels join reservoirs and junctions into pressure networks. Measure
//! heads above one datum `D` per network. A flow `Q` at head `h` carries the
//! energy flux `Q h` (m³/s · m). For a hydraulic step of duration `T`:
//!
//! ```text
//!   reservoir   Ψ(V) = ∫ (level(v) − D) dv   gives   dΨ/dt = h (inflow − outflow), so
//!               Σ leaving energy ≤ (Ψ(V[t]) − Ψ(V[t+1])) / T + arriving energy
//!   tunnel      delivered = entering − loss,   loss ≥ R |Q|³
//!   passage     the same with its least loss, and planes around its
//!               discharge between two levels                  (passages.rs)
//!   junction    Σ drawn by units and leaving tunnels ≤ Σ delivered
//!   unit        x + y = q h_source,   y ≥ q (h_behind − lowest outlet head)
//!               P ≤ α x + a q + c · on                              (surface.rs)
//!               P and q within what the machine does at its head    (machine.rs)
//!   outlet      h_behind is the head behind the machines. A tunnel or a passage leads
//!               their flow from there to the receiving node
//!   reserve     P ± r is the power at other discharges `q±` and the same heads of the
//!               nodes                                         (machine.rs)
//!   moments     limits on the head of a junction and on the power and discharge of a
//!               unit hold at both ends of a step as well
//! ```
//!
//! The generated power of all units on a network is thus limited by one
//! account of stored energy, inflow and friction, instead of by separate
//! head ranges in every step. The level increases with volume, so `Ψ` is
//! convex: tangents bound it below, and a chord over the reachable volumes
//! bounds it above. The head of every lake and junction is a column. The chord,
//! the level of a lake and the products `Q h` are laws with planes around them
//! (local.rs). A machine is off or draws at least its least flow, and its state
//! brings the planes of a product closer. Every row holds for all feasible
//! schedules.
//!
//! The tangents to the loss and the unit planes are added where a solution
//! of the master violates the physical law (cuts.rs).

use super::{
    cuts::{EnergyRows, Friction, Supplied},
    discharge::DischargeLimit,
    gates::{Branch, Gates, Position},
    hydraulics::Network,
    local::{Argument, Curve, Law, Relation, Shape, Side},
    machine::{Running, Surface},
    mean_level::{MeanLevel, Segment},
    passages::PassageStep,
    surface::{Power, PowerSurface},
};
use crate::hydraulics::physics::WATER_WEIGHT;
use crate::model::PreparedTunnel;
use crate::numerics::accuracy::{LINEAR, PHYSICAL};
use crate::operation::limits::{self, Direction};
use crate::reserves::{Output, response_allowance};
use crate::river::TransferEquation;
use crate::{
    Bounds, Error, PreparedProblem, StorageCurve, UnitMode,
    numerics::{LinearForm, VariableForm},
    optimization::{
        master::Master,
        nlp::{linear_expression, linear_form},
    },
};
use oximo::prelude::*;
use std::{cell::RefCell, collections::BTreeMap, sync::Arc};

/// Flow in all open positions of a tunnel together, which may also be closed unless
/// it is `always` open.
fn flow_range(rated: Bounds, always: bool, branches: &[Branch<'_>]) -> Bounds {
    let closed = (!always).then_some(Bounds::new(0., 0.));
    let ranges = branches.iter().map(|b| b.range).chain(closed);
    let Some(range) = ranges.reduce(Bounds::hull).filter(|_| !branches.is_empty()) else {
        return Bounds::new(0., 0.);
    };
    let (min, max) = (range.min.max(rated.min), range.max.min(rated.max));
    if min <= max {
        Bounds::new(min, max)
    } else {
        rated
    }
}

/// A head above the datum, and its range.
#[derive(Clone, Copy)]
struct Head<'m> {
    h: Expr<'m>,
    range: Bounds,
}

/// Greatest magnitude in a range.
fn greatest(range: Bounds) -> f64 {
    range.min.abs().max(range.max.abs())
}

/// Greatest magnitude of a price: what an error in energy can be worth.
fn greatest_price(problem: &PreparedProblem<'_>) -> f64 {
    problem
        .data
        .operating
        .prices
        .iter()
        .fold(0., |most, price| most.max(price.abs()))
}

/// Greatest magnitude of what a unit of plant `p` earns or saves by 1 MW of reserve for an
/// hour.
fn reserve_price(problem: &PreparedProblem<'_>, p: usize, j: usize, direction: Direction) -> f64 {
    let plant = &problem.data.topology.plants[p].units;
    let groups = &problem.data.reserves.groups;
    let groups = groups.iter().zip(&problem.case().reserve_groups);
    let takes_part = groups.filter(|(group, _)| group.units.iter().any(|g| plant.contains(g)));
    let prices = takes_part.map(|(group, case)| {
        let price = group.market[j][direction].price.abs();
        price.max(case.shortfall_cost.unwrap_or(0.))
    });
    prices.fold(0., f64::max)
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
        let volume = |k: usize| self.path_volume(problem, r, t, k);
        let whole: f64 = terms.iter().map(|&(_, _, weight)| weight).sum();
        terms.iter().fold(self.zero, |sum, &(left, right, weight)| {
            sum + (volume(left) + volume(right)) * (weight / whole / 2.)
        })
    }

    /// Volume at point `k` of the path of reservoir `r` over step `t`.
    fn path_volume(&self, problem: &PreparedProblem<'_>, r: usize, t: usize, k: usize) -> Expr<'m> {
        let storage = problem.case().system.reservoirs[r].storage;
        let (f, correction) = &problem.routing.storage_shape[r][t][k];
        let straight = self.storage[r][t] * (1. - f) + self.storage[r][t + 1] * *f;
        straight * (storage.max - storage.min)
            + storage.min
            + linear_expression(correction, self.columns, self.zero)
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
        account.delayed_arrivals()?;
        let stored = account.stored_energy()?;
        let units: Vec<_> = (0..nu).map(|g| account.machine(g)).collect();
        for (t, &j) in mesh.interval.iter().enumerate() {
            let mut step = account.step(t, j)?;
            for (g, machine) in units.iter().enumerate() {
                let (x, y) = (unit_energy[[g, t]], outlet_energy[[g, t]]);
                account.draw(&mut step, g, x.into(), y.into(), machine.as_ref())?;
            }
            for e in 0..ne {
                let (x, loss) = (tunnel_energy[[e, t]], tunnel_loss[[e, t]]);
                let branches = &mut gates.branches[e][t];
                account.passage(&step, e, branches, &gates.positions[e][j])?;
                account.convey(&mut step, e, x.into(), loss.into(), branches)?;
            }
            for g in 0..nu {
                account.deliver(&mut step, g)?;
            }
            for &junction in &step.leaving[junctions.clone()] {
                constraint!(model, junction / account.s <= 0.);
            }
            account.keep_limits(&step, &units)?;
            for p in 0..topology.plants.len() {
                account.activate(&step, p, &units)?;
            }
            for (r, stored) in stored.iter().enumerate() {
                let arriving = account.arriving_energy(&step, r)?;
                let released = (stored[t] - stored[t + 1]) / (3600. * mesh.dt[t]);
                constraint!(
                    model,
                    step.leaving[r] / account.s <= released + arriving / account.s
                );
            }
        }
        Ok(EnergyRows {
            laws: account.laws.take(),
            energy_scale: account.s,
            hours: mesh.dt.iter().sum(),
        })
    }
}

/// What a unit can do over all heads and discharges that it reaches.
struct Machine {
    /// Its power, for planes above and below.
    most: Arc<PowerSurface>,
    least: Arc<PowerSurface>,
    /// Limits on its discharge that depend on its head.
    discharge: Vec<Arc<DischargeLimit>>,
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
    s: f64,
    laws: RefCell<Vec<Box<dyn Law>>>,
}

/// One end of a hydraulic step.
struct End<'s, 'm> {
    step: &'s Step<'m>,
    /// The storage vertex there.
    vertex: usize,
    /// Heads of the nodes at that moment, as far as they have been needed.
    heads: RefCell<Vec<Option<Expr<'m>>>>,
}

/// The account of one hydraulic step.
struct Step<'m> {
    t: usize,
    /// Operating interval.
    j: usize,
    /// Head of each node.
    head: Vec<Head<'m>>,
    /// Head behind the machines of each plant.
    behind: Vec<Head<'m>>,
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
            s: master.flow_scale * network.head_unit,
            laws: RefCell::default(),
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
                return self.lake_head(n, t, &terms, self.drawn(n, t));
            }
            let (reach, datum) = (self.domains[t][n], self.datum[n]);
            let range = Bounds::new(reach.min - datum, reach.max - datum);
            let h = if range.max > range.min {
                // One head for all that meet here.
                let unit = self.network.head_unit;
                column(self.model, Bounds::new(range.min / unit, range.max / unit))? * unit
            } else {
                zero + range.min
            };
            Ok(Head { h, range })
        };
        let head: Vec<_> = (0..self.group.len()).map(head).collect::<Result<_, _>>()?;
        let plants = 0..self.problem.data.topology.plants.len();
        let behind = plants.map(|p| {
            let scheduled = self.discharge(t, p, |g| self.network.flow[g][t]);
            self.behind(t, p, &head, scheduled)
        });
        Ok(Step {
            t,
            j,
            behind: behind.collect::<Result<_, _>>()?,
            head,
            leaving: vec![zero; self.group.len()],
        })
    }

    /// Discharge of plant `p` if its units draw `flow`, and the most it can be.
    fn discharge(
        &self,
        t: usize,
        p: usize,
        flow: impl Fn(usize) -> Expr<'m>,
    ) -> (Expr<'m>, Bounds) {
        let units = &self.problem.data.topology.plants[p].units;
        let limits = &self.problem.data.operating.units;
        let most = |&g: &usize| limits[g][self.problem.mesh.interval[t]].flow.max.max(0.);
        let flows = units.iter().map(|&g| flow(g));
        (
            flows.fold(self.network.zero, |sum, q| sum + q),
            Bounds::new(0., units.iter().map(most).sum()),
        )
    }

    /// Head behind the machines of plant `p`. The water loses the rest in the outlet, which
    /// is a passage from there to the receiving node.
    fn behind(
        &self,
        t: usize,
        p: usize,
        head: &[Head<'m>],
        (q, flow): (Expr<'m>, Bounds),
    ) -> Result<Head<'m>, Error> {
        let plant = &self.problem.data.topology.plants[p];
        let (target, receiving) = (plant.ends[1], self.domains[t][plant.ends[1]]);
        let (datum, unit, to) = (self.datum[target], self.network.head_unit, head[target]);
        let Some(outlet) = &plant.outlet else {
            return Ok(to);
        };
        let levels = outlet.outlet_levels(flow, receiving);
        let range = Bounds::new(levels.min - datum, levels.max - datum);
        let h = column(self.model, Bounds::new(range.min / unit, range.max / unit))? * unit;
        let [most, slope] = outlet.line_above_outlet(flow.max, receiving);
        let above = (to.h + datum - receiving.min) * slope + most - datum;
        constraint!(self.model, (h - to.h) / unit >= 0.);
        constraint!(self.model, (h - above) / unit <= 0.);
        if let Some(factor) = outlet.resistance() {
            self.hold(Relation {
                y: self.form(h - to.h)?,
                shape: Shape::Curve {
                    curve: Curve::Friction(Bounds::new(factor, factor)),
                    x: self.argument(q, flow)?,
                },
                chosen: None,
                scale: unit,
                worth: self.form(q)?.scaled(self.worth(t) * unit),
            });
        } else if outlet.loses_head() {
            let scale = self.master.flow_scale;
            let total = column(self.model, Bounds::new(0., flow.max / scale))?;
            constraint!(self.model, total == q / scale);
            self.hold(PassageStep {
                flow: id(total),
                chosen: None,
                range: flow,
                openings: Bounds::new(1., 1.),
                source: self.argument(h + datum, levels)?,
                target: self.argument(to.h + datum, receiving)?,
                falls: false,
                passage: Arc::clone(outlet),
                scale,
                worth: self.worth(t) * self.s,
            });
        }
        Ok(Head { h, range })
    }

    fn form(&self, x: Expr<'m>) -> Result<VariableForm, Error> {
        linear_form(self.model, x)
    }

    fn argument(&self, x: Expr<'m>, range: Bounds) -> Result<Argument, Error> {
        let form = self.form(x)?;
        Ok(Argument { form, range })
    }

    /// The water that leaves reservoir `r` through units and tunnels, or enters.
    fn drawn(&self, r: usize, t: usize) -> Expr<'m> {
        let topology = &self.problem.data.topology;
        let units = topology.unit_incidence[r].iter();
        let units = units.map(|&(g, sign)| self.network.flow[g][t] * sign);
        let tunnels = topology.tunnel_incidence[r].iter();
        let tunnels = tunnels.map(|&(e, sign)| self.network.tunnel[e][t] * sign);
        units
            .chain(tunnels)
            .fold(self.network.zero, |sum, q| sum + q)
    }

    /// Greatest total flow of the tunnels of reservoir `r` and of the units that
    /// draw from it.
    fn pressurized(&self, r: usize, t: usize) -> f64 {
        let (problem, j) = (self.problem, self.problem.mesh.interval[t]);
        let topology = &problem.data.topology;
        let units = topology.unit_incidence[r].iter();
        let units = units.filter(|&&(_, sign)| sign < 0.);
        let units = units.map(|&(g, _)| problem.data.operating.units[g][j].flow.max.max(0.));
        let links = topology.tunnel_incidence[r].iter();
        let links = links.filter(|&&(e, _)| topology.tunnels[e].link().is_some());
        let flows = links.map(|&(e, _)| greatest(self.master.tunnel_bounds(problem, e, t)));
        units.chain(flows).sum()
    }

    /// Keep a law. Planes around it are drawn once all laws are known, as they share
    /// the error that they may leave.
    fn hold(&self, law: impl Law + 'static) {
        self.laws.borrow_mut().push(Box::new(law));
    }

    /// Hold `y` on one side of `q h`.
    fn product(
        &self,
        t: usize,
        y: Expr<'m>,
        (q, flow): (Expr<'m>, Bounds),
        head: Head<'m>,
        side: Side,
    ) -> Result<(), Error> {
        self.hold(Relation {
            y: self.form(y)?,
            shape: Shape::Product {
                flow: self.argument(q, flow)?,
                head: self.argument(head.h, head.range)?,
                side,
            },
            chosen: None,
            scale: self.s,
            worth: VariableForm::constant(self.worth(t) * self.s),
        });
        Ok(())
    }

    /// Most income from one m³/s · m over step `t`, in currency.
    fn worth(&self, t: usize) -> f64 {
        greatest_price(self.problem) * self.problem.mesh.dt[t] * WATER_WEIGHT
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
        let least = (h.h - h.range.max + idle) * a;
        constraint!(self.model, y / s <= (q * h.range.max + least) / s);
        let least = (h.h - h.range.min - idle) * a;
        constraint!(self.model, y / s >= (q * h.range.min + least) / s);
    }

    /// What unit `g` can do over all heads and discharges it can reach, or `None` if it
    /// never runs.
    fn machine(&self, g: usize) -> Option<Machine> {
        let problem = self.problem;
        let unit = &problem.case().system.units[g];
        let [a, b] = problem.data.topology.plant_of(g).ends;
        let mut head = Bounds::new(f64::INFINITY, 0.);
        let mut flow = Bounds::new(f64::INFINITY, 0.);
        for (reach, &j) in self.domains.iter().zip(&problem.mesh.interval) {
            let n = problem.unit_head_from_nodes(g, j, reach[a], reach[b]);
            head = head.hull(n);
            let q = problem.unit_discharge_bounds(g, j);
            if q.min <= q.max && q.max > 0. {
                flow = flow.hull(q);
            }
        }
        let power = |side| Arc::new(PowerSurface::new(unit, flow, head, side));
        let limits = DischargeLimit::of(unit).into_iter();
        (flow.max > 0.).then(|| Machine {
            most: power(Side::Below),
            least: power(Side::Above),
            discharge: limits.map(Arc::new).collect(),
        })
    }

    /// A head as an elevation.
    fn level_at(&self, head: Head<'m>, node: usize) -> Result<Argument, Error> {
        let datum = self.datum[node];
        let range = Bounds::new(head.range.min + datum, head.range.max + datum);
        self.argument(head.h + datum, range)
    }

    /// Range of the head that unit `g` works over, from the ranges of the heads before and
    /// behind it, each above the datum of its node.
    fn gross(&self, g: usize, [from, behind]: [Bounds; 2]) -> Bounds {
        let [source, target] = self.problem.data.topology.plant_of(g).ends;
        let apart = self.datum[source] - self.datum[target];
        let range = Bounds::new(from.min - behind.max + apart, from.max - behind.min + apart);
        match self.problem.case().system.units[g].mode {
            UnitMode::Generate => range,
            UnitMode::Pump => Bounds::new(-range.max, -range.min),
        }
    }

    /// Hold the power of unit `g` on the sides of `surfaces`, and its discharge within the
    /// limits at its head, given the heads before and behind it. An error of 1 MWh is worth
    /// up to `price`.
    fn run(
        &self,
        (t, j, g): (usize, usize, usize),
        (surfaces, limits): (&[&Arc<PowerSurface>], &[Arc<DischargeLimit>]),
        [from, behind]: [Head<'m>; 2],
        (flow, power): (Expr<'m>, Expr<'m>),
        price: f64,
    ) -> Result<(), Error> {
        let problem = self.problem;
        let unit = &problem.case().system.units[g];
        let [source, target] = problem.data.topology.plant_of(g).ends;
        let [up, down] = [self.level_at(from, source)?, self.level_at(behind, target)?];
        let sign = unit.mode.power_sign();
        let mut gross = up.form.scaled(sign);
        gross.add_scaled(&down.form, -sign);
        let gross = Argument {
            form: gross,
            range: self.gross(g, [from.range, behind.range]),
        };
        let flow = self.argument(flow, problem.unit_discharge_bounds(g, j))?;
        let hold = |surface: Arc<dyn Surface>, quantity: &VariableForm, scale: f64, power: f64| {
            self.hold(Running {
                surface,
                quantity: quantity.clone(),
                on: id(self.master.on[[g, j]].into()),
                flow: flow.clone(),
                gross: gross.clone(),
                scale,
                worth: price * problem.mesh.dt[t] * power * scale,
            });
        };
        let power = self.form(power)?;
        for &surface in surfaces {
            hold(Arc::clone(surface) as _, &power, unit.power.max.max(1.), 1.);
        }
        let power_per_discharge = WATER_WEIGHT * greatest(gross.range);
        for limit in limits {
            let scale = unit.flow.max.max(1.);
            hold(
                Arc::clone(limit) as _,
                &flow.form,
                scale,
                power_per_discharge,
            );
        }
        Ok(())
    }

    /// Reserve capacity of plant `p`. With all reserves in one direction active, each unit
    /// has another discharge `q±`, at which it gives `P ± r` at the scheduled heads of the
    /// nodes. The outlet carries the discharge of all units then.
    ///
    /// One side of the power is enough. If every unit could give at least `P + r` at
    /// `q⁺ ≥ q`, lower its discharge until it gives just that, which is not below `q`, as
    /// it gives `P` there. This lowers the level in the outlet and leaves the other units
    /// at least as much. Repeated in turn, the discharges fall to some at which each gives
    /// `P + r`, still within the limits on them. In the same way `P − r` or less at
    /// `q⁻ ≤ q` is enough downward.
    fn activate(
        &self,
        step: &Step<'m>,
        p: usize,
        machines: &[Option<Machine>],
    ) -> Result<(), Error> {
        let (problem, model, network) = (self.problem, self.model, self.network);
        let Some(reserve) = network.reserve else {
            return Ok(());
        };
        let Some(hours) = problem.data.reserves.response_hours[p] else {
            return Ok(());
        };
        let (t, j) = (step.t, step.j);
        let plant = &problem.data.topology.plants[p];
        let operating = &problem.data.operating;
        let time = problem.mesh.grid[t] + problem.mesh.dt[t] / 2.;
        let scale = self.master.flow_scale;
        let allowance = |machine, direction| {
            response_allowance(operating, machine, Output::Flow, time, hours, direction)
        };
        for direction in Direction::BOTH {
            let sign = direction.sign();
            let mut active = BTreeMap::new();
            for &g in &plant.units {
                let limits = operating.units[g][j].flow;
                let on = network.unit_on[g][j];
                let q = column(model, Bounds::new(0., limits.max.max(0.) / scale))? * scale;
                constraint!(model, q / scale >= on * (limits.min / scale));
                constraint!(model, q / scale <= on * (limits.max / scale));
                let change = (q - network.flow[g][t]) * sign;
                constraint!(model, change / scale >= 0.);
                if let Some(most) = allowance(limits::Machine::Unit(g), direction) {
                    constraint!(model, change / scale <= most / scale);
                }
                active.insert(g, q);
            }
            let flow = self.discharge(t, p, |g| active[&g]);
            let (scheduled, _) = self.discharge(t, p, |g| network.flow[g][t]);
            constraint!(
                model,
                flow.0 / scale <= operating.plants[p][j].flow.max / scale
            );
            if let Some(most) = allowance(limits::Machine::Plant(p), direction) {
                constraint!(model, (flow.0 - scheduled) * (sign / scale) <= most / scale);
            }
            let heads = [
                step.head[plant.ends[0]],
                self.behind(t, p, &step.head, flow)?,
            ];
            let price = greatest_price(problem).max(reserve_price(problem, p, j, direction));
            for (&g, &q) in &active {
                let running = problem.unit_discharge_bounds(g, j);
                let Some(machine) = &machines[g] else {
                    continue;
                };
                if running.max <= 0. || running.min > running.max {
                    continue;
                }
                let margin = operating.units[g][j].reserve_margin[direction];
                let capacity = reserve.total(direction, g, j) + network.unit_on[g][j] * margin;
                let power = network.power[g][t] + capacity * sign;
                let surface = match direction {
                    Direction::Up => &machine.most,
                    Direction::Down => &machine.least,
                };
                let laws = (&[surface][..], &machine.discharge[..]);
                self.run((t, j, g), laws, heads, (q, power), price)?;
            }
        }
        Ok(())
    }

    /// Energy drawn by unit `g`: `x` above its lowest outlet and `y` below.
    /// Without a power surface, `x` is the whole flux at the source.
    fn draw(
        &self,
        step: &mut Step<'m>,
        g: usize,
        drawn: Expr<'m>,
        outlet: Expr<'m>,
        machine: Option<&Machine>,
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
        let behind = step.behind[topology.unit_plants[g]];
        let down = self.level_at(behind, target)?;
        let unit = &problem.case().system.units[g];
        let (running, price) = (problem.unit_discharge_bounds(g, j), greatest_price(problem));
        let power_scale = unit.power.max.max(1.);
        if let Some(machine) = machine
            && running.max > 0.
            && running.min <= running.max
        {
            // The energy balance below holds the most that a turbine gives.
            let surfaces = match unit.mode {
                UnitMode::Generate => &[&machine.least][..],
                UnitMode::Pump => &[&machine.least, &machine.most],
            };
            let power = self.network.power[g][t];
            let laws = (surfaces, &machine.discharge[..]);
            self.run((t, j, g), laws, [from, behind], (q, power), price)?;
        }
        let turbine = machine.filter(|_| unit.mode == UnitMode::Generate);
        let Some(Machine { most: surface, .. }) = turbine else {
            model.fix(outlet, 0.)?;
            self.product(t, x, (q, flow), from, Side::Above)?;
            let top = flow.max * from.range.max.max(0.) / s;
            let low = (flow.max * from.range.min / s).min(0.);
            model.set_bounds(drawn, low, top)?;
            step.leaving[source] = step.leaving[source] + x;
            return Ok(());
        };
        // Heads are received above the least level behind the machines.
        let lowest = behind.range.min;
        let rise = behind.range.max - lowest;
        model.set_bounds(outlet, 0., flow.max * rise / s)?;
        if rise > 0. {
            let head = Head {
                h: behind.h - lowest,
                range: Bounds::new(0., rise),
            };
            self.product(t, y, (q, flow), head, Side::Above)?;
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
        self.product(t, x + y, (q, flow), from, Side::Below)?;
        self.product(t, x + y, (q, flow), from, Side::Above)?;
        let on = self.master.on[[g, j]].into();
        self.product_running(x + y, q, (on, running.min), from);
        let reservoirs = topology.nodes.reservoirs();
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
                (x + y) / s <= (q * low + (step.head[r].h - low) * flow.max) / s
            );
        }
        step.leaving[source] = step.leaving[source] + x + y;

        if running.max <= 0. || running.min > running.max {
            return Ok(());
        }
        self.hold(Power {
            surface: Arc::clone(surface),
            power: id(self.master.power[[g, t]].into()),
            flow: id(self.master.flow[[g, t]].into()),
            on: id(self.master.on[[g, j]].into()),
            energy: id(drawn),
            source: self.argument(from.h, from.range)?,
            behind: down,
            datum: self.datum[source],
            range: running,
            supply: self.domains[t][root].max - self.datum[source],
            resistance,
            limit: limits.power.max,
            power_scale,
            flow_scale: self.master.flow_scale,
            energy_scale: s,
            hours: problem.mesh.dt[t],
            price,
        });
        Ok(())
    }

    /// Energy entering tunnel `e` at its source and lost to friction in it.
    fn convey(
        &self,
        step: &mut Step<'m>,
        e: usize,
        entering: Expr<'m>,
        lost: Expr<'m>,
        branches: &mut [Branch<'m>],
    ) -> Result<(), Error> {
        let (problem, model, s) = (self.problem, self.model, self.s);
        let t = step.t;
        let topology = &problem.data.topology;
        let tunnel = &topology.tunnels[e];
        let a = tunnel.source();
        if tunnel.link().is_none() && !self.is_junction(a) {
            // A free fall leaves a reservoir like a commanded release.
            model.fix(entering, 0.)?;
            model.fix(lost, 0.)?;
            return Ok(());
        }
        let from = step.head[a];
        let q = self.network.tunnel[e][t];
        let rated = self.master.tunnel_bounds(problem, e, t);
        let positions = &problem.data.operating.tunnels[e][step.j].positions;
        let flow = flow_range(rated, positions.iter().all(|p| p.conducts), branches);
        let (x, loss) = (entering * s, lost * s);
        let span = greatest(flow) * greatest(from.range) / s;
        model.set_bounds(entering, -span, span)?;
        self.product(t, x, (q, flow), from, Side::Above)?;
        let Some(link) = tunnel.receiving_link() else {
            // The water leaves for a river.
            model.fix(lost, 0.)?;
            step.leaving[a] = step.leaving[a] + x;
            return Ok(());
        };
        let b = link.ends[1];
        let to = step.head[b];
        self.product(t, x, (q, flow), from, Side::Below)?;
        self.product(t, x - loss, (q, flow), to, Side::Below)?;
        self.product(t, x - loss, (q, flow), to, Side::Above)?;
        step.leaving[a] = step.leaving[a] + x;
        step.leaving[b] = step.leaving[b] - x + loss;

        for branch in branches.iter_mut() {
            // At levels known from storage, discharge and level difference
            // determine each other at a given position.
            branch.entering = Some((
                id(self.master.tunnel[[e, t]].into()),
                id(entering),
                self.datum[a],
            ));
        }
        self.friction(step, e, (q, flow), lost, branches)
    }

    /// Energy lost to friction in tunnel `e` at a flow, in each open gate position.
    fn friction(
        &self,
        step: &Step<'m>,
        e: usize,
        (q, flow): (Expr<'m>, Bounds),
        lost: Expr<'m>,
        branches: &mut [Branch<'m>],
    ) -> Result<(), Error> {
        let (problem, model, s, t) = (self.problem, self.model, self.s, step.t);
        let link = problem.data.topology.tunnels[e].receiving_link();
        let [from, to] = link.expect("a tunnel to a node").ends.map(|n| step.head[n]);
        // R|q|³ is convex: no loss exceeds its chord at the largest R.
        let positions = &problem.data.operating.tunnels[e][step.j].positions;
        let open = positions.iter().filter(|p| p.conducts);
        let largest = open.map(|p| p.resistance_max).fold(0., f64::max);
        // Near its sill a passage has no largest R, but the ends limit the loss.
        let cube = |q: f64| largest * q.abs().powi(3);
        let drop = Bounds::new(from.range.min - to.range.max, from.range.max - to.range.min);
        let most = if largest.is_finite() {
            cube(greatest(flow))
        } else {
            greatest(flow) * greatest(drop)
        };
        model.set_bounds(lost, 0., most / s)?;
        if flow.max > flow.min && largest.is_finite() {
            let slope = (cube(flow.max) - cube(flow.min)) / (flow.max - flow.min);
            let offset = cube(flow.min) - slope * flow.min;
            constraint!(model, lost <= (q * slope + offset) / s);
        }
        let several = branches.len() > 1;
        let supplied = self.supplied(e, step.j);
        let mut sum = self.network.zero;
        for branch in branches {
            if largest.is_finite() {
                let unit = self.network.head_unit;
                self.hold(Relation {
                    y: self.form(from.h - to.h)?,
                    shape: Shape::Curve {
                        curve: Curve::Friction(Bounds::new(
                            branch.resistance,
                            branch.resistance_max,
                        )),
                        x: self.argument(branch.flow * branch.flow_scale, branch.range)?,
                    },
                    chosen: branch.chosen.map(|chosen| (chosen, drop)),
                    scale: unit,
                    worth: self
                        .form(branch.flow * branch.flow_scale)?
                        .scaled(self.worth(t) * unit),
                });
            }
            let share = if several {
                column(model, Bounds::new(0., most / s))?
            } else {
                lost
            };
            sum = sum + share;
            branch.loss = Some(id(share));
            if branch.resistance > 0. {
                self.hold(Friction {
                    flow: id(branch.flow),
                    loss: id(share),
                    chosen: branch.chosen,
                    resistance: branch.resistance,
                    range: flow,
                    supplied: supplied.clone().filter(|_| branch.chosen.is_none()),
                    flow_scale: self.master.flow_scale,
                    energy_scale: s,
                    hours: problem.mesh.dt[t],
                    price: greatest_price(problem),
                });
            }
        }
        if several {
            constraint!(model, sum == lost);
        }
        Ok(())
    }

    /// The open positions of a passage between the heads of this step.
    fn passage(
        &self,
        step: &Step<'m>,
        e: usize,
        branches: &mut [Branch<'m>],
        positions: &[Position],
    ) -> Result<(), Error> {
        let topology = &self.problem.data.topology;
        let tunnel = &topology.tunnels[e];
        let Some(passage) = tunnel.passage() else {
            return Ok(());
        };
        let source = self.end(step, tunnel.source())?;
        let (target, falls) = match tunnel {
            PreparedTunnel::Link(link) => (self.end(step, link.ends[1])?, false),
            PreparedTunnel::Fall(_) => (Argument::at(passage.outlet_floor()), true),
        };
        let highest = source.range.max.max(target.range.max);
        let wet = |branch: &&mut Branch<'m>| !falls || branch.range.max > 0.;
        for branch in branches.iter_mut().filter(wet) {
            let openings = positions[branch.position].range;
            if !falls {
                // No level in the passage exceeds those at its ends.
                branch.resistance = passage.law(openings.max).least_loss(highest);
            }
            self.hold(PassageStep {
                flow: id(branch.flow),
                chosen: branch.chosen,
                range: branch.range,
                openings,
                source: source.clone(),
                target: target.clone(),
                falls,
                passage: Arc::clone(passage),
                scale: self.master.flow_scale,
                // The flow is worth its energy over the whole drop of the watercourse.
                worth: self.worth(step.t) * self.s,
            });
        }
        Ok(())
    }

    /// Elevation of node `n` with its range.
    fn end(&self, step: &Step<'m>, n: usize) -> Result<Argument, Error> {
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
        self.elevation(step, n, range)
    }

    fn elevation(&self, step: &Step<'m>, n: usize, range: Bounds) -> Result<Argument, Error> {
        self.argument(step.head[n].h + self.datum[n], range)
    }

    /// Hold limits that apply at every moment at both ends of a step, where the level of a
    /// lake is furthest from its mean: those on the head of a junction, and those on the
    /// power and the discharge of a machine at its head.
    fn keep_limits(&self, step: &Step<'m>, machines: &[Option<Machine>]) -> Result<(), Error> {
        for vertex in [step.t, step.t + 1] {
            let end = End {
                step,
                vertex,
                heads: RefCell::new(vec![None; self.group.len()]),
            };
            self.keep_junctions(&end)?;
            for (g, machine) in machines.iter().enumerate() {
                if let Some(machine) = machine {
                    self.keep_machine(&end, g, machine)?;
                }
            }
        }
        Ok(())
    }

    fn keep_junctions(&self, end: &End<'_, 'm>) -> Result<(), Error> {
        let nodes = self.problem.data.topology.nodes;
        for (n, limits) in nodes
            .junctions()
            .zip(&self.problem.data.operating.junctions)
        {
            let Some(reach) = self.range_at(end, n) else {
                continue;
            };
            let (limits, datum) = (limits[end.step.j], self.datum[n]);
            let limits = Bounds::new(limits.min - datum, limits.max - datum);
            if limits.min <= reach.min && reach.max <= limits.max {
                continue;
            }
            let unit = self.network.head_unit;
            let here = self.head_at(end, n)? / unit;
            if limits.min > reach.min {
                constraint!(self.model, here >= limits.min / unit);
            }
            if limits.max < reach.max {
                constraint!(self.model, here <= limits.max / unit);
            }
        }
        Ok(())
    }

    fn keep_machine(&self, end: &End<'_, 'm>, g: usize, machine: &Machine) -> Result<(), Error> {
        let step = end.step;
        let (problem, t, j) = (self.problem, step.t, step.j);
        let topology = &problem.data.topology;
        let units = &problem.case().system.units;
        let p = topology.unit_plants[g];
        let plant = &topology.plants[p];
        let [source, target] = plant.ends;
        let running = problem.unit_discharge_bounds(g, j);
        // A pump of fixed speed follows the head, and then the outlet does.
        let follows = |&g: &usize| units[g].pump_characteristic.is_some();
        let reached = |n: usize| {
            let domain =
                self.domains[t][n].add_scaled(-1., Bounds::new(self.datum[n], self.datum[n]));
            let reach = limits::intersect(self.range_at(end, n)?, domain);
            (reach.min <= reach.max).then_some(reach)
        };
        let (Some(from), Some(to)) = (reached(source), reached(target)) else {
            return Ok(());
        };
        if running.max <= 0. || running.min > running.max || plant.units.iter().any(follows) {
            return Ok(());
        }
        // The loss in an outlet is constant if it depends on the discharge alone.
        let datum = self.datum[target];
        let behind = match &plant.outlet {
            None => to,
            Some(outlet) if outlet.resistance().is_some() => {
                let (_, flow) = self.discharge(t, p, |_| self.network.zero);
                let receiving = Bounds::new(to.min + datum, to.max + datum);
                let levels = outlet.outlet_levels(flow, receiving);
                Bounds::new(levels.min - datum, levels.max - datum)
            }
            Some(_) => return Ok(()),
        };

        // Power rises with the discharge and the head.
        let (power, head) = (
            problem.data.operating.units[g][j].power,
            self.gross(g, [from, behind]),
        );
        let exceeds = machine.least.value(running.max, head.max) > power.max;
        let falls_short = machine.least.value(running.min, head.min) < power.min;
        if !exceeds && !falls_short && machine.discharge.is_empty() {
            return Ok(());
        }
        let heads = [
            Head {
                h: self.head_at(end, source)?,
                range: from,
            },
            Head {
                h: step.behind[p].h + self.head_at(end, target)? - step.head[target].h,
                range: behind,
            },
        ];
        let (q, on) = (self.network.flow[g][t], self.network.unit_on[g][j]);
        let price = greatest_price(problem);
        let hold = |surfaces: &[&Arc<PowerSurface>], limits: &[Arc<DischargeLimit>], most: f64| {
            self.run((t, j, g), (surfaces, limits), heads, (q, on * most), price)
        };
        hold(&[], &machine.discharge, 0.)?;
        if exceeds {
            hold(&[&machine.least], &[], power.max)?;
        }
        if falls_short {
            hold(&[&machine.most], &[], power.min)?;
        }
        Ok(())
    }

    /// Range of the head of node `n` at one end of a step, above the datum, or none if the
    /// flows at the node can change for other reasons than the levels.
    ///
    /// The units hold their discharge. If all levels around a pressure network rose by the
    /// same height, its heads would rise by it and its flows would stay. Every head rises
    /// with each level, so a junction moves no more than the level that moves most.
    fn range_at(&self, end: &End<'_, 'm>, n: usize) -> Option<Bounds> {
        let mean = |n: usize| end.step.head[n].range;
        if self.is_junction(n) {
            let nodes = self.problem.data.topology.nodes;
            let around = nodes.surfaces().filter(|&r| self.group[r] == self.group[n]);
            let moved = around.map(|r| {
                let level = self.level_range(r, end);
                Bounds::new(level.min - mean(r).max, level.max - mean(r).min)
            });
            let moved = moved.reduce(Bounds::hull)?;
            return self
                .steady(n, end.step.j)
                .then(|| mean(n).add_scaled(1., moved));
        }
        Some(self.level_range(n, end))
    }

    /// Range of the level of a lake or a boundary at one end of a step, above the datum.
    fn level_range(&self, n: usize, end: &End<'_, 'm>) -> Bounds {
        let Some(lake) = self.problem.case().system.reservoirs.get(n) else {
            return end.step.head[n].range;
        };
        let volumes = self.network.vertex_domain[n][end.vertex];
        let level = |v: f64| lake.level.trial_level(v) - self.datum[n];
        Bounds::new(level(volumes.min), level(volumes.max))
    }

    /// Head of node `n` at one end of a step, if that has a `range_at`. Below a single lake
    /// the flows and losses are those of the whole step, and the head moves with the level:
    ///
    /// ```text
    ///   h_junction(τ) = h_junction + level(V(τ)) − h_lake
    /// ```
    fn head_at(&self, end: &End<'_, 'm>, n: usize) -> Result<Expr<'m>, Error> {
        if let Some(h) = end.heads.borrow()[n] {
            return Ok(h);
        }
        let step = end.step;
        let h = if self.is_junction(n) {
            let Some(r) = self.sole_supply(n) else {
                return self.network_at(end, n);
            };
            step.head[n].h + self.head_at(end, r)? - step.head[r].h
        } else if let Some(lake) = self.problem.case().system.reservoirs.get(n) {
            let Bounds { min, max } = lake.storage;
            let volume = self.network.storage[n][end.vertex] * (max - min) + min;
            let volumes = self.network.vertex_domain[n][end.vertex];
            let moment = [(volume, volume, 1.)];
            let through = (step.t, self.drawn(n, step.t));
            self.level(n, &moment, volumes, through)?.h
        } else {
            step.head[n].h
        };
        end.heads.borrow_mut()[n] = Some(h);
        Ok(h)
    }

    /// Heads of the pressure network of junction `n` at one end of a step, and that of `n`.
    /// The units draw what they draw during the whole step, but the flows in the tunnels
    /// belong to the levels at this moment:
    ///
    /// ```text
    ///   tunnel     h_a − h_b = R Q|Q|
    ///   junction   Σ Q in − Σ Q out = drawn by the units
    /// ```
    fn network_at(&self, end: &End<'_, 'm>, n: usize) -> Result<Expr<'m>, Error> {
        let (topology, step) = (&self.problem.data.topology, end.step);
        let (unit, t) = (self.network.head_unit, step.t);
        let junctions = topology.nodes.junctions();
        let inside: Vec<_> = junctions
            .filter(|&v| self.group[v] == self.group[n])
            .collect();
        for &v in &inside {
            let range = self.range_at(end, v).expect("a steady network");
            let range = Bounds::new(range.min / unit, range.max / unit);
            end.heads.borrow_mut()[v] = Some(column(self.model, range)? * unit);
        }
        let mut supplied = vec![self.network.zero; self.group.len()];
        for (e, tunnel) in topology.tunnels.iter().enumerate() {
            let Some(link) = tunnel.receiving_link() else {
                continue;
            };
            let [a, b] = link.ends;
            if !inside.contains(&a) && !inside.contains(&b) {
                continue;
            }
            let operating = &self.problem.data.operating.tunnels[e][step.j];
            let [from, to] = [a, b].map(|v| self.range_at(end, v).expect("a steady network"));
            let position = &operating.positions[0];
            let flow = position.discharge_bounds(from, to, operating.flow(position));
            let scale = self.master.flow_scale;
            let bounds = Bounds::new(flow.min / scale, flow.max / scale);
            let q = column(self.model, bounds)? * scale;
            supplied[a] = supplied[a] - q;
            supplied[b] = supplied[b] + q;
            self.hold(Relation {
                y: self.form(self.head_at(end, a)? - self.head_at(end, b)?)?,
                shape: Shape::Curve {
                    curve: Curve::Friction(Bounds::new(
                        position.resistance,
                        position.resistance_max,
                    )),
                    x: self.argument(q, flow)?,
                },
                chosen: None,
                scale: unit,
                worth: self
                    .form(self.network.tunnel[e][t])?
                    .scaled(self.worth(t) * unit),
            });
        }
        for &v in &inside {
            let units = topology.unit_incidence[v].iter();
            let sum = units.fold(supplied[v], |sum, &(g, sign)| {
                sum + self.network.flow[g][t] * sign
            });
            constraint!(self.model, sum / self.master.flow_scale == 0.);
        }
        Ok(end.heads.borrow()[n].expect("a junction of the network"))
    }

    /// Whether the flows around junction `n` change during a step only with the levels of
    /// the lakes, by laws that [`Self::network_at`] can state. A pump of fixed speed follows
    /// the head, and the loss of a passage that may run partly full follows the level. A
    /// gate with a choice of positions is not covered between several lakes.
    fn steady(&self, n: usize, j: usize) -> bool {
        let data = &self.problem.data;
        let inside = |v: usize| self.group[v] == self.group[n];
        let units = self.problem.case().system.units.iter().enumerate();
        let follows = units
            .filter(|(_, unit)| unit.pump_characteristic.is_some())
            .any(|(g, _)| data.topology.plant_of(g).ends.into_iter().any(inside));
        let alone = self.sole_supply(n).is_some();
        let tunnels = data.topology.tunnels.iter().zip(&data.operating.tunnels);
        let mut around = tunnels.filter(|(tunnel, _)| inside(tunnel.source()));
        let held = around.all(|(tunnel, operating)| match tunnel.receiving_link() {
            Some(link) if link.loss.passage().is_none() => {
                let positions = &operating[j].positions;
                alone
                    || (positions.len() == 1
                        && positions[0].conducts
                        && positions[0].range.min > 0.)
            }
            Some(_) => false,
            // A free fall takes water by the level of a lake, or of a junction.
            None => !self.is_junction(tunnel.source()),
        });
        held && !follows
    }

    /// Water that unit `g` delivers to a junction arrives with its head.
    fn deliver(&self, step: &mut Step<'m>, g: usize) -> Result<(), Error> {
        let topology = &self.problem.data.topology;
        let target = topology.plant_of(g).ends[1];
        if self.is_junction(target) && topology.unit_incidence[target].contains(&(g, 1.)) {
            let (q, to, s) = (self.network.flow[g][step.t], step.head[target], self.s);
            let most = self.problem.data.operating.units[g][step.j]
                .flow
                .max
                .max(0.);
            let span = most * greatest(to.range) / s;
            let arriving = column(self.model, Bounds::new(-span, span))? * s;
            self.product(
                step.t,
                arriving,
                (q, Bounds::new(0., most)),
                to,
                Side::Below,
            )?;
            step.leaving[target] = step.leaving[target] - arriving;
        }
        Ok(())
    }

    /// Mean head of reservoir `r` over part of a step, during which the flow
    /// `through` moves at this head. The average of the level over a straight
    /// volume path lies between any two lines that enclose the curve.
    fn lake_head(
        &self,
        r: usize,
        t: usize,
        terms: &[(usize, usize, f64)],
        through: Expr<'m>,
    ) -> Result<Head<'m>, Error> {
        let volume = |k: usize| self.network.path_volume(self.problem, r, t, k);
        let segments = terms
            .iter()
            .map(|&(a, b, weight)| (volume(a), volume(b), weight));
        let volumes = self.network.storage_domain[r][t];
        self.level(r, &segments.collect::<Vec<_>>(), volumes, (t, through))
    }

    /// Mean head of reservoir `r` over segments of its volume path, each with its ends and
    /// weight. An error is worth the energy of the flow that moves at it in a step.
    fn level(
        &self,
        r: usize,
        segments: &[(Expr<'m>, Expr<'m>, f64)],
        volumes: Bounds,
        (t, through): (usize, Expr<'m>),
    ) -> Result<Head<'m>, Error> {
        let (unit, zero) = (self.network.head_unit, self.datum[r]);
        let curve = &self.problem.case().system.reservoirs[r].level;
        let level = |v: f64| curve.trial_level(v) - zero;
        let range = Bounds::new(level(volumes.min), level(volumes.max));
        if volumes.max <= volumes.min {
            let h = self.network.zero + range.min;
            return Ok(Head { h, range });
        }
        let whole: f64 = segments.iter().map(|&(_, _, weight)| weight).sum();
        if let StorageCurve::Polynomial {
            curvature: 0.,
            slope,
            ..
        } = curve
        {
            let mean = segments
                .iter()
                .fold(self.network.zero, |sum, &(a, b, weight)| {
                    sum + (a + b) * (weight / whole / 2.)
                });
            let h = (mean - volumes.min) * *slope + range.min;
            return Ok(Head { h, range });
        }
        let h = column(self.model, Bounds::new(range.min / unit, range.max / unit))? * unit;
        let segment = |&(a, b, weight): &(Expr<'m>, Expr<'m>, f64)| {
            Ok(Segment {
                ends: [self.form(a)?, self.form(b)?],
                weight: weight / whole,
            })
        };
        self.hold(MeanLevel {
            head: self.form(h)?,
            curve: curve.clone(),
            zero,
            volumes,
            path: segments.iter().map(segment).collect::<Result<_, Error>>()?,
            scale: unit,
            worth: self.form(through)?.scaled(self.worth(t) * unit),
        });
        Ok(Head { h, range })
    }

    /// Flows that arrive of releases into rivers whose delay depends on the flow.
    fn delayed_arrivals(&self) -> Result<(), Error> {
        let (problem, scale) = (self.problem, self.master.flow_scale);
        let routing = &problem.routing;
        let hours = problem.case().grid.windows(2).map(|t| t[1] - t[0]);
        // The water is worth its energy over the whole drop of the watercourse.
        let energy = hours.fold(0., f64::max) * WATER_WEIGHT * self.s;
        for (k, transfer) in routing.transfers.iter().enumerate() {
            let TransferEquation::Fraction { flow, fraction, .. } = transfer else {
                continue;
            };
            if fraction.linear_coefficient().is_some() {
                continue;
            }
            let (columns, zero) = (self.network.columns, self.network.zero);
            let references = &fraction.references;
            let reached = flow.bounds(&self.master.column_bounds);
            let least = reached.min.max(references[0]);
            let most = reached.max.min(references[references.len() - 1]);
            self.hold(Relation {
                y: self.form(columns[routing.discharges.len + k])?,
                shape: Shape::Curve {
                    curve: Curve::Arriving(Arc::clone(fraction)),
                    x: self.argument(
                        linear_expression(flow, columns, zero),
                        Bounds::new(least, most.max(least)),
                    )?,
                },
                chosen: None,
                scale,
                worth: VariableForm::constant(greatest_price(problem) * energy),
            });
        }
        Ok(())
    }

    /// `Ψ(V[t]) / s` for each reservoir and hydraulic vertex.
    fn stored_energy(&self) -> Result<Vec<Vec<Expr<'m>>>, Error> {
        let (problem, model, s) = (self.problem, self.model, self.s);
        let system = &problem.case().system;
        let nt = problem.mesh.dt.len();
        let price = greatest_price(problem);
        variable!(model, energy_content[r in 0..system.reservoirs.len(), t in 0..=nt]);
        for (r, lake) in system.reservoirs.iter().enumerate() {
            let volume = lake.storage;
            let stored = Curve::Stored {
                curve: lake.level.clone(),
                zero: self.datum[r],
                start: lake.initial_storage,
            };
            // One unit of the scaled row is one scaled energy flux for an hour.
            let unit = 3600. * s;
            for t in 0..=nt {
                let range = self.network.vertex_domain[r][t];
                let e = energy_content[[r, t]];
                let (low, high) = (stored.at(range.min).max, stored.at(range.max).max);
                let pad = LINEAR * low.abs().max(high.abs()).max(unit);
                model.set_bounds(e, (low - pad) / unit, (high + pad) / unit)?;
                if range.max <= range.min {
                    continue;
                }
                let v = self.network.storage[r][t] * (volume.max - volume.min) + volume.min;
                self.hold(Relation {
                    y: self.form((e * unit).into())?,
                    shape: Shape::Curve {
                        curve: stored.clone(),
                        x: self.argument(v, range)?,
                    },
                    chosen: None,
                    scale: unit,
                    // One m³ falling one metre yields `WATER_WEIGHT / 3600` MWh.
                    worth: VariableForm::constant(price * WATER_WEIGHT / 3600. * unit),
                });
            }
        }
        let stored = (0..system.reservoirs.len())
            .map(|r| {
                (0..=nt)
                    .map(|t| (energy_content[[r, t]] * 3600.).into())
                    .collect()
            })
            .collect();
        Ok(stored)
    }

    /// Mean rate at which water arrives in reservoir `r` during a step at the level of the
    /// lake, less the releases and free falls that leave it at that level.
    fn arrivals(&self, r: usize, t: usize) -> LinearForm {
        let problem = self.problem;
        let (routing, topology) = (&problem.routing, &problem.data.topology);
        let mut arrivals = routing.reservoir_net[r][t].clone();
        arrivals.constant += problem.data.operating.reservoirs[r].inflow[problem.mesh.interval[t]];
        for &(e, sign) in &topology.tunnel_incidence[r] {
            if topology.tunnels[e].link().is_none() {
                let fall = routing.discharges.tunnel(e, t);
                arrivals.add_scaled(&LinearForm::variable(fall, sign), 1.);
            }
        }
        for &(g, sign) in &topology.unit_incidence[r] {
            if sign > 0. {
                let unit = routing.discharges.unit(g, t);
                arrivals.add_scaled(&LinearForm::variable(unit, sign), 1.);
            }
        }
        arrivals
    }

    /// Mean of `arrival × head` over a step of length `T`, above the datum. Withdrawals
    /// count as negative arrivals, and they are constant. Let `I` be the mean rate, `h` the
    /// mean head and `V` the volume. As `V′` is the rate less a constant, and `h dV = dΨ`,
    ///
    /// ```text
    ///   mean(arrival × head) = I h + mean((arrival − I) (head − h))
    ///                        = I h + mean(V′ head) − mean(V′) h
    ///                        = I h + ΔV / T (ΔΨ / ΔV − h)
    /// ```
    ///
    /// Here `ΔΨ / ΔV` is the mean head on a straight path between the same volumes. It
    /// differs from `h` by no more than the departure of the path from that line can lift
    /// the level, and not at all if the rate is constant.
    fn arriving_energy(&self, step: &Step<'m>, r: usize) -> Result<Expr<'m>, Error> {
        let (network, problem, t) = (self.network, self.problem, step.t);
        let ranges = &self.master.column_bounds;
        let path = &problem.routing.storage_shape[r][t];
        let level = &problem.case().system.reservoirs[r].level;
        let domain = network.storage_domain[r][t];
        let mean = self.arrivals(r, t);
        let rate = linear_expression(&mean, network.columns, network.zero);
        let bounds = mean.bounds(ranges);
        let pad = LINEAR * greatest(bounds).max(1.);
        let bounds = Bounds::new(bounds.min - pad, bounds.max + pad);
        let around = step.head[r];
        let total = if mean.coefficients.is_empty() {
            around.h * mean.constant
        } else {
            self.carried(t, (rate, bounds), around)?
        };

        let departures = path.iter().map(|(_, c)| greatest(c.bounds(ranges)));
        let lift = steepest(level, domain) * departures.fold(0., f64::max);
        if lift == 0. {
            return Ok(total);
        }
        let [start, end] = [0, path.len() - 1].map(|k| network.path_volume(problem, r, t, k));
        let net = (end - start) / (3600. * problem.mesh.dt[t]);
        let most = self.pressurized(r, t) + greatest(bounds);
        let straight = self.level(r, &[(start, end, 1.)], domain, (t, net))?;
        // Columns of their own, as a difference is known far better than its parts.
        let own = |x: Expr<'m>, most: f64, unit: f64| -> Result<_, Error> {
            let value = column(self.model, Bounds::new(-most / unit, most / unit))?;
            constraint!(self.model, value == x / unit);
            Ok((value * unit, Bounds::new(-most, most)))
        };
        let net = own(net, most, self.master.flow_scale)?;
        let (h, range) = own(straight.h - around.h, lift, network.head_unit)?;
        Ok(total + self.carried(t, net, Head { h, range })?)
    }

    /// No more than the energy that a flow carries at a head.
    fn carried(
        &self,
        t: usize,
        flow: (Expr<'m>, Bounds),
        head: Head<'m>,
    ) -> Result<Expr<'m>, Error> {
        let span = greatest(flow.1) * greatest(head.range) / self.s;
        let energy = column(self.model, Bounds::new(-span, span))? * self.s;
        self.product(t, energy, flow, head, Side::Below)?;
        Ok(energy)
    }

    /// The units that draw all water of tunnel `e`, in interval `j`.
    fn supplied(&self, e: usize, j: usize) -> Option<Supplied> {
        let topology = &self.problem.data.topology;
        let ends = topology.tunnels[e].receiving_link()?.ends;
        let units = ends.into_iter().find_map(|end| self.drawn_beyond(e, end))?;
        let most = |&g: &usize| self.problem.unit_discharge_bounds(g, j).max.max(0.);
        let mut sizes: Vec<f64> = units.iter().map(most).collect();
        sizes.sort_unstable_by(|a, b| b.total_cmp(a));
        let sum = |m: usize| sizes[..m].iter().sum();
        let on = units.iter().map(|&g| id(self.master.on[[g, j]].into()));
        Some(Supplied {
            on: on.collect(),
            capacity: (0..=sizes.len()).map(sum).collect(),
        })
    }

    /// The units beyond the end `node` of tunnel `e`, if its water can go
    /// nowhere else and no other water arrives there.
    fn drawn_beyond(&self, e: usize, node: usize) -> Option<Vec<usize>> {
        let topology = &self.problem.data.topology;
        let (mut units, mut seen) = (vec![], vec![]);
        let mut pending = vec![(e, node)];
        while let Some((from, n)) = pending.pop() {
            if !self.is_junction(n) || seen.contains(&n) {
                return None;
            }
            seen.push(n);
            for &(g, sign) in &topology.unit_incidence[n] {
                if sign > 0. {
                    return None;
                }
                units.push(g);
            }
            for &(k, _) in topology.tunnel_incidence[n].iter().filter(|t| t.0 != from) {
                pending.push((k, topology.tunnels[k].receiving_link()?.across(n)));
            }
        }
        (!units.is_empty()).then_some(units)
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
