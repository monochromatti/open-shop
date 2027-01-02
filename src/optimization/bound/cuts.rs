//! Laws of the energy account that are added where a solution of the master
//! violates them.
//!
//! ```text
//!   friction    loss ≥ 3 R q|q| Q − 2 R |q|³                 tangent at Q = q
//!               loss ≥ a |Q| − c₀ − c₁ Σ on_g                supply of units only
//!   passage     Q ≤ α H_s + β H_r + γ                        passages.rs
//!   unit        P ≤ α x + a q + c · on                       surface.rs
//! ```

use super::local::{Law, Region};
use super::passages::PassageStep;
use super::scip::{LocalCut, Node};
use super::surface::{Plane, PowerSurface, Reach};
use crate::hydraulics::physics::WATER_WEIGHT;
use crate::numerics::accuracy::{EQUATION, GAP_SHARE, LINEAR, PHYSICAL};
use crate::{Bounds, numerics::enclose};
use oximo::prelude::*;

/// `Σ terms ≤ upper`. It says nothing about where it holds, so it can be added
/// nowhere before that is declared: as a [`Cut`] of the whole case, or below a
/// node of the tree with [`Node::confine`](super::scip::Node::confine).
pub(super) struct Inequality {
    pub terms: Vec<(VarId, f64)>,
    pub upper: f64,
}

/// A row that every schedule of the case obeys.
pub(super) struct Cut(pub Inequality);

impl Inequality {
    /// `Σ terms − upper` at a point.
    pub fn excess(&self, x: impl Fn(VarId) -> f64) -> f64 {
        self.terms.iter().map(|&(v, a)| a * x(v)).sum::<f64>() - self.upper
    }

    /// Add the row to a model, unless it has no terms.
    pub fn add(self, model: &Model) {
        if !self.terms.is_empty() {
            let mut sum = model.affine_builder();
            for (v, a) in self.terms {
                sum.add_term(a, model.variable_handle(v));
            }
            constraint!(model, sum.build() <= self.upper);
        }
    }
}

/// The row that every plan but some obeys. It bounds nothing by itself.
pub(super) struct Exclusion(pub Inequality);

pub(super) struct UnitStep {
    pub power: VarId,
    pub flow: VarId,
    pub on: VarId,
    pub energy: VarId,
    pub reach: Reach,
    pub limit: f64,
}

pub(super) struct UnitRows {
    pub surface: PowerSurface,
    pub power_scale: f64,
    /// Lowest outlet head, tailrace loss included, less the datum.
    pub outlet: Vec<f64>,
    pub steps: Vec<Option<UnitStep>>,
}

/// Friction `loss · w² ≥ R|q|³` of the discharge through one gate position,
/// with `w = 1` where the gate has no choice.
///
/// If all water of the tunnel goes to the units `g ∈ S`, a unit that runs for a
/// fraction of the step would seem to cost less friction than its flow while
/// it runs. At most `F_m = max a q − R q³` over `0 ≤ q ≤ C_m` can be missing
/// from `a |Q|` while `m` units run, where `C_m` adds up the `m` largest
/// capacities. `F_m` is concave in `m`, so a line through two neighbours lies
/// above the others:
///
/// ```text
///   loss ≥ a |Q| − F_k − (F_{k+1} − F_k) (Σ_g on_g − k)
/// ```
///
/// For one unit this is `loss ≥ 3 R q² |Q| − 2 R q³ on`.
pub(super) struct TunnelStep {
    /// Hydraulic step.
    pub t: usize,
    pub flow: VarId,
    pub loss: VarId,
    pub chosen: Option<VarId>,
    pub resistance: f64,
    pub range: Bounds,
    /// The units that receive all water of the tunnel, if there are such.
    pub supplied: Option<Supplied>,
}

#[derive(Clone)]
pub(super) struct Supplied {
    pub on: Vec<VarId>,
    /// Greatest discharge of 0, 1, 2, … units together.
    pub capacity: Vec<f64>,
}

/// Columns needed to separate the nonlinear laws.
pub(super) struct EnergyRows {
    pub units: Vec<Option<UnitRows>>,
    pub tunnels: Vec<TunnelStep>,
    pub passages: Vec<PassageStep>,
    pub hours: Vec<f64>,
    /// Highest price, currency per MWh.
    pub price: f64,
    pub flow_scale: f64,
    pub energy_scale: f64,
    /// The laws that get closer rows in the tree.
    pub laws: Vec<Law>,
}

impl EnergyRows {
    /// Income that each law may overstate if all together may overstate it by
    /// `budget`.
    fn part(&self, budget: f64) -> f64 {
        let units = self.units.iter().flatten().count();
        let steps = units * self.hours.len();
        budget / (self.tunnels.len() + self.passages.len() + steps + self.laws.len()).max(1) as f64
    }

    /// The laws beyond which a point lies by more than their part of `budget`,
    /// each with the excess that is worth its part.
    pub(super) fn exceeded(&self, point: &[f64], budget: f64) -> Vec<(&Law, f64)> {
        let part = self.part(budget);
        let laws = self
            .laws
            .iter()
            .map(|law| (law, PHYSICAL.max(part / law.worth_at(point))));
        laws.filter(|(law, tolerance)| law.excess(point) > *tolerance)
            .collect()
    }

    /// Planes around each law before any solution is known. Like the first linear
    /// program they serve a gap of one, here relative to the energy that the greatest
    /// flow yields over the whole drop of the watercourse.
    pub(super) fn initial(&self) -> Vec<Cut> {
        let most = self.energy_scale * WATER_WEIGHT * self.hours.iter().sum::<f64>();
        let part = self.part(GAP_SHARE * most);
        let mut rows: Vec<_> = self.laws.iter().flat_map(|law| law.planes(part)).collect();
        for step in &self.tunnels {
            let (r, tolerance) = (step.resistance, self.power(step.t, part) / WATER_WEIGHT);
            // Below this discharge the loss itself is within the tolerance.
            let least = (tolerance / r).cbrt();
            for end in [step.range.min, step.range.max] {
                if end.abs() <= least {
                    continue;
                }
                let range = Bounds::new(least, end.abs());
                let height = |&q: &f64, x: f64| r * q * q * (2. * q - 3. * x);
                for q in enclose(range, tolerance, Some, height) {
                    let q = q.copysign(end);
                    rows.push(match &step.supplied {
                        Some(units) if units.on.len() == 1 => self.supply_row(step, units, 0, q),
                        _ => self.loss_tangent(step, q),
                    });
                }
            }
        }
        let planes = |unit: &UnitRows| {
            let steps = unit.steps.iter().enumerate();
            let steps = steps.filter_map(|(t, step)| Some((t, step.as_ref()?)));
            let planes = steps.flat_map(|(t, step)| {
                let reach = step.above(unit.outlet[t]);
                let tolerance = self.power(t, part);
                let head = |q: f64| reach.top(q).max(reach.head.min);
                let touch = |q: f64| {
                    let at = [q, head(q)];
                    unit.surface.touching(&reach, step.limit, at, tolerance)
                };
                let height = |p: &Plane, q: f64| (p.energy * head(q) + p.flow) * q + p.on;
                let planes = enclose(reach.flow, tolerance, touch, height);
                let planes = planes.into_iter();
                planes.map(move |p| self.plane_row(unit, step, unit.outlet[t], p))
            });
            planes.collect::<Vec<_>>()
        };
        std::thread::scope(|scope| {
            let units = self.units.iter().flatten();
            let units: Vec<_> = units.map(|unit| scope.spawn(|| planes(unit))).collect();
            for unit in units {
                rows.extend(unit.join().expect("power planes"));
            }
        });
        rows.into_iter().map(Cut).collect()
    }

    /// Units in the steps in which they may run.
    fn unit_steps(&self) -> impl Iterator<Item = (&UnitRows, usize, &UnitStep)> {
        self.units.iter().flatten().flat_map(|unit| {
            let steps = unit.steps.iter().enumerate();
            steps.filter_map(move |(t, step)| Some((unit, t, step.as_ref()?)))
        })
    }

    /// Power that yields `energy` in step `t`, in MW and MWh, but no less than the error
    /// of the equations.
    fn power(&self, t: usize, energy: f64) -> f64 {
        (energy / self.hours[t]).max(EQUATION * self.energy_scale * WATER_WEIGHT)
    }

    /// Planes that touch the laws near a point of the master and that it violates by
    /// more than is worth their part of `budget`. They hold for every schedule.
    pub(super) fn violated(&self, point: &[f64], budget: f64) -> Vec<Cut> {
        let x = |v: VarId| point[v.index()];
        let exceeded = self.exceeded(point, budget).into_iter();
        let touching = exceeded.filter_map(|(law, tolerance)| law.touching(point, tolerance));
        let mut rows: Vec<_> = touching.collect();
        let energy = self.part(budget) / self.price;
        let excess = |t: usize| self.power(t, energy);
        for step in &self.tunnels {
            if let Some(units) = &step.supplied {
                rows.extend(self.violated_supply(step, units, x, excess(step.t)));
                continue;
            }
            let share = step.chosen.map_or(1., &x);
            if share < PHYSICAL {
                continue;
            }
            let q = x(step.flow) * self.flow_scale / share;
            let loss = x(step.loss) * self.energy_scale;
            let law = share * step.resistance * q.abs().powi(3);
            if loss < law - excess(step.t) / WATER_WEIGHT {
                rows.push(self.loss_tangent(step, q));
            }
        }
        // One m³/s is worth the energy of a head of ordinary size.
        let head = self.energy_scale / self.flow_scale;
        for step in &self.passages {
            let tolerance = excess(step.t) / WATER_WEIGHT / head;
            rows.extend(step.violated(x, self.flow_scale, tolerance));
        }
        let planes = self.unit_steps();
        rows.extend(planes.filter_map(|(unit, t, step)| {
            let reach = step.above(unit.outlet[t]);
            self.violated_plane(unit, t, reach, point, excess(t))
        }));
        rows.into_iter().map(Cut).collect()
    }

    /// `P ≤ α (x − outlet q) + a q + c · on`, with heads above the outlet.
    fn plane_row(&self, unit: &UnitRows, step: &UnitStep, outlet: f64, plane: Plane) -> Inequality {
        let s = unit.power_scale;
        let slope = plane.flow - plane.energy * outlet;
        Inequality {
            terms: vec![
                (step.power, 1.),
                (step.energy, -plane.energy * self.energy_scale / s),
                (step.flow, -slope * self.flow_scale / s),
                (step.on, -plane.on / s),
            ],
            upper: 0.,
        }
    }

    /// Planes over the ranges of a node that its solution violates by more than their
    /// part of `budget`, unless those over the whole case are as close.
    pub(super) fn closer(&self, node: &Node, budget: f64) -> Vec<LocalCut> {
        let Region { point, ranges } = &node.region;
        let laws = self.exceeded(point, budget).into_iter();
        let laws = laws.filter_map(|(law, tolerance)| law.closer(node, tolerance));
        let energy = self.part(budget) / self.price;
        let units = self.unit_steps().filter_map(|(unit, t, step)| {
            let (reach, tolerance) = (step.above(unit.outlet[t]), self.power(t, energy));
            let violated = |reach| self.violated_plane(unit, t, reach, point, tolerance);
            // The flow of a unit that runs, as no other needs a plane.
            let here = ranges[step.flow.index()];
            let least = reach.flow.min.max(here.min * self.flow_scale);
            let most = reach.flow.max.min(here.max * self.flow_scale);
            let flow = Bounds::new(least, most.max(least));
            let row = violated(Reach { flow, ..reach })?;
            violated(reach).is_none().then(|| node.confine(row))
        });
        laws.chain(units).collect()
    }

    /// The plane over `reach` that is lowest at the flow and head of a point of the
    /// master, if the point violates it.
    fn violated_plane(
        &self,
        unit: &UnitRows,
        t: usize,
        reach: Reach,
        point: &[f64],
        tolerance: f64,
    ) -> Option<Inequality> {
        let (step, outlet) = (unit.steps[t].as_ref()?, unit.outlet[t]);
        let x = |v: VarId| point[v.index()];
        let on = x(step.on);
        if on < PHYSICAL {
            return None;
        }
        let power = x(step.power) * unit.power_scale;
        let flow = x(step.flow) * self.flow_scale;
        let energy = x(step.energy) * self.energy_scale - outlet * flow;
        let q = (flow / on).clamp(reach.flow.min, reach.flow.max);
        let z = (energy / flow.max(LINEAR)).clamp(reach.head.min, reach.top(q).max(reach.head.min));
        if power <= on * unit.surface.power(q, z, step.limit) + tolerance {
            return None;
        }
        let surface = &unit.surface;
        let plane = surface.touching(&reach, step.limit, [q, z], tolerance)?;
        (power > plane.energy * energy + plane.flow * flow + plane.on * on + tolerance)
            .then(|| self.plane_row(unit, step, outlet, plane))
    }

    /// The friction row for units that run for a fraction of the step, if a
    /// point of the master violates it.
    fn violated_supply(
        &self,
        step: &TunnelStep,
        units: &Supplied,
        x: impl Fn(VarId) -> f64,
        tolerance: f64,
    ) -> Option<Inequality> {
        let running: f64 = units.on.iter().map(|&on| x(on)).sum();
        let flow = x(step.flow) * self.flow_scale;
        if running < PHYSICAL || flow.abs() < PHYSICAL {
            return None;
        }
        let (k, q) = units.touching(flow.abs(), running);
        let cut = self.supply_row(step, units, k, q.copysign(flow));
        (cut.excess(x) * self.energy_scale > tolerance / WATER_WEIGHT).then_some(cut)
    }

    /// `loss ≥ a |Q| − c₀ − c₁ Σ on`, the line of `Supplied::friction`.
    fn supply_row(&self, step: &TunnelStep, units: &Supplied, k: usize, q: f64) -> Inequality {
        let r = step.resistance / self.energy_scale;
        let [a, idle, each] = units.friction(r, k, q.abs());
        let flow = (step.flow, a.copysign(q) * self.flow_scale);
        let on = units.on.iter().map(|&on| (on, -each));
        Inequality {
            terms: [flow, (step.loss, -1.)].into_iter().chain(on).collect(),
            upper: idle,
        }
    }

    fn loss_tangent(&self, step: &TunnelStep, q: f64) -> Inequality {
        // R|Q|³ ≥ 3 R q|q| Q − 2 R |q|³, with equality at Q = q. A gate
        // position not chosen carries no water, which scales the constant.
        let r = step.resistance / self.energy_scale;
        let constant = 2. * r * q.abs().powi(3);
        let mut terms = vec![
            (step.flow, 3. * r * q * q.abs() * self.flow_scale),
            (step.loss, -1.),
        ];
        let upper = match step.chosen {
            Some(w) => {
                terms.push((w, -constant));
                0.
            }
            None => constant,
        };
        Inequality { terms, upper }
    }
}

impl Supplied {
    /// `a = 3 R q²`, `c₀ = F_k − k c₁` and `c₁ = F_{k+1} − F_k`, for which
    /// `R Q³ ≥ a Q − c₀ − c₁ m` wherever `m` units can take the discharge `Q`.
    fn friction(&self, resistance: f64, k: usize, q: f64) -> [f64; 3] {
        let a = 3. * resistance * q * q;
        let missing = |m: usize| {
            let q = q.min(self.capacity[m]);
            a * q - resistance * q.powi(3)
        };
        let each = missing(k + 1) - missing(k);
        [a, missing(k) - k as f64 * each, each]
    }

    /// The `k` and `q` of the strictest line at a mean discharge `flow > 0`
    /// with `running > 0` units on average. The least loss is reached by `k`
    /// units for one part of the step and `k + 1` for the rest, at equal
    /// discharge if `k` units can take theirs.
    fn touching(&self, flow: f64, running: f64) -> (usize, f64) {
        let k = (running as usize).min(self.on.len() - 1);
        let part = (running - k as f64).max(PHYSICAL);
        let few = self.capacity[k];
        let q = if flow <= few {
            flow
        } else {
            (flow - (1. - part) * few) / part
        };
        (k, q.min(self.capacity[k + 1]))
    }
}

impl UnitStep {
    /// The reachable heads measured above the outlet.
    fn above(&self, outlet: f64) -> Reach {
        Reach {
            head: Bounds::new(self.reach.head.min - outlet, self.reach.head.max - outlet),
            ..self.reach
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Friction stays above the line whichever units run and however much water
    /// they take, and the line gives the loss of units that take turns.
    #[test]
    fn friction_of_a_supply_exceeds_its_line_for_every_number_of_units() {
        for sizes in [&[9.][..], &[20., 12.], &[8., 8., 8.], &[15., 15., 4., 1.]] {
            let n = sizes.len();
            let sum = |m: usize| sizes[..m].iter().sum::<f64>();
            let units = Supplied {
                on: (0..n).map(|g| VarId(g as u32)).collect(),
                capacity: (0..=n).map(sum).collect(),
            };
            for (i, k) in (1..=24).flat_map(|i| (1..=16).map(move |k| (i, k))) {
                let running = (i * n) as f64 / 24.;
                let few = (running as usize).min(n - 1);
                let part = running - few as f64;
                let most = (1. - part) * sum(few) + part * sum(few + 1);
                let flow = most * f64::from(k) / 16.;
                let (k, q) = units.touching(flow, running);
                let [a, idle, each] = units.friction(1., k, q);
                let line = |flow: f64, running: f64| a * flow - idle - each * running;
                for m in 0..=n {
                    for x in (0..=50).map(|i| sum(m) * f64::from(i) / 50.) {
                        assert!(x.powi(3) >= line(x, m as f64) - 1e-6);
                    }
                }
                // `few` units, full if they must be, take turns with one more.
                let first = flow.min(sum(few));
                let rest = (flow - (1. - part) * first) / part.max(PHYSICAL);
                let loss = (1. - part) * first.powi(3) + part * rest.powi(3);
                assert!((line(flow, running) - loss).abs() <= 1e-6 * (1. + loss));
            }
        }
    }
}
