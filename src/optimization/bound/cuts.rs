//! Laws of the energy account that are added where a solution of the master
//! violates them.
//!
//! ```text
//!   friction    loss ≥ 3 R q|q| Q − 2 R |q|³                 tangent at Q = q
//!               loss ≥ a |Q| − c₀ − c₁ Σ on_g                supply of units only
//!   passage     Q ≤ α H_s + β H_r + γ                        passages.rs
//!   unit        P ≤ α x + a q + c · on                       surface.rs
//! ```

use super::local::Law;
use super::scip::{LocalCut, Node};
use crate::hydraulics::physics::WATER_WEIGHT;
use crate::numerics::accuracy::{GAP_SHARE, PHYSICAL};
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
        let terms = self.terms.iter();
        let terms = terms.map(|&(v, a)| model.variable_handle(v) * a);
        if let Some(sum) = terms.reduce(|a, b| a + b) {
            constraint!(model, sum <= self.upper);
        }
    }
}

/// The row that every plan but some obeys. It bounds nothing by itself.
pub(super) struct Exclusion(pub Inequality);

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
pub(super) struct Friction {
    pub flow: VarId,
    pub loss: VarId,
    pub chosen: Option<VarId>,
    pub resistance: f64,
    pub range: Bounds,
    /// The units that receive all water of the tunnel, if there are such.
    pub supplied: Option<Supplied>,
    /// Units of the columns.
    pub flow_scale: f64,
    pub energy_scale: f64,
    pub hours: f64,
    /// Greatest price, currency per MWh.
    pub price: f64,
}

#[derive(Clone)]
pub(super) struct Supplied {
    pub on: Vec<VarId>,
    /// Greatest discharge of 0, 1, 2, … units together.
    pub capacity: Vec<f64>,
}

/// The physical laws of the energy account.
pub(super) struct EnergyRows {
    pub laws: Vec<Box<dyn Law>>,
    pub energy_scale: f64,
    /// Duration of the case.
    pub hours: f64,
}

impl EnergyRows {
    /// Income that each law may overstate if all together may overstate it by
    /// `budget`.
    fn part(&self, budget: f64) -> f64 {
        budget / self.laws.len().max(1) as f64
    }

    /// Income that all laws together may overstate at a point.
    pub(super) fn error(&self, point: &[f64]) -> f64 {
        self.laws.iter().map(|law| law.error(point)).sum()
    }

    /// The laws beyond which a point lies by more than their part of `budget`,
    /// each with the excess that is worth its part.
    pub(super) fn exceeded<'a>(
        &'a self,
        point: &'a [f64],
        budget: f64,
    ) -> impl Iterator<Item = (&'a dyn Law, f64)> {
        let part = self.part(budget);
        let laws = self.laws.iter().map(move |law| {
            let tolerance = PHYSICAL.max(part / law.worth_at(point));
            (law.as_ref(), tolerance)
        });
        laws.filter(|(law, tolerance)| law.excess(point) > *tolerance)
    }

    /// Planes around each law before any solution is known. Like the first linear
    /// program they serve a gap of one, here relative to the energy that the greatest
    /// flow yields over the whole drop of the watercourse.
    pub(super) fn initial(&self) -> Vec<Cut> {
        let most = self.energy_scale * WATER_WEIGHT * self.hours;
        let part = self.part(GAP_SHARE * most);
        let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
        let share = self.laws.len().div_ceil(threads).max(1);
        std::thread::scope(|scope| {
            let shares = self.laws.chunks(share).map(|laws| {
                scope.spawn(move || -> Vec<_> {
                    laws.iter().flat_map(|law| law.initial(part)).collect()
                })
            });
            let shares: Vec<_> = shares.collect();
            let rows = shares.into_iter().map(|rows| rows.join().expect("planes"));
            rows.flatten().map(Cut).collect()
        })
    }

    /// Planes that touch the laws near a point of the master and that it violates by
    /// more than is worth their part of `budget`. Some hold for every schedule, others
    /// are drawn on the ranges of a node.
    pub(super) fn violated(
        &self,
        point: &[f64],
        node: Option<&Node>,
        budget: f64,
    ) -> (Vec<Cut>, Vec<LocalCut>) {
        let (mut everywhere, mut here) = (vec![], vec![]);
        for (law, tolerance) in self.exceeded(point, budget) {
            let (cut, closer) = law.violated(point, node, tolerance);
            everywhere.extend(cut);
            here.extend(closer);
        }
        (everywhere, here)
    }
}

impl Friction {
    /// The row that touches the loss at a point, if water flows there.
    fn touching(&self, point: &[f64]) -> Option<Inequality> {
        let share = self.chosen.map_or(1., |chosen| point[chosen.index()]);
        let flow = point[self.flow.index()] * self.flow_scale;
        if share < PHYSICAL || flow.abs() < PHYSICAL {
            return None;
        }
        let Some(units) = &self.supplied else {
            return Some(self.loss_tangent(flow / share));
        };
        let running: f64 = units.on.iter().map(|on| point[on.index()]).sum();
        (running >= PHYSICAL).then(|| {
            let (k, q) = units.touching(flow.abs(), running);
            self.supply_row(units, k, q.copysign(flow))
        })
    }

    /// `loss ≥ a |Q| − c₀ − c₁ Σ on`, the line of `Supplied::friction`.
    fn supply_row(&self, units: &Supplied, k: usize, q: f64) -> Inequality {
        let r = self.resistance / self.energy_scale;
        let [a, idle, each] = units.friction(r, k, q.abs());
        let flow = (self.flow, a.copysign(q) * self.flow_scale);
        let on = units.on.iter().map(|&on| (on, -each));
        Inequality {
            terms: [flow, (self.loss, -1.)].into_iter().chain(on).collect(),
            upper: idle,
        }
    }

    fn loss_tangent(&self, q: f64) -> Inequality {
        // R|Q|³ ≥ 3 R q|q| Q − 2 R |q|³, with equality at Q = q. A gate
        // position not chosen carries no water, which scales the constant.
        let r = self.resistance / self.energy_scale;
        let constant = 2. * r * q.abs().powi(3);
        let mut terms = vec![
            (self.flow, 3. * r * q * q.abs() * self.flow_scale),
            (self.loss, -1.),
        ];
        let upper = match self.chosen {
            Some(w) => {
                terms.push((w, -constant));
                0.
            }
            None => constant,
        };
        Inequality { terms, upper }
    }
}

/// The loss is convex, so its tangents meet it whatever the ranges.
impl Law for Friction {
    fn excess(&self, point: &[f64]) -> f64 {
        let row = self.touching(point);
        row.map_or(0., |row| row.excess(|v| point[v.index()]))
    }

    fn worth_at(&self, _: &[f64]) -> f64 {
        self.price * self.hours * WATER_WEIGHT * self.energy_scale
    }

    fn initial(&self, energy: f64) -> Vec<Inequality> {
        let r = self.resistance;
        let tolerance = (energy / self.hours / WATER_WEIGHT).max(PHYSICAL * self.energy_scale);
        // Below this discharge the loss itself is within the tolerance.
        let least = (tolerance / r).cbrt();
        let ends = [self.range.min, self.range.max].into_iter();
        let rows = ends.filter(|end| end.abs() > least).flat_map(|end| {
            let range = Bounds::new(least, end.abs());
            let height = |&q: &f64, x: f64| r * q * q * (2. * q - 3. * x);
            let touched = enclose(range, tolerance, Some, height).into_iter();
            touched.map(move |q| match &self.supplied {
                Some(units) if units.on.len() == 1 => self.supply_row(units, 0, q.copysign(end)),
                _ => self.loss_tangent(q.copysign(end)),
            })
        });
        rows.collect()
    }

    fn rows(&self, point: &[f64], _: Option<&[Bounds]>, _: f64) -> Vec<Inequality> {
        self.touching(point).into_iter().collect()
    }

    fn columns(&self) -> Vec<usize> {
        vec![]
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

#[cfg(test)]
mod tests {
    use super::*;

    /// Columns: flow, loss and the choice of the position. The tangent holds at every flow,
    /// also if the position is not chosen, and gives the loss at its own.
    #[test]
    fn friction_exceeds_its_tangent_and_meets_it() {
        let law = Friction {
            flow: VarId(0),
            loss: VarId(1),
            chosen: Some(VarId(2)),
            resistance: 0.02,
            range: Bounds::new(-12., 15.),
            supplied: None,
            flow_scale: 5.,
            energy_scale: 30.,
            hours: 1.,
            price: 50.,
        };
        let at = |q: f64| [q / 5., 0.02 * q.abs().powi(3) / 30., 1.];
        for q in [-11., -2.5, 0.3, 7., 15.] {
            let row = law.touching(&at(q)).unwrap();
            let excess = |x: &[f64]| row.excess(|v| x[v.index()]);
            for other in (-12..=15).map(f64::from) {
                assert!(excess(&at(other)) <= 1e-12, "{q} {other}");
            }
            assert!(excess(&[0., 0., 0.]) <= 1e-12);
            assert!(excess(&at(q)).abs() <= 1e-12, "{q}");
        }
    }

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
