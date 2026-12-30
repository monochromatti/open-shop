//! Laws of the energy account that are added where a solution of the master
//! violates them.
//!
//! ```text
//!   friction    loss ≥ 3 R q|q| Q − 2 R |q|³ w               tangent at Q = q,
//!                                                            no flow at w = 0
//!   passage     Q ≤ α H_s + β H_r + γ                        passages.rs
//!   unit        P ≤ α x + a q + c · on                       surface.rs
//!   plant       Σ P ≤ α Σ x + Σ a_g q_g + Σ c_g on_g + c₀    units share a head
//!   storage     E ≤ chord of Ψ over the volumes of one part of the tree
//! ```

use super::local::{Drop, HeadTerms, Product};
use super::passages::PassageStep;
use super::surface::{Plane, PowerSurface, Reach};
use crate::hydraulics::physics::WATER_WEIGHT;
use crate::numerics::accuracy::{EQUATION, LINEAR, PHYSICAL};
use crate::{Bounds, StorageCurve, optimization::nlp::quadratic};
use oximo::expr::VarId;
use piqp::{CscMatrix, Problem};
use std::sync::Arc;

/// Energy flux in m³/s · m, about 0.05 MW, below which a tunnel's loss
/// waits for separation.
const INITIAL_LOSS: f64 = 5.;

/// `Σ terms ≤ upper`, found by separation from a point.
pub(super) struct Cut {
    pub terms: Vec<(VarId, f64)>,
    pub upper: f64,
}

impl Cut {
    /// `Σ terms − upper` at a point.
    pub fn excess(&self, x: impl Fn(VarId) -> f64) -> f64 {
        self.terms.iter().map(|&(v, a)| a * x(v)).sum::<f64>() - self.upper
    }
}

#[derive(Clone)]
pub(super) struct UnitStep {
    pub power: VarId,
    pub flow: VarId,
    pub on: VarId,
    pub energy: VarId,
    pub reach: Reach,
    pub limit: f64,
    /// Head at the intake, and at the lake that supplies it.
    pub source: Arc<HeadTerms>,
    pub root: Arc<HeadTerms>,
    /// Most by which the level behind the machines exceeds its least.
    pub below: f64,
}

#[derive(Clone)]
pub(super) struct UnitRows {
    pub surface: PowerSurface,
    pub power_scale: f64,
    /// Lowest outlet head, tailrace loss included, less the datum.
    pub outlet: Vec<f64>,
    pub steps: Vec<Option<UnitStep>>,
}

/// Friction `loss · w² ≥ R|q|³` of the discharge through one gate position.
/// `w` is one while the position is chosen, or, without a choice, while a
/// machine behind the tunnel runs.
#[derive(Clone)]
pub(super) struct TunnelStep {
    /// Hydraulic step.
    pub t: usize,
    pub flow: VarId,
    pub loss: VarId,
    /// `w`, or one if water can always flow.
    pub running: Option<VarId>,
    pub resistance: f64,
    pub range: Bounds,
}

/// The law `E = Ψ(V)` of stored energy at one hydraulic vertex. The linear
/// rows hold `E` below the chord of the convex `Ψ` over a range of volumes,
/// which is exact only at the ends of that range.
#[derive(Clone)]
pub(super) struct Store {
    pub volume: VarId,
    pub energy: VarId,
    pub curve: StorageCurve,
    pub storage: Bounds,
    pub start: f64,
    pub datum: f64,
    pub unit: f64,
    /// Highest price of one unit of the energy column.
    pub price: f64,
    /// Gain from one unit of the energy column that is stored without being
    /// there: taken from the step before and used in the step after.
    pub gain: f64,
}

impl Store {
    /// `Ψ` at a storage fraction, in units of the energy column.
    pub fn law(&self, fraction: f64) -> f64 {
        let v = self.storage.min + fraction * (self.storage.max - self.storage.min);
        (v - self.start) * (self.curve.trial_mean_level(self.start, v) - self.datum) / self.unit
    }

    /// `E ≤` chord of `Ψ` between two storage fractions.
    pub fn chord(&self, low: f64, high: f64) -> Cut {
        let (a, b) = (self.law(low), self.law(high));
        let slope = (b - a) / (high - low);
        let pad = LINEAR * a.abs().max(b.abs()).max(1.);
        Cut {
            terms: vec![(self.energy, 1.), (self.volume, -slope)],
            upper: a - slope * low + pad,
        }
    }
}

/// Columns needed to separate the nonlinear laws.
#[derive(Clone)]
pub(super) struct EnergyRows {
    pub units: Vec<Option<UnitRows>>,
    /// Units of one plant, which share its head.
    pub stations: Vec<Vec<usize>>,
    pub tunnels: Vec<TunnelStep>,
    pub passages: Vec<PassageStep>,
    pub stores: Vec<Store>,
    pub hours: Vec<f64>,
    /// Highest price, currency per MWh.
    pub price: f64,
    pub flow_scale: f64,
    pub energy_scale: f64,
    pub products: Vec<Product>,
    pub drops: Vec<Drop>,
    /// Price in each step, currency per MWh.
    pub prices: Vec<f64>,
}

/// Numbers that products and stores had before others were left out.
pub(super) struct Numbers {
    products: Vec<usize>,
    stores: Vec<usize>,
}

impl Numbers {
    /// The name of a plane of a law with the law's new number. `None` if the
    /// row belongs to no law that is left.
    pub fn rename(&self, name: &str) -> Option<String> {
        let (kind, list) = match name.as_bytes().first()? {
            b'p' => ('p', &self.products),
            b's' => ('s', &self.stores),
            _ => return None,
        };
        let old: usize = name[1..].split('_').next()?.parse().ok()?;
        let new = list.binary_search(&old).ok()?;
        Some(format!("{kind}{new}"))
    }
}

/// Keep some elements of a list, and return the places they had.
fn select<T>(list: &mut Vec<T>, keep: impl Fn(&T) -> bool) -> Vec<usize> {
    let places = (0..list.len()).filter(|&i| keep(&list[i])).collect();
    list.retain(keep);
    places
}

impl EnergyRows {
    /// The laws of some steps and of the volumes that are `present`.
    pub(super) fn part(
        &self,
        steps: &std::ops::Range<usize>,
        present: impl Fn(VarId) -> bool,
    ) -> (Self, Numbers) {
        let mut part = self.clone();
        for unit in part.units.iter_mut().flatten() {
            for (t, step) in unit.steps.iter_mut().enumerate() {
                step.take_if(|_| !steps.contains(&t));
            }
        }
        part.tunnels.retain(|s| steps.contains(&s.t));
        part.passages.retain(|s| steps.contains(&s.t));
        part.drops.retain(|d| steps.contains(&d.t));
        let numbers = Numbers {
            products: select(&mut part.products, |p| steps.contains(&p.t)),
            stores: select(&mut part.stores, |s| present(s.volume)),
        };
        (part, numbers)
    }

    /// Price that ranks the laws of step `t`. Water without a price there still
    /// has one elsewhere.
    pub(super) fn price_at(&self, t: usize) -> f64 {
        self.prices[t].max(0.02 * self.price)
    }

    /// The columns whose ranges set how close the planes are.
    pub(super) fn ranged(&self) -> Vec<VarId> {
        let products = self.products.iter().flat_map(|p| {
            let head = p.head.above.terms.iter().chain(&p.head.below.terms);
            p.flow.terms.iter().chain(head).map(|t| t.0)
        });
        let units = self
            .units
            .iter()
            .flatten()
            .flat_map(|u| u.steps.iter().flatten());
        let mut all: Vec<VarId> = products
            .chain(self.stores.iter().map(|s| s.volume))
            .chain(units.map(|s| s.flow))
            .collect();
        all.sort_unstable_by_key(|v| v.index());
        all.dedup();
        all
    }

    /// Tangents and unit planes violated by a point of the master.
    ///
    /// The laws may together overstate income by `budget`. With equal parts,
    /// one law may be exceeded by the power that is worth its part at the
    /// highest price.
    pub(super) fn violated(&self, x: impl Fn(VarId) -> f64, budget: f64) -> Vec<Cut> {
        let mut rows = Vec::new();
        let steps = self.hours.len();
        let units = self.units.iter().flatten().count() + self.stations.len();
        let part =
            budget / (self.tunnels.len() + self.passages.len() + units * steps).max(1) as f64;
        let excess = |t: usize| {
            (part / (self.hours[t] * self.price)).max(EQUATION * self.energy_scale * WATER_WEIGHT)
        };
        for step in &self.tunnels {
            let share = step.running.map_or(1., &x);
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
            rows.extend(step.violated(&x, self.flow_scale, tolerance));
        }
        for unit in self.units.iter().flatten() {
            for (t, step) in unit.steps.iter().enumerate() {
                if let Some(step) = step {
                    let reach = step.above(unit.outlet[t]);
                    rows.extend(self.violated_plane(
                        unit,
                        &unit.surface,
                        &reach,
                        step,
                        unit.outlet[t],
                        &x,
                        excess(t),
                    ));
                }
            }
        }
        for units in &self.stations {
            for t in 0..self.units[units[0]].as_ref().unwrap().steps.len() {
                rows.extend(self.violated_station_plane(units, t, &x, excess(t)));
            }
        }
        rows
    }

    /// Tangents at the capacity and part loads, and planes at three loads of
    /// each unit, before any solution is known.
    pub(super) fn initial(&self) -> Vec<Cut> {
        let mut rows = Vec::new();
        for step in &self.tunnels {
            // The tangent at Q meets zero loss at 2Q/3, where the next one
            // is most useful.
            for end in [step.range.min, step.range.max] {
                let mut q = end;
                for _ in 0..3 {
                    if step.resistance * q.abs().powi(3) > INITIAL_LOSS {
                        rows.push(self.loss_tangent(step, q));
                    }
                    q *= 2. / 3.;
                }
            }
        }
        let planes = |unit: &UnitRows| {
            let mut rows = Vec::new();
            for (t, step) in unit.steps.iter().enumerate() {
                let Some(step) = step else { continue };
                let reach = step.above(unit.outlet[t]);
                for load in [0.55, 0.8, 0.98] {
                    let q =
                        step.reach.flow.min + load * (step.reach.flow.max - step.reach.flow.min);
                    let z = reach.top(q).max(reach.head.min);
                    let (energy, slope) = unit.surface.slopes(q, z, f64::INFINITY);
                    let plane = unit.surface.plane(&reach, step.limit, energy, slope);
                    rows.extend(plane.map(|p| self.plane_row(unit, step, unit.outlet[t], p)));
                }
            }
            rows
        };
        std::thread::scope(|scope| {
            let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
            let share = self.passages.len().div_ceil(threads).max(1);
            let passages: Vec<_> = self
                .passages
                .chunks(share)
                .map(|steps| {
                    let planes = |step: &PassageStep| step.initial(self.flow_scale);
                    scope.spawn(move || steps.iter().flat_map(planes).collect::<Vec<_>>())
                })
                .collect();
            for planes in passages {
                rows.extend(planes.join().expect("passage planes"));
            }
            let units: Vec<_> = self
                .units
                .iter()
                .flatten()
                .map(|unit| scope.spawn(|| planes(unit)))
                .collect();
            for unit in units {
                rows.extend(unit.join().expect("power planes"));
            }
        });
        rows
    }

    /// `P ≤ α (x − outlet q) + a q + c · on`, with heads above the outlet.
    fn plane_row(&self, unit: &UnitRows, step: &UnitStep, outlet: f64, plane: Plane) -> Cut {
        let s = unit.power_scale;
        let slope = plane.flow - plane.energy * outlet;
        Cut {
            terms: vec![
                (step.power, 1.),
                (step.energy, -plane.energy * self.energy_scale / s),
                (step.flow, -slope * self.flow_scale / s),
                (step.on, -plane.on / s),
            ],
            upper: 0.,
        }
    }

    /// The plane through the concave envelope of power near the solution's
    /// own flow and head. Its slopes come from samples of the surface and
    /// may be inexact; its constant is a bound over the whole surface.
    #[allow(clippy::too_many_arguments)]
    fn violated_plane(
        &self,
        unit: &UnitRows,
        surface: &PowerSurface,
        reach: &Reach,
        step: &UnitStep,
        outlet: f64,
        x: impl Fn(VarId) -> f64,
        tolerance: f64,
    ) -> Option<Cut> {
        const FLOWS: usize = 40;
        const HEADS: usize = 12;
        let on = x(step.on);
        if on < PHYSICAL {
            return None;
        }
        let power = x(step.power) * unit.power_scale;
        let flow = x(step.flow) * self.flow_scale;
        let energy = x(step.energy) * self.energy_scale - outlet * flow;
        let (q_min, q_max) = (reach.flow.min, reach.flow.max);
        let q = (flow / on).clamp(q_min, q_max);
        let z = (energy / flow.max(LINEAR)).clamp(reach.head.min, reach.top(q).max(reach.head.min));
        if power <= on * surface.power(q, z, step.limit) + tolerance {
            return None;
        }
        // For a fixed α, maximize over head and take the upper envelope in
        // discharge at `q`: the highest chord between points on either side.
        let sample = |i: usize| q_min + (q_max - q_min) * i as f64 / FLOWS as f64;
        let grid: Vec<Vec<(f64, f64)>> = (0..=FLOWS)
            .map(|i| {
                let q = sample(i);
                let top = reach.top(q).max(reach.head.min);
                (0..=HEADS)
                    .map(|k| {
                        let z = reach.head.min + (top - reach.head.min) * k as f64 / HEADS as f64;
                        (z, surface.power(q, z, step.limit))
                    })
                    .collect()
            })
            .collect();
        let below = (((q - q_min) / (q_max - q_min).max(1e-12)) * FLOWS as f64) as usize;
        let below = below.min(FLOWS - 1);
        let mut best: Option<(f64, f64, f64)> = None;
        let candidates = (0..=6).map(|k| k * FLOWS / 6).chain([below]);
        for i in candidates {
            let (low, high) = (grid[i][0], grid[i][HEADS]);
            let rise = high.0 - low.0;
            if rise <= LINEAR || sample(i) <= 0. {
                continue;
            }
            let alpha = ((high.1 - low.1) / rise / sample(i)).max(0.);
            let top: Vec<f64> = grid
                .iter()
                .enumerate()
                .map(|(i, row)| {
                    row.iter()
                        .map(|&(z, p)| p - alpha * sample(i) * z)
                        .fold(f64::NEG_INFINITY, f64::max)
                })
                .collect();
            let mut chord = (f64::NEG_INFINITY, 0.);
            for a in 0..=below {
                for b in below + 1..=FLOWS {
                    let slope = (top[b] - top[a]) / (sample(b) - sample(a));
                    let value = top[a] + slope * (q - sample(a));
                    if value > chord.0 {
                        chord = (value, slope);
                    }
                }
            }
            let value = alpha * energy + on * chord.0;
            if best.is_none_or(|(v, _, _)| value < v) {
                best = Some((value, alpha, chord.1));
            }
        }
        let (alpha, slope) = match best {
            Some((_, alpha, slope)) => (alpha, slope),
            None => surface.slopes(q, z, step.limit),
        };
        let plane = surface.plane(reach, step.limit, alpha, slope)?;
        (power > plane.energy * energy + plane.flow * flow + plane.on * on + tolerance)
            .then(|| self.plane_row(unit, step, outlet, plane))
    }

    /// One plane for all units of a plant, which share the head `z`:
    ///
    /// ```text
    ///   Σ P ≤ α Σ x + Σ a_g q_g + Σ c_g on_g + c₀,   Σ_{g ∈ S} c_g + c₀ ≥ C(S)
    ///   C(S) = max over z of Σ_{g ∈ S} max over q of (P_g − α q z − a_g q)
    /// ```
    ///
    /// for every set `S` of running units. Running units also share the
    /// tunnel flow, so more units reach less head.
    fn violated_station_plane(
        &self,
        units: &[usize],
        t: usize,
        x: impl Fn(VarId) -> f64,
        tolerance: f64,
    ) -> Option<Cut> {
        const BINS: usize = 48;
        let members: Vec<_> = units
            .iter()
            .filter_map(|&g| {
                let unit = self.units[g].as_ref()?;
                Some((unit, unit.steps[t].as_ref()?))
            })
            .collect();
        let n = members.len();
        if n < 2 {
            return None;
        }
        let outlet = members[0].0.outlet[t];
        let on: Vec<f64> = members.iter().map(|(_, s)| x(s.on)).collect();
        if on.iter().all(|&v| v < PHYSICAL) {
            return None;
        }
        let flow: Vec<f64> = members
            .iter()
            .map(|(_, s)| x(s.flow) * self.flow_scale)
            .collect();
        let total: f64 = flow.iter().sum();
        let energy = members
            .iter()
            .map(|(_, s)| x(s.energy) * self.energy_scale)
            .sum::<f64>()
            - outlet * total;
        let power: f64 = members
            .iter()
            .map(|(u, s)| x(s.power) * u.power_scale)
            .sum();
        let reach = members[0].1.above(outlet);
        let head = Bounds::new(reach.head.min, reach.top(0.).max(reach.head.min + 1e-6));
        let z = (energy / total.max(LINEAR)).clamp(head.min, head.max);
        // Slopes of the plant's output at the shared head.
        let (mut by_head, mut drawn, mut actual) = (0., 0., 0.);
        let mut by_flow = Vec::with_capacity(n);
        for ((unit, step), (&on, &flow)) in members.iter().zip(on.iter().zip(&flow)) {
            let limits = step.reach.flow;
            let load = if on > PHYSICAL {
                flow / on
            } else {
                limits.min + 0.8 * (limits.max - limits.min)
            };
            let margin = 1e-3 * (limits.max - limits.min);
            let q = load.clamp(limits.min + margin, limits.max - margin);
            let (alpha, slope) = unit.surface.slopes(q, z, step.limit);
            by_head += on * alpha * q;
            drawn += on * q;
            actual += on * unit.surface.power(q, z, step.limit);
            by_flow.push(slope + alpha * z);
        }
        if power <= actual + tolerance {
            return None;
        }
        let alpha = by_head / drawn.max(LINEAR);
        let slopes: Vec<f64> = by_flow.iter().map(|d| d - alpha * z).collect();
        let width = (head.max - head.min) / BINS as f64;
        let bin = |z: f64| (((z - head.min) / width).max(0.) as usize).min(BINS - 1);
        let mut cover = Vec::with_capacity((1 << n) - 1);
        for running in 1_usize..1 << n {
            let least: f64 = (0..n)
                .filter(|i| running >> i & 1 == 1)
                .map(|i| members[i].1.reach.flow.min)
                .sum();
            let mut sum = vec![0.; BINS];
            for i in (0..n).filter(|i| running >> i & 1 == 1) {
                let (unit, step) = members[i];
                let reach = Reach {
                    others: least - step.reach.flow.min,
                    ..step.above(outlet)
                };
                let mut most = [f64::NEG_INFINITY; BINS];
                unit.surface
                    .excess(&reach, step.limit, alpha, slopes[i], |z, value| {
                        for m in &mut most[bin(z.min)..=bin(z.max)] {
                            *m = m.max(value);
                        }
                    });
                for (s, m) in sum.iter_mut().zip(most) {
                    *s += m;
                }
            }
            let value = sum.into_iter().fold(f64::NEG_INFINITY, f64::max);
            // No shared head allows these units together: any value covers it.
            cover.push((running, value));
        }
        let (each, common) = covering_line(&on, &cover);
        let margin = LINEAR * power.abs().max(1.);
        let ceiling = alpha * energy
            + slopes.iter().zip(&flow).map(|(a, q)| a * q).sum::<f64>()
            + each.iter().zip(&on).map(|(c, z)| c * z).sum::<f64>()
            + common;
        if power <= ceiling + tolerance {
            return None;
        }
        let scale: f64 = members
            .iter()
            .map(|(u, _)| u.power_scale)
            .fold(1., f64::max);
        let mut terms = Vec::with_capacity(4 * n);
        for (i, (unit, step)) in members.iter().enumerate() {
            terms.extend([
                (step.power, unit.power_scale / scale),
                (step.energy, -alpha * self.energy_scale / scale),
                (
                    step.flow,
                    -(slopes[i] - alpha * outlet) * self.flow_scale / scale,
                ),
                (step.on, -each[i] / scale),
            ]);
        }
        Some(Cut {
            terms,
            upper: (common + margin) / scale,
        })
    }

    /// Power of a unit beyond its law at a point, MW.
    pub(super) fn unit_excess(&self, unit: &UnitRows, t: usize, x: impl Fn(VarId) -> f64) -> f64 {
        let Some(step) = &unit.steps[t] else {
            return 0.;
        };
        let on = x(step.on);
        if on < PHYSICAL {
            return 0.;
        }
        let outlet = unit.outlet[t];
        let flow = x(step.flow) * self.flow_scale;
        let energy = x(step.energy) * self.energy_scale - outlet * flow;
        let reach = step.above(outlet);
        let q = (flow / on).clamp(reach.flow.min, reach.flow.max);
        let z = (energy / flow.max(LINEAR)).max(0.);
        x(step.power) * unit.power_scale - on * unit.surface.power(q, z, step.limit)
    }

    /// The plane of `violated_plane` over the flows and heads of a node.
    pub(super) fn unit_plane(
        &self,
        unit: &UnitRows,
        t: usize,
        x: impl Fn(VarId) -> f64,
        column: &impl Fn(VarId) -> Option<Bounds>,
        tolerance: f64,
    ) -> Option<Cut> {
        let step = unit.steps[t].as_ref()?;
        let outlet = unit.outlet[t];
        let flow = column(step.flow)?;
        let min = step.reach.flow.min.max(flow.min * self.flow_scale);
        let flow = Bounds::new(
            min,
            step.reach.flow.max.min(flow.max * self.flow_scale).max(min),
        );
        let (source, root) = (step.source.local(column)?, step.root.local(column)?);
        let low = (source.min - step.below).max(step.reach.head.min);
        let reach = Reach {
            flow,
            head: Bounds::new(low, root.max.min(step.reach.head.max).max(low)),
            resistance: step.reach.resistance,
            others: 0.,
            cap: source.max.min(step.reach.cap).max(low),
        };
        let reach = UnitStep::shifted(reach, outlet);
        let surface = &unit.surface;
        let net = Bounds::new(
            (reach.head.min - surface.drop(flow.max)).max(0.),
            (reach.top(flow.min) - surface.drop(flow.min)).max(1e-6),
        );
        let net = Bounds::new(net.min.min(net.max), net.max);
        let part = surface.part(flow, net);
        self.violated_plane(unit, &part, &reach, step, outlet, x, tolerance)
    }

    fn loss_tangent(&self, step: &TunnelStep, q: f64) -> Cut {
        // R|Q|³ ≥ 3 R q|q| Q − 2 R |q|³, with equality at Q = q. Without
        // flow at `w = 0`, the constant can be scaled by `w`.
        let r = step.resistance / self.energy_scale;
        let constant = 2. * r * q.abs().powi(3);
        let mut terms = vec![
            (step.flow, 3. * r * q * q.abs() * self.flow_scale),
            (step.loss, -1.),
        ];
        let upper = match step.running {
            Some(w) => {
                terms.push((w, -constant));
                0.
            }
            None => constant,
        };
        Cut { terms, upper }
    }
}

impl UnitStep {
    /// The reachable heads measured above the outlet.
    fn above(&self, outlet: f64) -> Reach {
        Self::shifted(self.reach, outlet)
    }

    fn shifted(reach: Reach, outlet: f64) -> Reach {
        Reach {
            head: Bounds::new(reach.head.min - outlet, reach.head.max - outlet),
            cap: reach.cap - outlet,
            ..reach
        }
    }
}

/// `min Σ c_g on_g + c₀` with `Σ_{g ∈ S} c_g + c₀ ≥ C(S)` for every listed
/// set and `c₀ ≥ 0`. A solution that misses a set by a rounding error is
/// raised by the largest miss, so the result always covers.
fn covering_line(on: &[f64], cover: &[(usize, f64)]) -> (Vec<f64>, f64) {
    let n = on.len();
    let cover: Vec<_> = cover.iter().filter(|(_, v)| v.is_finite()).collect();
    let size = cover.iter().map(|(_, v)| v.abs()).fold(1., f64::max);
    let mut columns = vec![Vec::new(); n + 1];
    for (row, (running, _)) in cover.iter().enumerate() {
        for (i, column) in columns.iter_mut().enumerate() {
            if i == n || running >> i & 1 == 1 {
                column.push((row, 1.));
            }
        }
    }
    let mut cost = on.to_vec();
    cost.push(1.);
    let limit = 4. * n as f64;
    let mut low = vec![-limit; n + 1];
    low[n] = 0.;
    let target: Vec<f64> = cover.iter().map(|(_, v)| v / size).collect();
    let above = vec![f64::INFINITY; target.len()];
    let mut line = quadratic::matrix(target.len(), &columns)
        .and_then(|rows| {
            let program = Problem::new(CscMatrix::zeros(n + 1, n + 1), cost)
                .inequalities(rows, target, above)
                .bounds(low, vec![limit; n + 1]);
            quadratic::solve(&program, quadratic::settings())
        })
        .ok()
        .map(|s| s.x)
        .filter(|x| x.iter().all(|v| v.is_finite()))
        .unwrap_or_else(|| vec![0.; n + 1]);
    for v in &mut line {
        *v *= size;
    }
    let mut common = line.pop().unwrap().max(0.);
    let miss = cover
        .iter()
        .map(|&&(running, value)| {
            let sum: f64 = (0..n)
                .filter(|i| running >> i & 1 == 1)
                .map(|i| line[i])
                .sum();
            value - sum - common
        })
        .fold(0., f64::max);
    common += miss;
    (line, common)
}
