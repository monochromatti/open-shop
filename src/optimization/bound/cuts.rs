//! Laws of the energy account that are added where a solution of the master
//! violates them.
//!
//! ```text
//!   friction    loss ≥ 3 R q|q| Q − 2 R |q|³                 tangent at Q = q
//!               loss ≥ a |Q| − c₀ − c₁ Σ on_g                supply of units only
//!   passage     Q ≤ α H_s + β H_r + γ                        passages.rs
//!   lakes       loss ≥ α H_a + β H_b + κ Q − c               losses.rs
//!   unit        P ≤ α x + a q + c · on                       surface.rs
//!   plant       Σ P ≤ α Σ x + Σ a_g q_g + Σ c_g on_g + c₀    units share a head
//!   storage     E ≤ chord of Ψ over the volumes of one part of the tree
//! ```

use super::losses::LossStep;
use super::passages::PassageStep;
use super::surface::{Plane, PowerSurface, Reach};
use crate::hydraulics::physics::WATER_WEIGHT;
use crate::numerics::accuracy::{EQUATION, LINEAR, PHYSICAL};
use crate::{Bounds, StorageCurve, optimization::nlp::quadratic};
use oximo::expr::VarId;
use piqp::{CscMatrix, Problem};

/// Energy flux in m³/s · m, about 0.05 MW, below which a tunnel's loss
/// waits for separation.
const INITIAL_LOSS: f64 = 5.;

/// `Σ terms ≤ upper`, found by separation from a point.
pub(super) struct Cut {
    pub terms: Vec<(VarId, f64)>,
    pub upper: f64,
}

impl Cut {
    /// With the terms of each variable added up.
    pub fn new(mut terms: Vec<(VarId, f64)>, upper: f64) -> Self {
        terms.sort_unstable_by_key(|&(v, _)| v.index());
        terms.dedup_by(|next, kept| {
            let same = next.0 == kept.0;
            if same {
                kept.1 += next.1;
            }
            same
        });
        Self { terms, upper }
    }

    /// `Σ terms − upper` at a point.
    pub fn excess(&self, x: impl Fn(VarId) -> f64) -> f64 {
        self.terms.iter().map(|&(v, a)| a * x(v)).sum::<f64>() - self.upper
    }
}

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

pub(super) struct Supplied {
    pub on: Vec<VarId>,
    /// Greatest discharge of 0, 1, 2, … units together.
    pub capacity: Vec<f64>,
}

/// The law `E = Ψ(V)` of stored energy at one hydraulic vertex. The linear
/// rows hold `E` below the chord of the convex `Ψ` over a range of volumes,
/// which is exact only at the ends of that range.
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
pub(super) struct EnergyRows {
    pub units: Vec<Option<UnitRows>>,
    /// Units of one plant, which share its head.
    pub stations: Vec<Vec<usize>>,
    pub tunnels: Vec<TunnelStep>,
    pub passages: Vec<PassageStep>,
    /// Tunnels and passages between two bodies of water.
    pub losses: Vec<LossStep>,
    pub stores: Vec<Store>,
    pub hours: Vec<f64>,
    /// Highest price, currency per MWh.
    pub price: f64,
    pub flow_scale: f64,
    pub energy_scale: f64,
}

impl EnergyRows {
    /// The power by which one law may be exceeded in each hydraulic step.
    ///
    /// The laws may together overstate income by `budget`. With equal parts,
    /// one law may be exceeded by the power that is worth its part at the
    /// highest price.
    fn allowance(&self, budget: f64) -> impl Fn(usize) -> f64 {
        let units = self.units.iter().flatten().count() + self.stations.len();
        let conduits = self.tunnels.len() + self.passages.len() + self.losses.len();
        let part = budget / (conduits + units * self.hours.len()).max(1) as f64;
        move |t: usize| {
            (part / (self.hours[t] * self.price)).max(EQUATION * self.energy_scale * WATER_WEIGHT)
        }
    }

    /// Planes of flow, levels and loss between lakes that a point of the master
    /// violates.
    ///
    /// They are kept apart from the other laws because they slow down a rough
    /// solution. The volumes are narrowed by the income that such a solution
    /// proves, so these planes would widen them.
    pub(super) fn violated_losses(&self, x: impl Fn(VarId) -> f64, budget: f64) -> Vec<Cut> {
        let excess = self.allowance(budget);
        let planes = self.losses.iter().filter_map(|step| {
            let tolerance = excess(step.t) / WATER_WEIGHT;
            step.violated(&x, self.flow_scale, self.energy_scale, tolerance)
        });
        planes.collect()
    }

    /// Tangents and unit planes violated by a point of the master, where the
    /// laws may together overstate income by `budget`.
    pub(super) fn violated(&self, x: impl Fn(VarId) -> f64, budget: f64) -> Vec<Cut> {
        let mut rows = Vec::new();
        let excess = self.allowance(budget);
        for step in &self.tunnels {
            if let Some(units) = &step.supplied {
                rows.extend(self.violated_supply(step, units, &x, excess(step.t)));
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
            rows.extend(step.violated(&x, self.flow_scale, tolerance));
        }
        for unit in self.units.iter().flatten() {
            for (t, step) in unit.steps.iter().enumerate() {
                if let Some(step) = step {
                    rows.extend(self.violated_plane(unit, step, unit.outlet[t], &x, excess(t)));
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
                        rows.push(match &step.supplied {
                            Some(units) if units.on.len() == 1 => {
                                self.supply_row(step, units, 0, q)
                            }
                            _ => self.loss_tangent(step, q),
                        });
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
    fn violated_plane(
        &self,
        unit: &UnitRows,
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
        let reach = step.above(outlet);
        let (q_min, q_max) = (reach.flow.min, reach.flow.max);
        let q = (flow / on).clamp(q_min, q_max);
        let z = (energy / flow.max(LINEAR)).clamp(reach.head.min, reach.top(q).max(reach.head.min));
        if power <= on * unit.surface.power(q, z, step.limit) + tolerance {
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
                        (z, unit.surface.power(q, z, step.limit))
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
            None => unit.surface.slopes(q, z, step.limit),
        };
        let plane = unit.surface.plane(&reach, step.limit, alpha, slope)?;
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

    /// The friction row for units that run for a fraction of the step, if a
    /// point of the master violates it.
    fn violated_supply(
        &self,
        step: &TunnelStep,
        units: &Supplied,
        x: impl Fn(VarId) -> f64,
        tolerance: f64,
    ) -> Option<Cut> {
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
    fn supply_row(&self, step: &TunnelStep, units: &Supplied, k: usize, q: f64) -> Cut {
        let r = step.resistance / self.energy_scale;
        let [a, idle, each] = units.friction(r, k, q.abs());
        let flow = (step.flow, a.copysign(q) * self.flow_scale);
        let on = units.on.iter().map(|&on| (on, -each));
        Cut {
            terms: [flow, (step.loss, -1.)].into_iter().chain(on).collect(),
            upper: idle,
        }
    }

    fn loss_tangent(&self, step: &TunnelStep, q: f64) -> Cut {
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
        Cut { terms, upper }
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

#[cfg(test)]
mod tests {
    use super::*;

    /// Friction stays above the line whichever units run and however much water
    /// they take, and the line gives the loss of units that take turns.
    #[test]
    fn friction_of_a_supply_exceeds_its_line_for_every_number_of_units() {
        let resistance = 0.02;
        for sizes in [
            vec![9.],
            vec![20., 12.],
            vec![8., 8., 8.],
            vec![15., 15., 4., 1.],
        ] {
            let sum = |m: usize| sizes[..m].iter().sum::<f64>();
            let units = Supplied {
                on: (0..sizes.len()).map(|g| VarId(g as u32)).collect(),
                capacity: (0..=sizes.len()).map(sum).collect(),
            };
            let parts = |n: usize| (1..=n).map(move |i| i as f64 / n as f64);
            for running in parts(24).map(|x| x * sizes.len() as f64) {
                let few = running.floor() as usize;
                let part = running - few as f64;
                let most = (1. - part) * sum(few) + part * sum((few + 1).min(sizes.len()));
                for flow in parts(16).map(|x| x * most) {
                    let (k, q) = units.touching(flow, running);
                    let [a, idle, each] = units.friction(resistance, k, q);
                    for m in 0..=sizes.len() {
                        for x in (0..=50).map(|i| sum(m) * i as f64 / 50.) {
                            let line = a * x - idle - each * m as f64;
                            let loss = resistance * x.powi(3);
                            assert!(loss >= line - 1e-9 * (1. + loss), "{loss} below {line}");
                        }
                    }
                    // Turns of `few` and one more unit, the first of them full
                    // where the discharge exceeds what they can take.
                    let first = flow.min(sum(few));
                    let rest = if part > 0. {
                        (flow - (1. - part) * first) / part
                    } else {
                        0.
                    };
                    let turns = (1. - part) * first.powi(3) + part * rest.powi(3);
                    let line = a * flow - idle - each * running;
                    let loss = resistance * turns;
                    assert!(
                        (line - loss).abs() <= 1e-6 * (1. + loss),
                        "{line} against {loss}"
                    );
                }
            }
        }
    }
}
