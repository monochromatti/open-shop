//! Tunnel and unit laws near a simulated trajectory, for the completion of a
//! plan.
//!
//! The rows of the master must hold for every schedule, so they allow a range
//! of tunnel flows at given levels. A plan chosen in that range can count on
//! water that never arrives, or fill a lake that then spills. The simulation
//! of the relaxation's own flows gives heads `h°` that the plan will nearly
//! have. These flows balance the water. Rounded ones would not, and would fill
//! a small lake a thousand times over.
//!
//! ```text
//!   law        R q|q| = D(h_a, h_b),       D = h_a − h_b without mouths
//!   reference  R q°|q°| = D° = D(h_a°, h_b°)
//!   drive      D − D° = ∂D/∂h_a (h_a − h_a°) + ∂D/∂h_b (h_b − h_b°)
//!   residual   r(R) = (D − D°) − S (q − q°)
//!              S = R [ q|q| ] from q° − ρ to q° + ρ, over 2ρ
//! ```
//!
//! `S` is the mean slope of the loss over the flows within `ρ` of `q°`. The
//! slope at `q°` alone is zero in a tunnel at rest and would not limit its
//! flow. The gate decides which resistances are possible. With `σ` the sign of
//! `D°` and `w = 1` where a position is chosen,
//!
//! ```text
//!   no choice          r(R) = 0
//!   widest opening     σ r(R_min) ≥ −M (1 − w)      the least loss
//!   narrowest opening  σ r(R_max) ≤  M (1 − w)      the greatest loss
//! ```
//!
//! where `M` exceeds the residual of a position that carries no water. A mean
//! flow can keep within the capacity `C` when the flow at an end of the step does
//! not. A gate with a choice needs `|D| ≤ R_max C²` at both ends, where `D` follows
//! from the volumes there. The
//! changes of the heads are
//!
//! ```text
//!   lake      h − h° = L′(V°) (V̄ − V°),    L(V°) = h°
//!   junction  a column of its own
//!   outside   0
//! ```
//!
//! The opening `b` of an adjustable gate follows from the plan's flow and heads,
//! `R(b) = D / (q|q|)`.
//!
//! The master also overstates the power of a unit, most of all at partial load.
//! At the simulated head `n°` power is a curve in the discharge alone. While
//! the unit runs, it is at most the upper concave envelope of that curve,
//! moved by the changes of the heads:
//!
//! ```text
//!   P ≤ s q + c on + ∂P/∂n (Δh_source − Δh_outlet) + M (1 − on)
//! ```
//!
//! for every line `s q + c` of the envelope. `M` exceeds the head term.
//!
//! The master limits storage at the ends of the hydraulic steps and at sample
//! points within them. A small lake can overflow in between when water arrives
//! unevenly. Its volume over a step is a piecewise polynomial, which lies
//! between its Bernstein coefficients, so limit these too:
//!
//! ```text
//!   V_min ≤ (1 − f) V_t + f V_{t+1} + c_f(flows) ≤ V_max
//! ```
//!
//! This is sufficient, not necessary.
//!
//! The rows are approximate. They guide the choice of a plan and never enter
//! the bound.

use super::{
    curves::upper_envelope,
    gates::{Branch, Gates},
    hydraulics::Network,
    ranges::Row,
};
use crate::{
    Bounds, Error, PreparedProblem, Schedule, ScheduleCase, StorageCurve, UnitMode,
    deadline::Deadline,
    hydraulics::physics::mouth_drive,
    numerics::{accuracy::SHARE, time_grid::TimeDiscretization},
    operation::data::opening_at,
    optimization::nlp::linear_expression,
};
use oximo::{
    expr::{LinearTerms, extract_linear},
    prelude::*,
};

/// Linear rows for the changes from a trajectory.
pub(super) struct Linearization<'p> {
    /// Ranges of the columns that the rows add to the master's.
    pub columns: Vec<Bounds>,
    pub rows: Vec<Row>,
    case: &'p ScheduleCase,
    throttled: Vec<Throttled>,
}

impl Linearization<'_> {
    /// Set the adjustable gates to the flows and heads at a point of the
    /// extended program.
    pub fn set_openings(&self, point: &[f64], opening: &mut [Vec<f64>]) {
        for gate in &self.throttled {
            let (e, j) = (gate.tunnel, gate.interval);
            let chosen = gate.chosen.is_none_or(|w| point[w.index()] > 0.5);
            if chosen {
                let terms = gate.flow.coeffs.iter();
                let q = gate.flow.constant + terms.map(|&(v, a)| a * point[v.index()]).sum::<f64>();
                let drive = gate.drive.reference + gate.drive.change.excess(point);
                let resistance = if q * drive > 0. {
                    drive / (q * q.abs())
                } else {
                    // Only the least flow comes near a flow against the drive.
                    f64::INFINITY
                };
                opening[e][j] = opening_at(&self.case.system.tunnels[e], gate.range, resistance);
            }
        }
    }
}

/// An adjustable gate in one operating interval.
struct Throttled {
    tunnel: usize,
    interval: usize,
    chosen: Option<VarId>,
    range: Bounds,
    flow: LinearTerms<'static>,
    drive: Drive,
}

/// The driving head `D` of a tunnel.
struct Drive {
    /// `D°`
    reference: f64,
    /// `D − D° = 0`
    change: Row,
    /// Largest `|D − D°|` at reachable heads.
    largest: f64,
}

/// The laws of all open gate positions and generating units, with the columns of the master in them.
pub(super) struct LocalLaws<'p> {
    problem: &'p PreparedProblem<'p>,
    /// Reachable heads by hydraulic step and node.
    heads: &'p [Vec<Bounds>],
    /// Mean volume by reservoir and hydraulic step.
    volume: Vec<Vec<LinearTerms<'static>>>,
    /// Volume by reservoir and end of a hydraulic step.
    vertex: Vec<Vec<LinearTerms<'static>>>,
    passages: Vec<Passage>,
    machines: Vec<Machine>,
    /// Limits of storage within the steps.
    storage: Vec<Row>,
    /// Number of columns in the master.
    columns: usize,
}

/// One tunnel at one gate position over one hydraulic step.
struct Passage {
    tunnel: usize,
    t: usize,
    flow: LinearTerms<'static>,
    /// `w`, absent when the gate has no choice.
    chosen: Option<VarId>,
    /// Least and greatest `R`, at the widest and the narrowest opening.
    resistance: Bounds,
    /// Openings of an adjustable gate, at the first step of an interval.
    adjustable: Option<Bounds>,
    /// `ρ`
    reach: f64,
}

/// A generating unit over one hydraulic step.
struct Machine {
    unit: usize,
    t: usize,
    flow: LinearTerms<'static>,
    power: LinearTerms<'static>,
    on: LinearTerms<'static>,
}

/// Discharges at which a unit's power is evaluated, less one.
const FLOWS: usize = 16;

/// `P = slope q + constant` over a part of the discharge range.
struct Line {
    slope: f64,
    constant: f64,
    /// Middle of that part.
    middle: f64,
}

/// The lines through neighbouring points, or a level one through a single point.
fn lines(points: &[(f64, f64)]) -> Vec<Line> {
    if let &[(q, p)] = points {
        return vec![Line {
            slope: 0.,
            constant: p,
            middle: q,
        }];
    }
    let line = |ends: &[(f64, f64)]| {
        let ((q0, p0), (q1, p1)) = (ends[0], ends[1]);
        let slope = (p1 - p0) / (q1 - q0);
        Line {
            slope,
            constant: p0 - slope * q0,
            middle: 0.5 * (q0 + q1),
        }
    };
    points.windows(2).map(line).collect()
}

/// The flow at which the loss `R q|q|` equals `drive`.
fn flow_at(resistance: f64, drive: f64) -> f64 {
    drive.signum() * (drive.abs() / resistance).sqrt()
}

/// `S`, the mean slope of `R q|q|` over flows within `reach` of `q`.
fn mean_slope(resistance: f64, q: f64, reach: f64) -> f64 {
    let loss = |q: f64| resistance * q * q.abs();
    (loss(q + reach) - loss(q - reach)) / (2. * reach)
}

/// The volume at which a lake has level `h`, and `L′` there.
fn tangent(level: &StorageCurve, h: f64, range: Bounds) -> (f64, f64) {
    let v = level.volume_at(h, range);
    (v, level.mean_data(v, v).gradient.iter().sum())
}

impl<'p> LocalLaws<'p> {
    pub fn new(
        problem: &'p PreparedProblem<'p>,
        model: &Model,
        network: &Network<'_, '_>,
        gates: &Gates<'_>,
        heads: &'p [Vec<Bounds>],
        deadline: Deadline<'_>,
    ) -> Option<Self> {
        let terms = |x: Expr<'_>| extract_linear(&model.arena(), x.id).map(LinearTerms::into_owned);
        let mean = |r: usize| move |t: usize| terms(network.mean_volume(problem, r, t));
        let volume = (0..problem.case().system.reservoirs.len())
            .map(|r| (0..problem.mesh.dt.len()).map(mean(r)).collect())
            .collect::<Option<_>>()?;
        let ends = |(r, lake): (usize, &crate::Reservoir)| {
            let Bounds { min, max } = lake.storage;
            let volume = |share: &Expr<'_>| terms(*share * (max - min) + min);
            network.storage[r].iter().map(volume).collect()
        };
        let lakes = problem.case().system.reservoirs.iter().enumerate();
        let vertex = lakes.map(ends).collect::<Option<_>>()?;
        let passage = |tunnel: usize, t: usize, branch: &Branch<'_>| {
            let interval = problem.mesh.interval[t];
            let first = problem.mesh.cells[interval].start == t;
            let opening = gates.positions[tunnel][interval][branch.position].range;
            Some(Passage {
                tunnel,
                t,
                flow: terms(branch.flow * branch.flow_scale)?,
                chosen: branch.chosen,
                resistance: Bounds::new(branch.resistance, branch.resistance_max),
                adjustable: (first && opening.min < opening.max).then_some(opening),
                reach: SHARE * branch.range.min.abs().max(branch.range.max.abs()),
            })
        };
        let mut passages = Vec::new();
        for (e, steps) in gates.branches.iter().enumerate() {
            for (t, branches) in steps.iter().enumerate() {
                for branch in branches {
                    // An ideal link carries any flow.
                    if branch.resistance > 0. && branch.range.max > branch.range.min {
                        passages.push(passage(e, t, branch)?);
                    }
                }
            }
        }
        let mut machines = Vec::new();
        for (g, unit) in problem.case().system.units.iter().enumerate() {
            if unit.mode != UnitMode::Generate {
                continue;
            }
            for (t, &j) in problem.mesh.interval.iter().enumerate() {
                if problem.data.operating.units[g][j].flow.max > 0. {
                    machines.push(Machine {
                        unit: g,
                        t,
                        flow: terms(network.flow[g][t])?,
                        power: terms(network.power[g][t])?,
                        on: terms(network.unit_on[g][j])?,
                    });
                }
            }
        }
        let mut storage = Vec::new();
        let mut linear = true;
        problem
            .routing
            .paths
            .storage_control_points(&problem.layout, deadline, |r, t, f, change| {
                let volume = problem.case().system.reservoirs[r].storage;
                let limits =
                    problem.data.operating.reservoirs[r].interval_storage[problem.mesh.interval[t]];
                let range = volume.max - volume.min;
                let ends = &network.storage[r];
                let share = ends[t] * (1. - f)
                    + ends[t + 1] * f
                    + linear_expression(change, network.columns, network.zero) / range;
                let Some(share) = terms(share) else {
                    linear = false;
                    return;
                };
                let limit = |v: f64| (v - volume.min) / range - share.constant;
                let row = share.coeffs.iter().map(|&(v, a)| (v.index(), a)).collect();
                storage.push(Row::between(row, limit(limits.min), limit(limits.max)));
            })
            .ok()?;
        linear.then_some(Self {
            machines,
            storage,
            problem,
            heads,
            volume,
            vertex,
            passages,
            columns: model.resolved_variables().len(),
        })
    }

    /// The laws near a simulated trajectory.
    pub fn near(&self, trajectory: &Schedule) -> Result<Linearization<'p>, Error> {
        let problem = self.problem;
        let head = self.step_means(&trajectory.head, |n| trajectory.time.node(n))?;
        let mut rows = self.storage.clone();
        let mut throttled = Vec::new();
        for passage in &self.passages {
            let (widest, narrowest) = (passage.resistance.min, passage.resistance.max);
            if widest == narrowest && passage.chosen.is_none() {
                rows.push(self.residual(passage, widest, &head).0);
                continue;
            }
            for (resistance, side) in [(widest, -1.), (narrowest, 1.)] {
                let (residual, sign, most) = self.residual(passage, resistance, &head);
                // side σ r + M w ≤ M
                let mut row = residual.at_most(side * sign);
                if let Some(w) = passage.chosen {
                    row.terms.push((w.index(), most));
                    row.upper += most;
                }
                rows.push(row);
            }
            if let Some(w) = passage.chosen {
                rows.extend(self.capacity_at_ends(passage, w, &head));
            }
            if let Some(range) = passage.adjustable {
                throttled.push(Throttled {
                    tunnel: passage.tunnel,
                    interval: problem.mesh.interval[passage.t],
                    chosen: passage.chosen,
                    range,
                    flow: passage.flow.clone(),
                    drive: self.drive(passage, widest, &head, &self.volume, passage.t),
                });
            }
        }
        let plant = |g: usize| trajectory.time.plant(problem.data.topology.unit_plants[g]);
        let net_head = self.step_means(&trajectory.unit_head, plant)?;
        let flow = self.step_means(&trajectory.unit_flow, |g| trajectory.time.unit_flow(g))?;
        for machine in &self.machines {
            let (g, t) = (machine.unit, machine.t);
            rows.extend(self.power_rows(machine, flow[g][t], net_head[g][t], &head));
        }
        Ok(Linearization {
            columns: self.junction_changes(&head),
            rows,
            case: problem.case(),
            throttled,
        })
    }

    /// The planes above the power of one unit near a simulated discharge and
    /// net head.
    fn power_rows<'a>(
        &'a self,
        machine: &'a Machine,
        flow: f64,
        net_head: f64,
        head: &'a [Vec<f64>],
    ) -> impl Iterator<Item = Row> + 'a {
        let (g, t) = (machine.unit, machine.t);
        let unit = &self.problem.case().system.units[g];
        let limits = &self.problem.data.operating.units[g][self.problem.mesh.interval[t]];
        // The head before the loss in the unit's own waterway.
        let gross = net_head + unit.loss_factor * flow * flow;
        let power = move |q: f64, gross: f64| {
            unit.trial_power(q, (gross - unit.loss_factor * q * q).max(0.))
        };
        let (range, most) = (limits.flow, limits.power.max);
        let curve = (0..=FLOWS).map(|i| {
            let q = range.min + (range.max - range.min) * i as f64 / FLOWS as f64;
            (q, power(q, gross).min(most))
        });
        let step = SHARE * SHARE * gross.abs().max(1.);
        let (a, b) = self.problem.data.topology.unit_nodes[g];
        lines(&upper_envelope(curve)).into_iter().map(move |line| {
            let rise = power(line.middle, gross + step) - power(line.middle, gross - step);
            let by_head = (rise / (2. * step)).max(0.);
            let mut change = Row::zero();
            let mut largest = 0.;
            for (n, sign) in [(a, 1.), (b, -1.)] {
                let (h, reachable) = (head[n][t], self.heads[t][n]);
                let volume = self.volume.get(n).map(|v| &v[t]);
                self.add_head_change(&mut change, -sign * by_head, n, t, h, volume);
                largest += by_head * (reachable.max - h).abs().max((h - reachable.min).abs());
            }
            change.add_change(1., &machine.power, 0.);
            change.add_change(-line.slope, &machine.flow, 0.);
            change.add_change(largest - line.constant, &machine.on, 0.);
            let mut row = change.at_most(1.);
            row.upper += largest;
            row
        })
    }

    /// `r(R) = 0` as a row, with `σ` and `M`.
    fn residual(&self, passage: &Passage, resistance: f64, head: &[Vec<f64>]) -> (Row, f64, f64) {
        let drive = self.drive(passage, resistance, head, &self.volume, passage.t);
        let flow = flow_at(resistance, drive.reference);
        let slope = mean_slope(resistance, flow, passage.reach);
        let mut row = drive.change;
        row.add_change(-slope, &passage.flow, flow);
        let most = drive.largest + slope * flow.abs();
        (row, drive.reference.signum(), most)
    }

    /// The capacity `C` at both ends of a step,
    ///
    /// ```text
    ///   ±D ≤ R_max C² + M (1 − w)
    /// ```
    ///
    /// for tunnels between lakes and boundaries. Junctions have no head there.
    fn capacity_at_ends(&self, passage: &Passage, w: VarId, head: &[Vec<f64>]) -> Vec<Row> {
        let (e, t) = (passage.tunnel, passage.t);
        let system = &self.problem.case().system;
        let (a, b) = self.problem.data.topology.tunnel_nodes[e];
        let lakes = system.reservoirs.len();
        let junctions = lakes..lakes + system.junctions.len();
        if junctions.contains(&a) || junctions.contains(&b) {
            return Vec::new();
        }
        let interval = self.problem.mesh.interval[t];
        let capacity = self.problem.data.operating.tunnels[e][interval].capacity;
        let most = passage.resistance.max * capacity * capacity;
        let limit = |end: usize| {
            let drive = self.drive(passage, passage.resistance.max, head, &self.vertex, end);
            [1., -1.].map(|sign| {
                let mut row = drive.change.clone().at_most(sign);
                let room = most - sign * drive.reference;
                let free = (drive.largest - room).max(0.);
                row.terms.push((w.index(), free));
                row.upper += room + free;
                row
            })
        };
        [t, t + 1].into_iter().flat_map(limit).collect()
    }

    /// The driving head near the heads `h°`, with each lake `n` at `volume[n][at]`.
    /// An inlet weir makes it depend on the resistance.
    fn drive(
        &self,
        passage: &Passage,
        resistance: f64,
        head: &[Vec<f64>],
        volume: &[Vec<LinearTerms<'static>>],
        at: usize,
    ) -> Drive {
        let (e, t) = (passage.tunnel, passage.t);
        let tunnel = &self.problem.case().system.tunnels[e];
        let (a, b) = self.problem.data.topology.tunnel_nodes[e];
        let (reference, slopes) = num_dual::gradient(
            |h| mouth_drive(tunnel, resistance, h[0], h[1]),
            &nalgebra::vector![head[a][t], head[b][t]],
        );
        let mut drive = Drive {
            reference,
            change: Row::zero(),
            largest: 0.,
        };
        for (n, slope) in [(a, slopes[0]), (b, slopes[1])] {
            let (h, range) = (head[n][t], self.heads[t][n]);
            let volume = volume.get(n).map(|v| &v[at]);
            self.add_head_change(&mut drive.change, slope, n, t, h, volume);
            drive.largest += slope.abs() * (range.max - h).abs().max((h - range.min).abs());
        }
        drive
    }

    /// Means over the hydraulic steps of rows on their own partitions.
    fn step_means<'t>(
        &self,
        rows: &[Vec<f64>],
        grid: impl Fn(usize) -> &'t [f64],
    ) -> Result<Vec<Vec<f64>>, Error> {
        let operating = &self.problem.case().grid;
        rows.iter()
            .enumerate()
            .map(|(i, row)| {
                TimeDiscretization::new(operating, grid(i))?.project_rates(row, &self.problem.mesh)
            })
            .collect()
    }

    /// Add `factor (h − h°)` for node `n` in step `t`, a lake at `volume`.
    fn add_head_change(
        &self,
        row: &mut Row,
        factor: f64,
        n: usize,
        t: usize,
        h: f64,
        volume: Option<&LinearTerms<'static>>,
    ) {
        let system = &self.problem.case().system;
        let (lakes, junctions) = (system.reservoirs.len(), system.junctions.len());
        if let Some(volume) = volume {
            let lake = &system.reservoirs[n];
            let (reference, slope) = tangent(&lake.level, h, lake.storage);
            row.add_change(factor * slope, volume, reference);
        } else if n < lakes + junctions {
            let column = self.columns + t * junctions + (n - lakes);
            row.terms.push((column, factor));
        }
    }

    /// Ranges of the junctions' head changes, by step and junction.
    fn junction_changes(&self, head: &[Vec<f64>]) -> Vec<Bounds> {
        let system = &self.problem.case().system;
        let lakes = system.reservoirs.len();
        let junctions = lakes..lakes + system.junctions.len();
        let steps = self.heads.iter().enumerate();
        steps
            .flat_map(|(t, reachable)| {
                junctions.clone().map(move |n| {
                    let (h, range) = (head[n][t], reachable[n]);
                    Bounds::new((range.min - h).min(0.), (range.max - h).max(0.))
                })
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_slope_is_the_tangent_away_from_rest_and_positive_at_rest() {
        let (resistance, reach) = (0.002, 3.);
        for q in [-40., -5., 5., 40.] {
            let tangent = 2. * resistance * f64::abs(q);
            assert!((mean_slope(resistance, q, reach) - tangent).abs() < 1e-12);
        }
        let at_rest = mean_slope(resistance, 0., reach);
        assert!((at_rest - resistance * reach).abs() < 1e-12);
    }

    #[test]
    fn the_envelope_lies_above_the_curve_and_touches_it() {
        // Zero at rest, a dip, a best point and a fall beyond it.
        let curve = [
            (0., 0.),
            (1., 0.2),
            (2., 1.5),
            (3., 2.),
            (4., 2.2),
            (5., 2.1),
        ];
        let lines = lines(&upper_envelope(curve.into_iter()));
        let above = |q: f64| {
            let values = lines.iter().map(|l| l.slope * q + l.constant);
            values.fold(f64::INFINITY, f64::min)
        };
        for (q, p) in curve {
            assert!(above(q) >= p - 1e-12);
        }
        assert!((above(3.) - 2.).abs() < 1e-12);
        assert!((above(1.) - 0.75).abs() < 1e-12);
    }

    #[test]
    fn a_fixed_discharge_has_one_power() {
        let lines = lines(&upper_envelope([(7., 3.); 4].into_iter()));
        assert_eq!(lines.len(), 1);
        assert_eq!((lines[0].slope, lines[0].constant), (0., 3.));
    }

    #[test]
    fn the_tangent_touches_the_level_curve() {
        let level = StorageCurve::Polynomial {
            reference_volume: 0.,
            elevation: 100.,
            slope: 1e-5,
            curvature: -2e-12,
        };
        let range = Bounds::new(0., 1e6);
        let (volume, slope) = tangent(&level, level.trial_level(4e5), range);
        assert!((volume - 4e5).abs() < 1e-3);
        let change = level.trial_level(4e5 + 10.) - level.trial_level(4e5 - 10.);
        assert!((slope - change / 20.).abs() < 1e-3 * slope);
    }
}
