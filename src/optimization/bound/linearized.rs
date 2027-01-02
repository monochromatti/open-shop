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
//!   law        R q|q| = D(h_a, h_b),       D = h_a − h_b in a submerged tunnel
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
//! In a passage `R = 1/G_full`, and `D = R Q|Q|` with its discharge `Q(h_a, h_b)`
//! depends on the opening instead. Its slopes `G(h) / G_full` are bounded, and we
//! take them over a centimetre around `h°`. Over a wider range the flow into a
//! lake below the sill would seem to depend on the level of that lake.
//!
//! Here `M` exceeds the residual of a position that carries no water. A mean
//! flow can keep within the capacity `C` when the flow at an end of the step does
//! not. A gate with a choice needs `|D| ≤ R_max C²` at both ends, where `D` follows
//! from the volumes there. The changes of the heads are
//!
//! ```text
//!   lake      h − h° = L′(V°) (V̄ − V°),    L(V°) = h°
//!   junction  a column of its own
//!   outside   0
//! ```
//!
//! The opening `b` of an adjustable gate follows from the plan's flow and heads.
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
use crate::model::Link;
use crate::{
    Bounds, Error, PreparedProblem, Schedule, StorageCurve, UnitMode,
    deadline::Deadline,
    hydraulics::passage::{LossLaw, PassageLaw},
    model::Node,
    numerics::{accuracy::GAP_SHARE, time_grid::TimeDiscretization},
};
use oximo::{
    expr::{LinearTerms, extract_linear},
    prelude::*,
};

/// Linear rows for the changes from a trajectory.
pub(super) struct Linearization {
    /// Ranges of the columns that the rows add to the master's.
    pub columns: Vec<Bounds>,
    pub rows: Vec<Row>,
    throttled: Vec<Throttled>,
}

impl Linearization {
    /// Set the adjustable gates to the flows and heads at a point of the
    /// extended program.
    pub fn set_openings(&self, point: &[f64], opening: &mut [Vec<f64>]) {
        for gate in &self.throttled {
            let (e, j) = (gate.tunnel, gate.interval);
            let chosen = gate.chosen.is_none_or(|w| point[w.index()] > 0.5);
            if chosen {
                let terms = gate.flow.coeffs.iter();
                let q = gate.flow.constant + terms.map(|&(v, a)| a * point[v.index()]).sum::<f64>();
                let heads = gate.ends.each_ref().map(|(h, row)| h + row.excess(point));
                opening[e][j] = gate.law.opening(gate.range, heads, q);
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
    law: LossLaw,
    /// Heads of the trajectory at the source and the target, with their changes.
    ends: [(f64, Row); 2],
}

/// The law of a tunnel at one opening.
struct Law<'a> {
    /// `R`
    resistance: f64,
    /// Unless the tunnel is always full.
    passage: Option<PassageLaw<'a>>,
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
    conduits: Vec<Conduit>,
    machines: Vec<Machine>,
    /// Limits of storage within the steps.
    storage: Vec<Row>,
    /// Number of columns in the master.
    columns: usize,
}

/// One tunnel at one gate position over one hydraulic step.
struct Conduit {
    tunnel: usize,
    /// Source and target node.
    ends: [usize; 2],
    law: LossLaw,
    t: usize,
    flow: LinearTerms<'static>,
    /// `w`, absent when the gate has no choice.
    chosen: Option<VarId>,
    /// Openings of the gate.
    openings: Bounds,
    /// Least and greatest `R` over them.
    resistance: Bounds,
    /// Whether to set an adjustable gate here, at the first step of an interval.
    adjustable: bool,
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

/// Change of a level over which the slopes of a passage are taken, m.
const LEVEL: f64 = 0.01;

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
        deadline: Deadline,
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
        let conduit = |tunnel: usize, link: &Link, t: usize, branch: &Branch<'_>| {
            let interval = problem.mesh.interval[t];
            let first = problem.mesh.cells[interval].start == t;
            let opening = gates.positions[tunnel][interval][branch.position].range;
            Some(Conduit {
                tunnel,
                ends: link.ends,
                law: link.loss.clone(),
                t,
                flow: terms(branch.flow * branch.flow_scale)?,
                chosen: branch.chosen,
                resistance: Bounds::new(branch.resistance, branch.resistance_max),
                openings: opening,
                adjustable: first && opening.min < opening.max,
                reach: GAP_SHARE * branch.range.min.abs().max(branch.range.max.abs()),
            })
        };
        let mut conduits = Vec::new();
        for (e, steps) in gates.branches.iter().enumerate() {
            // A free fall does not depend on a difference of heads.
            let Some(link) = problem.data.topology.tunnels[e].link() else {
                continue;
            };
            for (t, branches) in steps.iter().enumerate() {
                for branch in branches {
                    // An ideal link carries any flow.
                    if branch.resistance > 0. && branch.range.max > branch.range.min {
                        conduits.push(conduit(e, link, t, branch)?);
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
        let columns = network
            .columns
            .iter()
            .copied()
            .map(terms)
            .collect::<Option<Vec<_>>>()?;
        let shares = network
            .storage
            .iter()
            .map(|ends| ends.iter().copied().map(terms).collect::<Option<Vec<_>>>())
            .collect::<Option<Vec<_>>>()?;
        let mut storage = Vec::new();
        problem
            .routing
            .storage_control_points(&problem.layout, deadline, |r, t, f, change| {
                let volume = problem.case().system.reservoirs[r].storage;
                let limits =
                    problem.data.operating.reservoirs[r].interval_storage[problem.mesh.interval[t]];
                let range = volume.max - volume.min;
                let offset = volume.min + change.constant;
                let mut row = Row::between(
                    vec![],
                    (limits.min - offset) / range,
                    (limits.max - offset) / range,
                );
                row.add_change(1. - f, &shares[r][t], 0.);
                row.add_change(f, &shares[r][t + 1], 0.);
                for (&i, &a) in &change.coefficients {
                    row.add_change(a / range, &columns[i], 0.);
                }
                row.merge();
                storage.push(row);
            })
            .ok()?;
        Some(Self {
            machines,
            storage,
            problem,
            heads,
            volume,
            vertex,
            conduits,
            columns: model.resolved_variables().len(),
        })
    }

    /// The laws near a simulated trajectory.
    pub fn near(&self, trajectory: &Schedule) -> Result<Linearization, Error> {
        let problem = self.problem;
        let head = self.step_means(&trajectory.head, |n| trajectory.time.node(n))?;
        let mut rows = self.storage.clone();
        let mut throttled = Vec::new();
        for conduit in &self.conduits {
            let [widest, narrowest] = self.extreme_laws(conduit);
            if conduit.openings.min == conduit.openings.max && conduit.chosen.is_none() {
                rows.push(self.residual(conduit, &widest, &head).0);
                continue;
            }
            for (law, side) in [(&widest, -1.), (&narrowest, 1.)] {
                let (residual, sign, most) = self.residual(conduit, law, &head);
                // side σ r + M w ≤ M
                let mut row = residual.at_most(side * sign);
                if let Some(w) = conduit.chosen {
                    row.terms.push((w.index(), most));
                    row.upper += most;
                }
                rows.push(row);
            }
            if let Some(w) = conduit.chosen {
                rows.extend(self.capacity_at_ends(conduit, w, &narrowest, &head));
            }
            if conduit.adjustable {
                let end = |n: usize| {
                    let (t, mut change) = (conduit.t, Row::zero());
                    let volume = self.volume.get(n).map(|v| &v[t]);
                    self.add_head_change(&mut change, 1., n, t, head[n][t], volume);
                    (head[n][t], change)
                };
                throttled.push(Throttled {
                    tunnel: conduit.tunnel,
                    interval: problem.mesh.interval[conduit.t],
                    chosen: conduit.chosen,
                    range: conduit.openings,
                    flow: conduit.flow.clone(),
                    law: conduit.law.clone(),
                    ends: conduit.ends.map(end),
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
        let step = GAP_SHARE * GAP_SHARE * gross.abs().max(1.);
        let [a, b] = self.problem.data.topology.plant_of(g).ends;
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

    /// The laws at the widest and the narrowest opening.
    fn extreme_laws<'a>(&self, conduit: &'a Conduit) -> [Law<'a>; 2] {
        let openings = conduit.openings;
        if let LossLaw::MixedRegime(passage) = &conduit.law {
            return [openings.max, openings.min].map(|b| Law {
                resistance: passage.full_loss(),
                passage: Some(passage.law(b)),
            });
        }
        [conduit.resistance.min, conduit.resistance.max].map(|resistance| Law {
            resistance,
            passage: None,
        })
    }

    /// `r(R) = 0` as a row, with `σ` and `M`.
    fn residual(&self, conduit: &Conduit, law: &Law<'_>, head: &[Vec<f64>]) -> (Row, f64, f64) {
        let resistance = law.resistance;
        let drive = self.drive(conduit, law, head, &self.volume, conduit.t);
        let flow = flow_at(resistance, drive.reference);
        let slope = mean_slope(resistance, flow, conduit.reach);
        let mut row = drive.change;
        row.add_change(-slope, &conduit.flow, flow);
        let most = drive.largest + slope * flow.abs();
        (row, drive.reference.signum(), most)
    }

    /// The capacity `C` at both ends of a step,
    ///
    /// ```text
    ///   ±D ≤ R C² + M (1 − w)
    /// ```
    ///
    /// with the `law` at the narrowest opening, for tunnels between lakes and
    /// boundaries. Junctions have no head there.
    fn capacity_at_ends(
        &self,
        conduit: &Conduit,
        w: VarId,
        law: &Law<'_>,
        head: &[Vec<f64>],
    ) -> Vec<Row> {
        let (e, t) = (conduit.tunnel, conduit.t);
        let topology = &self.problem.data.topology;
        let junctions = topology.nodes.junctions();
        if conduit.ends.iter().any(|n| junctions.contains(n)) {
            return Vec::new();
        }
        let interval = self.problem.mesh.interval[t];
        let capacity = self.problem.data.operating.tunnels[e][interval].capacity;
        let most = law.resistance * capacity * capacity;
        let limit = |end: usize| {
            let drive = self.drive(conduit, law, head, &self.vertex, end);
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
    fn drive(
        &self,
        conduit: &Conduit,
        law: &Law<'_>,
        head: &[Vec<f64>],
        volume: &[Vec<LinearTerms<'static>>],
        at: usize,
    ) -> Drive {
        let (t, [a, b]) = (conduit.t, conduit.ends);
        let h = [head[a][t], head[b][t]];
        let (reference, slopes) = match &law.passage {
            Some(passage) => {
                let drive = |h: [f64; 2]| {
                    let q = passage.discharge(h[0], h[1]);
                    law.resistance * q * q.abs()
                };
                let slope = |i: usize| {
                    let (mut low, mut high) = (h, h);
                    low[i] -= LEVEL / 2.;
                    high[i] += LEVEL / 2.;
                    (drive(high) - drive(low)) / LEVEL
                };
                (drive(h), [slope(0), slope(1)])
            }
            None => (h[0] - h[1], [1., -1.]),
        };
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
        let nodes = self.problem.data.topology.nodes;
        if let Some(volume) = volume {
            let lake = &self.problem.case().system.reservoirs[n];
            let (reference, slope) = tangent(&lake.level, h, lake.storage);
            row.add_change(factor * slope, volume, reference);
        } else if let Node::Junction(j) = nodes.node(n) {
            let column = self.columns + t * nodes.junctions().len() + j;
            row.terms.push((column, factor));
        }
    }

    /// Ranges of the junctions' head changes, by step and junction.
    fn junction_changes(&self, head: &[Vec<f64>]) -> Vec<Bounds> {
        let junctions = self.problem.data.topology.nodes.junctions();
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
        assert!(at_rest > 0.);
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
        let powers = lines.iter().map(|l| l.slope * 7. + l.constant);
        assert_eq!(powers.fold(f64::INFINITY, f64::min), 3.);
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
