//! Pressure and equipment limits of the dispatch at the observed instants.
//!
//! The dispatch holds adjustable discharge over each operating interval `j`.
//! At an instant `k` inside it, storage has a known path, and the equations of
//! steady pressure determine heads, tunnel flows and pump discharge. An
//! instant concerns only the pressure systems and plants marked active there.
//!
//! ```text
//! Variables (flows and power stored scaled; heads in m)
//!   H[k,n]   head of a junction, or of a reservoir with a curved level
//!   Q[k,e]   flow of a tunnel that meets a junction
//!   q[k,g]   discharge of a fixed-speed pump
//!   h[k,g]   net head of a running unit
//!   P[k,g]   its power, where the plant is limited more tightly than its units
//!
//! At every instant
//!   storage path      V_min ≤ V(k) ≤ V_max on a curved path
//!   reservoir head    H = level(V(k))                               (law)
//!   tunnel            Δh = r Q |Q|, or the law of its passage       (law)
//!   free fall         Q = D(h, b) into a river                      (law)
//!   between levels    flow limits, as limits on the heads and opening
//!   junction          Σ incident flows = 0
//!   machine head      h = upstream − N(downstream, Σ q) − k q²      (law)
//!   work direction    q h ≥ 0 where the head may be negative
//!   production        P = conversion(q, h) within power limits      (law)
//!   machine range     efficiency and tabulated flow limits at h     (law)
//!   pump              q = characteristic(h) at fixed speed          (law)
//!   plant totals      limits on Σ q and Σ P
//! Between consecutive instants of an interval
//!   head span         machine limits at every head in between       (law)
//! ```

use super::{OperatingPoint, OperatingPoints};
use crate::{
    Bounds, Error, PreparedProblem, StorageCurve, Unit,
    hydraulics::{
        HydraulicState, PressureSystems,
        head_limits::{HeadEnvelope, HeadLimit},
        machine_head,
    },
    numerics::LinearForm,
    operation::data::{TunnelPosition, output_scales},
    optimization::{
        constitutive::{Equation, PhysicalFunction, Term},
        dispatch::DispatchInitial,
        nlp,
        start::DiscreteControls,
    },
};
use oximo::{expr::Expr, prelude::*};
use std::{
    collections::{HashMap, HashSet},
    sync::Arc,
};

type Var<'m> = Expr<'m, Affine>;
/// One entry per instant and object, present where the object needs a variable.
type Observed<'m> = Vec<Vec<Option<Var<'m>>>>;

/// Discrete controls and expressions of the dispatch that the equations at the
/// instants use.
pub(crate) struct HeldDispatch<'a, 'm> {
    pub controls: &'a DiscreteControls,
    /// Storage of each reservoir at its node vertices, m³.
    pub storage: &'a [Vec<Expr<'m>>],
    /// Discharge of each unit on its flow partition, m³/s.
    pub flow: &'a [Vec<Expr<'m>>],
    /// Position of each continuous gate by operating interval.
    pub gate: &'a [Vec<Option<Expr<'m>>>],
    /// Flow columns of the river routing, m³/s.
    pub columns: &'a [Expr<'m>],
    pub start: Option<&'a DispatchInitial>,
}

struct Variables<'m> {
    head: Observed<'m>,
    tunnel_flow: Observed<'m>,
    pump_flow: Observed<'m>,
    unit_head: Observed<'m>,
    power: Observed<'m>,
}

/// An instant and the pressure state of the starting point there, if it has one.
struct Instant<'a> {
    k: usize,
    point: &'a OperatingPoint,
    /// Operating interval.
    j: usize,
    state: Option<HydraulicState>,
}

struct PointEquations<'a, 'm> {
    problem: &'a PreparedProblem<'a>,
    m: &'m Model,
    points: &'a [Arc<OperatingPoint>],
    held: HeldDispatch<'a, 'm>,
    x: Variables<'m>,
    zero: Expr<'m>,
    machines: Vec<Arc<Unit>>,
    levels: Vec<Arc<StorageCurve>>,
    /// Reservoir vertices whose head already has its level law.
    level_laws: HashSet<(usize, usize)>,
    laws: Vec<Equation>,
}

impl OperatingPoints {
    /// Add the variables and rows of every instant to the dispatch, and return
    /// its physical laws.
    pub fn constrain<'a, 'm>(
        &'a self,
        problem: &'a PreparedProblem<'a>,
        m: &'m Model,
        held: HeldDispatch<'a, 'm>,
    ) -> Result<Vec<Equation>, Error> {
        let points = &self.points;
        let units = problem.case().system.units.iter();
        let reservoirs = problem.case().system.reservoirs.iter();
        let mut f = PointEquations {
            x: Variables::declare(problem, m, points, held.controls),
            zero: held.storage[0][0] * 0.,
            problem,
            m,
            points,
            held,
            machines: units.cloned().map(Arc::new).collect(),
            levels: reservoirs.map(|r| Arc::new(r.level.clone())).collect(),
            level_laws: HashSet::new(),
            laws: Vec::new(),
        };
        let states = f.starting_states()?;
        for (k, (point, state)) in points.iter().zip(states).enumerate() {
            let j = problem.mesh.interval[point.interval];
            let at = Instant { k, point, j, state };
            f.storage_path(&at);
            let head = f.heads(&at)?;
            let flow = f.unit_flows(&at)?;
            f.tunnels(&at, &head)?;
            f.junction_balance(&at, &flow);
            let power = f.running_units(&at, &head, &flow)?;
            f.plant_totals(&at, &flow, &power);
        }
        f.head_spans()?;
        Ok(f.laws)
    }
}

impl OperatingPoint {
    fn has_node(&self, p: &PreparedProblem<'_>, n: usize) -> bool {
        self.groups[p.layout.component(n)]
    }
    fn has_tunnel(&self, p: &PreparedProblem<'_>, e: usize) -> bool {
        let (a, b) = p.data.topology.tunnel_nodes[e];
        self.groups[p.layout.component(a).min(p.layout.component(b))]
    }
    fn has_unit(&self, p: &PreparedProblem<'_>, g: usize) -> bool {
        self.plants[p.data.topology.unit_plants[g]]
    }
    /// Vertex of the storage path of reservoir `r`, if the point is at one.
    fn storage_vertex(&self, r: usize) -> Option<usize> {
        let (cell, fraction, _) = &self.storage[r];
        match *fraction {
            0. => Some(*cell),
            1. => Some(*cell + 1),
            _ => None,
        }
    }
}

/// Whether a head needs a variable. Affine level laws are already explicit at
/// prescribed reservoir volumes, and so is a constant level.
fn has_head_variable(p: &PreparedProblem<'_>, node: usize) -> bool {
    p.case().system.reservoirs.get(node).is_none_or(|r| {
        let affine = matches!(r.level, StorageCurve::Polynomial { curvature: 0., .. });
        !affine && r.level.trial_level(r.storage.min) != r.level.trial_level(r.storage.max)
    })
}

/// Whether a tunnel needs a flow variable. A tunnel between two prescribed
/// heads does not: its law at the capacity limits the heads and the opening.
fn has_flow_variable(p: &PreparedProblem<'_>, e: usize) -> bool {
    let nr = p.case().system.reservoirs.len();
    let junctions = nr..nr + p.data.topology.junctions.len();
    let (a, b) = p.data.topology.tunnel_nodes[e];
    junctions.contains(&a) || junctions.contains(&b)
}

/// Whether the power limits of plant `i` in operating interval `j` are tighter
/// than those of its running units together.
fn plant_power_limited(
    p: &PreparedProblem<'_>,
    controls: &DiscreteControls,
    i: usize,
    j: usize,
) -> bool {
    let running = || {
        let members = p.data.topology.plant_units[i].iter();
        members.filter(|&&g| controls.unit_on[g][j])
    };
    let power = |g: usize| p.data.operating.units[g][j].power;
    let least: f64 = running().map(|&g| power(g).min).sum();
    let largest: f64 = running().map(|&g| power(g).max).sum();
    let limits = p.data.operating.plants[i][j].power;
    (running().next().is_some() && limits.min > least) || limits.max < largest
}

impl<'m> Variables<'m> {
    fn declare(
        p: &PreparedProblem<'_>,
        m: &'m Model,
        points: &[Arc<OperatingPoint>],
        controls: &DiscreteControls,
    ) -> Self {
        let s = &p.case().system;
        let (nn, nu) = (
            s.reservoirs.len() + p.data.topology.junctions.len(),
            s.units.len(),
        );
        // Number the variables by instant, then by object.
        let number = |n: usize, needed: &dyn Fn(&OperatingPoint, usize) -> bool| {
            let mut count = 0;
            let rows: Vec<Vec<Option<usize>>> = points
                .iter()
                .map(|point| {
                    (0..n)
                        .map(|i| {
                            needed(point, i).then(|| {
                                count += 1;
                                count - 1
                            })
                        })
                        .collect()
                })
                .collect();
            (rows, count)
        };
        let runs = |point: &OperatingPoint, g: usize| {
            point.has_unit(p, g) && controls.unit_on[g][p.mesh.interval[point.interval]]
        };

        let (heads, nh) = Self::number_heads(p, points, nn);
        variable!(m, head[k in 0..nh]);
        let (tunnels, nt) = number(s.tunnels.len(), &|point, e| {
            point.has_tunnel(p, e) && has_flow_variable(p, e)
        });
        variable!(m, tunnel_flow[k in 0..nt]);
        let (pumps, np) = number(nu, &|point, g| {
            s.units[g].pump_characteristic.is_some() && point.has_unit(p, g)
        });
        variable!(m, pump_flow[k in 0..np]);
        let (running, nrun) = number(nu, &runs);
        variable!(m, unit_head[k in 0..nrun]);
        let (limited, nl) = number(nu, &|point, g| {
            let (plant, j) = (
                p.data.topology.unit_plants[g],
                p.mesh.interval[point.interval],
            );
            runs(point, g) && plant_power_limited(p, controls, plant, j)
        });
        variable!(m, power[k in 0..nl]);

        let take = |rows: Vec<Vec<Option<usize>>>, x: &IndexedVar<'m, usize>| -> Observed<'m> {
            rows.into_iter()
                .map(|row| row.into_iter().map(|i| i.map(|i| x[[i]])).collect())
                .collect()
        };
        Self {
            head: take(heads, &head),
            tunnel_flow: take(tunnels, &tunnel_flow),
            pump_flow: take(pumps, &pump_flow),
            unit_head: take(running, &unit_head),
            power: take(limited, &power),
        }
    }

    /// Instants at the same storage vertex share its head, such as the left and
    /// right limits of an operating boundary. Vertex 0 has the initial storage.
    fn number_heads(
        p: &PreparedProblem<'_>,
        points: &[Arc<OperatingPoint>],
        nodes: usize,
    ) -> (Vec<Vec<Option<usize>>>, usize) {
        let nr = p.case().system.reservoirs.len();
        let mut count = 0;
        let mut next = || {
            count += 1;
            count - 1
        };
        let mut shared = HashMap::new();
        let rows = points
            .iter()
            .map(|point| {
                (0..nodes)
                    .map(|n| {
                        if !point.has_node(p, n) || !has_head_variable(p, n) {
                            return None;
                        }
                        match (n < nr).then(|| point.storage_vertex(n)).flatten() {
                            Some(0) => None,
                            Some(v) => Some(*shared.entry((n, v)).or_insert_with(&mut next)),
                            None => Some(next()),
                        }
                    })
                    .collect()
            })
            .collect();
        (rows, count)
    }
}

fn index(x: Var<'_>) -> usize {
    x.var_id().unwrap().index()
}

fn middle(range: Bounds) -> f64 {
    (range.min + range.max) / 2.
}

/// Controls of the starting point, with the discrete ones replaced by those of
/// this dispatch.
fn starting_controls(
    p: &PreparedProblem<'_>,
    controls: &DiscreteControls,
    start: &DispatchInitial,
) -> crate::Controls {
    let mut result = start.controls.clone();
    result.commitment.clone_from(&controls.unit_on);
    for (row, on) in result.unit_flow.iter_mut().zip(&controls.unit_on) {
        for (q, on) in row.iter_mut().zip(on) {
            if !on {
                *q = 0.;
            }
        }
    }
    let gates = result.tunnel_opening.iter_mut();
    for ((row, intervals), chosen) in gates
        .zip(&p.data.operating.tunnels)
        .zip(&controls.gate_position)
    {
        for ((opening, interval), &position) in row.iter_mut().zip(intervals).zip(chosen) {
            let position = &interval.positions[position];
            if !position.contains(*opening) {
                *opening = position.opening;
            }
        }
    }
    result
}

impl<'a, 'm> PointEquations<'a, 'm> {
    /// Pressure states of the starting point at every instant. There is none
    /// without a starting point or where its pressure equations fail to solve.
    fn starting_states(&self) -> Result<Vec<Option<HydraulicState>>, Error> {
        let p = self.problem;
        let Some(start) = self.held.start else {
            return Ok(self.points.iter().map(|_| None).collect());
        };
        let controls = starting_controls(p, self.held.controls, start);
        let mut columns = p.routing.primary_column_values(
            &start.flow,
            &start.tunnel_flow,
            &start.river_withdrawal,
        );
        p.routing.complete_columns(&mut columns);
        let pressure = PressureSystems::new(p);
        self.points
            .iter()
            .map(|point| {
                let reference = Self::starting_reference(p, start, point, &columns);
                let volume = &reference.storage;
                let (t, groups) = (point.interval, &point.groups);
                match pressure.evaluate(&controls, t, volume, groups, Some(&reference)) {
                    Ok(state) => Ok(Some(state)),
                    Err(error) if error.failed_attempt() => Ok(None),
                    Err(error) => Err(error),
                }
            })
            .collect()
    }

    /// Step values of the starting point, from which its pressure at an instant
    /// is solved.
    fn starting_reference(
        p: &PreparedProblem<'_>,
        start: &DispatchInitial,
        point: &OperatingPoint,
        columns: &[f64],
    ) -> HydraulicState {
        let layout = &p.layout;
        let storage = start.storage.iter().enumerate();
        let head = start.head.iter().enumerate();
        let tunnel_flow = start.tunnel_flow.iter().enumerate();
        let outlets = p.routing.outlets.iter();
        let unit_flow = start.flow.iter().enumerate();
        HydraulicState {
            storage: storage
                .map(|(r, row)| point.volume(r, row, columns))
                .collect(),
            head: head
                .map(|(n, row)| row[point.rate_cell(layout.node(n))])
                .collect(),
            tunnel_flow: tunnel_flow
                .map(|(e, row)| row[point.rate_cell(layout.tunnel(e))])
                .collect(),
            river_withdrawal: outlets
                .map(|&e| start.river_withdrawal[e][point.rate_cell(layout.outlet(e).unwrap())])
                .collect(),
            unit_flow: unit_flow
                .map(|(g, row)| row[point.rate_cell(layout.unit_flow(g))])
                .collect(),
            iterations: 0,
        }
    }

    /// Initial value of a variable: from the pressure state at the instant,
    /// else from the steps of the starting point, else the given default.
    fn guess(
        &self,
        at: &Instant<'_>,
        observed: impl Fn(&HydraulicState) -> f64,
        stepped: impl Fn(&DispatchInitial) -> f64,
        default: f64,
    ) -> f64 {
        match (&at.state, self.held.start) {
            (Some(state), _) => observed(state),
            (None, Some(start)) => stepped(start),
            (None, None) => default,
        }
    }

    fn unit_flow_guess(&self, at: &Instant<'_>, g: usize, range: Bounds) -> f64 {
        let cell = at.point.rate_cell(self.problem.layout.unit_flow(g));
        self.guess(
            at,
            |state| state.unit_flow[g],
            |start| start.flow[g][cell],
            middle(range),
        )
    }

    /// Storage of reservoir `r` in m³ at the fixed time of the instant.
    /// `reservoir_head` adds the shift of a moving level crossing.
    fn volume(&self, point: &OperatingPoint, r: usize) -> Expr<'m> {
        let (cell, f, correction) = &point.storage[r];
        self.held.storage[r][*cell] * (1. - *f)
            + self.held.storage[r][*cell + 1] * *f
            + nlp::linear_expression(correction, self.held.columns, self.zero)
    }

    /// `V_min ≤ V(k) ≤ V_max` where dispersed arrivals bend the storage path.
    fn storage_path(&self, at: &Instant<'_>) {
        let (p, m) = (self.problem, self.m);
        for (r, reservoir) in p.case().system.reservoirs.iter().enumerate() {
            if !at.point.has_node(p, r) || !at.point.on_curved_storage(p, r) {
                continue;
            }
            let bounds = p.data.operating.reservoirs[r].interval_storage[at.j];
            let range = reservoir.storage.max - reservoir.storage.min;
            let share = (self.volume(at.point, r) - reservoir.storage.min) / range;
            constraint!(m, share >= (bounds.min - reservoir.storage.min) / range);
            constraint!(m, share <= (bounds.max - reservoir.storage.min) / range);
        }
    }

    /// Heads of reservoirs, junctions and boundaries. Those of inactive
    /// pressure systems are zero and unused.
    fn heads(&mut self, at: &Instant<'_>) -> Result<Vec<Expr<'m>>, Error> {
        let (p, zero) = (self.problem, self.zero);
        let nr = p.case().system.reservoirs.len();
        let mut head = Vec::new();
        for n in 0..nr + p.data.topology.junctions.len() {
            head.push(if !at.point.has_node(p, n) {
                zero
            } else if n < nr {
                self.reservoir_head(at, n)?
            } else {
                self.junction_head(at, n)?
            });
        }
        let boundaries = p.data.operating.boundary_heads(at.j);
        head.extend(boundaries.map(|h| zero + h));
        Ok(head)
    }

    /// `H = level(V(k))`
    fn reservoir_head(&mut self, at: &Instant<'_>, r: usize) -> Result<Expr<'m>, Error> {
        let (p, m, point, zero) = (self.problem, self.m, at.point, self.zero);
        let reservoir = &p.case().system.reservoirs[r];
        let level = &reservoir.level;
        let vertex = point.storage_vertex(r);
        if vertex == Some(0) {
            return Ok(zero + level.trial_level(reservoir.initial_storage));
        }
        // At a transverse level crossing V_c(t) = K, implicit
        // differentiation gives dt = -dV_c / V'_c. Every reservoir
        // observed at that instant acquires the term V'_r dt.
        let volume = match &point.crossing {
            Some(c) => {
                let chord = self.volume(point, c.reservoir)
                    + nlp::linear_expression(&c.chord_offset, self.held.columns, zero);
                self.volume(point, r) - (chord - c.volume) * c.rate_ratios[r]
            }
            None => self.volume(point, r),
        };
        if let StorageCurve::Polynomial {
            reference_volume,
            elevation,
            slope,
            curvature: 0.,
        } = *level
        {
            return Ok(zero + elevation + (volume - reference_volume) * slope);
        }
        let lo = level.trial_level(reservoir.storage.min);
        let hi = level.trial_level(reservoir.storage.max);
        if lo == hi {
            return Ok(zero + lo);
        }
        let head = self.x.head[at.k][r].unwrap();
        let first = vertex.is_none_or(|v| self.level_laws.insert((r, v)));
        if first {
            let (cell, f, _) = &point.storage[r];
            let guess = self.guess(
                at,
                |state| state.head[r],
                |start| {
                    let v = &start.storage[r];
                    level.trial_level(v[*cell] * (1. - *f) + v[*cell + 1] * *f)
                },
                level.trial_level(reservoir.initial_storage),
            );
            m.set_bounds(head, lo, hi)?;
            m.set_initial(head, guess.clamp(lo, hi))?;
            let v = nlp::linear_form(m, volume)?;
            self.laws.push(Equation {
                linear: LinearForm::variable(index(head), -1.),
                terms: vec![Term {
                    function: PhysicalFunction::StorageMean(self.levels[r].clone()),
                    inputs: [v.clone(), v, Default::default()],
                    weight: 1.,
                }],
                bounds: Bounds::new(0., 0.),
            });
        }
        Ok(head.into())
    }

    fn junction_head(&self, at: &Instant<'_>, node: usize) -> Result<Expr<'m>, Error> {
        let p = self.problem;
        let junction = node - p.case().system.reservoirs.len();
        let range = p.data.operating.junctions[junction][at.j];
        let cell = at.point.rate_cell(p.layout.node(node));
        let guess = self.guess(
            at,
            |state| state.head[node],
            |start| start.head[node][cell],
            middle(range),
        );
        let head = self.x.head[at.k][node].unwrap();
        self.m.set_bounds(head, range.min, range.max)?;
        self.m
            .set_initial(head, guess.clamp(range.min, range.max))?;
        Ok(head.into())
    }

    /// Discharge of each unit, m³/s. An adjustable machine has one held flow
    /// control, shared by all instants of its operating interval.
    fn unit_flows(&self, at: &Instant<'_>) -> Result<Vec<Expr<'m>>, Error> {
        let (p, m) = (self.problem, self.m);
        let units = p.case().system.units.iter().enumerate();
        units
            .map(|(g, u)| {
                if u.pump_characteristic.is_none() {
                    let mesh = p.layout.plant(p.data.topology.unit_plants[g]);
                    return Ok(self.held.flow[g][at.point.rate_cell(mesh)]);
                }
                let Some(flow) = self.x.pump_flow[at.k][g] else {
                    return Ok(self.zero);
                };
                let scale = u.flow.max.max(1.);
                let (range, guess) = if self.held.controls.unit_on[g][at.j] {
                    let limits = p.data.operating.units[g][at.j].flow;
                    let guess = self.unit_flow_guess(at, g, limits);
                    (limits, guess.clamp(limits.min, limits.max))
                } else {
                    (Bounds::new(0., 0.), 0.)
                };
                m.set_bounds(flow, range.min / scale, range.max / scale)?;
                m.set_initial(flow, guess / scale)?;
                Ok(Expr::from(flow * scale))
            })
            .collect()
    }

    /// `Δh = r Q |Q|`, or the law of the passage and its gate.
    fn tunnels(&mut self, at: &Instant<'_>, head: &[Expr<'m>]) -> Result<(), Error> {
        let (p, m) = (self.problem, self.m);
        for (e, &(a, b)) in p.data.topology.tunnel_nodes.iter().enumerate() {
            if !at.point.has_tunnel(p, e) {
                continue;
            }
            let interval = &p.data.operating.tunnels[e][at.j];
            let position = &interval.positions[self.held.controls.gate_position[e][at.j]];
            let limits = interval.flow(position);
            let Some(flow) = self.x.tunnel_flow[at.k][e] else {
                self.tunnel_between_levels(at, e, position, limits, [head[a], head[b]])?;
                continue;
            };
            let scale = p.case().system.tunnels[e].capacity.max(1.);
            let cell = at.point.rate_cell(p.layout.tunnel(e));
            let guess = self.guess(
                at,
                |state| state.tunnel_flow[e],
                |start| start.tunnel_flow[e][cell],
                0.,
            );
            m.set_bounds(flow, limits.min / scale, limits.max / scale)?;
            m.set_initial(flow, guess.clamp(limits.min, limits.max) / scale)?;
            self.laws.extend(Equation::tunnel(
                p,
                e,
                position,
                [nlp::linear_form(m, head[a])?, nlp::linear_form(m, head[b])?],
                LinearForm::variable(index(flow), scale),
                self.opening(at, e)?,
            ));
        }
        Ok(())
    }

    fn opening(&self, at: &Instant<'_>, e: usize) -> Result<Option<LinearForm>, Error> {
        self.held.gate[e][at.j]
            .map(|b| nlp::linear_form(self.m, b))
            .transpose()
    }

    /// Flow limits of a tunnel between two prescribed heads. The tunnel law at
    /// the least and the largest flow restricts the heads and the gate opening.
    fn tunnel_between_levels(
        &mut self,
        at: &Instant<'_>,
        e: usize,
        position: &TunnelPosition,
        limits: Bounds,
        [source, target]: [Expr<'m>; 2],
    ) -> Result<(), Error> {
        let (p, m) = (self.problem, self.m);
        if !position.open {
            return Ok(());
        }
        if p.data.topology.passages[e].is_none() && !position.continuous() {
            let drop = |q: f64| position.resistance * q * q.abs();
            let difference = source - target;
            if drop(limits.min).is_finite() {
                constraint!(m, difference >= drop(limits.min));
            }
            if drop(limits.max).is_finite() {
                constraint!(m, difference <= drop(limits.max));
            }
            return Ok(());
        }
        // The residual of the law at a limit has the sign of the
        // flow in excess of it. Omit limits that no heads can reach.
        let (a, b) = p.data.topology.tunnel_nodes[e];
        let [from, to] = [a, b].map(|n| p.node_head_bounds(n, at.j));
        let any = Bounds::new(f64::NEG_INFINITY, f64::INFINITY);
        let flow = p.tunnel_flow_range(e, position, from, to, any);
        let below = (limits.max, Bounds::new(f64::NEG_INFINITY, 0.));
        let above = (limits.min, Bounds::new(0., f64::INFINITY));
        let below = (flow.max > limits.max).then_some(below);
        let above = (flow.min < limits.min).then_some(above);
        for (limit, bounds) in below.into_iter().chain(above) {
            let heads = [nlp::linear_form(m, source)?, nlp::linear_form(m, target)?];
            let limit = LinearForm {
                constant: limit,
                ..Default::default()
            };
            let residual = Equation::tunnel(p, e, position, heads, limit, self.opening(at, e)?);
            self.laws
                .extend(residual.map(|law| Equation { bounds, ..law }));
        }
        Ok(())
    }

    /// `Σ incident flows = 0`
    fn junction_balance(&self, at: &Instant<'_>, unit_flow: &[Expr<'m>]) {
        let (p, m) = (self.problem, self.m);
        let (s, topology) = (&p.case().system, &p.data.topology);
        let nr = s.reservoirs.len();
        for node in nr..nr + topology.junctions.len() {
            if !at.point.has_node(p, node) {
                continue;
            }
            let mut net = self.zero;
            let mut scale: f64 = 1.;
            for &(g, sign) in &topology.incidence[node] {
                net = net + unit_flow[g] * sign;
                scale = scale.max(s.units[g].flow.max);
            }
            for &(e, sign) in &topology.tunnel_incidence[node] {
                let capacity = s.tunnels[e].capacity.max(1.);
                net = net + self.x.tunnel_flow[at.k][e].unwrap() * (sign * capacity);
                scale = scale.max(capacity);
            }
            constraint!(m, net / scale == 0.);
        }
    }

    /// `h = upstream − N(downstream, Σ q) − k q²` and `P = conversion(q, h)` of
    /// each running unit. Returns the power in MW where it has a variable.
    fn running_units(
        &mut self,
        at: &Instant<'_>,
        head: &[Expr<'m>],
        unit_flow: &[Expr<'m>],
    ) -> Result<Vec<Expr<'m>>, Error> {
        let (p, m) = (self.problem, self.m);
        let topology = &p.data.topology;
        let mut power = vec![self.zero; unit_flow.len()];
        for (g, u) in p.case().system.units.iter().enumerate() {
            let Some(net_head) = self.x.unit_head[at.k][g] else {
                continue;
            };
            let limits = &p.data.operating.units[g][at.j];
            let domain = p.data.operating.machine_domains[g];
            let flow_scale = u.flow.max.max(1.);
            let head_guess = at
                .state
                .as_ref()
                .map_or(middle(u.head), |state| {
                    machine_head(p, g, &state.head, &state.unit_flow)
                })
                .clamp(u.head.min, u.head.max);
            m.set_bounds(net_head, u.head.min, u.head.max)?;
            m.set_initial(net_head, head_guess)?;
            if u.head.min < 0. {
                constraint!(m, unit_flow[g] * net_head / flow_scale >= 0.);
            }

            let plant = topology.unit_plants[g];
            let members = &topology.plant_units[plant];
            let plant_flow = members.iter().fold(self.zero, |sum, &g| sum + unit_flow[g]);
            let (a, b) = topology.unit_nodes[g];
            let q = nlp::linear_form(m, unit_flow[g])?;
            let h = LinearForm::variable(index(net_head), 1.);
            self.laws.push(Equation::machine_head(
                u,
                topology.outlets[plant].as_ref(),
                h.clone(),
                [nlp::linear_form(m, head[a])?, nlp::linear_form(m, head[b])?],
                nlp::linear_form(m, plant_flow)?,
                &q,
            ));

            let machine = self.machines[g].clone();
            let Some(output) = self.x.power[at.k][g] else {
                self.laws
                    .extend(Equation::power_limits(machine, q, h, limits, domain));
                continue;
            };
            let scale = u.power.max.max(1.);
            let guess = u.trial_power(self.unit_flow_guess(at, g, u.flow), head_guess);
            let guess = if guess.is_finite() {
                guess.clamp(limits.power.min, limits.power.max)
            } else {
                middle(limits.power)
            };
            m.set_bounds(output, limits.power.min / scale, limits.power.max / scale)?;
            m.set_initial(output, guess / scale)?;
            let output_form = LinearForm::variable(index(output), scale);
            self.laws.extend(Equation::production(
                machine,
                q,
                h,
                output_form,
                flow_scale,
                scale,
                domain,
            ));
            power[g] = (output * scale).into();
        }
        Ok(power)
    }

    /// Limits on `Σ q` where pressure moves it, and on `Σ P` where the limits of
    /// the units do not imply them.
    fn plant_totals(&self, at: &Instant<'_>, unit_flow: &[Expr<'m>], power: &[Expr<'m>]) {
        let (p, m, controls) = (self.problem, self.m, self.held.controls);
        let units = &p.case().system.units;
        for (i, members) in p.data.topology.plant_units.iter().enumerate() {
            if !at.point.plants[i] {
                continue;
            }
            let limits = &p.data.operating.plants[i][at.j];
            let on = members.iter().any(|&g| controls.unit_on[g][at.j]);
            let least = |range: Bounds| if on { range.min } else { 0. };
            let total = |rows: &[Expr<'m>]| members.iter().fold(self.zero, |v, &g| v + rows[g]);
            let [flow_scale, power_scale] = output_scales(units, members);
            let limit = |total: Expr<'m>, range: Bounds, scale: f64| {
                constraint!(m, total / scale >= least(range) / scale);
                constraint!(m, total / scale <= range.max / scale);
            };
            if members
                .iter()
                .any(|&g| units[g].pump_characteristic.is_some())
            {
                limit(total(unit_flow), limits.flow, flow_scale);
            }
            if plant_power_limited(p, controls, i, at.j) {
                limit(total(power), limits.power, power_scale);
            }
        }
    }

    /// Machine limits at every head between two consecutive instants. Discharge
    /// is held, or follows from the head for a fixed-speed pump.
    fn head_spans(&mut self) -> Result<(), Error> {
        let p = self.problem;
        for (g, u) in p.case().system.units.iter().enumerate() {
            let mesh = p.layout.plant(p.data.topology.unit_plants[g]);
            let required = p.data.operating.machine_domains[g].head_span_required;
            let flow_scale = u.flow.max.max(1.);
            let power_scale = u.power.max.max(1.);
            let observed: Vec<_> = (0..self.points.len())
                .filter(|&k| self.points[k].has_unit(p, g))
                .collect();
            for pair in observed.windows(2) {
                let (k, l) = (pair[0], pair[1]);
                let [j, next] = [k, l].map(|k| p.mesh.interval[self.points[k].interval]);
                if next != j || !self.held.controls.unit_on[g][j] {
                    continue;
                }
                let limits = &p.data.operating.units[g][j];
                let envelope = Arc::new(HeadEnvelope {
                    unit: self.machines[g].clone(),
                    power: limits.power,
                    flow: limits.flow,
                });
                let flow = self.held.flow[g][self.points[k].rate_cell(mesh)];
                let head =
                    |k: usize| LinearForm::variable(index(self.x.unit_head[k][g].unwrap()), 1.);
                let components = [
                    (HeadLimit::UpperPower, power_scale),
                    (HeadLimit::LowerPower, power_scale),
                    (HeadLimit::Efficiency, 1.),
                    (HeadLimit::Flow, flow_scale),
                ];
                for ((component, scale), _) in
                    components.into_iter().zip(required).filter(|(_, r)| *r)
                {
                    self.laws.push(Equation {
                        linear: Default::default(),
                        terms: vec![Term {
                            function: PhysicalFunction::HeadSpan(envelope.clone(), component),
                            inputs: [nlp::linear_form(self.m, flow)?, head(k), head(l)],
                            weight: 1. / scale,
                        }],
                        bounds: Bounds::new(f64::NEG_INFINITY, 0.),
                    });
                }
            }
        }
        Ok(())
    }
}
