//! Pressure and equipment limits of the dispatch at the observed instants.
//!
//! The dispatch holds adjustable discharge over each operating interval `j`.
//! At an instant `k` inside it, storage has a known path, and the equations of
//! steady pressure determine heads, tunnel flows and pump discharge. An
//! instant concerns only the pressure systems and plants marked active there.
//!
//! ```text
//! Variables (flows and power stored scaled; heads in m)
//!   H[r,v]   head of a reservoir with a curved level at a storage vertex,
//!            shared by the instants there
//!   H[k,n]   head of a junction, or of a reservoir where it shares no vertex
//!   Q[k,e]   flow of a tunnel that meets a junction
//!   q[k,g]   discharge of a fixed-speed pump
//!   h[k,g]   net head of a running unit
//!   P[k,g]   its power, where the plant is limited more tightly than its units
//!   s[c]     change in volume that selects the slopes of levels, for pricing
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
//! For pricing, where a loss and a gain have different slopes
//!   reservoir head    H = H₀ + slope (V − V₀) + kink min(s, 0)      (law)
//!   machine head      the same correction to N(downstream, Σ q)
//! ```

use super::{OperatingPoint, OperatingPoints, sensitivity::OneSidedLevel};
use crate::{
    Bounds, Error, PreparedProblem, Reservoir, StorageCurve, Unit,
    hydraulics::{
        HydraulicState, PressureSystems,
        head_limits::{HeadEnvelope, HeadLimit},
        machine_head,
    },
    numerics::{LinearForm, time_grid::TimeDiscretization},
    operation::data::{TunnelPosition, output_range, output_scales},
    optimization::{
        constitutive::{Equation, PhysicalFunction, Term},
        dispatch::DispatchInitial,
        nlp,
        start::DiscreteControls,
    },
};
use oximo::{expr::Expr, prelude::*};
use std::{collections::HashSet, sync::Arc};

type Var<'m> = Expr<'m, Affine>;
/// Variables by instant and object, present where the object needs one.
type Observed<'m> = IndexedVar<'m, (usize, usize)>;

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
    /// By reservoir and storage vertex. All instants at a vertex have its head,
    /// such as the left and right limits of an operating boundary.
    vertex_head: Observed<'m>,
    /// Heads of junctions, and of reservoirs at instants that share no vertex.
    head: Observed<'m>,
    /// Change in volume that selects the slopes of levels, m³.
    level_change: IndexedVar<'m, usize>,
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
        // After the laws of the instants. Before them, a dispatch that starts on a
        // level knot can stall (docs/solver-experiments.md).
        f.vertex_levels()?;
        f.head_spans()?;
        Ok(f.laws)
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
        let (nu, nt) = (s.units.len(), s.tunnels.len());
        let nodes = s.reservoirs.len() + p.data.topology.junctions.len();
        let runs = |point: &OperatingPoint, g: usize| {
            point.has_unit(p, g) && controls.unit_on[g][p.mesh.interval[point.interval]]
        };
        let limited = |point: &OperatingPoint, g: usize| {
            let j = p.mesh.interval[point.interval];
            plant_power_limited(p, controls, p.data.topology.unit_plants[g], j)
        };

        // Vertex 0 has the initial storage.
        let nr = s.reservoirs.len();
        let nv = (0..nr)
            .map(|r| p.layout.node(r).grid.len())
            .max()
            .unwrap_or(0);
        let needed = |point: &OperatingPoint, n: usize| {
            let variable = has_head_variable(p, n) || point.one_sided_level(n).is_some();
            point.has_node(p, n) && variable && point.storage_vertex(n) != Some(0)
        };
        let vertices: HashSet<_> = (0..nr)
            .flat_map(|r| points.iter().map(move |point| (r, point)))
            .filter(|(r, point)| needed(point, *r))
            .filter_map(|(r, point)| Some((r, point.shared_vertex(r)?)))
            .collect();
        variable!(m, vertex_head[r in 0..nr, v in 0..nv if vertices.contains(&(r, v))]);
        let nk = points.len();
        variable!(m, head[k in 0..nk, n in 0..nodes
            if needed(&points[k], n) && points[k].shared_vertex(n).is_none()]);
        let one_sided = points.iter().flat_map(|point| &point.one_sided);
        let changes: HashSet<_> = one_sided.map(|level| level.change).collect();
        let nc = changes.iter().max().map_or(0, |c| c + 1);
        variable!(m, level_change[c in 0..nc if changes.contains(&c)]);
        variable!(m, tunnel_flow[k in 0..nk, e in 0..nt
            if points[k].has_tunnel(p, e) && has_flow_variable(p, e)]);
        variable!(m, pump_flow[k in 0..nk, g in 0..nu
            if s.units[g].pump_characteristic.is_some() && points[k].has_unit(p, g)]);
        variable!(m, unit_head[k in 0..nk, g in 0..nu if runs(&points[k], g)]);
        variable!(m, power[k in 0..nk, g in 0..nu
            if runs(&points[k], g) && limited(&points[k], g)]);
        Self {
            vertex_head,
            head,
            level_change,
            tunnel_flow,
            pump_flow,
            unit_head,
            power,
        }
    }
}

/// `scale x`, as an input of a physical law.
fn scaled(x: Var<'_>, scale: f64) -> LinearForm {
    LinearForm::variable(x.var_id().unwrap().index(), scale)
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
    for (g, on) in controls.unit_on.iter().enumerate() {
        for (j, _) in on.iter().enumerate().filter(|(_, on)| !**on) {
            result.unit_flow[g][j] = 0.;
        }
    }
    for (e, intervals) in p.data.operating.tunnels.iter().enumerate() {
        for (j, interval) in intervals.iter().enumerate() {
            let position = &interval.positions[controls.gate_position[e][j]];
            let opening = &mut result.tunnel_opening[e][j];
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
        p: &'a PreparedProblem<'a>,
        start: &DispatchInitial,
        point: &OperatingPoint,
        columns: &[f64],
    ) -> HydraulicState {
        let layout = &p.layout;
        let at = |rows: &[Vec<f64>], mesh: &dyn Fn(usize) -> &'a TimeDiscretization| {
            let value = |(i, row): (usize, &Vec<f64>)| row[point.rate_cell(mesh(i))];
            rows.iter().enumerate().map(value).collect()
        };
        let storage = start.storage.iter().enumerate();
        let withdrawal =
            |&e: &usize| start.river_withdrawal[e][point.rate_cell(layout.outlet(e).unwrap())];
        HydraulicState {
            storage: storage
                .map(|(r, row)| point.volume(r, row, columns))
                .collect(),
            head: at(&start.head, &|n| layout.node(n)),
            tunnel_flow: at(&start.tunnel_flow, &|e| layout.tunnel(e)),
            river_withdrawal: p.routing.outlets.iter().map(withdrawal).collect(),
            unit_flow: at(&start.flow, &|g| layout.unit_flow(g)),
            iterations: 0,
        }
    }

    /// Keep a variable in `range` and start it at `guess`, which are `scale`
    /// times its values.
    fn bound(&self, x: Var<'m>, range: Bounds, guess: f64, scale: f64) -> Result<(), Error> {
        self.m.set_bounds(x, range.min / scale, range.max / scale)?;
        let guess = guess.clamp(range.min, range.max);
        self.m.set_initial(x, guess / scale)?;
        Ok(())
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

    /// `H = level(V)` at the storage vertices that instants observe.
    fn vertex_levels(&mut self) -> Result<(), Error> {
        let p = self.problem;
        for (r, reservoir) in p.case().system.reservoirs.iter().enumerate() {
            for v in 0..p.layout.node(r).grid.len() {
                if let Some(head) = self.x.vertex_head.get_at([r, v]) {
                    let start = self.held.start;
                    let guess = start.map_or(reservoir.initial_storage, |s| s.storage[r][v]);
                    let guess = reservoir.level.trial_level(guess);
                    self.level_law(r, head, self.held.storage[r][v], guess)?;
                }
            }
        }
        Ok(())
    }

    /// `head = level(volume)` of reservoir `r`
    fn level_law(
        &mut self,
        r: usize,
        head: Var<'m>,
        volume: Expr<'m>,
        guess: f64,
    ) -> Result<(), Error> {
        let Reservoir { level, storage, .. } = &self.problem.case().system.reservoirs[r];
        let range = Bounds::new(
            level.trial_level(storage.min),
            level.trial_level(storage.max),
        );
        self.bound(head, range, guess, 1.)?;
        let v = nlp::linear_form(self.m, volume)?;
        self.laws.push(Equation {
            linear: scaled(head, -1.),
            terms: vec![Term {
                function: PhysicalFunction::StorageMean(self.levels[r].clone()),
                inputs: [v.clone(), v, Default::default()],
                weight: 1.,
            }],
            bounds: Bounds::new(0., 0.),
        });
        Ok(())
    }

    /// `s = δV` of reservoir `r`, m³, if it selects the slope of a level.
    fn level_change(&self, change: usize, r: usize, moves: Expr<'m>) -> Result<(), Error> {
        if let Some(s) = self.x.level_change.get_at([change]) {
            let storage = self.problem.case().system.reservoirs[r].storage;
            let range = storage.max - storage.min;
            self.bound(s, Bounds::new(-range, range), 0., 1.)?;
            constraint!(self.m, (s - moves) / range == 0.);
        }
        Ok(())
    }

    /// `H = H₀ + slope (V − V₀) + kink min(s, 0)`
    fn one_sided_head(
        &mut self,
        k: usize,
        level: &OneSidedLevel,
        volume: Expr<'m>,
    ) -> Result<Var<'m>, Error> {
        let r = level.reservoir;
        let head = self.x.head[[k, r]];
        let start = self.problem.case().system.reservoirs[r]
            .level
            .trial_level(level.volume);
        self.m.set_initial(head, start)?;
        let change = volume - level.volume;
        if level.knot.is_some() && self.points[k].crossing.is_some() {
            self.level_change(level.change, r, change)?;
        }
        let mut linear = nlp::linear_form(self.m, change * level.slope)?;
        linear.constant += start;
        linear.add_scaled(&scaled(head, 1.), -1.);
        self.laws.push(Equation {
            linear,
            terms: vec![self.lesser(level.change, level.kink)],
            bounds: Bounds::new(0., 0.),
        });
        Ok(head)
    }

    /// `slope min(δV, 0)` for a change `δV` that selects the slope.
    fn lesser(&self, change: usize, slope: f64) -> Term {
        Term::unary(
            PhysicalFunction::NegativePart,
            scaled(self.x.level_change[[change]], 1.),
            slope,
        )
    }

    /// `H = level(V(k))`
    fn reservoir_head(&mut self, at: &Instant<'_>, r: usize) -> Result<Expr<'m>, Error> {
        let (p, point, zero) = (self.problem, at.point, self.zero);
        let reservoir = &p.case().system.reservoirs[r];
        let level = &reservoir.level;
        if point.storage_vertex(r) == Some(0) {
            return Ok(zero + level.trial_level(reservoir.initial_storage));
        }
        // At a transverse level crossing V_c(t) = K, implicit
        // differentiation gives dt = -dV_c / V'_c. Every reservoir
        // observed at that instant acquires the term V'_r dt.
        let mut volume = self.volume(point, r);
        if let Some(c) = &point.crossing {
            let chord = self.volume(point, c.reservoir)
                + nlp::linear_expression(&c.chord_offset, self.held.columns, zero);
            let change = chord - c.volume;
            volume = volume - change * c.rate_ratios[r];
            if r == c.reservoir {
                self.level_change(c.change, r, change)?;
            }
        }
        if let Some(two_slopes) = point.one_sided_level(r) {
            return Ok(self.one_sided_head(at.k, two_slopes, volume)?.into());
        }
        if let StorageCurve::Polynomial {
            reference_volume,
            elevation,
            slope,
            curvature: 0.,
        } = *level
        {
            return Ok(zero + elevation + (volume - reference_volume) * slope);
        }
        if !has_head_variable(p, r) {
            return Ok(zero + level.trial_level(reservoir.storage.min));
        }
        if let Some(v) = point.shared_vertex(r) {
            return Ok(self.x.vertex_head[[r, v]].into());
        }
        let head = self.x.head[[at.k, r]];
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
        self.level_law(r, head, volume, guess)?;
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
        let head = self.x.head[[at.k, node]];
        self.bound(head, range, guess, 1.)?;
        Ok(head.into())
    }

    /// Discharge of each unit, m³/s. An adjustable machine has one held flow
    /// control, shared by all instants of its operating interval.
    fn unit_flows(&self, at: &Instant<'_>) -> Result<Vec<Expr<'m>>, Error> {
        let p = self.problem;
        let units = p.case().system.units.iter().enumerate();
        units
            .map(|(g, u)| {
                if u.pump_characteristic.is_none() {
                    let mesh = p.layout.plant(p.data.topology.unit_plants[g]);
                    return Ok(self.held.flow[g][at.point.rate_cell(mesh)]);
                }
                let Some(flow) = self.x.pump_flow.get_at([at.k, g]) else {
                    return Ok(self.zero);
                };
                let scale = u.flow.max.max(1.);
                let range = if self.held.controls.unit_on[g][at.j] {
                    p.data.operating.units[g][at.j].flow
                } else {
                    Bounds::new(0., 0.)
                };
                self.bound(flow, range, self.unit_flow_guess(at, g, range), scale)?;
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
            let Some(flow) = self.x.tunnel_flow.get_at([at.k, e]) else {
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
            self.bound(flow, limits, guess, scale)?;
            self.laws.extend(Equation::tunnel(
                p,
                e,
                position,
                [nlp::linear_form(m, head[a])?, nlp::linear_form(m, head[b])?],
                scaled(flow, scale),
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
                net = net + self.x.tunnel_flow[[at.k, e]] * (sign * capacity);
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
            let Some(net_head) = self.x.unit_head.get_at([at.k, g]) else {
                continue;
            };
            let limits = &p.data.operating.units[g][at.j];
            let domain = p.data.operating.machine_domains[g];
            let flow_scale = u.flow.max.max(1.);
            let head_guess = at.state.as_ref().map_or(middle(u.head), |state| {
                machine_head(p, g, &state.head, &state.unit_flow)
            });
            let head_guess = head_guess.clamp(u.head.min, u.head.max);
            self.bound(net_head, u.head, head_guess, 1.)?;
            if u.head.min < 0. {
                constraint!(m, unit_flow[g] * net_head / flow_scale >= 0.);
            }

            let plant = topology.unit_plants[g];
            let members = &topology.plant_units[plant];
            let plant_flow = members.iter().fold(self.zero, |sum, &g| sum + unit_flow[g]);
            let (a, b) = topology.unit_nodes[g];
            let q = nlp::linear_form(m, unit_flow[g])?;
            let h = scaled(net_head, 1.);
            let mut law = Equation::machine_head(
                u,
                topology.outlets[plant].as_ref(),
                h.clone(),
                [nlp::linear_form(m, head[a])?, nlp::linear_form(m, head[b])?],
                nlp::linear_form(m, plant_flow)?,
                &q,
            );
            self.one_sided_outlet(at, b, members, &mut law);
            self.laws.push(law);

            let machine = self.machines[g].clone();
            let Some(output) = self.x.power.get_at([at.k, g]) else {
                self.laws
                    .extend(Equation::power_limits(machine, q, h, limits, domain));
                continue;
            };
            let scale = u.power.max.max(1.);
            let guess = u.trial_power(self.unit_flow_guess(at, g, u.flow), head_guess);
            let guess = if guess.is_finite() {
                guess
            } else {
                middle(limits.power)
            };
            self.bound(output, limits.power, guess, scale)?;
            let output_form = scaled(output, scale);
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

    /// Slopes of the level behind the machines on both sides of a level `H` at
    /// which the outlet changes, such as the height of a sill:
    /// `N(Q, H) ≈ N(Q, H⁺) + (N′(H⁻) − N′(H⁺)) min(dH, 0)`.
    fn one_sided_outlet(
        &self,
        at: &Instant<'_>,
        node: usize,
        members: &[usize],
        law: &mut Equation,
    ) {
        /// Distance from the level at which the slopes are taken, m.
        const STEP: f64 = 1e-6;
        let (Some(level), Some(state)) = (at.point.one_sided_level(node), &at.state) else {
            return;
        };
        let Some(knot) = level.knot else { return };
        let reservoir = &self.problem.case().system.reservoirs[node];
        let knot = reservoir.level.trial_level(knot);
        let flow: f64 = members.iter().map(|&g| state.unit_flow[g]).sum();
        let is_outlet = |t: &&mut Term| matches!(t.function, PhysicalFunction::OutletLevel(_));
        let Some(outlet) = law.terms.iter_mut().find(is_outlet) else {
            return;
        };
        let slope = |h: f64| outlet.function.gradient([flow, h, 0.])[1];
        let kink = slope(knot - STEP) - slope(knot + STEP);
        let value = |h: f64| outlet.function.value([flow, h, 0.]);
        // Take the slopes of the law just above the knot, with its value here.
        let shift = knot + STEP - state.head[node];
        law.linear.constant -= outlet.weight * (value(knot + STEP) - value(state.head[node]));
        outlet.inputs[1].constant += shift;
        let weight = outlet.weight * kink * (level.slope + level.kink);
        law.terms.push(self.lesser(level.change, weight));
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
            let total = |rows: &[Expr<'m>]| members.iter().fold(self.zero, |v, &g| v + rows[g]);
            let [flow_scale, power_scale] = output_scales(units, members);
            let limit = |total: Expr<'m>, range: Bounds, scale: f64| {
                let range = output_range(range, on);
                constraint!(m, total / scale >= range.min / scale);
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
            let (flow_scale, power_scale) = (u.flow.max.max(1.), u.power.max.max(1.));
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
                let head = |k: usize| scaled(self.x.unit_head[[k, g]], 1.);
                let components = [
                    (HeadLimit::UpperPower, power_scale),
                    (HeadLimit::LowerPower, power_scale),
                    (HeadLimit::Efficiency, 1.),
                    (HeadLimit::Flow, flow_scale),
                ];
                for (component, scale) in (0..4).filter(|&i| required[i]).map(|i| components[i]) {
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
