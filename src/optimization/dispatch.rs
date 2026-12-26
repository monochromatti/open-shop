//! Nonlinear dispatch with the discrete controls fixed.
//!
//! Each object has its own hydraulic time partition (`layout`); operating
//! intervals `j = 0..J` are the input price grid. Water balances, pressure
//! laws and operating equations hold simultaneously. Smooth physical
//! functions enter as [`Equation`]s with exact sparse derivatives; the rest
//! are algebraic rows of the oximo model.
//!
//! ```text
//! Variables (stored scaled; per-object scale = capacity; heads in m)
//!   V[r,t] ∈ [0,1]  storage fraction at node vertices
//!   q[g,j]          discharge, held over j; fixed-speed pumps per step
//!   Q[e,t]          tunnel flow          R[k,t]  outlet withdrawal
//!   α[k,j] ∈ [0,1]  outlet gate opening  F[f]    routed transfer
//!   H[n,t]          junction head        h̄[r,t]  mean reservoir level
//!   h[g,t]          net machine head     P[g,·]  electrical power
//!   T[p,t]          tailwater level      ℓ[r,j]  vertex level (tables)
//!   ρ[k,t] ≥ 0      √(depth) above an orifice or weir crest
//!
//! maximize  Σ price P Δt − startup and shutdown costs + water value
//!           − observation, transition, soft-limit and gate costs
//! subject to
//!   transfer         F = fraction(release)                          (law)
//!   release          routed release ≤ river capacity
//!   water balance    ΔV_r (V[r,t+1] − V[r,t]) / (3600 Δt) = net inflow
//!   storage path     V_min ≤ interior transport-knot storage ≤ V_max
//!   level change     |ℓ_{j+1} − ℓ_j| within limits
//!   junction         Σ incident flows = 0
//!   mean level       h̄ = mean level over the storage path           (law)
//!   outlet           R = α (C − I) | curve(Δh) | table(h, α) | c ρ α | c ρ³,
//!                    ρ² = wet depth
//!   level band       floor ≤ mean level ≤ floor + Δ                 (law)
//!   tunnel           Δh = r Q |Q|                                   (law)
//!   tailwater        T = curve(Σ plant discharge)                   (law)
//!   machine head     h = upstream − T − downstream − k q²           (law)
//!   production       P = conversion(q, h) within power limits       (law)
//!   gross head       operating and startup limits on running units
//! ```
//!
//! Operating points, soft limits, reserves, interlocks and operating
//! restrictions add the rows of their own modules.

mod coordinates;
pub(crate) use coordinates::{DispatchInitial, DispatchVariables};

use super::constitutive::{Equation, Nlp, PhysicalFunction, StorageHeadEquation, Term};
use super::{
    commitment, nlp,
    start::{DiscreteControls, StartingPoint},
};
use crate::operation::equations::OperatingExpressions;
use crate::operation::points::OperatingPoints;
use crate::{
    Bounds, Error, PreparedProblem, ReferenceLevel, RiverLaw, StorageCurve, Unit, UnitMode,
    deadline::Deadline, hydraulics::passage::TunnelLaw, numerics::LinearForm,
    river::TransferEquation,
};
use oximo::{expr::Expr, prelude::*};
use std::sync::Arc;

pub(crate) struct Dispatch {
    pub problem: Nlp,
    pub variables: DispatchVariables,
}

type Var<'m> = Expr<'m, Affine>;
type Rows<'m> = Vec<Vec<Expr<'m>>>;

/// Views into a batch of variables, with one contiguous interval range per object.
fn rows<T: Copy>(lengths: &[usize], mut element: impl FnMut(usize) -> T) -> Vec<Vec<T>> {
    let mut first = 0;
    lengths
        .iter()
        .map(|&n| {
            let row = (first..first + n).map(&mut element).collect();
            first += n;
            row
        })
        .collect()
}

/// Decision variables, each on its object's hydraulic partition.
struct Variables<'m> {
    /// `V[r][t]` at every node vertex.
    storage: Vec<Vec<Var<'m>>>,
    /// `q[g][t]` on the unit-flow partition; held cells share a variable.
    flow: Vec<Vec<Var<'m>>>,
    tunnel: Vec<Vec<Var<'m>>>,
    junction_head: Vec<Vec<Var<'m>>>,
    withdrawal: Vec<Vec<Var<'m>>>,
    opening: Vec<Vec<Var<'m>>>,
    /// Open position of a continuous tunnel gate, per control interval, when
    /// the selected state is the continuous open range.
    gate: Vec<Vec<Option<Var<'m>>>>,
    /// Mean level of reservoirs with a curved storage table, by `curve_index`.
    mean_level: Vec<Vec<Var<'m>>>,
    /// Net head of running units on the plant partition.
    unit_head: Vec<Vec<Option<Var<'m>>>>,
    /// Electrical power of running units: per operating interval when
    /// `mean_power[g]`, otherwise on the plant partition.
    power: Vec<Vec<Option<Var<'m>>>>,
    /// Tailwater level of each plant in `curved_plants`.
    tailwater: Vec<Vec<Var<'m>>>,
    /// Vertex level of each reservoir in `level_reservoirs`.
    vertex_level: IndexedVar<'m, (usize, usize)>,

    curve_index: Vec<Option<usize>>,
    curves: Vec<Arc<StorageCurve>>,
    mean_power: Vec<bool>,
    level_reservoirs: Vec<usize>,
    curved_plants: Vec<usize>,
}

/// Flow scales in m³/s: shared by transfers, per object otherwise.
struct Scales {
    flow: f64,
    unit: Vec<f64>,
    tunnel: Vec<f64>,
    river: Vec<f64>,
}

/// Shared inputs of every constraint family and the collected physical laws.
struct Formulation<'a, 'm> {
    m: &'m Model,
    problem: &'a PreparedProblem<'a>,
    controls: &'a DiscreteControls,
    start: Option<&'a DispatchInitial>,
    deadline: Deadline<'a>,
    zero: Expr<'m>,
    scale: Scales,
    x: Variables<'m>,
    laws: Vec<Equation>,
    nc: usize,
}

pub(crate) fn build_dispatch(
    problem: &PreparedProblem<'_>,
    controls: &DiscreteControls,
    start: Option<&StartingPoint>,
    points: &OperatingPoints,
    deadline: Deadline,
) -> Result<Dispatch, Error> {
    assemble(problem, controls, start, points, deadline, None)
}

/// Optional fixed perturbations in m³/s expose the inflow Jacobian on every
/// hydraulic substep without changing the production dispatch model.
pub(crate) fn assemble(
    problem: &PreparedProblem<'_>,
    controls: &DiscreteControls,
    start: Option<&StartingPoint>,
    points: &OperatingPoints,
    deadline: Deadline,
    parameters: Option<&mut Vec<Vec<usize>>>,
) -> Result<Dispatch, Error> {
    deadline.check()?;
    let initial = start
        .map(|p| DispatchInitial::new(problem, p))
        .transpose()?;
    let case = problem.case();
    let s = &case.system;
    let m = Model::new("hydropower dispatch");
    let x = Variables::declare(problem, &m, &controls.unit_on);
    let mut f = Formulation {
        m: &m,
        problem,
        controls,
        start: initial.as_ref(),
        deadline,
        zero: Expr::constant(x.storage[0][0].arena(), 0.0).into(),
        scale: Scales {
            flow: commitment::flow_scale(s),
            unit: s.units.iter().map(|u| u.flow.max.max(1.)).collect(),
            tunnel: s.tunnels.iter().map(|e| e.capacity.max(1.)).collect(),
            river: s.rivers.iter().map(|r| r.capacity.max(1.)).collect(),
        },
        x,
        laws: Vec::new(),
        nc: case.prices.len(),
    };
    let zero = f.zero;

    let mut columns = f.primary_columns()?;
    let (transfer, reference_columns) = f.transfers(&mut columns)?;
    problem.observations.constrain(&m, &columns, zero);
    let river_transition_cost = f.river_states(&columns);
    f.release_capacity(&columns)?;
    let inflow = parameters.map(|indices| {
        let nr = s.reservoirs.len();
        let nc = case.prices.len();
        variable!(m, 0.0 <= extra[r in 0..nr,j in 0..nc] <= 0.0);
        let vars = rows(&vec![nc; nr], |k| extra[[k / nc, k % nc]]);
        *indices = vars
            .iter()
            .map(|row| row.iter().copied().map(var_index).collect())
            .collect();
        vars
    });
    let storage_paths = f.water_balance(&columns, inflow.as_deref())?;
    let vertex_levels = f.vertex_levels()?;
    f.junction_balance()?;
    let head = f.mean_heads(&storage_paths)?;
    f.outlet_laws(&head)?;
    f.level_bands(&storage_paths)?;
    f.tunnel_laws(&head)?;
    let tailwater = f.tailwater(&head)?;
    let (mut units, mut revenue) = f.units(&head, &tailwater)?;
    units.plant_on = f.plant_states();
    problem
        .data
        .interlocks
        .constrain(&m, &units.on, &f.gate_states(), zero, f.nc);
    let volumes = f.volumes();
    points.constrain(
        problem,
        &m,
        &volumes,
        &columns,
        &units.flow,
        &tailwater,
        controls,
        &f.gate_positions(),
        f.start,
        &mut f.laws,
    )?;
    let layout = &problem.layout;
    let operating_power = f.operating_means(&units.power)?;
    let operating_flow = f.operating_means(&units.flow)?;
    let vertex_volumes = (0..s.reservoirs.len())
        .map(|r| {
            let vertices = &layout.node(r).vertices;
            vertices.iter().map(|&k| volumes[r][k]).collect()
        })
        .collect::<Vec<_>>();
    revenue = revenue
        - problem.data.soft_limits.constrain(
            &m,
            &vertex_volumes,
            &vertex_levels,
            &operating_power,
            &operating_flow,
            &problem.observations.observed(&columns, zero),
            zero,
        )?;
    let reserve_capacity = if problem.data.reserves.groups.is_empty() {
        None
    } else {
        let (reserve, value) = f.reserves(&units, &head)?;
        revenue = revenue + value;
        Some(reserve)
    };
    let units = OperatingExpressions {
        power: operating_power,
        flow: operating_flow,
        ..units
    };
    crate::operation::equations::constrain(
        &m,
        case,
        &problem.data.topology,
        &problem.data.operating,
        &units,
    );
    revenue = revenue + nlp::linear_expression(&problem.water_value, &columns, zero);
    if problem.data.terminal.has_envelopes() {
        revenue = revenue
            + problem.data.terminal.income(
                &m,
                zero,
                |r| *volumes[r].last().unwrap() - s.reservoirs[r].initial_storage,
                |r| {
                    f.start.map_or(0., |p| {
                        *p.storage[r].last().unwrap() - s.reservoirs[r].initial_storage
                    })
                },
            )?;
    }
    revenue = revenue
        - problem.observations.cost(
            &m,
            &columns,
            zero,
            f.start.map(|_| reference_columns.as_slice()),
        )?;
    revenue = revenue - river_transition_cost;
    revenue = revenue - f.gate_adjustment_cost()?;
    objective!(m, Max, revenue);
    f.finish(transfer, reserve_capacity)
}

impl<'m> Variables<'m> {
    fn declare(problem: &PreparedProblem<'_>, m: &'m Model, commitment: &[Vec<bool>]) -> Self {
        let (layout, topology) = (&problem.layout, &problem.data.topology);
        let operating = &problem.data.operating;
        let s = &problem.case().system;
        let (nr, nu, nc) = (
            s.reservoirs.len(),
            s.units.len(),
            problem.case().prices.len(),
        );
        let routing = &problem.routing;
        let nv: Vec<_> = (0..nr).map(|r| layout.node(r).grid.len()).collect();
        variable!(m,0.0 <= vv[k in 0..nv.iter().sum::<usize>()] <= 1.0);
        let storage = rows(&nv, |k| vv[[k]]);
        let adjustable: Vec<_> = (0..nu)
            .filter(|&g| s.units[g].pump_characteristic.is_none())
            .collect();
        let pumps: Vec<_> = (0..nu)
            .filter(|&g| s.units[g].pump_characteristic.is_some())
            .collect();
        variable!(m,qc[g in 0..adjustable.len(),j in 0..nc] >= 0.0);
        let np: Vec<_> = pumps
            .iter()
            .map(|&g| layout.unit_flow(g).dt.len())
            .collect();
        variable!(m,qp_flat[k in 0..np.iter().sum::<usize>()] >= 0.0);
        let qp = rows(&np, |k| qp_flat[[k]]);
        // Adjustable discharges are controls; repeated hydraulic cells refer to
        // the same variable. Fixed-speed pump flows follow the pressure equation.
        let flow = (0..nu)
            .map(|g| {
                if let Some(i) = adjustable.iter().position(|&i| i == g) {
                    let intervals = &layout.unit_flow(g).interval;
                    intervals.iter().map(|&j| qc[[i, j]]).collect()
                } else {
                    qp[pumps.iter().position(|&i| i == g).unwrap()].clone()
                }
            })
            .collect();
        let nqt: Vec<_> = (0..s.tunnels.len())
            .map(|e| layout.tunnel(e).dt.len())
            .collect();
        variable!(m,qt_flat[k in 0..nqt.iter().sum::<usize>()]);
        let nhj: Vec<_> = (0..s.junctions.len())
            .map(|j| layout.node(nr + j).dt.len())
            .collect();
        variable!(m,hj_flat[k in 0..nhj.iter().sum::<usize>()]);
        let nqr: Vec<_> = routing
            .outlets
            .iter()
            .map(|&e| layout.outlet(e).unwrap().dt.len())
            .collect();
        variable!(m,qr_flat[k in 0..nqr.iter().sum::<usize>()]);
        variable!(m,0.<=gc[e in 0..routing.outlets.len(),j in 0..nc]<=1.);
        let opening = routing
            .outlets
            .iter()
            .enumerate()
            .map(|(k, &e)| {
                let intervals = &layout.outlet(e).unwrap().interval;
                intervals.iter().map(|&j| gc[[k, j]]).collect()
            })
            .collect();

        // A straight storage curve or a constant level needs no mean-level unknown.
        let mut curves = Vec::new();
        let curve_index: Vec<_> = s
            .reservoirs
            .iter()
            .map(|r| {
                let straight = matches!(r.level, StorageCurve::Polynomial { curvature: 0., .. });
                let constant =
                    r.level.trial_level(r.storage.min) == r.level.trial_level(r.storage.max);
                (!straight && !constant).then(|| {
                    curves.push(Arc::new(r.level.clone()));
                    curves.len() - 1
                })
            })
            .collect();
        let nhm: Vec<_> = curve_index
            .iter()
            .enumerate()
            .filter_map(|(r, k)| k.map(|_| layout.node(r).dt.len()))
            .collect();
        variable!(m,hm_flat[k in 0..nhm.iter().sum::<usize>()]);

        // Running units on the plant partition get a net head.
        let plant_mesh = |g: usize| layout.plant(topology.unit_plants[g]);
        let mut nht = 0;
        let ht_idx: Vec<Vec<Option<usize>>> = (0..nu)
            .map(|g| {
                let mesh = plant_mesh(g);
                mesh.interval
                    .iter()
                    .map(|&j| commitment[g][j].then(|| post_increment(&mut nht)))
                    .collect()
            })
            .collect();
        variable!(m,ht_flat[k in 0..nht]);
        // Electrical power is needed at the operating resolution, except
        // for local reserve activation or an implicit electrical conversion.
        // Sum the shaft work directly into one mean-power equation per interval.
        let mean_power: Vec<_> = s
            .units
            .iter()
            .enumerate()
            .map(|(g, u)| {
                plant_mesh(g).dt.len() > nc
                    && problem.data.reserves.groups.is_empty()
                    && u.mode == UnitMode::Generate
                    && u.generator_efficiency_curve.is_none()
            })
            .collect();
        let mut n_power_on = 0;
        let pt_idx: Vec<Vec<Option<usize>>> = (0..nu)
            .map(|g| {
                let intervals: Vec<usize> = if mean_power[g] {
                    (0..nc).collect()
                } else {
                    plant_mesh(g).interval.clone()
                };
                intervals
                    .iter()
                    .map(|&j| commitment[g][j].then(|| post_increment(&mut n_power_on)))
                    .collect()
            })
            .collect();
        variable!(m,pt_flat[k in 0..n_power_on]);
        let curved_plants: Vec<_> = (0..s.plants.len())
            .filter(|&p| problem.data.topology.tailwater[p].is_some())
            .collect();
        let nhw: Vec<_> = curved_plants
            .iter()
            .map(|&p| layout.plant(p).dt.len())
            .collect();
        variable!(m,hw_flat[k in 0..nhw.iter().sum::<usize>()]);
        // Tabulated levels at vertices, where level changes or soft limits need them.
        let level_reservoirs: Vec<_> = (0..nr)
            .filter(|&r| {
                matches!(s.reservoirs[r].level, StorageCurve::Table(_))
                    && (problem.data.soft_limits.needs_level(r)
                        || limits_level_change(operating, r))
            })
            .collect();
        variable!(m,hv[k in 0..level_reservoirs.len(),t in 0..nc+1]);
        let select = |index: &Vec<Vec<Option<usize>>>, family: &IndexedVar<'m, usize>| {
            index
                .iter()
                .map(|row| row.iter().map(|i| i.map(|k| family[[k]])).collect())
                .collect()
        };
        Self {
            storage,
            flow,
            tunnel: rows(&nqt, |k| qt_flat[[k]]),
            junction_head: rows(&nhj, |k| hj_flat[[k]]),
            withdrawal: rows(&nqr, |k| qr_flat[[k]]),
            opening,
            gate: vec![],
            mean_level: rows(&nhm, |k| hm_flat[[k]]),
            unit_head: select(&ht_idx, &ht_flat),
            power: select(&pt_idx, &pt_flat),
            tailwater: rows(&nhw, |k| hw_flat[[k]]),
            vertex_level: hv,
            curve_index,
            curves,
            mean_power,
            level_reservoirs,
            curved_plants,
        }
    }
}

impl<'a, 'm> Formulation<'a, 'm> {
    /// Discharge of unit `g` in the flow cell containing `time`.
    fn unit_flow_at(&self, g: usize, time: f64) -> Var<'m> {
        self.x.flow[g][self.problem.layout.unit_flow(g).cell_at(time)]
    }

    /// Routing columns `x` in m³/s: unit flows, tunnel flows, outlet
    /// withdrawals. Signed outlets get their capacity as bounds; a
    /// nonnegative gate and rating already bound the others.
    fn primary_columns(&self) -> Result<Vec<Expr<'m>>, Error> {
        let (m, problem, scale) = (self.m, self.problem, &self.scale);
        let (s, operating) = (&problem.case().system, &problem.data.operating);
        let mut columns = Vec::new();
        for (g, row) in self.x.flow.iter().enumerate() {
            for &q in row {
                columns.push(Expr::from(q * scale.unit[g]));
            }
        }
        for (e, row) in self.x.tunnel.iter().enumerate() {
            for &flow in row {
                columns.push((flow * scale.tunnel[e]).into());
            }
        }
        for (k, &e) in problem.routing.outlets.iter().enumerate() {
            self.deadline.check()?;
            let mesh = problem.layout.outlet(e).unwrap();
            for (t, &withdrawal) in self.x.withdrawal[k].iter().enumerate() {
                let capacity = operating.river_capacity[e][mesh.interval[t]] / scale.river[e];
                let lower = if s.rivers[e].law.is_delta() {
                    -capacity
                } else {
                    0.
                };
                if s.rivers[e].law.is_delta() {
                    m.set_bounds(withdrawal, lower, capacity)?;
                }
                // Total-release bounds below impose capacity. Repeating these
                // as withdrawal bounds makes closed outlets degenerate.
                let guess = self
                    .start
                    .map_or(0., |p| p.river_withdrawal[e][t] / scale.river[e]);
                m.set_initial(withdrawal, guess.clamp(lower, capacity))?;
                columns.push(Expr::from(withdrawal * scale.river[e]));
            }
        }
        Ok(columns)
    }

    /// Routed transfer `F = fraction(release)`. Returns the transfer
    /// variables and the reference value of every column.
    fn transfers(
        &mut self,
        columns: &mut Vec<Expr<'m>>,
    ) -> Result<(IndexedVar<'m, usize>, Vec<f64>), Error> {
        let (m, zero, flow_scale) = (self.m, self.zero, self.scale.flow);
        let routing = &self.problem.routing;
        variable!(m,rf[k in 0..routing.transfers.len()]);
        let mut reference = self.start.map_or(vec![0.; routing.primary_columns], |p| {
            routing.primary_column_values(&p.flow, &p.tunnel_flow, &p.river_withdrawal)
        });
        for (k, equation) in routing.transfers.iter().enumerate() {
            self.deadline.check()?;
            let release = |columns: &[Expr<'m>], flow| nlp::linear_expression(flow, columns, zero);
            match equation {
                TransferEquation::Linear { flow } => {
                    let value = flow.value(&reference);
                    reference.push(value);
                    m.set_initial(rf[[k]], value / flow_scale)?;
                    let input = release(columns, flow);
                    constraint!(m, rf[[k]] - input / flow_scale == 0.);
                }
                TransferEquation::Fraction { flow, fraction, .. } => {
                    let value = fraction.data(flow.value(&reference)).value;
                    reference.push(value);
                    m.set_initial(rf[[k]], value / flow_scale)?;
                    let input = release(columns, flow);
                    self.laws.push(Equation {
                        linear: LinearForm::variable(var_index(rf[[k]]), -flow_scale),
                        terms: vec![unary(
                            PhysicalFunction::Transfer(fraction.clone()),
                            nlp::linear_form(m, input)?,
                            1.,
                        )],
                        bounds: Bounds::new(0., 0.),
                    });
                }
            }
            columns.push((rf[[k]] * flow_scale).into());
        }
        Ok((rf, reference))
    }

    /// River operating states are fixed; return their transition cost.
    fn river_states(&self, columns: &[Expr<'m>]) -> Expr<'m> {
        let (zero, observations) = (self.zero, &self.problem.observations);
        let indicator = |on: bool| zero + if on { 1. } else { 0. };
        let river_on: Rows<'m> = self
            .controls
            .river_on
            .iter()
            .map(|row| row.iter().map(|&on| indicator(on)).collect())
            .collect();
        let river_starts: Rows<'m> = self
            .controls
            .river_on
            .iter()
            .enumerate()
            .map(|(k, row)| {
                row.iter()
                    .enumerate()
                    .map(|(t, &on)| {
                        let prior = if t == 0 {
                            observations.domains[k].initial_on
                        } else {
                            row[t - 1]
                        };
                        indicator(on && !prior)
                    })
                    .collect()
            })
            .collect();
        observations.constrain_states(self.m, columns, &river_on, &river_starts, zero)
    }

    /// Every routed release within the river capacity of its interval.
    fn release_capacity(&self, columns: &[Expr<'m>]) -> Result<(), Error> {
        let (m, flow_scale) = (self.m, self.scale.flow);
        let (case, operating) = (self.problem.case(), &self.problem.data.operating);
        for (i, series) in self.problem.routing.releases.iter().enumerate() {
            self.deadline.check()?;
            for (k, rate) in series.rates.iter().enumerate() {
                let period = case
                    .grid
                    .partition_point(|time| *time <= series.grid[k])
                    .saturating_sub(1)
                    .min(self.nc - 1);
                let release = nlp::linear_expression(rate, columns, self.zero);
                constraint!(
                    m,
                    release / flow_scale <= operating.river_capacity[i][period] / flow_scale
                );
            }
        }
        Ok(())
    }

    /// Storage bounds and guesses, volume-change limits, the water balance
    /// on each hydraulic step and storage bounds at interior transport knots.
    /// Returns each step's storage path `(fraction, volume in m³)`.
    fn water_balance(
        &self,
        columns: &[Expr<'m>],
        inflow: Option<&[Vec<Var<'m>>]>,
    ) -> Result<Vec<Vec<StoragePath<'m>>>, Error> {
        let (m, zero, scale, problem) = (self.m, self.zero, &self.scale, self.problem);
        let (s, routing, operating) = (
            &problem.case().system,
            &problem.routing,
            &problem.data.operating,
        );
        let (layout, topology) = (&problem.layout, &problem.data.topology);
        let v = &self.x.storage;
        let mut storage_paths = vec![Vec::new(); s.reservoirs.len()];
        for (r, reservoir) in s.reservoirs.iter().enumerate() {
            self.deadline.check()?;
            let mesh = layout.node(r);
            let limits = &operating.reservoirs[r];
            let base = reservoir.storage.min;
            let range = reservoir.storage.max - base;
            if range <= 0. {
                return Err(Error::Input(format!(
                    "{}: positive storage range required",
                    reservoir.name
                )));
            }
            for (t, &volume) in v[r].iter().enumerate() {
                let bounds = match mesh.vertices.binary_search(&t) {
                    Ok(j) => limits.storage[j],
                    Err(_) => limits.interval_storage[mesh.interval[t]],
                };
                m.set_bounds(
                    volume,
                    (bounds.min - base) / range,
                    (bounds.max - base) / range,
                )?;
            }
            let initial = (reservoir.initial_storage - base) / range;
            m.fix(v[r][0], initial)?;
            for (t, &volume) in v[r].iter().enumerate() {
                let guess = self
                    .start
                    .map_or(initial, |p| (p.storage[r][t] - base) / range);
                m.set_initial(volume, guess)?;
            }
            for j in 0..self.nc {
                let change = (v[r][mesh.vertices[j + 1]] - v[r][mesh.vertices[j]]) * range;
                if let Some(up) = limits.volume_change[j].up {
                    constraint!(m, change <= up);
                }
                if let Some(down) = limits.volume_change[j].down {
                    constraint!(m, -change <= down);
                }
            }
            storage_paths[r].reserve(mesh.dt.len());
            for t in 0..mesh.dt.len() {
                let mut local_net = zero + limits.inflow[mesh.interval[t]];
                if let Some(extra) = inflow {
                    local_net = local_net + extra[r][mesh.interval[t]];
                }
                for &(g, sign) in &topology.incidence[r] {
                    local_net =
                        local_net + self.unit_flow_at(g, mesh.grid[t]) * (sign * scale.unit[g]);
                }
                for &(e, sign) in &topology.tunnel_incidence[r] {
                    local_net = local_net + self.x.tunnel[e][t] * (sign * scale.tunnel[e]);
                }
                let net =
                    local_net + nlp::linear_expression(&routing.reservoir_net[r][t], columns, zero);
                let rate = (v[r][t + 1] - v[r][t]) * (range / (3600. * mesh.dt[t]));
                constraint!(
                    m,
                    name = format!("water_balance[{r},{t}]"),
                    rate - net == 0.0
                );

                // All local rates are constant within this hydraulic cell.
                // Only the cumulative arrival relative to its mean changes
                // the storage path between the two endpoint states.
                let shape = &routing.storage_shape[r][t];
                let mut path = Vec::with_capacity(shape.len());
                let bounds = limits.interval_storage[mesh.interval[t]];
                for (j, (fraction, correction)) in shape.iter().enumerate() {
                    let volume = if j == 0 {
                        v[r][t].into()
                    } else if j + 1 == shape.len() {
                        v[r][t + 1].into()
                    } else {
                        let volume = v[r][t] * (1. - fraction)
                            + v[r][t + 1] * *fraction
                            + nlp::linear_expression(correction, columns, zero) / range;
                        constraint!(m, volume >= (bounds.min - base) / range);
                        constraint!(m, volume <= (bounds.max - base) / range);
                        volume
                    };
                    path.push((*fraction, volume * range + base));
                }
                storage_paths[r].push(path);
            }
        }
        Ok(storage_paths)
    }

    /// Reservoir level at operating vertices, where level-change limits or
    /// soft limits need it, and the level-change rows. Levels in metres.
    fn vertex_levels(&mut self) -> Result<Rows<'m>, Error> {
        let (m, zero, problem) = (self.m, self.zero, self.problem);
        let s = &problem.case().system;
        let operating = &problem.data.operating;
        let mut vertex_levels = vec![vec![zero; self.nc + 1]; s.reservoirs.len()];
        for (r, reservoir) in s.reservoirs.iter().enumerate() {
            self.deadline.check()?;
            if !limits_level_change(operating, r) && !problem.data.soft_limits.needs_level(r) {
                continue;
            }
            let vertices = &problem.layout.node(r).vertices;
            let range = reservoir.storage.max - reservoir.storage.min;
            let mut levels: Vec<Expr<'m>> = Vec::new();
            for (j, &vertex) in vertices.iter().enumerate().take(self.nc + 1) {
                let storage = self.x.storage[r][vertex];
                let volume: Expr<'m> = (storage * range + reservoir.storage.min).into();
                let level = match &reservoir.level {
                    StorageCurve::Polynomial {
                        reference_volume,
                        elevation,
                        slope,
                        curvature,
                    } => crate::hydraulics::physics::polynomial_mean_level(
                        *reference_volume,
                        *elevation,
                        *slope,
                        *curvature,
                        volume,
                        volume,
                    ),
                    StorageCurve::Table(c) => {
                        let k = self
                            .x
                            .level_reservoirs
                            .iter()
                            .position(|&i| i == r)
                            .unwrap();
                        let level = self.x.vertex_level[[k, j]];
                        let end = |v| reservoir.level.trial_level(v);
                        let storage_range = reservoir.storage;
                        m.set_bounds(level, end(storage_range.min), end(storage_range.max))?;
                        m.set_initial(
                            level,
                            reservoir.level.trial_level(reservoir.initial_storage),
                        )?;
                        self.laws.push(Equation {
                            linear: LinearForm::variable(var_index(level), -1.),
                            terms: vec![unary(
                                PhysicalFunction::Table(Arc::new(c.clone())),
                                LinearForm {
                                    constant: reservoir.storage.min,
                                    coefficients: [(var_index(storage), range)].into(),
                                },
                                1.,
                            )],
                            bounds: Bounds::new(0., 0.),
                        });
                        level.into()
                    }
                };
                levels.push(level);
            }
            vertex_levels[r].clone_from(&levels);
            for j in 0..self.nc {
                let change = levels[j + 1] - levels[j];
                if let Some(up) = operating.reservoirs[r].level_change[j].up {
                    constraint!(m, change <= up);
                }
                if let Some(down) = operating.reservoirs[r].level_change[j].down {
                    constraint!(m, -change <= down);
                }
            }
        }
        Ok(vertex_levels)
    }

    /// Junctions store no water: incident unit and tunnel flows sum to zero.
    fn junction_balance(&self) -> Result<(), Error> {
        let (m, zero, scale, problem) = (self.m, self.zero, &self.scale, self.problem);
        let s = &problem.case().system;
        let topology = &problem.data.topology;
        let nr = s.reservoirs.len();
        for (j, junction) in s.junctions.iter().enumerate() {
            let node = nr + j;
            let mesh = problem.layout.node(node);
            for t in 0..mesh.dt.len() {
                let head = self.x.junction_head[j][t];
                m.set_bounds(head, junction.head.min, junction.head.max)?;
                let guess = self
                    .start
                    .map_or((junction.head.min + junction.head.max) / 2., |p| {
                        p.head[node][t]
                    });
                m.set_initial(head, guess.clamp(junction.head.min, junction.head.max))?;
                let mut net = zero;
                for &(g, sign) in &topology.incidence[node] {
                    net = net + self.unit_flow_at(g, mesh.grid[t]) * (sign * scale.unit[g]);
                }
                for &(e, sign) in &topology.tunnel_incidence[node] {
                    net = net + self.x.tunnel[e][t] * (sign * scale.tunnel[e]);
                }
                constraint!(
                    m,
                    name = format!("junction_balance[{j},{t}]"),
                    net / self.scale.flow == 0.
                );
            }
        }
        Ok(())
    }

    /// Head of every node on its own partition, in metres: the mean
    /// reservoir level over each step's storage path, the junction head and
    /// the fixed boundary head.
    fn mean_heads(&mut self, storage_paths: &[Vec<StoragePath<'m>>]) -> Result<Rows<'m>, Error> {
        let (m, zero, problem) = (self.m, self.zero, self.problem);
        let s = &problem.case().system;
        let layout = &problem.layout;
        let mut head = Vec::new();
        for (r, reservoir) in s.reservoirs.iter().enumerate() {
            self.deadline.check()?;
            let c = &reservoir.level;
            let (lo, hi) = (
                c.trial_level(reservoir.storage.min),
                c.trial_level(reservoir.storage.max),
            );
            let mut values: Vec<Expr<'m>> = Vec::new();
            for (t, vertices) in storage_paths[r].iter().enumerate() {
                let rule = &problem.routing.head_rules[r][t];
                let level = if let StorageCurve::Polynomial {
                    reference_volume,
                    elevation,
                    slope,
                    curvature: 0.,
                } = c
                {
                    let mean = rule.terms(vertices).fold(zero, |value, (a, b, weight)| {
                        value + (vertices[a].1 + vertices[b].1) * (weight * 0.5)
                    });
                    zero + *elevation + (mean - *reference_volume) * *slope
                } else if let Some(k) = self.x.curve_index[r] {
                    let level = self.x.mean_level[k][t];
                    m.set_bounds(level, lo, hi)?;
                    let (before, after) = self.start.map_or(
                        (reservoir.initial_storage, reservoir.initial_storage),
                        |p| (p.storage[r][t], p.storage[r][t + 1]),
                    );
                    let guess = self
                        .start
                        .map_or(c.trial_mean_level(before, after), |p| p.head[r][t]);
                    m.set_initial(level, guess.clamp(lo, hi))?;
                    let path = {
                        let arena = m.arena();
                        vertices
                            .iter()
                            .map(|(fraction, volume)| {
                                let linear = oximo::expr::extract_linear(&arena, volume.id())
                                    .ok_or_else(|| {
                                        Error::Model("storage path must be affine".into())
                                    })?;
                                Ok((
                                    *fraction,
                                    LinearForm {
                                        constant: linear.constant,
                                        coefficients: linear
                                            .coeffs
                                            .iter()
                                            .map(|(v, c)| (v.index(), *c))
                                            .collect(),
                                    },
                                ))
                            })
                            .collect::<Result<Vec<_>, Error>>()?
                    };
                    self.laws.push(
                        StorageHeadEquation {
                            curve: self.x.curves[k].clone(),
                            vertices: path,
                            rule: rule.clone(),
                            head: var_index(level),
                        }
                        .into(),
                    );
                    Expr::from(level)
                } else {
                    // A nondecreasing curve with equal endpoint levels is constant
                    // throughout the allowed storage range; no unknown head is needed.
                    zero + lo
                };
                values.push(level);
            }
            head.push(values);
        }
        head.extend(
            self.x
                .junction_head
                .iter()
                .map(|row| row.iter().map(|&h| Expr::from(h)).collect()),
        );
        let first_boundary = s.reservoirs.len() + s.junctions.len();
        head.extend(
            s.boundaries
                .iter()
                .enumerate()
                .map(|(i, b)| vec![zero + b.head; layout.node(first_boundary + i).dt.len()]),
        );
        Ok(head)
    }

    /// Outlet withdrawal laws on the outlet partition. Orifices and weirs use
    /// a square-root lift `ρ² = wet depth` so wet derivatives stay finite.
    fn outlet_laws(&mut self, head: &Rows<'m>) -> Result<(), Error> {
        let (m, problem) = (self.m, self.problem);
        let (s, routing, operating) = (
            &problem.case().system,
            &problem.routing,
            &problem.data.operating,
        );
        let layout = &problem.layout;
        let head_at = |node: usize, time: f64| head[node][layout.node(node).cell_at(time)];
        let nroot: Vec<_> = routing
            .outlets
            .iter()
            .map(|&e| {
                if matches!(
                    s.rivers[e].law,
                    RiverLaw::Orifice { .. } | RiverLaw::Weir { .. }
                ) {
                    layout.outlet(e).unwrap().dt.len()
                } else {
                    0
                }
            })
            .collect();
        variable!(m,root_flat[k in 0..nroot.iter().sum::<usize>()]>=0.);
        let root = rows(&nroot, |k| root_flat[[k]]);
        let reservoir = |name: &str| s.reservoirs.iter().position(|r| r.name == name).unwrap();
        for (k, &e) in routing.outlets.iter().enumerate() {
            self.deadline.check()?;
            let river = &s.rivers[e];
            let mesh = layout.outlet(e).unwrap();
            let source = reservoir(&river.source);
            for t in 0..mesh.dt.len() {
                let j = mesh.interval[t];
                let (opening, q) = (self.x.opening[k][t], self.x.withdrawal[k][t]);
                let gate = operating.river_gate[e][j];
                m.set_bounds(opening, gate.min, gate.max)?;
                let guess = self
                    .start
                    .map_or((gate.min + gate.max) / 2., |p| p.river_opening[e][t]);
                m.set_initial(opening, guess.clamp(gate.min, gate.max))?;
                let h = head_at(source, mesh.grid[t]);
                let withdrawal = q * self.scale.river[e];
                let outflow_law = |function, inputs| Equation {
                    linear: LinearForm::variable(var_index(q), -self.scale.river[e]),
                    terms: vec![Term {
                        function,
                        inputs,
                        weight: 1.,
                    }],
                    bounds: Bounds::new(0., 0.),
                };
                match &river.law {
                    RiverLaw::Controlled => {
                        let net = operating.river_capacity[e][j] - operating.river_inflow[e][j];
                        constraint!(m, withdrawal - opening * net == 0.);
                    }
                    RiverLaw::Delta { curve, reference } => {
                        let downstream = head_at(reservoir(&river.target), mesh.grid[t]);
                        let level = match reference {
                            ReferenceLevel::Upstream => h,
                            ReferenceLevel::Downstream => downstream,
                        };
                        self.laws.push(outflow_law(
                            PhysicalFunction::LevelFlow(Arc::new(curve.clone())),
                            [
                                nlp::linear_form(m, h - downstream)?,
                                nlp::linear_form(m, level)?,
                                Default::default(),
                            ],
                        ));
                        m.fix(opening, 0.)?;
                    }
                    RiverLaw::GatedLevel { rating } => {
                        self.laws.push(outflow_law(
                            PhysicalFunction::LevelFlow(Arc::new(rating.columns().clone())),
                            [
                                nlp::linear_form(m, h)?,
                                nlp::linear_form(m, opening.into())?,
                                Default::default(),
                            ],
                        ));
                    }
                    RiverLaw::Level { curve } => {
                        // The rating is nonnegative and nondecreasing. If the
                        // highest feasible level is still dry, the slope above
                        // the crest would predict negative spill as head falls.
                        let highest = problem.node_head_bounds(source, j).max;
                        if curve
                            .coordinates()
                            .iter()
                            .zip(curve.values())
                            .any(|(&level, &rate)| level >= highest && rate == 0.)
                        {
                            m.fix(q, 0.)?;
                            continue;
                        }
                        self.laws.push(outflow_law(
                            PhysicalFunction::OutletTable(Arc::new(curve.clone())),
                            [
                                nlp::linear_form(m, h)?,
                                nlp::linear_form(m, opening.into())?,
                                Default::default(),
                            ],
                        ));
                    }
                    RiverLaw::Orifice {
                        coefficient,
                        crest,
                        allow_dry,
                    }
                    | RiverLaw::Weir {
                        coefficient,
                        crest,
                        allow_dry,
                    } => {
                        let root = root[k][t];
                        let level = &s.reservoirs[source];
                        let depth_root =
                            |volume| (level.level.trial_level(volume) - crest).max(0.).sqrt();
                        let lo = depth_root(level.storage.min);
                        let hi = depth_root(level.storage.max);
                        m.set_bounds(root, lo, hi)?;
                        let guess = self.start.map_or((lo + hi) / 2., |p| {
                            (p.head[source][t] - crest).max(0.).sqrt()
                        });
                        m.set_initial(root, guess.clamp(lo, hi))?;
                        let depth = h - *crest;
                        let wet_depth = if *allow_dry {
                            (depth + depth.abs()) * 0.5
                        } else {
                            depth
                        };
                        if lo < hi {
                            constraint!(m, root.square() - wet_depth == 0.);
                        }
                        let discharge: Expr<'m> = if matches!(river.law, RiverLaw::Weir { .. }) {
                            ((root * root * root) * *coefficient).into()
                        } else {
                            (root * opening * *coefficient).into()
                        };
                        constraint!(m, withdrawal - discharge == 0.);
                    }
                }
            }
        }
        Ok(())
    }

    /// Level-band windows: every sampled mean level lies within
    /// `max_change` above a common floor, in metres.
    fn level_bands(&mut self, storage_paths: &[Vec<StoragePath<'m>>]) -> Result<(), Error> {
        let m = self.m;
        let s = &self.problem.case().system;
        let bands = &self.problem.level_windows.bands;
        variable!(m,band_floor[k in 0..bands.len()]);
        for (k, band) in bands.iter().enumerate() {
            let i = band.reservoir;
            let r = &s.reservoirs[i];
            let floor = band_floor[[k]];
            m.set_bounds(floor, band.floor.min, band.floor.max)?;
            let guess = r.level.trial_level(r.initial_storage);
            m.set_initial(floor, guess.clamp(band.floor.min, band.floor.max))?;
            let curve = Arc::new(r.level.clone());
            for point in &band.points {
                let (t, fraction) = (point.interval, point.fraction);
                let path = &storage_paths[i][t];
                let j = path
                    .partition_point(|v| v.0 <= fraction)
                    .saturating_sub(1)
                    .min(path.len() - 2);
                let w = (fraction - path[j].0) / (path[j + 1].0 - path[j].0);
                let volume = path[j].1 * (1. - w) + path[j + 1].1 * w;
                let input = nlp::linear_form(m, volume)?;
                self.laws.push(Equation {
                    linear: LinearForm::variable(var_index(floor), -1.),
                    terms: vec![Term {
                        function: PhysicalFunction::StorageMean(curve.clone()),
                        inputs: [input.clone(), input, Default::default()],
                        weight: 1.,
                    }],
                    bounds: Bounds::new(0., band.max_change),
                });
            }
        }
        Ok(())
    }

    /// Tunnel flow bounds from the fixed gate position, and the pressure law
    /// `Δh = r Q |Q|` through every open gate.
    fn tunnel_laws(&mut self, head: &Rows<'m>) -> Result<(), Error> {
        let (m, problem) = (self.m, self.problem);
        let (layout, topology) = (&problem.layout, &problem.data.topology);
        let initial_head = problem.initial_heads();
        let head_at = |node: usize, time: f64| head[node][layout.node(node).cell_at(time)];
        let tunnels: Vec<_> = problem
            .case()
            .system
            .tunnels
            .iter()
            .cloned()
            .map(Arc::new)
            .collect();
        // One open position per control interval for a continuous gate.
        let selected = |e: usize, j: usize| {
            &problem.data.operating.tunnels[e][j].positions[self.controls.gate_position[e][j]]
        };
        let count = (0..tunnels.len())
            .flat_map(|e| (0..self.nc).map(move |j| (e, j)))
            .filter(|&(e, j)| selected(e, j).continuous())
            .count();
        variable!(m, gate_flat[k in 0..count]);
        let mut next = 0;
        let mut gate = Vec::new();
        for (e, intervals) in problem.data.operating.tunnels.iter().enumerate() {
            let mut row = Vec::new();
            for j in 0..intervals.len() {
                let law = selected(e, j);
                if !law.continuous() {
                    row.push(None);
                    continue;
                }
                let b = gate_flat[[next]];
                next += 1;
                m.set_bounds(b, law.range.min, law.range.max)?;
                let guess = self
                    .start
                    .map(|p| p.controls.tunnel_opening[e][j])
                    .filter(|&v| law.contains(v))
                    .unwrap_or(law.range.max);
                m.set_initial(b, guess)?;
                row.push(Some(b));
            }
            gate.push(row);
        }
        self.x.gate = gate;
        for (e, row) in self.x.tunnel.iter().enumerate() {
            let mesh = layout.tunnel(e);
            let scale = self.scale.tunnel[e];
            let (source, target) = topology.tunnel_nodes[e];
            for (t, &tunnel_flow) in row.iter().enumerate() {
                let j = mesh.interval[t];
                let interval = &problem.data.operating.tunnels[e][j];
                let law = &interval.positions[self.controls.gate_position[e][j]];
                let guess = if law.opening > 0. {
                    TunnelLaw::new(problem, e, law.opening)
                        .discharge(initial_head[source], initial_head[target])
                } else {
                    0.
                };
                let capacity = if law.opening == 0. {
                    0.
                } else {
                    interval.capacity / scale
                };
                let lower = if topology.tunnel_outfalls[e].is_some() {
                    0.
                } else {
                    -capacity
                };
                m.set_bounds(tunnel_flow, lower, capacity)?;
                let guess = self
                    .start
                    .map_or(guess / scale, |p| p.tunnel_flow[e][t] / scale);
                m.set_initial(tunnel_flow, guess.clamp(lower, capacity))?;
                if law.opening > 0.
                    && let Some(passage) = &topology.passages[e]
                {
                    let opening = self.x.gate[e][j].map_or_else(
                        || LinearForm {
                            constant: law.opening,
                            ..Default::default()
                        },
                        |b| LinearForm::variable(var_index(b), 1.),
                    );
                    self.laws.push(Equation::passage_pressure(
                        nlp::linear_form(m, head_at(source, mesh.grid[t]))?,
                        nlp::linear_form(m, head_at(target, mesh.grid[t]))?,
                        LinearForm::variable(var_index(tunnel_flow), scale),
                        opening,
                        passage.clone(),
                    ));
                } else if let Some(b) = self.x.gate[e][j] {
                    let difference = head_at(source, mesh.grid[t]) - head_at(target, mesh.grid[t]);
                    self.laws.push(Equation::gate_pressure(
                        nlp::linear_form(m, difference)?,
                        LinearForm::variable(var_index(tunnel_flow), scale),
                        LinearForm::variable(var_index(b), 1.),
                        tunnels[e].clone(),
                    ));
                } else if law.opening > 0. && has_mouth(&tunnels[e]) {
                    self.laws.push(Equation::mouth_pressure(
                        nlp::linear_form(m, head_at(source, mesh.grid[t]))?,
                        nlp::linear_form(m, head_at(target, mesh.grid[t]))?,
                        LinearForm::variable(var_index(tunnel_flow), scale),
                        tunnels[e].clone(),
                        law.resistance,
                    ));
                } else if law.opening > 0. {
                    let difference = head_at(source, mesh.grid[t]) - head_at(target, mesh.grid[t]);
                    self.laws.push(Equation::tunnel_pressure(
                        nlp::linear_form(m, difference)?,
                        LinearForm::variable(var_index(tunnel_flow), scale),
                        law.resistance,
                    ));
                }
            }
        }
        Ok(())
    }

    /// Tailrace loss `T = L(Σ plant discharge, receiving level)` of plants
    /// with a curve, in metres on the plant partition; zero otherwise.
    fn tailwater(&mut self, head: &Rows<'m>) -> Result<Rows<'m>, Error> {
        let (m, problem) = (self.m, self.problem);
        let (s, layout, topology) = (
            &problem.case().system,
            &problem.layout,
            &problem.data.topology,
        );
        let mut tailwater = (0..s.plants.len())
            .map(|p| vec![self.zero; layout.plant(p).dt.len()])
            .collect::<Vec<_>>();
        for (k, &p) in self.x.curved_plants.iter().enumerate() {
            let mesh = layout.plant(p);
            let curve = topology.tailwater[p].clone().unwrap();
            let units = &topology.plant_units[p];
            let receiving = topology.unit_nodes[units[0]].1;
            let receiving_mesh = layout.node(receiving);
            for (t, slot) in tailwater[p].iter_mut().enumerate() {
                let level = self.x.tailwater[k][t];
                let range = curve.range(0., units.iter().map(|&g| s.units[g].flow.max).sum());
                m.set_bounds(level, range.min, range.max)?;
                let cell = receiving_mesh.cell_at(mesh.grid[t]);
                let mut total = LinearForm::default();
                for &g in units {
                    let q = self.unit_flow_at(g, mesh.grid[t]);
                    total.coefficients.insert(var_index(q), self.scale.unit[g]);
                }
                let guess = self.start.map_or(curve.curves()[0].values()[0], |start| {
                    curve.extended_value(
                        units
                            .iter()
                            .map(|&g| start.flow[g][layout.unit_flow(g).cell_at(mesh.grid[t])])
                            .sum(),
                        start.head[receiving][cell],
                    )
                });
                m.set_initial(level, guess)?;
                self.laws.push(Equation {
                    linear: LinearForm::variable(var_index(level), -1.),
                    terms: vec![Term {
                        function: PhysicalFunction::LevelFlow(curve.clone()),
                        inputs: [
                            total,
                            nlp::linear_form(m, head[receiving][cell])?,
                            Default::default(),
                        ],
                        weight: 1.,
                    }],
                    bounds: Bounds::new(0., 0.),
                });
                *slot = level.into();
            }
        }
        Ok(tailwater)
    }

    /// Discharge bounds, gross-head limits, machine head and production laws
    /// of every unit on its plant partition. Returns unit power and flow in
    /// physical units, fixed commitment indicators without plant states, and
    /// the revenue net of startup and shutdown costs.
    fn units(
        &mut self,
        head: &Rows<'m>,
        tailwater: &Rows<'m>,
    ) -> Result<(OperatingExpressions<'m>, Expr<'m>), Error> {
        let (m, zero, problem) = (self.m, self.zero, self.problem);
        let case = problem.case();
        let s = &case.system;
        let (layout, topology, operating) = (
            &problem.layout,
            &problem.data.topology,
            &problem.data.operating,
        );
        let commitment = &self.controls.unit_on;
        let head_at = |node: usize, time: f64| head[node][layout.node(node).cell_at(time)];
        let operating_head = self.operating_heads(head);
        let initial_head = problem.initial_heads();
        let indicator = |on: bool| zero + if on { 1. } else { 0. };
        let mut revenue = zero;
        let mut units = OperatingExpressions {
            power: vec![],
            flow: vec![],
            on: vec![],
            starts: vec![],
            stops: vec![],
            plant_on: vec![],
        };
        for (g, u) in s.units.iter().enumerate() {
            self.deadline.check()?;
            let plant = topology.unit_plants[g];
            let mesh = layout.plant(plant);
            let machine = Arc::new(u.clone());
            let (source, target) = topology.unit_nodes[g];
            let unit_scale = self.scale.unit[g];
            let mut energy = Vec::new();
            let mut initial_power = 0.;
            let (mut powers, mut flows) = (vec![], vec![]);
            for (t, &dt) in mesh.dt.iter().enumerate() {
                let j = mesh.interval[t];
                let limits = &operating.units[g][j];
                let on = commitment[g][j];
                let q = self.unit_flow_at(g, mesh.grid[t]);
                let (lo, hi) = if on {
                    (limits.flow.min / unit_scale, limits.flow.max / unit_scale)
                } else {
                    (0., 0.)
                };
                m.set_bounds(q, lo, hi)?;
                let q_guess =
                    |p: &DispatchInitial| p.flow[g][layout.unit_flow(g).cell_at(mesh.grid[t])];
                let guess = self
                    .start
                    .map_or((lo + hi) / 2., |p| q_guess(p) / unit_scale);
                m.set_initial(q, guess.clamp(lo, hi))?;
                let flow: Expr<'m> = (q * unit_scale).into();
                let p = &s.plants[plant];
                if t == mesh.cells[j].start
                    && let Some(gross) = &topology.gross_heads[g]
                {
                    let gross_head = (operating_head[j][gross.source]
                        - operating_head[j][gross.target])
                        * u.mode.power_sign();
                    if on {
                        if let Some(lo) = limits.gross_head_min {
                            constraint!(m, gross_head >= lo);
                        }
                        if let Some(hi) = limits.gross_head_max {
                            constraint!(m, gross_head <= hi);
                        }
                    }
                    if u.operation.transitions(&commitment[g], j).0
                        && let Some(lo) = limits.startup_gross_head_min
                    {
                        let law = self.startup_head(u, [gross.source, gross.target], j, lo)?;
                        self.laws.push(law);
                    }
                }
                let scale = u.power.max.max(1.);
                let power: Expr<'m> = if on {
                    let head_var = self.x.unit_head[g][t].unwrap();
                    let power_var =
                        self.x.power[g][if self.x.mean_power[g] { j } else { t }].unwrap();
                    m.set_bounds(head_var, u.head.min, u.head.max)?;
                    m.set_bounds(
                        power_var,
                        limits.power.min / scale,
                        limits.power.max / scale,
                    )?;

                    // Starting guess for net head and power from the reference.
                    let node_guess = |node: usize, initial: f64| {
                        self.start.map_or(initial, |p| {
                            p.head[node][layout.node(node).cell_at(mesh.grid[t])]
                        })
                    };
                    let upstream = node_guess(source, initial_head[source]);
                    let receiving = node_guess(target, initial_head[target]);
                    let downstream =
                        receiving.max(p.outlet_head_floor.unwrap_or(f64::NEG_INFINITY));
                    let total_flow = topology.plant_units[plant]
                        .iter()
                        .map(|&i| {
                            self.start
                                .map_or((s.units[i].flow.min + s.units[i].flow.max) / 2., |p| {
                                    p.flow[i][layout.unit_flow(i).cell_at(mesh.grid[t])]
                                })
                        })
                        .sum();
                    let tail = topology.tailwater[plant]
                        .as_ref()
                        .map_or(0., |c| c.extended_value(total_flow, receiving));
                    let q0 = self
                        .start
                        .map_or((u.flow.min + u.flow.max) / 2., q_guess)
                        .clamp(u.flow.min, u.flow.max);
                    let h0 = ((upstream - downstream - tail - u.loss_factor * q0 * q0)
                        * u.mode.power_sign())
                    .clamp(u.head.min, u.head.max);
                    m.set_initial(head_var, h0)?;
                    let guess = u.trial_power(q0, h0);
                    let p0 = if guess.is_finite() {
                        guess.clamp(limits.power.min, limits.power.max)
                    } else {
                        (u.power.min + u.power.max) / 2.
                    };

                    if u.head.min < 0. {
                        constraint!(m, flow * head_var / unit_scale >= 0.);
                    }
                    let q_form = LinearForm::variable(var_index(q), unit_scale);
                    let h_form = LinearForm::variable(var_index(head_var), 1.);
                    self.laws.push(Equation::machine_head(
                        u,
                        p.outlet_head_floor,
                        h_form.clone(),
                        nlp::linear_form(m, head_at(source, mesh.grid[t]) - tailwater[plant][t])?,
                        nlp::linear_form(m, head_at(target, mesh.grid[t]))?,
                        &q_form,
                    ));
                    if self.x.mean_power[g] {
                        // P_j = Σ_t (Δt / Δj) shaft power over the interval.
                        self.laws.extend(Equation::power_limits(
                            machine.clone(),
                            q_form.clone(),
                            h_form.clone(),
                            limits,
                            operating.machine_domains[g],
                        ));
                        let weight = dt / mesh.duration[j] / scale;
                        energy.push(Term {
                            function: PhysicalFunction::ShaftPower(machine.clone()),
                            inputs: [q_form, h_form, Default::default()],
                            weight,
                        });
                        initial_power += p0 * weight;
                        if t + 1 == mesh.cells[j].end {
                            m.set_initial(
                                power_var,
                                initial_power
                                    .clamp(limits.power.min / scale, limits.power.max / scale),
                            )?;
                            self.laws.push(Equation {
                                linear: LinearForm::variable(var_index(power_var), -1.),
                                terms: std::mem::take(&mut energy),
                                bounds: Bounds::new(0., 0.),
                            });
                            initial_power = 0.;
                        }
                    } else {
                        m.set_initial(power_var, p0 / scale)?;
                        self.laws.extend(Equation::production(
                            machine.clone(),
                            q_form,
                            h_form,
                            LinearForm::variable(var_index(power_var), scale),
                            unit_scale,
                            scale,
                            operating.machine_domains[g],
                        ));
                    }
                    (power_var * scale).into()
                } else {
                    zero
                };
                powers.push(power);
                flows.push(flow);
                revenue = revenue + power * (u.mode.power_sign() * case.prices[j] * dt);
                let (start, stop) = u.operation.transitions(&commitment[g], j);
                if t == mesh.cells[j].start {
                    revenue = revenue
                        - if start { limits.startup_cost } else { 0. }
                        - if stop { limits.shutdown_cost } else { 0. };
                }
            }
            let transitions: Vec<_> = (0..self.nc)
                .map(|j| u.operation.transitions(&commitment[g], j))
                .collect();
            units.power.push(powers);
            units.flow.push(flows);
            units
                .on
                .push(commitment[g].iter().map(|&on| indicator(on)).collect());
            units.starts.push(
                transitions
                    .iter()
                    .map(|&(start, _)| indicator(start))
                    .collect(),
            );
            units.stops.push(
                transitions
                    .iter()
                    .map(|&(_, stop)| indicator(stop))
                    .collect(),
            );
        }
        Ok((units, revenue))
    }

    /// Unit quantities on plant partitions averaged over operating intervals.
    fn operating_means(&self, rows: &Rows<'m>) -> Result<Rows<'m>, Error> {
        let (layout, topology) = (&self.problem.layout, &self.problem.data.topology);
        rows.iter()
            .enumerate()
            .map(|(g, row)| {
                layout
                    .plant(topology.unit_plants[g])
                    .mean_row(row, self.zero)
            })
            .collect()
    }

    /// Node heads averaged over each operating interval, `[j][node]`.
    fn operating_heads(&self, head: &Rows<'m>) -> Rows<'m> {
        let layout = &self.problem.layout;
        (0..self.nc)
            .map(|j| {
                head.iter()
                    .enumerate()
                    .map(|(n, row)| {
                        let mesh = layout.node(n);
                        mesh.cells[j].clone().fold(self.zero, |sum, k| {
                            sum + row[k] * (mesh.dt[k] / mesh.duration[j])
                        })
                    })
                    .collect()
            })
            .collect()
    }

    /// Startup gross head `±(level(source) − level(target)) ≥ lo` at the
    /// operating vertex where unit `u` starts. Levels in metres.
    fn startup_head(
        &self,
        u: &Unit,
        nodes: [usize; 2],
        j: usize,
        lo: f64,
    ) -> Result<Equation, Error> {
        let s = &self.problem.case().system;
        let nr = s.reservoirs.len();
        let mut equation = Equation {
            linear: Default::default(),
            terms: Vec::new(),
            bounds: Bounds::new(lo, f64::INFINITY),
        };
        for (node, sign) in nodes.into_iter().zip([1., -1.]) {
            let sign = sign * u.mode.power_sign();
            if node < nr {
                let r = &s.reservoirs[node];
                let range = r.storage.max - r.storage.min;
                let vertex = self.problem.layout.node(node).vertices[j];
                let volume = nlp::linear_form(
                    self.m,
                    (self.x.storage[node][vertex] * range + r.storage.min).into(),
                )?;
                equation.terms.push(Term {
                    function: PhysicalFunction::StorageMean(Arc::new(r.level.clone())),
                    inputs: [volume.clone(), volume, Default::default()],
                    weight: sign,
                });
            } else {
                equation.linear.constant += sign * s.boundaries[node - nr - s.junctions.len()].head;
            }
        }
        Ok(equation)
    }

    /// Fixed plant on indicators: any member unit runs.
    fn plant_states(&self) -> Rows<'m> {
        let commitment = &self.controls.unit_on;
        self.problem
            .data
            .topology
            .plant_units
            .iter()
            .map(|members| {
                (0..self.nc)
                    .map(|j| {
                        let on = members.iter().any(|&g| commitment[g][j]);
                        self.zero + if on { 1. } else { 0. }
                    })
                    .collect()
            })
            .collect()
    }

    /// Fixed tunnel gate open indicators.
    /// Continuous gate positions as expressions, per tunnel and control interval.
    fn gate_positions(&self) -> Vec<Vec<Option<Expr<'m>>>> {
        self.x
            .gate
            .iter()
            .map(|row| row.iter().map(|b| b.map(Expr::from)).collect())
            .collect()
    }

    fn gate_states(&self) -> Rows<'m> {
        let positions = &self.controls.gate_position;
        self.problem
            .data
            .operating
            .tunnels
            .iter()
            .enumerate()
            .map(|(e, row)| {
                row.iter()
                    .enumerate()
                    .map(|(j, interval)| {
                        let open = interval.positions[positions[e][j]].opening > 0.;
                        self.zero + if open { 1. } else { 0. }
                    })
                    .collect()
            })
            .collect()
    }

    /// Storage volume in m³ at every node vertex.
    fn volumes(&self) -> Rows<'m> {
        let reservoirs = &self.problem.case().system.reservoirs;
        reservoirs
            .iter()
            .zip(&self.x.storage)
            .map(|(reservoir, row)| {
                let range = reservoir.storage.max - reservoir.storage.min;
                row.iter()
                    .map(|&v| (v * range + reservoir.storage.min).into())
                    .collect()
            })
            .collect()
    }

    /// Reserve allocation, power headroom and activation hydraulics. Returns
    /// the capacity variables and the reserve value.
    fn reserves(
        &mut self,
        units: &OperatingExpressions<'m>,
        head: &Rows<'m>,
    ) -> Result<(crate::reserves::CapacityIds, Expr<'m>), Error> {
        let (m, zero, problem) = (self.m, self.zero, self.problem);
        let reserve = crate::reserves::allocate(
            problem,
            m,
            &units.on,
            self.start.and_then(|p| p.reserve_capacity.as_ref()),
            zero,
        )?;
        crate::reserves::constrain_power(
            problem,
            m,
            &reserve,
            &units.on,
            &units.plant_on,
            &units.power,
            zero,
        );
        let nominal_head: Rows<'m> = self
            .x
            .unit_head
            .iter()
            .map(|row| row.iter().map(|h| h.map_or(zero, |v| v.into())).collect())
            .collect();
        crate::reserves::constrain_hydraulics(
            problem,
            m,
            &reserve,
            &self.controls.unit_on,
            &units.power,
            &units.flow,
            &nominal_head,
            head,
            self.start,
            &mut self.laws,
            zero,
        )?;
        let value = reserve.value;
        Ok((reserve.ids(), value))
    }

    /// Cost of moving tunnel gates between the fixed positions.
    /// `Σ c |b_j − b_{j−1}|` with epigraph variables where a continuous gate
    /// position is a decision; fixed positions contribute constants.
    fn gate_adjustment_cost(&self) -> Result<Expr<'m>, Error> {
        let m = self.m;
        let tunnels = &self.problem.case().system.tunnels;
        let count = tunnels
            .iter()
            .filter(|t| t.gate_adjustment_cost > 0.)
            .count()
            * self.nc;
        variable!(m, gate_change[k in 0..count] >= 0.);
        let mut next = 0;
        let mut cost = self.zero;
        for (e, tunnel) in tunnels.iter().enumerate() {
            if tunnel.gate_adjustment_cost == 0. {
                continue;
            }
            let mut previous: Expr<'m> =
                self.zero + tunnel.initial_opening.unwrap_or(tunnel.opening);
            for (j, interval) in self.problem.data.operating.tunnels[e].iter().enumerate() {
                let opening: Expr<'m> = match self.x.gate[e][j] {
                    Some(b) => b.into(),
                    None => {
                        self.zero + interval.positions[self.controls.gate_position[e][j]].opening
                    }
                };
                let change = gate_change[[next]];
                next += 1;
                constraint!(m, change >= opening - previous);
                constraint!(m, change >= previous - opening);
                cost = cost + change * tunnel.gate_adjustment_cost;
                previous = opening;
            }
        }
        Ok(cost)
    }

    /// Translate the model and laws to the NLP, with reduction hints for
    /// local elimination, and the variable map for decoding iterates.
    fn finish(
        self,
        transfer: IndexedVar<'m, usize>,
        reserve_capacity: Option<crate::reserves::CapacityIds>,
    ) -> Result<Dispatch, Error> {
        let (problem, x) = (self.problem, &self.x);
        let (routing, layout) = (&problem.routing, &problem.layout);
        let ids = |rows: &[Vec<Var<'m>>]| -> Vec<Vec<oximo::expr::VarId>> {
            rows.iter()
                .map(|row| row.iter().map(|var| var.var_id().unwrap()).collect())
                .collect()
        };
        let storage = ids(&x.storage);
        let flow = ids(&x.flow);
        let tunnel_flow = ids(&x.tunnel);
        let junction_head = ids(&x.junction_head);
        let river_withdrawal = ids(&x.withdrawal);
        let m = self.m;
        let laws = self.laws;
        let deadline = self.deadline;
        let mut nlp_problem = nlp::prepare_before(m, laws, deadline)?;
        let transfer_vars = (0..routing.transfers.len())
            .map(|k| var_index(transfer[[k]]))
            .collect();
        // Storage vertices of condensed blocks stay as elimination interfaces.
        let mut storage_vars = Vec::with_capacity(x.storage.iter().map(Vec::len).sum::<usize>());
        let mut protected_interfaces = Vec::new();
        for (r, row) in x.storage.iter().enumerate() {
            storage_vars.extend(row.iter().map(|&var| var_index(var)));
            let mesh = layout.node(r);
            let has_condensed_block = mesh.dt.len() > self.nc
                || routing.storage_shape[r].iter().any(|path| path.len() > 2);
            if has_condensed_block {
                protected_interfaces.extend(mesh.vertices.iter().map(|&k| var_index(row[k])));
            }
        }
        nlp_problem.set_reduction_hints(nlp::reduce::ReductionHints {
            transfer_vars,
            storage_vars,
            protected_interfaces,
        });
        nlp_problem.set_income_unit(commitment::income_unit(problem.case()));
        Ok(Dispatch {
            problem: nlp_problem,
            variables: DispatchVariables {
                storage,
                flow,
                tunnel_flow,
                junction_head,
                river_withdrawal,
                river_opening: ids(&x.opening),
                tunnel_opening: x
                    .gate
                    .iter()
                    .map(|row| row.iter().map(|b| b.map(|b| b.var_id().unwrap())).collect())
                    .collect(),
                unit_flow_scale: self.scale.unit,
                tunnel_flow_scale: self.scale.tunnel,
                river_flow_scale: self.scale.river,
                reserve_capacity,
            },
        })
    }
}

/// `(time fraction, volume in m³)` vertices of one hydraulic step.
type StoragePath<'m> = Vec<(f64, Expr<'m>)>;

fn has_mouth(tunnel: &crate::Tunnel) -> bool {
    tunnel.source_mouth.is_some() || tunnel.target_mouth.is_some()
}

fn var_index(var: Var<'_>) -> usize {
    var.var_id().unwrap().index()
}

fn unary(function: PhysicalFunction, input: LinearForm, weight: f64) -> Term {
    Term {
        function,
        inputs: [input, Default::default(), Default::default()],
        weight,
    }
}

fn post_increment(counter: &mut usize) -> usize {
    *counter += 1;
    *counter - 1
}

fn limits_level_change(operating: &crate::operation::data::OperatingData, r: usize) -> bool {
    operating.reservoirs[r]
        .level_change
        .iter()
        .any(|c| c.up.is_some() || c.down.is_some())
}
