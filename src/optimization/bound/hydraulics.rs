//! Coupled algebraic interval hydraulics for SCIP's spatial search.
//!
//! ```text
//!   storage mean   h̄[r,t] = mean level over the step's storage path
//!   tunnel         h_a − h_b = r Q |Q| through the chosen gate position
//!   passage        (h_a − h_b) Q ≥ R |Q|³ next to the planes of `passages`
//!   machine head   h = on · (h_up − T(Σq) − max(h_down, floor) − k q²)
//!   efficiency     η = on · η(q, h),  η ≥ η_min · on
//!   power          P = 0.00981 h q η η_e(P)   (pump: P η η_m = 0.00981 h q)
//!   reserve        the same laws at activated flows q ± Δq
//!   outlet         R = R(h, α) for a passage that is a rating,
//!                  else R(h, α_min) ≤ R ≤ R(h, α_max);
//!                  transfers and operating limits on heads
//! ```
//!
//! Every equality is imposed within `EQUATION_RADIUS` after scaling.

use crate::hydraulics::passage::{LossLaw, OutletStage, PreparedPassage};
use crate::hydraulics::physics::WATER_WEIGHT;
use crate::model::{Fall, Node, PreparedTunnel};
use crate::numerics::{LinearForm, accuracy::LINEAR};
use crate::river::{TransferEquation, transport::ReleaseFraction};
use crate::{
    Bounds, Efficiency, ElectricalEfficiency, Error, PreparedProblem, ReferenceLevel, StorageCurve,
    UnitMode,
    operation::limits::Direction,
    operation::{
        limit_equations::LimitVariables,
        limits::{Machine, State},
    },
    optimization::bound::StorageDomains,
    optimization::bound::curves::{self as curves, positive},
    optimization::master::{Generation, Master},
    optimization::nlp::linear_expression,
    optimization::rows,
    reserves::{Output, ReserveVariables, response_allowance},
};
use oximo::prelude::*;

// Applied after scaling, on nonlinear equalities only.
const EQUATION_RADIUS: f64 = LINEAR;

fn equation(model: &Model, residual: Expr<'_>) {
    constraint!(model, -EQUATION_RADIUS <= residual <= EQUATION_RADIUS);
}

pub(crate) struct Network<'a, 'm> {
    pub storage_domain: &'a [Vec<Bounds>],
    pub vertex_domain: &'a [Vec<Bounds>],
    pub wander: &'a [Vec<Wander<'m>>],
    pub leads: &'a [Vec<Expr<'m>>],
    pub inlet: &'a [f64],
    pub storage: &'a [Vec<Expr<'m>>],
    pub flow: &'a [Vec<Expr<'m>>],
    pub power: &'a [Vec<Expr<'m>>],
    pub unit_on: &'a [Vec<Expr<'m>>],
    pub starts: &'a [Vec<Expr<'m>>],
    pub plant_on: &'a [Vec<Expr<'m>>],
    pub reserve: Option<&'a ReserveVariables<'m>>,
    pub tunnel: &'a [Vec<Expr<'m>>],
    pub columns: &'a [Expr<'m>],
    pub zero: Expr<'m>,
    /// `commitment::head_unit`.
    pub head_unit: f64,
}

pub(crate) struct PressureVariables<'a, 'm> {
    pub node: Vec<Vec<Expr<'m>>>,
    /// Reachable heads by hydraulic step and node, m.
    pub range: &'a [Vec<Bounds>],
    pub running_unit: Vec<Vec<Expr<'m>>>,
}

/// How far free flows that vary take the mean volume from the path of constant
/// flows, as a share of the storage range.
pub(crate) struct Wander<'m> {
    pub total: Expr<'m>,
    /// By straight piece of the path.
    pub pieces: Vec<Expr<'m>>,
}

impl<'m> Wander<'m> {
    fn new(
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        master: &Master<'m>,
        domains: &StorageDomains,
        r: usize,
        t: usize,
    ) -> Result<Self, Error> {
        let zero = master.zero;
        let free = domains.free[r][t];
        let path = &problem.routing.storage_shape[r][t];
        let terms: Vec<_> = problem.routing.head_rules[r][t].terms(path).collect();
        let free = if super::relaxation::tog('W') && free.max > free.min {
            free.add_scaled(1., Bounds::new(-500., 500.))
        } else {
            free
        };
        if free.max <= free.min {
            return Ok(Self {
                total: zero,
                pieces: vec![zero; terms.len()],
            });
        }
        let storage = problem.case().system.reservoirs[r].storage;
        let unit = 3600. * problem.mesh.dt[t] / (storage.max - storage.min);
        let peak = unit * (free.max - free.min) / 4.;
        let (pieces, total) = if matches!(
            problem.routing.head_rules[r][t],
            crate::river::HeadRule::Chords
        ) && terms.len() > 1
        {
            let pieces: Vec<Expr<'m>> = terms
                .iter()
                .map(|_| super::energy::column(model, Bounds::new(-peak, peak)))
                .collect::<Result<_, _>>()?;
            let total = pieces
                .iter()
                .zip(&terms)
                .fold(zero, |sum, (w, term)| sum + *w * term.2);
            (pieces, total)
        } else {
            let total = super::energy::column(model, Bounds::new(-peak / 2., peak / 2.))?;
            (vec![total; terms.len()], total)
        };
        let topology = &problem.data.topology;
        let mut mean = zero;
        for &(g, sign) in &topology.unit_incidence[r] {
            if problem.case().system.units[g].pump_characteristic.is_some() {
                mean = mean + master.flow[[g, t]] * (sign * master.flow_scale);
            }
        }
        for &(e, sign) in &topology.tunnel_incidence[r] {
            mean = mean + master.tunnel[[e, t]] * (sign * master.flow_scale);
        }
        let spare = if domains.inlet[r] > 0. {
            vec![]
        } else {
            vec![mean * -1. + free.max, mean - free.min]
        };
        for spare in spare {
            constraint!(model, total <= spare * (unit / 2.));
            constraint!(model, total * -1. <= spare * (unit / 2.));
        }
        if pieces.len() > 1 {
            constraint!(model, -peak / 2. <= total <= peak / 2.);
        }
        Ok(Self { total, pieces })
    }
}

/// Storage and tunnel rows of the master in the form the
/// network equations use: storage fractions and flows in m³/s.
pub(crate) struct MasterRows<'m> {
    leads: Vec<Vec<Expr<'m>>>,
    inlet: Vec<f64>,
    wander: Vec<Vec<Wander<'m>>>,
    storage: Vec<Vec<Expr<'m>>>,
    tunnel: Vec<Vec<Expr<'m>>>,
}

impl<'m> MasterRows<'m> {
    pub fn new(
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        master: &Master<'m>,
        domains: &StorageDomains,
    ) -> Result<Self, Error> {
        let nt = problem.mesh.dt.len();
        let s = &problem.case().system;
        let scaled = |x: &IndexedVar<'m, (usize, usize)>, rows: usize| -> Vec<Vec<Expr<'m>>> {
            (0..rows)
                .map(|i| {
                    (0..nt)
                        .map(|t| (x[[i, t]] * master.flow_scale).into())
                        .collect()
                })
                .collect()
        };
        Ok(Self {
            leads: master.leads.clone(),
            inlet: domains.inlet.clone(),
            storage: (0..s.reservoirs.len())
                .map(|r| (0..=nt).map(|t| master.storage[[r, t]].into()).collect())
                .collect(),
            tunnel: scaled(&master.tunnel, s.tunnels.len()),
            wander: (0..s.reservoirs.len())
                .map(|r| {
                    (0..nt)
                        .map(|t| Wander::new(problem, model, master, domains, r, t))
                        .collect::<Result<_, _>>()
                })
                .collect::<Result<_, _>>()?,
        })
    }
}

impl<'a, 'm> Network<'a, 'm> {
    pub fn new(
        rows: &'a MasterRows<'m>,
        master: &'a Master<'m>,
        generation: &'a Generation<'m>,
        storage: &'a StorageDomains,
        head_unit: f64,
    ) -> Self {
        Self {
            storage: &rows.storage,
            storage_domain: &storage.cell,
            vertex_domain: &storage.vertex,
            wander: &rows.wander,
            leads: &rows.leads,
            inlet: &rows.inlet,
            flow: &generation.flow,
            power: &generation.power,
            unit_on: &generation.operating.on,
            starts: &generation.operating.starts,
            plant_on: &generation.operating.plant_on,
            reserve: generation.reserve.as_ref(),
            tunnel: &rows.tunnel,
            columns: &master.columns,
            zero: master.zero,
            head_unit,
        }
    }
}

impl<'m> Network<'_, 'm> {
    pub fn constrain(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        pressure: &PressureVariables<'_, 'm>,
        target_levels: &[Vec<Expr<'m>>],
        gates: &super::gates::Gates<'m>,
    ) -> Result<Expr<'m>, Error> {
        let head = &pressure.node;
        self.constrain_storage_means(problem, model, head)?;
        let gate_cost = self.constrain_tunnels(problem, model, head, gates)?;
        self.constrain_units(problem, model, pressure)?;
        self.constrain_transfer(problem, model)?;
        self.constrain_operating_limits(problem, model, head, target_levels)?;
        Ok(gate_cost)
    }

    fn constrain_storage_means(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        node_head: &[Vec<Expr<'m>>],
    ) -> Result<(), Error> {
        let s = &problem.case().system;
        let mesh = &problem.mesh;
        let segments: usize = s
            .reservoirs
            .iter()
            .enumerate()
            .filter(|(_, r)| matches!(r.level, StorageCurve::Table(_)))
            .map(|(r, _)| {
                problem.routing.storage_shape[r]
                    .iter()
                    .map(|v| v.len() - 1)
                    .sum::<usize>()
            })
            .sum();
        variable!(model, segment_head[i in 0..segments]);
        variable!(model, divided_slope[i in 0..segments]);
        let interiors = problem
            .routing
            .storage_shape
            .iter()
            .flatten()
            .map(|path| path.len() - 2)
            .sum::<usize>();
        variable!(model, interior_volume[k in 0..interiors]);
        let mut i = 0;
        let mut k = 0;
        for (r, reservoir) in s.reservoirs.iter().enumerate() {
            let volume = reservoir.storage;
            let range = volume.max - volume.min;
            for (t, &j) in mesh.interval.iter().enumerate() {
                let head = problem.node_head_bounds(r, j);
                let limit = self.storage_domain[r][t];
                let domain = Bounds::new(
                    (limit.min - volume.min) / range,
                    (limit.max - volume.min) / range,
                );
                let path = &problem.routing.storage_shape[r][t];
                let mut vertices = Vec::with_capacity(path.len());
                for (index, (f, correction)) in path.iter().enumerate() {
                    let value = self.storage[r][t] * (1. - f)
                        + self.storage[r][t + 1] * *f
                        + linear_expression(correction, self.columns, self.zero) / range;
                    let volume = if index > 0 && index + 1 < path.len() {
                        // Keep the storage polynomials in endpoint volumes.
                        // Expanding the upstream flux sum inside a square
                        // would create one term for each pair of fluxes.
                        let interior = interior_volume[[k]];
                        k += 1;
                        model.set_bounds(interior, domain.min, domain.max)?;
                        constraint!(model, interior == value);
                        interior.into()
                    } else {
                        value
                    };
                    vertices.push((*f, volume));
                }
                let potential = match &reservoir.level {
                    StorageCurve::Table(curve) => {
                        Some(curves::StoragePotential::new(curve, volume, domain))
                    }
                    StorageCurve::Polynomial { .. } => None,
                };
                let mut mean = self.zero;
                for (left, right, weight) in problem.routing.head_rules[r][t].terms(&vertices) {
                    let a = vertices[left].1;
                    let b = vertices[right].1;
                    let level = if let Some(potential) = &potential {
                        let h = segment_head[[i]];
                        let d = divided_slope[[i]];
                        i += 1;
                        let slope = potential.slope_range();
                        let reference = potential.reference_level();
                        if slope.min == slope.max {
                            model.fix(h, 0.)?;
                            model.fix(d, 0.)?;
                            self.zero + reference + ((a + b) * 0.5 - domain.min) * slope.min
                        } else {
                            model.set_bounds(
                                h,
                                (head.min - reference) / self.head_unit,
                                (head.max - reference) / self.head_unit,
                            )?;
                            model.set_bounds(
                                d,
                                slope.min / (2. * self.head_unit),
                                slope.max / (2. * self.head_unit),
                            )?;
                            equation(
                                model,
                                h - (b - a) * d - potential.relative_level(a) / self.head_unit,
                            );
                            equation(
                                model,
                                (b - a) * h
                                    - (potential.integral(b) - potential.integral(a))
                                        / self.head_unit,
                            );
                            (h * self.head_unit + reference).into()
                        }
                    } else {
                        curves::polynomial_mean(&reservoir.level, a, b, volume)
                    };
                    mean = mean + level * weight;
                }
                equation(model, (node_head[r][t] - mean) / self.head_unit);
            }
        }
        Ok(())
    }

    fn constrain_tunnels(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        head: &[Vec<Expr<'m>>],
        gates: &super::gates::Gates<'m>,
    ) -> Result<Expr<'m>, Error> {
        let case = problem.case();
        let mesh = &problem.mesh;
        let continuous: usize = problem
            .data
            .operating
            .tunnels
            .iter()
            .flatten()
            .flat_map(|interval| &interval.positions)
            .filter(|p| p.continuous())
            .count();
        variable!(model, gate_b[k in 0..continuous]);
        variable!(model, gate_r[k in 0..continuous]);
        let next_continuous = std::cell::Cell::new(0);
        let mut cost = self.zero;
        for (e, intervals) in problem.data.operating.tunnels.iter().enumerate() {
            let prepared = &problem.data.topology.tunnels[e];
            let tunnel = &case.system.tunnels[e];
            let mut previous = tunnel.previous_opening().map(|b| self.zero + b);
            let price = tunnel.movement_cost();
            // A continuous open range has position b and resistance r with
            // the exact link L / b = r.
            let gate_law = |gate: &crate::operation::data::TunnelPosition| -> Result<(Expr<'m>, Expr<'m>), Error> {
                if !gate.continuous() {
                    return Ok((self.zero + gate.opening, self.zero + gate.resistance));
                }
                let k = next_continuous.replace(next_continuous.get() + 1);
                let (b, r) = (gate_b[[k]], gate_r[[k]]);
                model.set_bounds(b, gate.range.min, gate.range.max)?;
                let Some(LossLaw::Pressurized(loss_factor)) = prepared.link().map(|link| &link.loss)
                else {
                    // Its opening stays free within the range.
                    model.fix(r, gate.resistance)?;
                    return Ok((b.into(), self.zero + gate.resistance));
                };
                model.set_bounds(r, gate.resistance, gate.resistance_max)?;
                equation(model, (r * b - *loss_factor).into());
                Ok((b.into(), r.into()))
            };
            let mut positions = Vec::new();
            for (j, interval) in intervals.iter().enumerate() {
                let mut open = self.zero;
                let mut resistance = self.zero;
                let mut opening = self.zero;
                if let [gate] = interval.positions.as_slice() {
                    let (b, r) = gate_law(gate)?;
                    positions.push(vec![(self.zero + 1., b)]);
                    opening = opening + b;
                    if gate.opening > 0. {
                        open = open + 1.;
                        resistance = resistance + r;
                    }
                } else {
                    // The master holds the choice and its interlocks.
                    let mut choices = Vec::new();
                    for (gate, position) in interval.positions.iter().zip(&gates.positions[e][j]) {
                        let w = model.variable_handle(position.chosen.unwrap());
                        let (b, r) = gate_law(gate)?;
                        opening = opening + w * b;
                        if gate.opening > 0. {
                            open = open + w;
                            resistance = resistance + w * r;
                        }
                        choices.push((w.into(), b));
                    }
                    positions.push(choices);
                }
                if let Some(previous) = previous.filter(|_| price > 0.) {
                    cost = cost + (opening - previous).abs() * price;
                }
                previous = Some(opening);
                let Some(link) = prepared.link() else {
                    continue;
                };
                let scale = interval.capacity.max(1.);
                for t in mesh.cells[j].clone() {
                    let q = self.tunnel[e][t] / scale;
                    constraint!(model, q <= open * (interval.capacity / scale));
                    constraint!(model, -q <= open * (interval.capacity / scale));
                    if link.loss.passage().is_some() {
                        let cube = q.square() * q.abs() * resistance;
                        let [a, b] = link.ends.map(|n| head[n][t]);
                        let drop = (a - b) / self.head_unit;
                        constraint!(
                            model,
                            cube * (scale * (scale / self.head_unit)) - drop * q <= EQUATION_RADIUS
                        );
                        continue;
                    }
                    let [a, b] = link.ends.map(|n| head[n][t]);
                    let drop = (a - b) / self.head_unit;
                    let signed_square = q * q.abs();
                    equation(
                        model,
                        open * drop
                            - signed_square * resistance * (scale * (scale / self.head_unit)),
                    );
                }
            }
            if let PreparedTunnel::Fall(fall) = prepared {
                self.constrain_fall(problem, model, e, fall, head, &positions);
            }
        }
        Ok(cost)
    }

    fn constrain_units(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        pressure: &PressureVariables<'_, 'm>,
    ) -> Result<(), Error> {
        let head = &pressure.node;
        let s = &problem.case().system;
        let mesh = &problem.mesh;
        let nt = mesh.dt.len();
        let reserve_units = problem
            .data
            .reserves
            .response_hours
            .iter()
            .enumerate()
            .filter(|(_, hours)| hours.is_some())
            .map(|(p, _)| problem.data.topology.plants[p].units.len())
            .sum::<usize>();
        let points = s.units.len() + 2 * reserve_units;
        variable!(model, activated_head[i in 0..2 * reserve_units,t in 0..nt]);
        variable!(model, 0. <= efficiency[i in 0..points,t in 0..nt] <= 1.);
        variable!(model, activation[i in 0..2 * reserve_units,t in 0..nt] >= 0.);
        // Levels within the outlet passages, for the plan and both reserves.
        let outlets = problem
            .data
            .topology
            .plants
            .iter()
            .filter_map(|p| p.outlet.as_ref());
        let inner: usize = outlets.map(|p| p.outlet_stages().count()).sum();
        variable!(model, outlet_level[i in 0..3 * inner,t in 0..nt]);
        let mut next_level = 0;
        let mut point = 0;
        let mut active_point = s.units.len();
        for (plant_id, plant) in problem.data.topology.plants.iter().enumerate() {
            let members = &plant.units;
            let [source, target] = plant.ends;
            let nominal = members.iter().map(|&g| &self.flow[g]).collect::<Vec<_>>();
            for direction in [None, Some(Direction::Up), Some(Direction::Down)] {
                let market = direction.and_then(|direction| {
                    Some((
                        direction,
                        self.reserve?,
                        problem.data.reserves.response_hours[plant_id]?,
                    ))
                });
                if direction.is_some() && market.is_none() {
                    continue;
                }
                let index = if market.is_some() {
                    active_point
                } else {
                    point
                };
                let activated: Vec<Vec<_>> = if market.is_some() {
                    (0..members.len())
                        .map(|i| {
                            (0..nt)
                                .map(|t| activation[[index + i - s.units.len(), t]].into())
                                .collect()
                        })
                        .collect()
                } else {
                    Vec::new()
                };
                let flows = if market.is_some() {
                    activated.iter().collect()
                } else {
                    nominal.clone()
                };
                let first_level = next_level;
                for (t, &j) in mesh.interval.iter().enumerate() {
                    next_level = first_level;
                    let total = flows.iter().fold(self.zero, |sum, row| sum + row[t]);
                    let cap: f64 = members
                        .iter()
                        .map(|&g| problem.data.operating.units[g][j].flow.max)
                        .sum();
                    let outlet = match &plant.outlet {
                        None => head[target][t],
                        Some(passage) => {
                            let receiving = (head[target][t], pressure.range[t][target]);
                            let mut unknown = |range: Bounds| {
                                let level = outlet_level[[next_level, t]];
                                next_level += 1;
                                model.set_bounds(level, range.min, range.max)?;
                                Ok(level.into())
                            };
                            self.outlet_level(
                                model,
                                passage,
                                (total, cap),
                                receiving,
                                &mut unknown,
                            )?
                        }
                    };
                    let time = mesh.grid[t] + mesh.dt[t] / 2.;
                    let mut change = self.zero;
                    for (i, &g) in members.iter().enumerate() {
                        let unit = &s.units[g];
                        let qscale = unit.flow.max.max(1.);
                        let pscale = unit.power.max.max(1.);
                        let on = self.unit_on[g][j];
                        let q = flows[i][t];
                        let p = self.power[g][t];
                        let limits = &problem.data.operating.units[g][j];
                        let p = if let Some((direction, reserve, hours)) = market {
                            let sign = direction.sign();
                            model.set_bounds(q, 0., limits.flow.max)?;
                            constraint!(model, q / qscale >= on * (limits.flow.min / qscale));
                            constraint!(model, q / qscale <= on * (limits.flow.max / qscale));
                            let delta = (q - nominal[i][t]) * sign;
                            constraint!(model, delta / qscale >= 0.);
                            if let Some(max) = response_allowance(
                                &problem.data.operating,
                                Machine::Unit(g),
                                Output::Flow,
                                time,
                                hours,
                                direction,
                            ) {
                                constraint!(model, delta / qscale <= max / qscale);
                            }
                            change = change + delta;
                            p + reserve.total(direction, g, j) * sign
                        } else {
                            p
                        };
                        let physical = (head[source][t] - outlet - q.square() * unit.loss_factor)
                            * unit.mode.power_sign();
                        let range = problem.unit_head_bounds(g, j);
                        let h = if market.is_some() {
                            let h = activated_head[[index + i - s.units.len(), t]];
                            let lo = range.min / self.head_unit;
                            let hi = range.max / self.head_unit;
                            model.set_bounds(h, lo.min(0.), hi.max(0.))?;
                            constraint!(model, h >= on * lo);
                            constraint!(model, h <= on * hi);
                            h.into()
                        } else {
                            pressure.running_unit[g][t]
                        };
                        equation(model, h - on * (physical / self.head_unit));
                        let safe_head = h * self.head_unit + (1. - on) * range.min;
                        let flow_domain = limits.flow;
                        let safe_flow = q + (1. - on) * flow_domain.min;
                        let eta = if let Some(pump) = &unit.pump_characteristic {
                            let ordinate = |efficiency| {
                                pump.heads()
                                    .iter()
                                    .map(|&h| self.zero + pump.coefficients(h, efficiency).1)
                                    .collect::<Vec<_>>()
                            };
                            let discharge =
                                curves::linear(safe_head, range, pump.heads(), &ordinate(false));
                            equation(model, (q - on * discharge) / qscale);
                            curves::linear(safe_head, range, pump.heads(), &ordinate(true))
                        } else {
                            match &unit.efficiency {
                                Efficiency::Quadratic {
                                    peak,
                                    best_flow,
                                    flow_curvature,
                                    best_head,
                                    head_curvature,
                                } => crate::hydraulics::physics::quadratic_efficiency(
                                    *peak,
                                    *best_flow,
                                    *flow_curvature,
                                    *best_head,
                                    *head_curvature,
                                    safe_flow,
                                    safe_head,
                                ),
                                Efficiency::Table(table) => {
                                    let discharge = |max| {
                                        table
                                            .flow_envelopes()
                                            .iter()
                                            .map(|q| self.zero + if max { q.max } else { q.min })
                                            .collect::<Vec<_>>()
                                    };
                                    let minimum = curves::linear(
                                        safe_head,
                                        range,
                                        table.heads(),
                                        &discharge(false),
                                    );
                                    let maximum = curves::linear(
                                        safe_head,
                                        range,
                                        table.heads(),
                                        &discharge(true),
                                    );
                                    constraint!(
                                        model,
                                        (q - on * minimum) / qscale >= -EQUATION_RADIUS
                                    );
                                    constraint!(
                                        model,
                                        (q - on * maximum) / qscale <= EQUATION_RADIUS
                                    );
                                    curves::turbine(
                                        table,
                                        safe_flow / qscale,
                                        flow_domain,
                                        qscale,
                                        safe_head,
                                        range,
                                    )
                                }
                            }
                        };
                        let eta_var = efficiency[[index + i, t]];
                        constraint!(model, eta_var >= unit.minimum_efficiency * on);
                        equation(model, eta_var - on * eta);
                        let hydraulic = (h * q) * (WATER_WEIGHT * self.head_unit / pscale);
                        if range.min < 0. {
                            constraint!(model, hydraulic >= 0.);
                        }
                        let electrical = match &unit.electrical_efficiency {
                            ElectricalEfficiency::Constant(value) => self.zero + *value,
                            ElectricalEfficiency::Curve(curve) => curves::table(
                                p,
                                Bounds::new(0., limits.power.max),
                                curve,
                                self.zero,
                            ),
                        };
                        if unit.mode == UnitMode::Pump {
                            equation(model, (p / pscale) * eta_var * electrical - hydraulic);
                        } else {
                            equation(model, p / pscale - hydraulic * eta_var * electrical);
                        }
                    }
                    if let Some((direction, _, hours)) = market {
                        let limits = &problem.data.operating.plants[plant_id][j];
                        let scale = cap.max(1.);
                        constraint!(
                            model,
                            total / scale >= self.plant_on[plant_id][j] * (limits.flow.min / scale)
                        );
                        constraint!(model, total / scale <= limits.flow.max / scale);
                        if let Some(max) = response_allowance(
                            &problem.data.operating,
                            Machine::Plant(plant_id),
                            Output::Flow,
                            time,
                            hours,
                            direction,
                        ) {
                            constraint!(model, change / scale <= max / scale);
                        }
                    }
                }
                if market.is_some() {
                    active_point += members.len();
                } else {
                    point += members.len();
                }
            }
        }
        Ok(())
    }

    /// The level behind the machines of a plant, `N(H, Q)`, for its discharge
    /// `Q` in `[0, cap]` and the receiving level `H` with its range. `unknown`
    /// supplies variables for levels within the passage.
    fn outlet_level(
        &self,
        model: &'m Model,
        passage: &PreparedPassage,
        (flow, cap): (Expr<'m>, f64),
        (mut level, mut range): (Expr<'m>, Bounds),
        unknown: &mut impl FnMut(Bounds) -> Result<Expr<'m>, Error>,
    ) -> Result<Expr<'m>, Error> {
        for stage in passage.outlet_stages() {
            let raised = Bounds::new(stage.raise(range.min, 0.), stage.raise(range.max, cap));
            level = match stage {
                OutletStage::Sill(crest) if range.min >= crest => level,
                OutletStage::Sill(crest) => self.zero + crest + positive(level - crest),
                OutletStage::Loss(factor) => level + flow.square() * factor,
                OutletStage::Measured { loss } => {
                    let supplying = loss.reference == ReferenceLevel::Upstream;
                    let curves = &loss.curves;
                    let levels = curves.levels();
                    let column = |c: usize| {
                        let flows = Bounds::new(0., cap);
                        curves::table(flow, flows, &curves.curves()[c], self.zero)
                    };
                    if levels.len() == 1 {
                        level + column(0)
                    } else {
                        let (measured, domain) = if supplying {
                            (unknown(raised)?, raised)
                        } else {
                            (level, range)
                        };
                        // The nearest curve holds outside the measured levels.
                        let (vl, vu) = (levels[0], levels[levels.len() - 1]);
                        let clamped =
                            self.zero + vl + positive(measured - vl) - positive(measured - vu);
                        let domain =
                            Bounds::new(domain.min.clamp(vl, vu), domain.max.clamp(vl, vu));
                        let loss = curves::interpolate_columns(clamped, domain, levels, column);
                        if supplying {
                            equation(model, (measured - level - loss) / self.head_unit);
                            measured
                        } else {
                            level + loss
                        }
                    }
                }
                OutletStage::Conducting(element) => {
                    // `Φ(E) = Φ(H) + Q²` within tables around `Φ`.
                    let above = unknown(raised)?;
                    let levels = Bounds::new(range.min, raised.max);
                    let sill = element.floor().unwrap_or(range.min);
                    let tables = curves::bracket(|h| element.at(h), sill, levels);
                    let scale = (cap * cap).max(1.);
                    let [low, high] = [0, 1].map(|i| {
                        [(above, raised), (level, range)]
                            .map(|(h, r)| curves::table(h, r, &tables[i], self.zero) / scale)
                    });
                    let square = flow.square() / scale;
                    constraint!(model, low[0] - high[1] - square <= EQUATION_RADIUS);
                    constraint!(model, high[0] - low[1] - square >= -EQUATION_RADIUS);
                    above
                }
            };
            range = raised;
        }
        Ok(level)
    }

    /// Discharge that falls freely into a river, `Q = Σ w D(h, b)` over the
    /// positions of the gate, each with its weight `w` and opening `b`.
    fn constrain_fall(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        e: usize,
        fall: &Fall,
        head: &[Vec<Expr<'m>>],
        positions: &[Vec<(Expr<'m>, Expr<'m>)>],
    ) {
        let (source, passage) = (fall.source, &fall.passage);
        let scale = problem.case().system.tunnels[e].capacity.max(1.);
        let reachable = |j| problem.node_head_bounds(source, j);
        let widest = (0..positions.len())
            .map(reachable)
            .reduce(|a, b| Bounds::new(a.min.min(b.min), a.max.max(b.max)))
            .unwrap();
        let mut tables = std::collections::HashMap::new();
        for (t, &j) in problem.mesh.interval.iter().enumerate() {
            let (h, domain) = (head[source][t], reachable(j));
            let gates = &problem.data.operating.tunnels[e][j].positions;
            let q = self.tunnel[e][t] / scale;
            let open = gates
                .iter()
                .zip(&positions[j])
                .filter(|(gate, _)| gate.conducts);
            if let Some(rating) = passage.rating() {
                let discharge = open.fold(self.zero, |sum, (gate, &(w, b))| {
                    let table = |c: usize| curves::table(h, domain, &rating.curves()[c], self.zero);
                    sum + w * curves::interpolate_columns(b, gate.range, rating.levels(), table)
                });
                equation(model, q - discharge / scale);
                continue;
            }
            let mut limit = |opening: f64, i: usize| {
                let tables = tables
                    .entry(opening.to_bits())
                    .or_insert_with(|| curves::free_fall_tables(passage, opening, widest));
                curves::table(h, domain, &tables[i], self.zero) / scale
            };
            let (mut below, mut above) = (self.zero, self.zero);
            for (gate, &(w, _)) in open {
                below = below + w * limit(gate.range.min, 0);
                above = above + w * limit(gate.range.max, 1);
            }
            constraint!(model, q - below >= 0.);
            constraint!(model, q - above <= 0.);
        }
    }

    fn constrain_operating_limits(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        head: &[Vec<Expr<'m>>],
        target_levels: &[Vec<Expr<'m>>],
    ) -> Result<(), Error> {
        let case = problem.case();
        let s = &case.system;
        let mesh = &problem.mesh;
        let level = |r: usize, fraction: Expr<'m>| {
            let reservoir = &s.reservoirs[r];
            let domain = reservoir.storage;
            match &reservoir.level {
                StorageCurve::Table(curve) => curves::table(
                    fraction * (domain.max - domain.min) + domain.min,
                    domain,
                    curve,
                    self.zero,
                ),
                StorageCurve::Polynomial { .. } => {
                    curves::polynomial_mean(&reservoir.level, fraction, fraction, domain)
                }
            }
        };
        let levels: Vec<Vec<_>> = s
            .reservoirs
            .iter()
            .enumerate()
            .map(|(r, _)| {
                mesh.vertices
                    .iter()
                    .map(|&i| level(r, self.storage[r][i]))
                    .collect()
            })
            .collect();
        for (enclosed, exact) in target_levels.iter().zip(&levels) {
            for (&value, &level) in enclosed.iter().zip(exact) {
                equation(model, (value - level) / self.head_unit);
            }
        }
        variable!(model, level_band[k in 0..problem.level_windows.bands.len()]);
        for (k, band) in problem.level_windows.bands.iter().enumerate() {
            let r = band.reservoir;
            let range = s.reservoirs[r].storage.max - s.reservoirs[r].storage.min;
            let floor = level_band[[k]];
            model.set_bounds(
                floor,
                band.floor.min / self.head_unit,
                band.floor.max / self.head_unit,
            )?;
            for point in &band.points {
                let t = point.interval;
                let f = point.fraction;
                let fraction = self.storage[r][t] * (1. - f)
                    + self.storage[r][t + 1] * f
                    + linear_expression(&point.correction, self.columns, self.zero) / range;
                let delta = level(r, fraction) / self.head_unit - floor;
                constraint!(model, 0. <= delta <= band.max_change / self.head_unit);
            }
        }
        let operating_head = mesh.means(head, self.zero)?;
        let level_at = |node: usize, j: usize| match problem.data.topology.nodes.node(node) {
            Node::Reservoir(r) => levels[r][j],
            Node::Boundary(b) => self.zero + problem.data.operating.boundaries[b][j],
            Node::Junction(_) => unreachable!("a head difference is between water surfaces"),
        };
        // While its condition does not hold, a limit relaxes to the least or
        // greatest difference that the storage ranges permit.
        for limit in &problem.data.operating.head_differences {
            for (j, bounds) in limit.bounds.iter().enumerate() {
                let state = limit.when.map(|state| match state {
                    State::Running(Machine::Unit(g)) => self.unit_on[g][j],
                    State::Running(Machine::Plant(p)) => self.plant_on[p][j],
                    State::Starting(g) => self.starts[g][j],
                });
                let difference = if matches!(limit.when, Some(State::Starting(_))) {
                    level_at(limit.from, j) - level_at(limit.to, j)
                } else {
                    operating_head[limit.from][j] - operating_head[limit.to][j]
                } / self.head_unit;
                let idle = state.map_or(self.zero, |on| 1. - on);
                if bounds.min.is_finite() {
                    let relaxed = (bounds.min - limit.possible.min).max(0.);
                    constraint!(
                        model,
                        difference
                            >= bounds.min / self.head_unit - idle * (relaxed / self.head_unit)
                    );
                }
                if bounds.max.is_finite() {
                    let relaxed = (limit.possible.max - bounds.max).max(0.);
                    constraint!(
                        model,
                        difference
                            <= bounds.max / self.head_unit + idle * (relaxed / self.head_unit)
                    );
                }
            }
        }

        Ok(())
    }

    /// Impose the limits on flows, power, storage and level. Returns their
    /// cost with that of river starts, and the river states.
    pub fn constrain_limits(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        volumes: &[Vec<Expr<'m>>],
        target_levels: &[Vec<Expr<'m>>],
    ) -> Result<(Expr<'m>, Vec<Vec<Expr<'m>>>), Error> {
        let nc = problem.case().intervals();
        let states = &problem.data.operating.river_states;
        let lengths: Vec<_> = (states.iter())
            .map(|river| river.as_ref().map_or(0, |_| nc))
            .collect();
        let count = lengths.iter().sum::<usize>();
        variable!(model, river_on[k in 0..count], Bin);
        variable!(model, 0. <= river_start[k in 0..count] <= 1.);
        let on: Vec<Vec<Expr<'m>>> = rows(&lengths, |k| river_on[[k]].into());
        let starts: Vec<Vec<Expr<'m>>> = rows(&lengths, |k| river_start[[k]].into());
        let river_cost = problem.limits.constrain_states(
            model,
            &problem.data.operating,
            self.columns,
            &on,
            &starts,
            self.zero,
        );
        let limits = LimitVariables {
            columns: self.columns,
            power: &problem.mesh.means(self.power, self.zero)?,
            storage: volumes,
            level: target_levels,
            on: self.unit_on,
            plant_on: self.plant_on,
            zero: self.zero,
            bounded: true,
        };
        let cost = problem.limits.constrain(model, &limits, None)?;
        Ok((river_cost + cost, on))
    }

    fn constrain_transfer(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
    ) -> Result<(), Error> {
        let column = problem.routing.discharges.len;
        let transfers = &problem.routing.transfers;
        let flow_scale = problem
            .case()
            .system
            .units
            .iter()
            .map(|u| u.flow.max)
            .chain(problem.case().system.tunnels.iter().map(|e| e.capacity))
            .chain(problem.case().system.rivers.iter().map(|r| r.capacity))
            .fold(1.0, f64::max);
        // Consecutive fractions divide one release until a partition ends.
        let mut partitions: Vec<(usize, &LinearForm, Vec<&ReleaseFraction>)> = Vec::new();
        let mut open = false;
        for (i, transfer) in transfers.iter().enumerate() {
            match transfer {
                TransferEquation::Linear { flow } => {
                    let upstream = linear_expression(flow, self.columns, self.zero);
                    constraint!(
                        model,
                        self.columns[column + i] / flow_scale == upstream / flow_scale
                    );
                }
                TransferEquation::Fraction {
                    flow,
                    fraction,
                    partition_end,
                } => {
                    match partitions.last_mut() {
                        Some((.., fractions)) if open => fractions.push(fraction),
                        _ => partitions.push((i, flow, vec![fraction])),
                    }
                    open = !partition_end;
                }
            }
        }
        variable!(model, release[k in 0..partitions.len()]);
        for (k, (start, flow, fractions)) in partitions.iter().enumerate() {
            let knots = &fractions[0].references;
            let domain = Bounds::new(knots[0], *knots.last().unwrap());
            let scale = domain.max.max(1.);
            // The parts of a release share one flow coordinate. Its
            // conservation row stays affine in the upstream transport.
            let q = release[[k]];
            model.set_bounds(q, domain.min / scale, domain.max / scale)?;
            let upstream = linear_expression(flow, self.columns, self.zero);
            constraint!(model, q == upstream / scale);
            for (offset, law) in fractions.iter().enumerate() {
                let weights: Vec<_> = law.coefficients.iter().map(|&c| self.zero + c).collect();
                let fraction = curves::linear((q * scale).into(), domain, knots, &weights);
                equation(
                    model,
                    self.columns[column + start + offset] / scale - q * fraction,
                );
            }
        }
        Ok(())
    }
}
