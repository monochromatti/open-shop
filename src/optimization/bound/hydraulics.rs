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
//!   outlet         R = α (c − inflow), or the rating R(h, α) of a passage that
//!                  consists of one, else R(h, α_min) ≤ R ≤ R(h, α_max);
//!                  transfers and operating limits on heads
//! ```
//!
//! Every equality is imposed within `EQUATION_RADIUS` after scaling.

use crate::hydraulics::passage::{OutletStage, PreparedPassage};
use crate::numerics::accuracy::LINEAR;
use crate::{
    Attribute, Bounds, Efficiency, Error, Object, PreparedProblem, ReferenceLevel, StorageCurve,
    UnitMode,
    optimization::bound::StorageDomains,
    optimization::bound::curves::{self as curves, positive},
    optimization::master::{Generation, Master},
    optimization::nlp::linear_expression,
    reserves::{ReserveVariables, response_allowance},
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
    pub storage: &'a [Vec<Expr<'m>>],
    pub flow: &'a [Vec<Expr<'m>>],
    pub power: &'a [Vec<Expr<'m>>],
    pub unit_on: &'a [Vec<Expr<'m>>],
    pub starts: &'a [Vec<Expr<'m>>],
    pub plant_on: &'a [Vec<Expr<'m>>],
    pub reserve: Option<&'a ReserveVariables<'m>>,
    pub tunnel: &'a [Vec<Expr<'m>>],
    pub withdrawal: &'a [Vec<Expr<'m>>],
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

/// Storage, tunnel and withdrawal rows of the master in the form the
/// network equations use: storage fractions and flows in m³/s.
pub(crate) struct MasterRows<'m> {
    storage: Vec<Vec<Expr<'m>>>,
    tunnel: Vec<Vec<Expr<'m>>>,
    withdrawal: Vec<Vec<Expr<'m>>>,
}

impl<'m> MasterRows<'m> {
    pub fn new(problem: &PreparedProblem<'_>, master: &Master<'m>) -> Self {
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
        Self {
            storage: (0..s.reservoirs.len())
                .map(|r| (0..=nt).map(|t| master.storage[[r, t]].into()).collect())
                .collect(),
            tunnel: scaled(&master.tunnel, s.tunnels.len()),
            withdrawal: scaled(&master.withdrawal, problem.routing.outlets.len()),
        }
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
            flow: &generation.flow,
            power: &generation.power,
            unit_on: &generation.operating.on,
            starts: &generation.operating.starts,
            plant_on: &generation.operating.plant_on,
            reserve: generation.reserve.as_ref(),
            tunnel: &rows.tunnel,
            withdrawal: &rows.withdrawal,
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
        self.constrain_rivers(problem, model, head)?;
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
            let (a, b) = problem.data.topology.tunnel_nodes[e];
            let tunnel = &case.system.tunnels[e];
            let mut previous = self.zero + tunnel.initial_opening.unwrap_or(tunnel.opening);
            // A continuous open range has position b and resistance r with
            // the exact link L / b = r.
            let gate_law = |gate: &crate::operation::data::TunnelPosition| -> Result<(Expr<'m>, Expr<'m>), Error> {
                if !gate.continuous() {
                    return Ok((self.zero + gate.opening, self.zero + gate.resistance));
                }
                let k = next_continuous.replace(next_continuous.get() + 1);
                let (b, r) = (gate_b[[k]], gate_r[[k]]);
                model.set_bounds(b, gate.range.min, gate.range.max)?;
                if tunnel.passage.is_some() {
                    // Its opening stays free within the range.
                    model.fix(r, gate.resistance)?;
                    return Ok((b.into(), self.zero + gate.resistance));
                }
                model.set_bounds(r, gate.resistance, gate.resistance_max)?;
                equation(model, (r * b - tunnel.loss_factor).into());
                Ok((b.into(), r.into()))
            };
            for (j, interval) in intervals.iter().enumerate() {
                let mut open = self.zero;
                let mut resistance = self.zero;
                let mut opening = self.zero;
                if let [gate] = interval.positions.as_slice() {
                    let (b, r) = gate_law(gate)?;
                    opening = opening + b;
                    if gate.opening > 0. {
                        open = open + 1.;
                        resistance = resistance + r;
                    }
                } else {
                    // The master holds the choice and its interlocks.
                    for (gate, position) in interval.positions.iter().zip(&gates.positions[e][j]) {
                        let w = model.variable_handle(position.chosen.unwrap());
                        let (b, r) = gate_law(gate)?;
                        opening = opening + w * b;
                        if gate.opening > 0. {
                            open = open + w;
                            resistance = resistance + w * r;
                        }
                    }
                }
                if tunnel.gate_adjustment_cost > 0. {
                    cost = cost + (opening - previous).abs() * tunnel.gate_adjustment_cost;
                }
                previous = opening;
                let scale = interval.capacity.max(1.);
                for t in mesh.cells[j].clone() {
                    let q = self.tunnel[e][t] / scale;
                    constraint!(model, q <= open * (interval.capacity / scale));
                    constraint!(model, -q <= open * (interval.capacity / scale));
                    if tunnel.passage.is_some() {
                        let cube = q.square() * q.abs() * resistance;
                        let drop = (head[a][t] - head[b][t]) / self.head_unit;
                        constraint!(
                            model,
                            cube * (scale * (scale / self.head_unit)) - drop * q <= EQUATION_RADIUS
                        );
                        continue;
                    }
                    let drop = (head[a][t] - head[b][t]) / self.head_unit;
                    let signed_square = q * q.abs();
                    equation(
                        model,
                        open * drop
                            - signed_square * resistance * (scale * (scale / self.head_unit)),
                    );
                }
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
            .map(|(p, _)| problem.data.topology.plant_units[p].len())
            .sum::<usize>();
        let points = s.units.len() + 2 * reserve_units;
        variable!(model, activated_head[i in 0..2 * reserve_units,t in 0..nt]);
        variable!(model, 0. <= efficiency[i in 0..points,t in 0..nt] <= 1.);
        variable!(model, activation[i in 0..2 * reserve_units,t in 0..nt] >= 0.);
        // Levels within the outlet passages, for the plan and both reserves.
        let outlets = problem.data.topology.outlets.iter().flatten();
        let inner: usize = outlets.map(|p| p.outlet_stages().count()).sum();
        variable!(model, outlet_level[i in 0..3 * inner,t in 0..nt]);
        let mut next_level = 0;
        let mut point = 0;
        let mut active_point = s.units.len();
        for (plant_id, plant) in s.plants.iter().enumerate() {
            let members = &problem.data.topology.plant_units[plant_id];
            if members.is_empty() {
                continue;
            }
            let (source, target) = problem.data.topology.unit_nodes[members[0]];
            let nominal = members.iter().map(|&g| &self.flow[g]).collect::<Vec<_>>();
            for direction in [None, Some(0), Some(1)] {
                let market = direction.and_then(|d| {
                    Some((
                        d,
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
                    let outlet = match &problem.data.topology.outlets[plant_id] {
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
                    let rates = [Attribute::FlowRampUp, Attribute::FlowRampDown];
                    let mut change = self.zero;
                    for (i, &g) in members.iter().enumerate() {
                        let unit = &s.units[g];
                        let qscale = unit.flow.max.max(1.);
                        let pscale = unit.power.max.max(1.);
                        let on = self.unit_on[g][j];
                        let q = flows[i][t];
                        let p = self.power[g][t];
                        let limits = &problem.data.operating.units[g][j];
                        let p = if let Some((d, reserve, hours)) = market {
                            let sign = if d == 0 { 1. } else { -1. };
                            model.set_bounds(q, 0., limits.flow.max)?;
                            constraint!(model, q / qscale >= on * (limits.flow.min / qscale));
                            constraint!(model, q / qscale <= on * (limits.flow.max / qscale));
                            let delta = (q - nominal[i][t]) * sign;
                            constraint!(model, delta / qscale >= 0.);
                            if let Some(max) = response_allowance(
                                problem.case(),
                                &Object::Unit(unit.name.clone()),
                                &unit.operation.flow_ramp,
                                rates,
                                time,
                                hours,
                                d,
                            ) {
                                constraint!(model, delta / qscale <= max / qscale);
                            }
                            change = change + delta;
                            p + reserve.total(d, g, j) * sign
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
                        let hydraulic = (h * q) * (0.00981 * self.head_unit / pscale);
                        if range.min < 0. {
                            constraint!(model, hydraulic >= 0.);
                        }
                        if unit.mode == UnitMode::Pump {
                            let motor = unit.generator_efficiency_curve.as_ref().map_or(
                                self.zero + unit.motor_efficiency,
                                |curve| {
                                    curves::table(
                                        p,
                                        Bounds::new(0., limits.power.max),
                                        curve,
                                        self.zero,
                                    )
                                },
                            );
                            equation(model, (p / pscale) * eta_var * motor - hydraulic);
                        } else {
                            let electrical = unit.generator_efficiency_curve.as_ref().map_or(
                                self.zero + 1.,
                                |curve| {
                                    curves::table(
                                        p,
                                        Bounds::new(0., limits.power.max),
                                        curve,
                                        self.zero,
                                    )
                                },
                            );
                            equation(model, p / pscale - hydraulic * eta_var * electrical);
                        }
                    }
                    if let Some((d, _, hours)) = market {
                        let limits = &problem.data.operating.plants[plant_id][j];
                        let scale = cap.max(1.);
                        constraint!(
                            model,
                            total / scale >= self.plant_on[plant_id][j] * (limits.flow.min / scale)
                        );
                        constraint!(model, total / scale <= limits.flow.max / scale);
                        if let Some(max) = response_allowance(
                            problem.case(),
                            &Object::Plant(plant.name.clone()),
                            &plant.operation.flow_ramp,
                            rates,
                            time,
                            hours,
                            d,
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

    fn constrain_rivers(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        head: &[Vec<Expr<'m>>],
    ) -> Result<(), Error> {
        let s = &problem.case().system;
        let mesh = &problem.mesh;
        let outlets = &problem.routing.outlets;
        variable!(model, outlet_gate[k in 0..outlets.len(),j in 0..problem.case().prices.len()]);
        for (k, &r) in outlets.iter().enumerate() {
            let river = &s.rivers[r];
            let source = s
                .reservoirs
                .iter()
                .position(|v| v.name == river.source)
                .unwrap();
            for j in 0..problem.case().prices.len() {
                let gate = problem.data.operating.river_gate[r][j];
                model.set_bounds(outlet_gate[[k, j]], gate.min, gate.max)?;
            }
            let storage = s.reservoirs[source].storage;
            let level = |v| s.reservoirs[source].level.trial_level(v);
            let reachable = Bounds::new(level(storage.min), level(storage.max));
            let mut tables = std::collections::HashMap::new();
            for (t, &j) in mesh.interval.iter().enumerate() {
                let gate = outlet_gate[[k, j]];
                let h = head[source][t];
                let domain = problem.node_head_bounds(source, j);
                let discharge: Expr<'_> = match &problem.data.topology.river_passages[r] {
                    None => {
                        let net = problem.data.operating.river_capacity[r][j]
                            - problem.data.operating.river_inflow[r][j];
                        (gate * net).into()
                    }
                    Some(passage) => {
                        let Some(rating) = passage.rating() else {
                            let q = self.withdrawal[k][t] / river.capacity.max(1.);
                            let opening = problem.data.operating.river_gate[r][j];
                            let mut limit = |opening: f64, i: usize| {
                                let tables = tables.entry(opening.to_bits()).or_insert_with(|| {
                                    curves::outfall_tables(passage, opening, reachable)
                                });
                                curves::table(h, domain, &tables[i], self.zero)
                                    / river.capacity.max(1.)
                            };
                            let (below, above) = (limit(opening.min, 0), limit(opening.max, 1));
                            constraint!(model, q - below >= 0.);
                            constraint!(model, q - above <= 0.);
                            continue;
                        };
                        let opening = problem.data.operating.river_gate[r][j];
                        curves::interpolate_columns(
                            self.zero + gate,
                            opening,
                            rating.levels(),
                            |c| curves::table(h, domain, &rating.curves()[c], self.zero),
                        )
                    }
                };
                equation(
                    model,
                    (self.withdrawal[k][t] - discharge) / river.capacity.max(1.),
                );
            }
        }
        Ok(())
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
        for (r, row) in levels.iter().enumerate() {
            for (j, pair) in row.windows(2).enumerate() {
                let limit = problem.data.operating.reservoirs[r].level_change[j];
                let change = (pair[1] - pair[0]) / self.head_unit;
                if let Some(up) = limit.up {
                    constraint!(model, change <= up / self.head_unit);
                }
                if let Some(down) = limit.down {
                    constraint!(model, -change <= down / self.head_unit);
                }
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
        let level_at = |node: usize, j: usize| {
            if node < s.reservoirs.len() {
                levels[node][j]
            } else {
                self.zero + s.boundaries[node - s.reservoirs.len() - s.junctions.len()].head
            }
        };
        for (g, reference) in problem.data.topology.gross_heads.iter().enumerate() {
            let Some(reference) = reference else { continue };
            let sign = s.units[g].mode.power_sign() / self.head_unit;
            let source = &operating_head[reference.source];
            let target = &operating_head[reference.target];
            for (j, (&source_head, &target_head)) in source.iter().zip(target).enumerate() {
                let off = 1. - self.unit_on[g][j];
                let row = &problem.data.operating.units[g][j];
                let gross = (source_head - target_head) * sign;
                if let Some(min) = row.gross_head_min {
                    constraint!(
                        model,
                        gross
                            >= min / self.head_unit
                                - off * ((min - reference.range.min).max(0.) / self.head_unit)
                    );
                }
                if let Some(max) = row.gross_head_max {
                    constraint!(
                        model,
                        gross
                            <= max / self.head_unit
                                + off * ((reference.range.max - max).max(0.) / self.head_unit)
                    );
                }
                if let Some(min) = row.startup_gross_head_min {
                    let value =
                        (level_at(reference.source, j) - level_at(reference.target, j)) * sign;
                    let inactive = 1. - self.starts[g][j];
                    constraint!(
                        model,
                        value
                            >= min / self.head_unit
                                - inactive * ((min - reference.range.min).max(0.) / self.head_unit)
                    );
                }
            }
        }

        Ok(())
    }

    pub fn constrain_economics(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        target_levels: &[Vec<Expr<'m>>],
    ) -> Result<(Expr<'m>, Vec<Vec<Expr<'m>>>), Error> {
        let nc = problem.case().prices.len();
        let mesh = &problem.mesh;
        let s = &problem.case().system;
        let nr = problem.observations.domains.len();
        variable!(model, river_on[k in 0..nr,j in 0..nc], Bin);
        variable!(model, 0. <= river_start[k in 0..nr,j in 0..nc] <= 1.);
        let on: Vec<Vec<Expr<'m>>> = (0..nr)
            .map(|k| (0..nc).map(|j| river_on[[k, j]].into()).collect())
            .collect();
        let starts: Vec<Vec<Expr<'m>>> = (0..nr)
            .map(|k| (0..nc).map(|j| river_start[[k, j]].into()).collect())
            .collect();
        let river_cost =
            problem
                .observations
                .constrain_states(model, self.columns, &on, &starts, self.zero);
        let volumes = s
            .reservoirs
            .iter()
            .enumerate()
            .map(|(r, reservoir)| {
                let width = reservoir.storage.max - reservoir.storage.min;
                mesh.vertices
                    .iter()
                    .map(|&i| self.storage[r][i] * width + reservoir.storage.min)
                    .collect()
            })
            .collect::<Vec<Vec<_>>>();
        let target_cost = problem.data.soft_limits.constrain(
            model,
            &volumes,
            target_levels,
            &mesh.means(self.power, self.zero)?,
            &mesh.means(self.flow, self.zero)?,
            &problem.observations.observed(self.columns, self.zero),
            self.zero,
        )?;
        Ok((river_cost + target_cost, on))
    }

    fn constrain_transfer(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
    ) -> Result<(), Error> {
        let column = problem.routing.primary_columns;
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
        let mut partitions = Vec::new();
        let mut i = 0;
        while i < transfers.len() {
            match &transfers[i] {
                crate::river::TransferEquation::Linear { flow } => {
                    let upstream = linear_expression(flow, self.columns, self.zero);
                    constraint!(
                        model,
                        self.columns[column + i] / flow_scale == upstream / flow_scale
                    );
                    i += 1;
                }
                crate::river::TransferEquation::Fraction { .. } => {
                    let start = i;
                    while i < transfers.len() {
                        let done = matches!(
                            &transfers[i],
                            crate::river::TransferEquation::Fraction {
                                partition_end: true,
                                ..
                            }
                        );
                        i += 1;
                        if done {
                            break;
                        }
                    }
                    partitions.push((start, i));
                }
            }
        }
        variable!(model, release[k in 0..partitions.len()]);
        for (k, &(start, end)) in partitions.iter().enumerate() {
            let crate::river::TransferEquation::Fraction {
                flow,
                fraction: first_law,
                ..
            } = &transfers[start]
            else {
                unreachable!()
            };
            let knots = &first_law.references;
            let domain = Bounds::new(knots[0], *knots.last().unwrap());
            let scale = domain.max.max(1.);
            // The parts of a release share one flow coordinate. Its
            // conservation row stays affine in the upstream transport.
            let q = release[[k]];
            model.set_bounds(q, domain.min / scale, domain.max / scale)?;
            let upstream = linear_expression(flow, self.columns, self.zero);
            constraint!(model, q == upstream / scale);
            for (offset, transfer) in transfers[start..end].iter().enumerate() {
                let crate::river::TransferEquation::Fraction { fraction: law, .. } = transfer
                else {
                    unreachable!()
                };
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
