//! Independent reconstruction of the station response and market costs.

use super::{ReserveCapacity, ReserveData, ReserveSchedule, response_allowance};
use crate::numerics::accuracy::{EQUATION, ROUNDING};
use crate::{Attribute, Error, Object, PreparedProblem};
use nalgebra::{DMatrix, DVector};
use num_dual::{Dual64, DualNum};

struct MarketAssessment {
    shortfall: [Vec<Vec<f64>>; 2],
    revenue: f64,
    cost: f64,
    violation: f64,
}

impl ReserveData {
    fn capacity<'a>(
        &self,
        case: &crate::ScheduleCase,
        capacity: Option<&'a ReserveCapacity>,
    ) -> Result<std::borrow::Cow<'a, ReserveCapacity>, Error> {
        let nt = case.prices.len();
        let zeros = || {
            self.groups
                .iter()
                .map(|group| vec![vec![0.; nt]; group.units.len()])
                .collect()
        };
        let capacity = capacity.map_or_else(
            || {
                std::borrow::Cow::Owned(ReserveCapacity {
                    up: zeros(),
                    down: zeros(),
                })
            },
            std::borrow::Cow::Borrowed,
        );
        let matrix = |rows: &[Vec<Vec<f64>>]| {
            rows.len() == self.groups.len()
                && rows.iter().zip(&self.groups).all(|(members, group)| {
                    members.len() == group.units.len()
                        && members.iter().all(|row| {
                            row.len() == nt && row.iter().all(|x| x.is_finite() && *x >= 0.)
                        })
                })
        };
        if !matrix(&capacity.up) || !matrix(&capacity.down) {
            return Err(Error::Input("reserve allocations must be finite nonnegative MW on the group, eligible-unit and operating axes".into()));
        }
        Ok(capacity)
    }

    fn market_assessment(
        &self,
        case: &crate::ScheduleCase,
        capacity: &ReserveCapacity,
    ) -> Result<MarketAssessment, Error> {
        let mut reported = MarketAssessment {
            shortfall: std::array::from_fn(|_| {
                vec![vec![0.; case.prices.len()]; self.groups.len()]
            }),
            revenue: 0.,
            cost: 0.,
            violation: 0.,
        };
        for (d, capacity) in [&capacity.up, &capacity.down].into_iter().enumerate() {
            for (k, group) in self.groups.iter().enumerate() {
                for (j, limits) in group.market.iter().enumerate() {
                    let market = limits[d];
                    let total: f64 = capacity[k].iter().map(|row| row[j]).sum();
                    let dt = case.grid[j + 1] - case.grid[j];
                    let shortfall = (market.requirement - total).max(0.);
                    reported.shortfall[d][k][j] = shortfall;
                    reported.violation = reported
                        .violation
                        .max((total - market.maximum) / market.maximum.max(1.));
                    reported.revenue += dt * market.price * total;
                    if let Some(price) = case.reserve_groups[k].shortfall_cost {
                        reported.cost += dt * price * shortfall;
                    } else {
                        reported.violation = reported
                            .violation
                            .max(shortfall / market.requirement.max(1.));
                    }
                }
            }
        }
        if !reported.revenue.is_finite() || !reported.cost.is_finite() {
            return Err(Error::Input(
                "reserve economics exceeds finite arithmetic".into(),
            ));
        }
        Ok(reported)
    }

    pub(crate) fn objective_values(
        &self,
        case: &crate::ScheduleCase,
        capacity: Option<&ReserveCapacity>,
    ) -> Result<(f64, f64), Error> {
        if self.groups.is_empty() && capacity.is_none() {
            return Ok((0., 0.));
        }
        let capacity = self.capacity(case, capacity)?;
        let market = self.market_assessment(case, &capacity)?;
        Ok((market.revenue, market.cost))
    }

    /// Evaluate allocation and hydraulics without a mathematical optimizer.
    pub(crate) fn assess(
        &self,
        problem: &PreparedProblem<'_>,
        schedule: &crate::Schedule,
        capacity: Option<&ReserveCapacity>,
    ) -> Result<ReserveCheck, Error> {
        let case = problem.case();
        let nt = case.prices.len();
        let mut shortfall = vec![vec![[0.; 2]; nt]; case.system.units.len()];
        let none = ReserveCheck {
            schedule: None,
            violation: 0.,
            shortfall: shortfall.clone(),
        };
        if self.groups.is_empty() && capacity.is_none() {
            return Ok(none);
        }
        let capacity = self.capacity(case, capacity)?;
        if self.groups.is_empty() {
            return Ok(none);
        }
        let market = self.market_assessment(case, &capacity)?;
        let mut error = market.violation;
        let layout = &problem.layout;
        let flow: Vec<Vec<_>> = schedule
            .unit_flow
            .iter()
            .enumerate()
            .map(|(g, row)| {
                let mesh = layout.plant(problem.data.topology.unit_plants[g]);
                mesh.grid[..mesh.dt.len()]
                    .iter()
                    .map(|&time| row[layout.unit_flow(g).cell_at(time)])
                    .collect()
            })
            .collect();
        let mut activated = [flow.clone(), flow.clone()];
        let controls = schedule.controls()?;
        let s = &case.system;
        for (d, allocation) in [&capacity.up, &capacity.down].into_iter().enumerate() {
            let mut power = vec![vec![0.; nt]; s.units.len()];
            let mut qualified_energy = vec![vec![0.; nt]; s.units.len()];
            for (k, group) in self.groups.iter().enumerate() {
                let spec = &case.reserve_groups[k];
                for j in 0..nt {
                    for (i, &g) in group.units.iter().enumerate() {
                        let reserve = allocation[k][i][j];
                        let on = controls.commitment[g][j];
                        let rating = s.units[g].power.max;
                        let capacity = if self.available[g][j] && on {
                            rating
                        } else {
                            0.
                        };
                        error = error.max((reserve - capacity) / rating.max(1.));
                        power[g][j] += reserve;
                        qualified_energy[g][j] += reserve * spec.activation_hours;
                    }
                }
            }
            for (g, unit) in s.units.iter().enumerate() {
                if let Some(qualification) = [unit.reserve.up_energy, unit.reserve.down_energy][d] {
                    for &used in &qualified_energy[g] {
                        error = error.max((used - qualification) / qualification.max(1.));
                    }
                }
            }
            for (p, members) in problem.data.topology.plant_units.iter().enumerate() {
                let Some(hours) = self.response_hours[p] else {
                    continue;
                };
                let mesh = layout.plant(p);
                let plant = &s.plants[p];
                let (source, target) = problem.data.topology.unit_nodes[members[0]];
                let tailwater = problem.data.topology.tailwater[p].as_deref();
                let station = Object::Plant(plant.name.clone());
                let sign = if d == 0 { 1. } else { -1. };
                for (t, &j) in mesh.interval.iter().enumerate() {
                    let mut units = Vec::new();
                    let mut requested_power = Vec::new();
                    let mut bounds = Vec::new();
                    let mut nominal = Vec::new();
                    let mut total_power = 0.;
                    let mut delta_power = 0.;
                    let time = mesh.grid[t] + mesh.dt[t] / 2.;
                    let power_rates = [Attribute::PowerRampUp, Attribute::PowerRampDown];
                    let flow_rates = [Attribute::FlowRampUp, Attribute::FlowRampDown];
                    for &g in members {
                        if !controls.commitment[g][j] {
                            continue;
                        }
                        let unit = &s.units[g];
                        let limits = &problem.data.operating.units[g][j];
                        let object = Object::Unit(unit.name.clone());
                        let q = flow[g][t];
                        let r = power[g][j];
                        let p = schedule.unit_power[g][t] + sign * (r + limits.reserve_margin[d]);
                        let response = response_allowance(
                            case,
                            &object,
                            &unit.operation.flow_ramp,
                            flow_rates,
                            time,
                            hours,
                            d,
                        )
                        .unwrap_or(f64::INFINITY);
                        let (lo, hi) = if d == 0 {
                            (q, q + response)
                        } else {
                            (q - response, q)
                        };
                        let lo = lo.max(limits.flow.min);
                        let hi = hi.min(limits.flow.max);
                        error = error.max((lo - hi) / unit.flow.max.max(1.));
                        bounds.push(crate::Bounds::new(lo.min(hi), hi));
                        if let Some(max) = response_allowance(
                            case,
                            &object,
                            &unit.operation.power_ramp,
                            power_rates,
                            time,
                            hours,
                            d,
                        ) {
                            error = error.max((r - max) / unit.power.max.max(1.));
                        }
                        let excess = (limits.power.min - p).max(p - limits.power.max);
                        error = error.max(excess / unit.power.max.max(1.));
                        shortfall[g][j][d] = excess.max(shortfall[g][j][d]);
                        units.push(g);
                        nominal.push(q);
                        requested_power.push(p);
                        total_power += p;
                        delta_power += r;
                    }
                    if units.is_empty() {
                        continue;
                    }
                    let power_scale = members
                        .iter()
                        .map(|&g| s.units[g].power.max)
                        .sum::<f64>()
                        .max(1.);
                    let flow_scale = members
                        .iter()
                        .map(|&g| s.units[g].flow.max)
                        .sum::<f64>()
                        .max(1.);
                    let limits = &problem.data.operating.plants[p][j];
                    error = error.max(
                        (limits.power.min - total_power).max(total_power - limits.power.max)
                            / power_scale,
                    );
                    if let Some(max) = response_allowance(
                        case,
                        &station,
                        &plant.operation.power_ramp,
                        power_rates,
                        time,
                        hours,
                        d,
                    ) {
                        error = error.max((delta_power - max) / power_scale);
                    }
                    let receiving =
                        schedule.head[target][layout.node(target).cell_at(mesh.grid[t])];
                    let outlet =
                        receiving.max(plant.outlet_head_floor.unwrap_or(f64::NEG_INFINITY));
                    let gross =
                        schedule.head[source][layout.node(source).cell_at(mesh.grid[t])] - outlet;
                    let point = StationResponse {
                        units: units.iter().map(|&g| &s.units[g]).collect(),
                        gross,
                        tailwater,
                        receiving,
                        requested_power,
                    };
                    let flows = point.solve(&nominal, &bounds);
                    for (&g, miss) in units.iter().zip(point.residual(&flows)) {
                        // Smaller misses are errors of the equation solver.
                        if miss.is_finite() && miss.abs() > EQUATION {
                            let miss = miss.abs() * s.units[g].power.max.max(1.);
                            shortfall[g][j][d] = miss.max(shortfall[g][j][d]);
                        }
                    }
                    error = error.max(point.violation(&flows));
                    let total: f64 = flows.iter().sum();
                    let delta = sign * (total - nominal.iter().sum::<f64>());
                    error = error
                        .max((limits.flow.min - total).max(total - limits.flow.max) / flow_scale);
                    if let Some(max) = response_allowance(
                        case,
                        &station,
                        &plant.operation.flow_ramp,
                        flow_rates,
                        time,
                        hours,
                        d,
                    ) {
                        error = error.max((delta - max) / flow_scale);
                    }
                    for (&g, flow) in units.iter().zip(flows) {
                        activated[d][g][t] = flow;
                    }
                }
            }
        }
        let [up_flow, down_flow] = activated;
        let [up_shortfall, down_shortfall] = market.shortfall;
        Ok(ReserveCheck {
            schedule: Some(ReserveSchedule {
                capacity: capacity.into_owned(),
                up_flow,
                down_flow,
                up_shortfall,
                down_shortfall,
                revenue: market.revenue,
                shortfall_cost: market.cost,
            }),
            violation: error,
            shortfall,
        })
    }
}

pub(crate) struct ReserveCheck {
    pub schedule: Option<ReserveSchedule>,
    /// Largest relative excess of any limit.
    pub violation: f64,
    /// Power that activation lacks, MW, by unit, operating interval and
    /// direction, up and down.
    pub shortfall: Vec<Vec<[f64; 2]>>,
}

struct StationResponse<'a> {
    units: Vec<&'a crate::Unit>,
    gross: f64,
    tailwater: Option<&'a crate::numerics::curve::CurveFamily>,
    /// Scheduled receiving level, m; activation does not move it.
    receiving: f64,
    requested_power: Vec<f64>,
}

impl StationResponse<'_> {
    fn heads<'a, D: DualNum<Primitive = f64> + Copy + 'a>(
        &'a self,
        q: &'a [D],
    ) -> impl Iterator<Item = D> + 'a {
        let total = q.iter().copied().fold(D::from(0.), |sum, q| sum + q);
        let receiving = D::from(self.receiving);
        let tail = self
            .tailwater
            .map_or(D::from(0.), |curve| curve.extended_value(total, receiving));
        let gross = self.gross;
        self.units
            .iter()
            .zip(q.iter().copied())
            .map(move |(unit, q)| D::from(gross) - tail - q * q * unit.loss_factor)
    }

    fn residual<D: DualNum<Primitive = f64> + Copy>(&self, q: &[D]) -> Vec<D> {
        self.units
            .iter()
            .zip(q.iter().zip(self.heads(q)))
            .zip(&self.requested_power)
            .map(|((unit, (&q, h)), &p)| {
                crate::hydraulics::machine::power_balance(unit, q, h, D::from(p))
                    / unit.power.max.max(1.)
            })
            .collect()
    }

    fn solve(&self, nominal: &[f64], bounds: &[crate::Bounds]) -> Vec<f64> {
        let mut selected = self.newton(nominal, bounds);
        let mut residual = self.violation(&selected);
        if residual > EQUATION {
            let midpoint: Vec<_> = bounds
                .iter()
                .map(|b| b.min + (b.max - b.min) / 2.)
                .collect();
            let alternative = self.newton(&midpoint, bounds);
            let alternative_residual = self.violation(&alternative);
            if alternative_residual < residual {
                selected = alternative;
                residual = alternative_residual;
            }
        }
        // A single unit permits a bracketed fallback even at a flat slope.
        if residual > EQUATION && bounds.len() == 1 {
            let (mut a, mut b) = (bounds[0].min, bounds[0].max);
            let mut fa = self.residual(&[a])[0];
            let fb = self.residual(&[b])[0];
            if fa.is_finite() && fb.is_finite() && fa.signum() != fb.signum() {
                for _ in 0..60 {
                    let q = a + (b - a) / 2.;
                    let r = self.residual(&[q])[0];
                    let next = self.violation(&[q]);
                    if next < residual {
                        selected[0] = q;
                        residual = next;
                    }
                    if residual <= ROUNDING || q == a || q == b || !r.is_finite() {
                        break;
                    }
                    if r.signum() == fa.signum() {
                        a = q;
                        fa = r;
                    } else {
                        b = q;
                    }
                }
            }
        }
        selected
    }

    fn newton(&self, q0: &[f64], bounds: &[crate::Bounds]) -> Vec<f64> {
        let mut q: Vec<_> = q0
            .iter()
            .zip(bounds)
            .map(|(&q, b)| q.clamp(b.min, b.max))
            .collect();
        let n = q.len();
        let norm = |v: &[f64]| v.iter().map(|x| x * x).sum::<f64>();
        let mut matrix = DMatrix::zeros(n, n);
        let mut dual = vec![Dual64::from_re(0.); n];
        for _ in 0..60 {
            let residual = self.residual(&q);
            let merit = norm(&residual);
            if merit <= ROUNDING * ROUNDING || !merit.is_finite() {
                break;
            }
            for (j, &value) in q.iter().enumerate() {
                dual[j] = Dual64::new(value, 0.);
            }
            for j in 0..n {
                dual[j].eps = 1.;
                for (i, f) in self.residual(&dual).iter().enumerate() {
                    matrix[(i, j)] = f.eps;
                }
                dual[j].eps = 0.;
            }
            let rhs = DVector::from_iterator(n, residual.iter().map(|f| -f));
            let Some(step) = matrix
                .clone()
                .lu()
                .solve(&rhs)
                .or_else(|| matrix.clone().svd(true, true).solve(&rhs, ROUNDING).ok())
            else {
                break;
            };
            let mut alpha = 1.;
            let mut next = None;
            for _ in 0..30 {
                let trial: Vec<_> = q
                    .iter()
                    .zip(step.iter())
                    .zip(bounds)
                    .map(|((&q, &dq), b)| (q + alpha * dq).clamp(b.min, b.max))
                    .collect();
                if norm(&self.residual(&trial)) < merit {
                    next = Some(trial);
                    break;
                }
                alpha *= 0.5;
            }
            let Some(trial) = next else {
                break;
            };
            q = trial;
        }
        q
    }

    fn violation(&self, q: &[f64]) -> f64 {
        let mut error = 0_f64;
        for (unit, (&q, h)) in self.units.iter().zip(q.iter().zip(self.heads(q))) {
            let eta = crate::hydraulics::machine::hydraulic_efficiency(unit, q, h);
            let head_scale = unit.head.max.abs().max(unit.head.min.abs()).max(1.);
            error = error
                .max((unit.head.min - h).max(h - unit.head.max) / head_scale)
                .max((unit.minimum_efficiency - eta).max(eta - 1.));
            if h < 0. && q > 0. {
                error = error.max(-q * h / (unit.flow.max.max(1.) * head_scale));
            }
            if let crate::Efficiency::Table(table) = &unit.efficiency {
                let low = table.envelope_data(h, false).value;
                let high = table.envelope_data(h, true).value;
                error = error.max((low - q).max(q - high) / unit.flow.max.max(1.));
            }
        }
        for value in self.residual(q) {
            error = error.max(if value.is_finite() {
                value.abs()
            } else {
                f64::INFINITY
            });
        }
        error
    }
}
