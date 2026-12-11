//! Simultaneous nonlinear water balances, pressure laws and operating equations.

mod coordinates;
pub(crate) use coordinates::{DispatchInitial, DispatchVariables};

use super::constitutive::{Equation, Nlp, PhysicalFunction, StorageHeadEquation, Term};
use super::{
    commitment::{DiscreteControls, Proposal},
    nlp,
};
use crate::operation::points::OperatingPoints;
use crate::{Error, PreparedProblem, deadline::Deadline, numerics::LinearForm};
use oximo::{expr::Expr, prelude::*};

pub(crate) struct Dispatch {
    pub problem: Nlp,
    pub variables: DispatchVariables,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum DispatchObjective {
    Revenue,
    FlowDistance,
}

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

pub(crate) fn build_dispatch(
    problem: &PreparedProblem<'_>,
    controls: &DiscreteControls,
    start: Option<&Proposal>,
    points: &OperatingPoints,
    objective: DispatchObjective,
    backend: nlp::Backend,
    deadline: Deadline,
) -> Result<Dispatch, Error> {
    deadline.check()?;
    let (case, topology, routing, operating) = (
        problem.case(),
        &problem.data.topology,
        &problem.routing,
        &problem.data.operating,
    );
    let layout = &problem.layout;
    let nc = case.prices.len();
    let initial = start
        .map(|p| DispatchInitial::new(problem, p))
        .transpose()?;
    let start = initial.as_ref();
    let commitment = &controls.unit_on;
    let s = &case.system;
    let (nr, nu) = (s.reservoirs.len(), s.units.len());
    let m = Model::new("hydropower dispatch");
    let nv: Vec<_> = (0..nr).map(|r| layout.node(r).grid.len()).collect();
    variable!(m,0.0 <= vv[k in 0..nv.iter().sum::<usize>()] <= 1.0);
    let v = rows(&nv, |k| vv[[k]]);
    let adjustable: Vec<_> = s
        .units
        .iter()
        .enumerate()
        .filter_map(|(g, u)| u.pump_characteristic.is_none().then_some(g))
        .collect();
    let pumps: Vec<_> = s
        .units
        .iter()
        .enumerate()
        .filter_map(|(g, u)| u.pump_characteristic.is_some().then_some(g))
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
    let q: Vec<Vec<_>> = (0..nu)
        .map(|g| {
            if let Some(i) = adjustable.iter().position(|&i| i == g) {
                layout
                    .unit_flow(g)
                    .interval
                    .iter()
                    .map(|&j| qc[[i, j]])
                    .collect()
            } else {
                let i = pumps.iter().position(|&i| i == g).unwrap();
                qp[i].clone()
            }
        })
        .collect();
    let nqt: Vec<_> = (0..s.tunnels.len())
        .map(|e| layout.tunnel(e).dt.len())
        .collect();
    variable!(m,qt_flat[k in 0..nqt.iter().sum::<usize>()]);
    let qt = rows(&nqt, |k| qt_flat[[k]]);
    let nhj: Vec<_> = (0..s.junctions.len())
        .map(|j| layout.node(nr + j).dt.len())
        .collect();
    variable!(m,hj_flat[k in 0..nhj.iter().sum::<usize>()]);
    let hj = rows(&nhj, |k| hj_flat[[k]]);
    let nqr: Vec<_> = routing
        .outlets
        .iter()
        .map(|&e| layout.outlet(e).unwrap().dt.len())
        .collect();
    variable!(m,qr_flat[k in 0..nqr.iter().sum::<usize>()]);
    let qr = rows(&nqr, |k| qr_flat[[k]]);
    variable!(m,0.<=gc[e in 0..routing.outlets.len(),j in 0..nc]<=1.);
    let ga: Vec<Vec<_>> = (0..routing.outlets.len())
        .map(|e| {
            layout
                .outlet(routing.outlets[e])
                .unwrap()
                .interval
                .iter()
                .map(|&j| gc[[e, j]])
                .collect()
        })
        .collect();
    let mut curves = Vec::new();
    let curve_index: Vec<_> = s
        .reservoirs
        .iter()
        .map(|r| {
            if !matches!(
                r.level,
                crate::StorageCurve::Polynomial { curvature: 0., .. }
            ) && r.level.trial_level(r.storage.min) != r.level.trial_level(r.storage.max)
            {
                let index = curves.len();
                curves.push(std::sync::Arc::new(r.level.clone()));
                Some(index)
            } else {
                None
            }
        })
        .collect();
    let nhm: Vec<_> = curve_index
        .iter()
        .enumerate()
        .filter_map(|(r, k)| k.map(|_| layout.node(r).dt.len()))
        .collect();
    variable!(m,hm_flat[k in 0..nhm.iter().sum::<usize>()]);
    let hm = rows(&nhm, |k| hm_flat[[k]]);
    let npt: Vec<_> = (0..nu)
        .map(|g| layout.plant(topology.unit_plants[g]).dt.len())
        .collect();
    let mut nht = 0;
    let ht_idx: Vec<Vec<Option<usize>>> = (0..nu)
        .map(|g| {
            let mesh = layout.plant(topology.unit_plants[g]);
            (0..mesh.dt.len())
                .map(|t| {
                    if commitment[g][mesh.interval[t]] {
                        let k = nht;
                        nht += 1;
                        Some(k)
                    } else {
                        None
                    }
                })
                .collect()
        })
        .collect();
    variable!(m,ht_flat[k in 0..nht]);
    let ht: Vec<Vec<_>> = ht_idx
        .iter()
        .map(|row| row.iter().map(|i| i.map(|k| ht_flat[[k]])).collect())
        .collect();
    // Electrical power is needed at the operating resolution, except
    // for local reserve activation or an implicit electrical conversion.
    // Sum the shaft work directly into one mean-power equation per interval.
    let mean_power: Vec<_> = s
        .units
        .iter()
        .enumerate()
        .map(|(g, u)| {
            npt[g] > nc
                && problem.data.reserves.groups.is_empty()
                && u.mode == crate::UnitMode::Generate
                && u.generator_efficiency_curve.is_none()
        })
        .collect();
    let mut n_power_on = 0;
    let pt_idx: Vec<Vec<Option<usize>>> = (0..nu)
        .map(|g| {
            if mean_power[g] {
                (0..nc)
                    .map(|j| {
                        if commitment[g][j] {
                            let k = n_power_on;
                            n_power_on += 1;
                            Some(k)
                        } else {
                            None
                        }
                    })
                    .collect()
            } else {
                let mesh = layout.plant(topology.unit_plants[g]);
                (0..mesh.dt.len())
                    .map(|t| {
                        if commitment[g][mesh.interval[t]] {
                            let k = n_power_on;
                            n_power_on += 1;
                            Some(k)
                        } else {
                            None
                        }
                    })
                    .collect()
            }
        })
        .collect();
    variable!(m,pt_flat[k in 0..n_power_on]);
    let pt: Vec<Vec<_>> = pt_idx
        .iter()
        .map(|row| row.iter().map(|i| i.map(|k| pt_flat[[k]])).collect())
        .collect();
    let machines: Vec<_> = s.units.iter().cloned().map(std::sync::Arc::new).collect();
    let curved_plants: Vec<_> = s
        .plants
        .iter()
        .enumerate()
        .filter_map(|(i, p)| p.tailwater_curve.as_ref().map(|_| i))
        .collect();
    let nhw: Vec<_> = curved_plants
        .iter()
        .map(|&p| layout.plant(p).dt.len())
        .collect();
    variable!(m,hw_flat[k in 0..nhw.iter().sum::<usize>()]);
    let hw = rows(&nhw, |k| hw_flat[[k]]);
    let level_reservoirs: Vec<_> = s
        .reservoirs
        .iter()
        .enumerate()
        .filter_map(|(r, reservoir)| {
            if matches!(reservoir.level, crate::StorageCurve::Table(_))
                && (problem.data.soft_limits.needs_level(r)
                    || operating.reservoirs[r]
                        .level_change
                        .iter()
                        .any(|c| c.up.is_some() || c.down.is_some()))
            {
                Some(r)
            } else {
                None
            }
        })
        .collect();
    variable!(m,hv[k in 0..level_reservoirs.len(),t in 0..nc+1]);
    let mut laws = Vec::new();
    let flow_scale = s
        .units
        .iter()
        .map(|u| u.flow.max)
        .chain(s.tunnels.iter().map(|e| e.capacity))
        .chain(s.rivers.iter().map(|r| r.capacity))
        .fold(1.0, f64::max);
    let unit_scale: Vec<_> = s.units.iter().map(|u| u.flow.max.max(1.)).collect();
    let tunnel_scale: Vec<_> = s.tunnels.iter().map(|e| e.capacity.max(1.)).collect();
    let river_scale: Vec<_> = s.rivers.iter().map(|r| r.capacity.max(1.)).collect();
    let zero = || -> Expr<'_> { Expr::constant(v[0][0].arena(), 0.0).into() };
    let mut river_columns = Vec::new();
    for (u, row) in q.iter().enumerate() {
        for &value in row {
            river_columns.push(Expr::from(value * unit_scale[u]));
        }
    }
    for e in 0..s.tunnels.len() {
        for &flow in &qt[e] {
            river_columns.push((flow * tunnel_scale[e]).into());
        }
    }
    for (k, &e) in routing.outlets.iter().enumerate() {
        deadline.check()?;
        let mesh = layout.outlet(e).unwrap();
        for (t, &withdrawal) in qr[k].iter().enumerate() {
            let lower = if s.rivers[e].law.is_delta() {
                -operating.river_capacity[e][mesh.interval[t]] / river_scale[e]
            } else {
                0.
            };
            if s.rivers[e].law.is_delta() {
                m.set_bounds(
                    withdrawal,
                    lower,
                    operating.river_capacity[e][mesh.interval[t]] / river_scale[e],
                )?;
            }
            // A nonnegative gate and rating already give nonnegative outlet
            // withdrawal. Total-release bounds below impose capacity. Repeating
            // these as withdrawal bounds makes closed outlets degenerate.
            m.set_initial(
                withdrawal,
                start
                    .map_or(0., |p| p.river_withdrawal[e][t] / river_scale[e])
                    .clamp(
                        lower,
                        operating.river_capacity[e][mesh.interval[t]] / river_scale[e],
                    ),
            )?;
            river_columns.push(Expr::from(withdrawal * river_scale[e]));
        }
    }
    variable!(m,rf[k in 0..routing.transfers.len()]);
    let mut reference_columns: Vec<_> = start.map_or(vec![0.; routing.primary_columns], |p| {
        p.flow
            .iter()
            .flatten()
            .copied()
            .chain(p.tunnel_flow.iter().flatten().copied())
            .chain(
                routing
                    .outlets
                    .iter()
                    .flat_map(|&e| p.river_withdrawal[e].iter().copied()),
            )
            .collect()
    });
    for (k, e) in routing.transfers.iter().enumerate() {
        deadline.check()?;
        match e {
            crate::river::TransferEquation::Linear { flow } => {
                let value = flow.value(&reference_columns);
                reference_columns.push(value);
                m.set_initial(rf[[k]], value / flow_scale)?;
                let input = nlp::linear_expression(flow, &river_columns, zero());
                constraint!(m, rf[[k]] - input / flow_scale == 0.);
            }
            crate::river::TransferEquation::Fraction { flow, fraction, .. } => {
                let q0 = flow.value(&reference_columns);
                let value = fraction.data(q0).value;
                reference_columns.push(value);
                m.set_initial(rf[[k]], value / flow_scale)?;
                let input = nlp::linear_expression(flow, &river_columns, zero());
                laws.push(Equation {
                    linear: LinearForm::variable(rf[[k]].var_id().unwrap().index(), -flow_scale),
                    terms: vec![Term {
                        function: PhysicalFunction::Transfer(fraction.clone()),
                        inputs: [
                            nlp::linear_form(&m, input)?,
                            Default::default(),
                            Default::default(),
                        ],
                        weight: 1.,
                    }],
                    bounds: crate::Bounds::new(0., 0.),
                });
            }
        }
        river_columns.push((rf[[k]] * flow_scale).into());
    }
    problem.observations.constrain(&m, &river_columns, zero());
    let river_on: Vec<Vec<_>> = controls
        .river_on
        .iter()
        .map(|row| {
            row.iter()
                .map(|&on| zero() + if on { 1. } else { 0. })
                .collect()
        })
        .collect();
    let river_starts: Vec<Vec<_>> = controls
        .river_on
        .iter()
        .enumerate()
        .map(|(k, row)| {
            row.iter()
                .enumerate()
                .map(|(t, &on)| {
                    let prior = if t == 0 {
                        problem.observations.domains[k].initial_on
                    } else {
                        row[t - 1]
                    };
                    zero() + if on && !prior { 1. } else { 0. }
                })
                .collect()
        })
        .collect();
    let river_transition_cost =
        problem
            .observations
            .constrain_states(&m, &river_columns, &river_on, &river_starts, zero());
    for (i, series) in routing.releases.iter().enumerate() {
        deadline.check()?;
        for (k, rate) in series.rates.iter().enumerate() {
            let period = case
                .grid
                .partition_point(|time| *time <= series.grid[k])
                .saturating_sub(1)
                .min(nc - 1);
            let release = crate::optimization::nlp::linear_expression(rate, &river_columns, zero());
            constraint!(
                m,
                release / flow_scale <= operating.river_capacity[i][period] / flow_scale
            );
        }
    }
    let nvs: usize = routing
        .storage_step
        .iter()
        .flatten()
        .map(|steps| steps.len().saturating_sub(1))
        .sum();
    variable!(m,0.0 <= vs_flat[k in 0..nvs] <= 1.0);
    let mut vs_cursor = 0;
    let mut substep_chains: Vec<(usize, Vec<usize>, usize)> = Vec::new();
    let mut storage_paths: Vec<Vec<Vec<(f64, Expr<'_>)>>> = vec![Vec::new(); nr];
    let reservoir_outlets: Vec<Vec<usize>> = (0..nr)
        .map(|r| {
            routing
                .outlets
                .iter()
                .enumerate()
                .filter_map(|(k, &e)| (s.rivers[e].source == s.reservoirs[r].name).then_some(k))
                .collect()
        })
        .collect();
    for (r, reservoir) in s.reservoirs.iter().enumerate() {
        deadline.check()?;
        let mesh = layout.node(r);
        let nt = mesh.dt.len();
        let range = reservoir.storage.max - reservoir.storage.min;
        if range <= 0. {
            return Err(Error::Input(format!(
                "{}: positive storage range required",
                reservoir.name
            )));
        }
        for (t, &volume) in v[r].iter().enumerate() {
            let bounds = match mesh.vertices.binary_search(&t) {
                Ok(j) => operating.reservoirs[r].storage[j],
                Err(_) => operating.reservoirs[r].interval_storage[mesh.interval[t]],
            };
            m.set_bounds(
                volume,
                (bounds.min - reservoir.storage.min) / range,
                (bounds.max - reservoir.storage.min) / range,
            )?;
        }
        let initial = (reservoir.initial_storage - reservoir.storage.min) / range;
        m.fix(v[r][0], initial)?;
        let mut v_guess = Vec::with_capacity(v[r].len());
        for (t, &volume) in v[r].iter().enumerate() {
            let guess = start
                .map_or(initial, |p| {
                    (p.storage[r][t] - reservoir.storage.min) / range
                })
                .clamp(0., 1.);
            m.set_initial(volume, guess)?;
            v_guess.push(guess);
        }
        for t in 0..nc {
            let change = (v[r][mesh.vertices[t + 1]] - v[r][mesh.vertices[t]]) * range;
            if let Some(up) = operating.reservoirs[r].volume_change[t].up {
                constraint!(m, change <= up);
            }
            if let Some(down) = operating.reservoirs[r].volume_change[t].down {
                constraint!(m, -change <= down);
            }
        }
        storage_paths[r].reserve(nt);
        for t in 0..nt {
            let mut local_net = zero() + operating.reservoirs[r].inflow[mesh.interval[t]];
            for &(u, sign) in &topology.incidence[r] {
                local_net = local_net
                    + q[u][layout.unit_flow(u).cell_at(mesh.grid[t])] * (sign * unit_scale[u]);
            }
            for &(e, sign) in &topology.tunnel_incidence[r] {
                local_net = local_net + qt[e][t] * (sign * tunnel_scale[e]);
            }
            let steps = &routing.storage_step[r][t];
            if steps.is_empty() {
                let net = local_net
                    + crate::optimization::nlp::linear_expression(
                        &routing.reservoir_net[r][t],
                        &river_columns,
                        zero(),
                    );
                let rate = (v[r][t + 1] - v[r][t]) * (range / (3600. * mesh.dt[t]));
                constraint!(
                    m,
                    name = format!("water_balance[{r},{t}]"),
                    rate - net == 0.0
                );
                storage_paths[r].push(vec![
                    (0., (v[r][t] * range + reservoir.storage.min).into()),
                    (1., (v[r][t + 1] * range + reservoir.storage.min).into()),
                ]);
            } else {
                for &ok in &reservoir_outlets[r] {
                    local_net = local_net - river_columns[routing.columns.outlets[ok].start + t];
                }
                let ibounds = operating.reservoirs[r].interval_storage[mesh.interval[t]];
                let lo = (ibounds.min - reservoir.storage.min) / range;
                let hi = (ibounds.max - reservoir.storage.min) / range;
                let k = steps.len();
                let mut cell_vars = Vec::with_capacity(k + 1);
                cell_vars.push(v[r][t]);
                for j in 1..k {
                    let sv = vs_flat[[vs_cursor]];
                    vs_cursor += 1;
                    m.set_bounds(sv, lo, hi)?;
                    let (fraction, correction) = &routing.storage_shape[r][t][j];
                    let guess = (v_guess[t] * (1. - fraction)
                        + v_guess[t + 1] * fraction
                        + correction.value(&reference_columns) / range)
                        .clamp(lo, hi);
                    m.set_initial(sv, guess)?;
                    cell_vars.push(sv);
                }
                cell_vars.push(v[r][t + 1]);
                if k > 1 {
                    substep_chains.push((
                        cell_vars[0].var_id().unwrap().index(),
                        cell_vars[1..k]
                            .iter()
                            .map(|var| var.var_id().unwrap().index())
                            .collect(),
                        cell_vars[k].var_id().unwrap().index(),
                    ));
                }
                for (j, (dt_sub, arrival_vol)) in steps.iter().enumerate() {
                    let denom = 3600. * dt_sub;
                    let rate = (cell_vars[j + 1] - cell_vars[j]) * (range / denom);
                    let arrival =
                        nlp::linear_expression(arrival_vol, &river_columns, zero()) / denom;
                    constraint!(
                        m,
                        name = format!("water_balance[{r},{t},{j}]"),
                        rate - local_net - arrival == 0.0
                    );
                }
                let path = routing.storage_shape[r][t]
                    .iter()
                    .zip(&cell_vars)
                    .map(|((fraction, _), &sv)| {
                        (*fraction, (sv * range + reservoir.storage.min).into())
                    })
                    .collect();
                storage_paths[r].push(path);
            }
        }
    }
    let mut vertex_levels = vec![vec![zero(); nc + 1]; nr];
    for (r, reservoir) in s.reservoirs.iter().enumerate() {
        deadline.check()?;
        let mesh = layout.node(r);
        if !operating.reservoirs[r]
            .level_change
            .iter()
            .any(|c| c.up.is_some() || c.down.is_some())
            && !problem.data.soft_limits.needs_level(r)
        {
            continue;
        }
        let range = reservoir.storage.max - reservoir.storage.min;
        let mut levels: Vec<Expr<'_>> = Vec::new();
        for t in 0..=nc {
            let volume: Expr<'_> = (v[r][mesh.vertices[t]] * range + reservoir.storage.min).into();
            let level = match &reservoir.level {
                crate::StorageCurve::Polynomial {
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
                crate::StorageCurve::Table(c) => {
                    let k = level_reservoirs.iter().position(|&i| i == r).unwrap();
                    m.set_initial(
                        hv[[k, t]],
                        reservoir.level.trial_level(reservoir.initial_storage) / 100.,
                    )?;
                    laws.push(Equation {
                        linear: LinearForm::variable(hv[[k, t]].var_id().unwrap().index(), -1.),
                        terms: vec![Term {
                            function: PhysicalFunction::Table(std::sync::Arc::new(c.clone())),
                            inputs: [
                                LinearForm {
                                    constant: reservoir.storage.min,
                                    coefficients: std::collections::BTreeMap::from([(
                                        v[r][mesh.vertices[t]].var_id().unwrap().index(),
                                        range,
                                    )]),
                                },
                                Default::default(),
                                Default::default(),
                            ],
                            weight: 1. / 100.,
                        }],
                        bounds: crate::Bounds::new(0., 0.),
                    });
                    (hv[[k, t]] * 100.).into()
                }
            };
            levels.push(level);
        }
        vertex_levels[r].clone_from(&levels);
        for t in 0..nc {
            let change = (levels[t + 1] - levels[t]) / 100.;
            if let Some(up) = operating.reservoirs[r].level_change[t].up {
                constraint!(m, change <= up / 100.);
            }
            if let Some(down) = operating.reservoirs[r].level_change[t].down {
                constraint!(m, -change <= down / 100.);
            }
        }
    }
    for (j, junction) in s.junctions.iter().enumerate() {
        let node = nr + j;
        let mesh = layout.node(node);
        for t in 0..mesh.dt.len() {
            m.set_bounds(hj[j][t], junction.head.min / 100., junction.head.max / 100.)?;
            m.set_initial(
                hj[j][t],
                start
                    .map_or((junction.head.min + junction.head.max) / 2., |p| {
                        p.head[node][t]
                    })
                    .clamp(junction.head.min, junction.head.max)
                    / 100.,
            )?;
            let mut net = zero();
            for &(u, sign) in &topology.incidence[node] {
                net =
                    net + q[u][layout.unit_flow(u).cell_at(mesh.grid[t])] * (sign * unit_scale[u]);
            }
            for &(e, sign) in &topology.tunnel_incidence[node] {
                net = net + qt[e][t] * (sign * tunnel_scale[e]);
            }
            constraint!(
                m,
                name = format!("junction_balance[{j},{t}]"),
                net / flow_scale == 0.
            );
        }
    }
    let mut head = Vec::new();
    for (r, reservoir) in s.reservoirs.iter().enumerate() {
        deadline.check()?;
        let mesh = layout.node(r);
        let mut values: Vec<Expr<'_>> = Vec::with_capacity(mesh.dt.len());
        for t in 0..mesh.dt.len() {
            let c = &reservoir.level;
            let vertices = &storage_paths[r][t];
            let level = {
                let lo = c.trial_level(reservoir.storage.min);
                let hi = c.trial_level(reservoir.storage.max);
                if let crate::StorageCurve::Polynomial {
                    reference_volume,
                    elevation,
                    slope,
                    curvature: 0.,
                } = c
                {
                    let mean = vertices.windows(2).fold(zero(), |value, w| {
                        value + (w[0].1 + w[1].1) * ((w[1].0 - w[0].0) * 0.5)
                    });
                    zero() + *elevation + (mean - *reference_volume) * *slope
                } else if let Some(k) = curve_index[r] {
                    m.set_bounds(hm[k][t], lo / 100., hi / 100.)?;
                    let (before, after) = start.map_or(
                        (reservoir.initial_storage, reservoir.initial_storage),
                        |p| (p.storage[r][t], p.storage[r][t + 1]),
                    );
                    m.set_initial(
                        hm[k][t],
                        start
                            .map_or(c.trial_mean_level(before, after), |p| p.head[r][t])
                            .clamp(lo, hi)
                            / 100.,
                    )?;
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
                    laws.push(
                        StorageHeadEquation {
                            curve: curves[k].clone(),
                            vertices: path,
                            head: hm[k][t].var_id().unwrap().index(),
                            head_scale: 100.,
                        }
                        .into(),
                    );
                    Expr::from(hm[k][t] * 100.)
                } else {
                    // A nondecreasing curve with equal endpoint levels is constant
                    // throughout the allowed storage range; no unknown head is needed.
                    zero() + lo
                }
            };
            values.push(level);
        }
        head.push(values);
    }
    head.extend(
        hj.iter()
            .map(|row| row.iter().map(|&h| Expr::from(h * 100.)).collect()),
    );
    head.extend(
        s.boundaries
            .iter()
            .enumerate()
            .map(|(i, b)| vec![zero() + b.head; layout.node(nr + s.junctions.len() + i).dt.len()]),
    );
    let operating_head: Vec<Vec<_>> = (0..nc)
        .map(|j| {
            head.iter()
                .enumerate()
                .map(|(n, row)| {
                    let mesh = layout.node(n);
                    mesh.cells[j].clone().fold(zero(), |sum, k| {
                        sum + row[k] * (mesh.dt[k] / mesh.duration[j])
                    })
                })
                .collect()
        })
        .collect();
    let head_at = |node: usize, time: f64| head[node][layout.node(node).cell_at(time)];
    // Reservoir outlet laws share the same interval mean heads as machines
    // and tunnels. Square-root lifts keep wet outlet derivatives finite.
    let nroot: Vec<_> = routing
        .outlets
        .iter()
        .map(|&e| {
            if matches!(
                s.rivers[e].law,
                crate::RiverLaw::Orifice { .. } | crate::RiverLaw::Weir { .. }
            ) {
                layout.outlet(e).unwrap().dt.len()
            } else {
                0
            }
        })
        .collect();
    variable!(m,root_flat[k in 0..nroot.iter().sum::<usize>()]>=0.);
    let root = rows(&nroot, |k| root_flat[[k]]);
    for (k, &e) in routing.outlets.iter().enumerate() {
        deadline.check()?;
        let river = &s.rivers[e];
        let mesh = layout.outlet(e).unwrap();
        let source = s
            .reservoirs
            .iter()
            .position(|r| r.name == river.source)
            .unwrap();
        for t in 0..mesh.dt.len() {
            let gate = operating.river_gate[e][mesh.interval[t]];
            m.set_bounds(ga[k][t], gate.min, gate.max)?;
            m.set_initial(
                ga[k][t],
                start
                    .map_or((gate.min + gate.max) / 2., |p| p.river_opening[e][t])
                    .clamp(gate.min, gate.max),
            )?;
            let h = head_at(source, mesh.grid[t]);
            let withdrawal = qr[k][t] * river_scale[e];
            match &river.law {
                crate::RiverLaw::Controlled => {
                    constraint!(
                        m,
                        withdrawal
                            - ga[k][t]
                                * (operating.river_capacity[e][mesh.interval[t]]
                                    - operating.river_inflow[e][mesh.interval[t]])
                            == 0.
                    );
                }
                crate::RiverLaw::Delta { curve, reference } => {
                    let target = s
                        .reservoirs
                        .iter()
                        .position(|r| r.name == river.target)
                        .unwrap();
                    let href = match reference {
                        crate::ReferenceLevel::Upstream => h,
                        crate::ReferenceLevel::Downstream => head_at(target, mesh.grid[t]),
                    };
                    laws.push(Equation {
                        linear: LinearForm::variable(
                            qr[k][t].var_id().unwrap().index(),
                            -river_scale[e],
                        ),
                        terms: vec![Term {
                            function: PhysicalFunction::LevelFlow(std::sync::Arc::new(
                                curve.clone(),
                            )),
                            inputs: [
                                nlp::linear_form(&m, h - head_at(target, mesh.grid[t]))?,
                                nlp::linear_form(&m, href)?,
                                Default::default(),
                            ],
                            weight: 1.,
                        }],
                        bounds: crate::Bounds::new(0., 0.),
                    });
                    m.fix(ga[k][t], 0.)?;
                }
                crate::RiverLaw::Level { curve } => {
                    laws.push(Equation {
                        linear: LinearForm::variable(
                            qr[k][t].var_id().unwrap().index(),
                            -river_scale[e],
                        ),
                        terms: vec![Term {
                            function: PhysicalFunction::OutletTable(std::sync::Arc::new(
                                curve.clone(),
                            )),
                            inputs: [
                                nlp::linear_form(&m, h)?,
                                nlp::linear_form(&m, ga[k][t].into())?,
                                Default::default(),
                            ],
                            weight: 1.,
                        }],
                        bounds: crate::Bounds::new(0., 0.),
                    });
                }
                crate::RiverLaw::Orifice {
                    coefficient,
                    crest,
                    allow_dry,
                }
                | crate::RiverLaw::Weir {
                    coefficient,
                    crest,
                    allow_dry,
                } => {
                    let reservoir = &s.reservoirs[source];
                    let lo = (reservoir.level.trial_level(reservoir.storage.min) - crest)
                        .max(0.)
                        .sqrt();
                    let hi = (reservoir.level.trial_level(reservoir.storage.max) - crest)
                        .max(0.)
                        .sqrt();
                    m.set_bounds(root[k][t], lo, hi)?;
                    m.set_initial(
                        root[k][t],
                        start
                            .map_or((lo + hi) / 2., |p| {
                                (p.head[source][t] - crest).max(0.).sqrt()
                            })
                            .clamp(lo, hi),
                    )?;
                    let depth = h - *crest;
                    let wet_depth = if *allow_dry {
                        (depth + depth.abs()) * 0.5
                    } else {
                        depth
                    };
                    if lo < hi {
                        constraint!(m, (root[k][t].square() - wet_depth) / 100. == 0.);
                    }
                    let discharge: Expr<'_> = if matches!(river.law, crate::RiverLaw::Weir { .. }) {
                        ((root[k][t] * root[k][t] * root[k][t]) * *coefficient).into()
                    } else {
                        (root[k][t] * ga[k][t] * *coefficient).into()
                    };
                    constraint!(m, withdrawal - discharge == 0.);
                }
            }
        }
    }
    variable!(m,band_floor[k in 0..problem.level_windows.bands.len()]);
    for (k, band) in problem.level_windows.bands.iter().enumerate() {
        let i = band.reservoir;
        let r = &s.reservoirs[i];
        m.set_bounds(
            band_floor[[k]],
            band.floor.min / 100.,
            band.floor.max / 100.,
        )?;
        m.set_initial(
            band_floor[[k]],
            r.level
                .trial_level(r.initial_storage)
                .clamp(band.floor.min, band.floor.max)
                / 100.,
        )?;
        let curve = std::sync::Arc::new(r.level.clone());
        for point in &band.points {
            let (t, fraction) = (point.interval, point.fraction);
            let path = &storage_paths[i][t];
            let j = path
                .partition_point(|v| v.0 <= fraction)
                .saturating_sub(1)
                .min(path.len() - 2);
            let w = (fraction - path[j].0) / (path[j + 1].0 - path[j].0);
            let volume = path[j].1 * (1. - w) + path[j + 1].1 * w;
            let input = nlp::linear_form(&m, volume)?;
            laws.push(Equation {
                linear: LinearForm::variable(band_floor[[k]].var_id().unwrap().index(), -1.),
                terms: vec![Term {
                    function: PhysicalFunction::StorageMean(curve.clone()),
                    inputs: [input.clone(), input, Default::default()],
                    weight: 1. / 100.,
                }],
                bounds: crate::Bounds::new(0., band.max_change / 100.),
            });
        }
    }
    let initial_head: Vec<_> = s
        .reservoirs
        .iter()
        .map(|r| r.level.trial_level(r.initial_storage))
        .chain(s.junctions.iter().map(|j| (j.head.min + j.head.max) / 2.))
        .chain(s.boundaries.iter().map(|b| b.head))
        .collect();
    for e in 0..s.tunnels.len() {
        let mesh = layout.tunnel(e);
        let (source, target) = topology.tunnel_nodes[e];
        let dh = initial_head[source] - initial_head[target];
        for (t, &tunnel_flow) in qt[e].iter().enumerate() {
            let interval = &operating.tunnels[e][mesh.interval[t]];
            let law = &interval.positions[controls.gate_position[e][mesh.interval[t]]];
            let guess = dh.signum() * (dh.abs() / law.resistance).sqrt();
            let capacity = if law.opening == 0. {
                0.
            } else {
                interval.capacity / tunnel_scale[e]
            };
            m.set_bounds(
                tunnel_flow,
                if topology.tunnel_outfalls[e].is_some() {
                    0.
                } else {
                    -capacity
                },
                capacity,
            )?;
            m.set_initial(
                tunnel_flow,
                start
                    .map_or(guess / tunnel_scale[e], |p| {
                        p.tunnel_flow[e][t] / tunnel_scale[e]
                    })
                    .clamp(
                        if topology.tunnel_outfalls[e].is_some() {
                            0.
                        } else {
                            -capacity
                        },
                        capacity,
                    ),
            )?;
            if law.opening > 0. {
                let flow = tunnel_flow * tunnel_scale[e];
                let pressure = (head_at(source, mesh.grid[t]) - head_at(target, mesh.grid[t]))
                    - flow * flow.abs() * law.resistance;
                constraint!(
                    m,
                    name = format!("pressure_loss[{e},{t}]"),
                    pressure / 100. == 0.
                );
            }
        }
    }
    let mut tailwater = (0..s.plants.len())
        .map(|p| vec![zero(); layout.plant(p).dt.len()])
        .collect::<Vec<_>>();
    for (k, &p) in curved_plants.iter().enumerate() {
        let mesh = layout.plant(p);
        let curve = std::sync::Arc::new(s.plants[p].tailwater_curve.as_ref().unwrap().clone());
        for t in 0..mesh.dt.len() {
            let mut total = LinearForm::default();
            for &g in &topology.plant_units[p] {
                total.coefficients.insert(
                    q[g][layout.unit_flow(g).cell_at(mesh.grid[t])]
                        .var_id()
                        .unwrap()
                        .index(),
                    unit_scale[g],
                );
            }
            m.set_initial(
                hw[k][t],
                start.map_or(curve.values()[0], |start| {
                    curve.extended_value(
                        topology.plant_units[p]
                            .iter()
                            .map(|&g| start.flow[g][layout.unit_flow(g).cell_at(mesh.grid[t])])
                            .sum(),
                    )
                }) / 100.,
            )?;
            laws.push(Equation {
                linear: LinearForm::variable(hw[k][t].var_id().unwrap().index(), -1.),
                terms: vec![Term {
                    function: PhysicalFunction::Table(curve.clone()),
                    inputs: [total, Default::default(), Default::default()],
                    weight: 1. / 100.,
                }],
                bounds: crate::Bounds::new(0., 0.),
            });
            tailwater[p][t] = (hw[k][t] * 100.).into();
        }
    }
    let mut all_power = Vec::new();
    let mut all_flow = Vec::new();
    let mut all_on = Vec::new();
    let mut all_starts = Vec::new();
    let mut all_stops = Vec::new();
    let mut revenue = zero();
    for (i, u) in s.units.iter().enumerate() {
        deadline.check()?;
        let mesh = layout.plant(topology.unit_plants[i]);
        let mut energy = Vec::new();
        let mut initial_power = 0.;
        let (source, target) = topology.unit_nodes[i];
        let mut powers = Vec::new();
        let mut flows = Vec::new();
        let mut states = Vec::new();
        let mut starts = Vec::new();
        let mut stops = Vec::new();
        for t in 0..mesh.dt.len() {
            let limits = &operating.units[i][mesh.interval[t]];
            let on = commitment[i][mesh.interval[t]];
            let (lo, hi) = if on {
                (
                    limits.flow.min / unit_scale[i],
                    limits.flow.max / unit_scale[i],
                )
            } else {
                (0., 0.)
            };
            m.set_bounds(q[i][layout.unit_flow(i).cell_at(mesh.grid[t])], lo, hi)?;
            m.set_initial(
                q[i][layout.unit_flow(i).cell_at(mesh.grid[t])],
                start
                    .map_or((lo + hi) / 2., |p| {
                        p.flow[i][layout.unit_flow(i).cell_at(mesh.grid[t])] / unit_scale[i]
                    })
                    .clamp(lo, hi),
            )?;
            let flow: Expr<'_> =
                (q[i][layout.unit_flow(i).cell_at(mesh.grid[t])] * unit_scale[i]).into();
            let plant = topology.unit_plants[i];
            let p = &s.plants[plant];
            let outlet = p
                .outlet_head_floor
                .map_or(head_at(target, mesh.grid[t]), |floor| {
                    (head_at(target, mesh.grid[t])
                        + floor
                        + (head_at(target, mesh.grid[t]) - floor).abs())
                        * 0.5
                });
            let net_head = (head_at(source, mesh.grid[t])
                - outlet
                - tailwater[plant][t]
                - flow.square() * u.loss_factor)
                * u.mode.power_sign();
            if t == mesh.cells[mesh.interval[t]].start
                && let Some(reference) = &topology.gross_heads[i]
            {
                let gross = (operating_head[mesh.interval[t]][reference.source]
                    - operating_head[mesh.interval[t]][reference.target])
                    * u.mode.power_sign();
                if on {
                    if let Some(lo) = limits.gross_head_min {
                        constraint!(m, gross / 100. >= lo / 100.);
                    }
                    if let Some(hi) = limits.gross_head_max {
                        constraint!(m, gross / 100. <= hi / 100.);
                    }
                }
                if u.operation.transitions(&commitment[i], mesh.interval[t]).0
                    && let Some(lo) = limits.startup_gross_head_min
                {
                    let mut equation = Equation {
                        linear: Default::default(),
                        terms: Vec::new(),
                        bounds: crate::Bounds::new(lo / 100., f64::INFINITY),
                    };
                    for (node, sign) in [
                        (reference.source, u.mode.power_sign()),
                        (reference.target, -u.mode.power_sign()),
                    ] {
                        if node < nr {
                            let r = &s.reservoirs[node];
                            let range = r.storage.max - r.storage.min;
                            let volume = nlp::linear_form(
                                &m,
                                (v[node][layout.node(node).vertices[mesh.interval[t]]] * range
                                    + r.storage.min)
                                    .into(),
                            )?;
                            equation.terms.push(Term {
                                function: PhysicalFunction::StorageMean(std::sync::Arc::new(
                                    r.level.clone(),
                                )),
                                inputs: [volume.clone(), volume, Default::default()],
                                weight: sign / 100.,
                            });
                        } else {
                            equation.linear.constant +=
                                sign * s.boundaries[node - nr - s.junctions.len()].head / 100.;
                        }
                    }
                    laws.push(equation);
                }
            }
            let scale = u.power.max.max(1.);
            let operating_t = mesh.interval[t];
            let power: Expr<'_> = if on {
                let head_var = ht[i][t].unwrap();
                let power_var = pt[i][if mean_power[i] { operating_t } else { t }].unwrap();
                m.set_bounds(head_var, u.head.min / 100., u.head.max / 100.)?;
                m.set_bounds(
                    power_var,
                    limits.power.min / scale,
                    limits.power.max / scale,
                )?;
                let upstream = start.map_or(initial_head[source], |p| {
                    p.head[source][layout.node(source).cell_at(mesh.grid[t])]
                });
                let downstream = start
                    .map_or(initial_head[target], |p| {
                        p.head[target][layout.node(target).cell_at(mesh.grid[t])]
                    })
                    .max(p.outlet_head_floor.unwrap_or(f64::NEG_INFINITY));
                let total_flow = topology.plant_units[plant]
                    .iter()
                    .map(|&g| {
                        start.map_or((s.units[g].flow.min + s.units[g].flow.max) / 2., |p| {
                            p.flow[g][layout.unit_flow(g).cell_at(mesh.grid[t])]
                        })
                    })
                    .sum();
                let tail = p
                    .tailwater_curve
                    .as_ref()
                    .map_or(0., |c| c.extended_value(total_flow));
                let q0 = start
                    .map_or((u.flow.min + u.flow.max) / 2., |p| {
                        p.flow[i][layout.unit_flow(i).cell_at(mesh.grid[t])]
                    })
                    .clamp(u.flow.min, u.flow.max);
                let h0 = ((upstream - downstream - tail - u.loss_factor * q0 * q0)
                    * u.mode.power_sign())
                .clamp(u.head.min, u.head.max);
                m.set_initial(head_var, h0 / 100.)?;
                let guess = u.trial_power(q0, h0);
                let p0 = if guess.is_finite() {
                    guess.clamp(limits.power.min, limits.power.max)
                } else {
                    (u.power.min + u.power.max) / 2.
                };

                constraint!(m, head_var - net_head / 100. == 0.);
                if u.head.min < 0. {
                    constraint!(m, flow * head_var / unit_scale[i] >= 0.);
                }
                let q_form = LinearForm::variable(
                    q[i][layout.unit_flow(i).cell_at(mesh.grid[t])]
                        .var_id()
                        .unwrap()
                        .index(),
                    unit_scale[i],
                );
                let h_form = LinearForm::variable(head_var.var_id().unwrap().index(), 100.);
                if mean_power[i] {
                    laws.extend(Equation::power_limits(
                        machines[i].clone(),
                        q_form.clone(),
                        h_form.clone(),
                        limits,
                        operating.machine_domains[i],
                    ));
                    let weight = mesh.dt[t] / mesh.duration[operating_t] / scale;
                    energy.push(Term {
                        function: PhysicalFunction::ShaftPower(machines[i].clone()),
                        inputs: [q_form, h_form, Default::default()],
                        weight,
                    });
                    initial_power += p0 * weight;
                    if t + 1 == mesh.cells[operating_t].end {
                        m.set_initial(
                            power_var,
                            initial_power.clamp(limits.power.min / scale, limits.power.max / scale),
                        )?;
                        laws.push(Equation {
                            linear: LinearForm::variable(power_var.var_id().unwrap().index(), -1.),
                            terms: std::mem::take(&mut energy),
                            bounds: crate::Bounds::new(0., 0.),
                        });
                        initial_power = 0.;
                    }
                } else {
                    m.set_initial(power_var, p0 / scale)?;
                    laws.extend(Equation::production(
                        machines[i].clone(),
                        q_form,
                        h_form,
                        LinearForm::variable(power_var.var_id().unwrap().index(), scale),
                        unit_scale[i],
                        scale,
                        operating.machine_domains[i],
                    ));
                }
                (power_var * scale).into()
            } else {
                zero()
            };
            powers.push(power);
            flows.push(flow);
            revenue = revenue
                + power * (u.mode.power_sign() * case.prices[mesh.interval[t]] * mesh.dt[t]);
            let (start, stop) = u.operation.transitions(&commitment[i], mesh.interval[t]);
            if t == mesh.cells[mesh.interval[t]].start {
                revenue = revenue
                    - if start { limits.startup_cost } else { 0. }
                    - if stop { limits.shutdown_cost } else { 0. };
            }
        }
        for j in 0..nc {
            let (start, stop) = u.operation.transitions(&commitment[i], j);
            states.push(zero() + if commitment[i][j] { 1. } else { 0. });
            starts.push(zero() + if start { 1. } else { 0. });
            stops.push(zero() + if stop { 1. } else { 0. });
        }
        all_power.push(powers);
        all_flow.push(flows);
        all_on.push(states);
        all_starts.push(starts);
        all_stops.push(stops);
    }
    let plant_on: Vec<Vec<_>> = topology
        .plant_units
        .iter()
        .map(|members| {
            (0..nc)
                .map(|t| {
                    zero()
                        + if members.iter().any(|&g| commitment[g][t]) {
                            1.
                        } else {
                            0.
                        }
                })
                .collect()
        })
        .collect();
    let gate_on: Vec<Vec<_>> = operating
        .tunnels
        .iter()
        .enumerate()
        .map(|(e, row)| {
            row.iter()
                .enumerate()
                .map(|(t, interval)| {
                    zero()
                        + if interval.positions[controls.gate_position[e][t]].opening > 0. {
                            1.
                        } else {
                            0.
                        }
                })
                .collect()
        })
        .collect();
    problem
        .data
        .interlocks
        .constrain(&m, &all_on, &gate_on, zero(), nc);
    let volumes: Vec<Vec<Expr<'_>>> = s
        .reservoirs
        .iter()
        .enumerate()
        .map(|(r, reservoir)| {
            (0..v[r].len())
                .map(|t| {
                    (v[r][t] * (reservoir.storage.max - reservoir.storage.min)
                        + reservoir.storage.min)
                        .into()
                })
                .collect()
        })
        .collect();
    points.constrain(
        problem,
        &m,
        &volumes,
        &storage_paths,
        &all_flow,
        &tailwater,
        controls,
        start,
        &mut laws,
    )?;
    let operating_power = all_power
        .iter()
        .enumerate()
        .map(|(g, row)| layout.plant(topology.unit_plants[g]).mean_row(row, zero()))
        .collect::<Result<Vec<_>, _>>()?;
    let operating_flow = all_flow
        .iter()
        .enumerate()
        .map(|(g, row)| layout.plant(topology.unit_plants[g]).mean_row(row, zero()))
        .collect::<Result<Vec<_>, _>>()?;
    revenue = revenue
        - problem.data.soft_limits.constrain(
            &m,
            &(0..nr)
                .map(|r| {
                    layout
                        .node(r)
                        .vertices
                        .iter()
                        .map(|&k| volumes[r][k])
                        .collect()
                })
                .collect::<Vec<_>>(),
            &vertex_levels,
            &operating_power,
            &operating_flow,
            zero(),
        )?;
    let reserve_capacity = if problem.data.reserves.groups.is_empty() {
        None
    } else {
        let reserve = crate::reserves::allocate(
            problem,
            &m,
            &all_on,
            start.and_then(|p| p.reserve_capacity.as_ref()),
            zero(),
        )?;
        crate::reserves::constrain_power(
            problem,
            &m,
            &reserve,
            &all_on,
            &plant_on,
            &all_power,
            zero(),
        );
        let nominal_head: Vec<_> = ht
            .iter()
            .map(|row| {
                row.iter()
                    .map(|h| h.map_or_else(zero, |v| (v * 100.).into()))
                    .collect()
            })
            .collect();
        crate::reserves::constrain_hydraulics(
            problem,
            &m,
            &reserve,
            commitment,
            &all_power,
            &all_flow,
            &nominal_head,
            &head,
            start,
            &mut laws,
            zero(),
        )?;
        revenue = revenue + reserve.value;
        Some(reserve.ids())
    };
    crate::operation::equations::constrain(
        &m,
        case,
        topology,
        operating,
        &crate::operation::equations::OperatingExpressions {
            power: operating_power,
            flow: operating_flow,
            on: all_on,
            starts: all_starts,
            stops: all_stops,
            plant_on,
        },
    );
    revenue = revenue + nlp::linear_expression(&problem.water_value, &river_columns, zero());
    revenue = revenue
        - problem.observations.cost(
            &m,
            &river_columns,
            zero(),
            start.map(|_| reference_columns.as_slice()),
        )?;
    revenue = revenue - river_transition_cost;
    let openings: Vec<Vec<f64>> = operating
        .tunnels
        .iter()
        .enumerate()
        .map(|(e, row)| {
            row.iter()
                .enumerate()
                .map(|(t, p)| p.positions[controls.gate_position[e][t]].opening)
                .collect()
        })
        .collect();
    revenue = revenue - crate::economics::gate_adjustment_cost(&s.tunnels, &openings);
    match objective {
        DispatchObjective::Revenue => {
            objective!(m, Max, revenue / 1000.);
        }
        DispatchObjective::FlowDistance => {
            // The closest water plan is measured in one common discharge unit.
            // A spillway's large capacity must not make spilling inexpensive.
            let mut distance = zero();
            for (g, u) in s.units.iter().enumerate() {
                let mesh = layout.unit_flow(g);
                for (t, &duration) in mesh.dt.iter().enumerate() {
                    let target = start.map_or_else(
                        || {
                            if controls.unit_on[g][mesh.interval[t]] {
                                (u.flow.min + u.flow.max) / 2.
                            } else {
                                0.
                            }
                        },
                        |p| p.flow[g][t],
                    );
                    let change = (river_columns[routing.columns.units[g].start + t] - target) / 50.;
                    distance = distance + change.square() * duration;
                }
            }
            for (e, series) in routing.releases.iter().enumerate() {
                let mesh = layout.outlet(e).unwrap_or_else(|| layout.river_base());
                for (t, w) in mesh.grid.windows(2).enumerate() {
                    let duration = mesh.dt[t];
                    let rate = series.integral(w[0], w[1]).scaled(1. / duration);
                    let target = rate.value(&reference_columns);
                    let change =
                        (nlp::linear_expression(&rate, &river_columns, zero()) - target) / 50.;
                    distance = distance + change.square() * duration;
                }
            }
            objective!(m, Min, distance);
        }
    }
    let storage = v
        .iter()
        .map(|row| row.iter().map(|var| var.var_id().unwrap()).collect())
        .collect();
    let flow = q
        .iter()
        .map(|row| row.iter().map(|var| var.var_id().unwrap()).collect())
        .collect();
    let tunnel_flow = qt
        .iter()
        .map(|row| row.iter().map(|var| var.var_id().unwrap()).collect())
        .collect();
    let junction_head = hj
        .iter()
        .map(|row| row.iter().map(|var| var.var_id().unwrap()).collect())
        .collect();
    let river_withdrawal = qr
        .iter()
        .map(|row| row.iter().map(|var| var.var_id().unwrap()).collect())
        .collect();
    let mut nlp_problem = nlp::prepare_before(&m, laws, backend, deadline)?;
    let transfer_vars = (0..routing.transfers.len())
        .map(|k| rf[[k]].var_id().unwrap().index())
        .collect();
    let mut storage_vars = Vec::with_capacity(v.iter().map(Vec::len).sum::<usize>() + nvs);
    let mut protected_interfaces = Vec::new();
    for (r, row) in v.iter().enumerate() {
        for var in row {
            storage_vars.push(var.var_id().unwrap().index());
        }
        let mesh = layout.node(r);
        let has_condensed_block =
            mesh.dt.len() > nc || routing.storage_step[r].iter().any(|steps| steps.len() > 1);
        if has_condensed_block {
            for &vertex in &mesh.vertices {
                protected_interfaces.push(row[vertex].var_id().unwrap().index());
            }
        }
    }
    for k in 0..nvs {
        storage_vars.push(vs_flat[[k]].var_id().unwrap().index());
    }
    nlp_problem.set_reduction_hints(nlp::reduce::ReductionHints {
        transfer_vars,
        storage_vars,
        substep_chains,
        protected_interfaces,
    });
    Ok(Dispatch {
        problem: nlp_problem,
        variables: DispatchVariables {
            storage,
            flow,
            tunnel_flow,
            junction_head,
            river_withdrawal,
            river_opening: ga
                .iter()
                .map(|row| row.iter().map(|var| var.var_id().unwrap()).collect())
                .collect(),
            unit_flow_scale: unit_scale,
            tunnel_flow_scale: tunnel_scale,
            river_flow_scale: river_scale,
            reserve_capacity,
        },
    })
}
