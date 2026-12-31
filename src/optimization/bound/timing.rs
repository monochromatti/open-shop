//! When water arrives from releases that vary within a step.
//!
//! A weir, spillway or sluice follows the level of its lake, so its flow varies
//! within a step. Its river delays the water by between `a` and `b` hours. Of the
//! volume `q T` released during a step, all has arrived after `end + b`
//! and none before `start + a`. In between, the arrived volume can
//! be anything from none to all of it. The volume `D[k]` by which arrivals up to
//! vertex `k` lead those of a constant release thus has
//!
//! ```text
//! |D[k]| ≤ Σ q[e,j] T[j]    over the steps with  start + a < time[k] < end + b
//! ```

use super::energy::column;
use crate::{
    Bounds, Error, model::prepared::PreparedProblem, optimization::master::Master,
    river::transport::RiverTransport,
};
use oximo::prelude::*;

/// A tunnel whose water reaches a lake through rivers.
pub(crate) struct Inlet {
    pub tunnel: usize,
    /// Least and greatest travel time, hours.
    delay: Bounds,
    /// Value of the water in transit, least and greatest over the rivers.
    value: Bounds,
}

/// The inlets of each lake.
pub(crate) fn inlets(problem: &PreparedProblem<'_>) -> Vec<Vec<Inlet>> {
    let topology = &problem.data.topology;
    let rivers = &problem.case().system.rivers;
    let mut lakes: Vec<Vec<Inlet>> = problem
        .case()
        .system
        .reservoirs
        .iter()
        .map(|_| vec![])
        .collect();
    let transit = &problem.data.terminal.transit;
    for (first, river) in topology.rivers.iter().enumerate() {
        let mut open = vec![(
            first,
            Bounds::new(0., 0.),
            Bounds::new(f64::INFINITY, f64::NEG_INFINITY),
        )];
        while let Some((i, before, value)) = open.pop() {
            let travel = match &rivers[i].transport {
                &RiverTransport::Fixed { delay } => Bounds::new(delay, delay),
                RiverTransport::Distributed { curves } => {
                    let edges = curves.iter().map(|c| c.edges());
                    edges.fold(Bounds::new(f64::INFINITY, 0.), |range, e| {
                        Bounds::new(range.min.min(e[0]), range.max.max(e[e.len() - 1]))
                    })
                }
            };
            let delay = before.add_scaled(1., travel);
            let value = Bounds::new(value.min.min(transit[i]), value.max.max(transit[i]));
            if let Some(r) = topology.rivers[i].target {
                for &tunnel in &river.tunnels {
                    lakes[r].push(Inlet {
                        tunnel,
                        delay,
                        value,
                    });
                }
            }
            for (k, next) in topology.rivers.iter().enumerate() {
                if next.upstream.contains(&i) {
                    open.push((k, delay, value));
                }
            }
        }
    }
    lakes
}

/// Greatest rate at which the inlets of a lake can deliver, m³/s.
pub(crate) fn greatest_rate(
    problem: &PreparedProblem<'_>,
    inlets: &[Inlet],
    flow: &[Bounds],
) -> f64 {
    let nt = problem.mesh.dt.len();
    let greatest = |i: &Inlet| {
        (0..nt)
            .map(|j| flow[problem.routing.discharges.tunnel(i.tunnel, j)].max)
            .fold(0., f64::max)
    };
    inlets.iter().map(greatest).sum()
}

/// Steps whose release through `inlet` can have arrived in part at `time`.
fn under_way<'a>(
    problem: &'a PreparedProblem<'_>,
    inlet: &'a Inlet,
    time: f64,
) -> impl Iterator<Item = usize> + 'a {
    let grid = &problem.mesh.grid;
    (0..grid.len() - 1)
        .filter(move |&j| grid[j] + inlet.delay.min < time && time < grid[j + 1] + inlet.delay.max)
}

/// Greatest `|D[k]|`, m³.
pub(crate) fn greatest_lead(
    problem: &PreparedProblem<'_>,
    inlets: &[Inlet],
    flow: &[Bounds],
    k: usize,
) -> f64 {
    let time = problem.mesh.grid[k];
    let mut most = 0.;
    for inlet in inlets {
        for j in under_way(problem, inlet, time) {
            most += flow[problem.routing.discharges.tunnel(inlet.tunnel, j)].max
                * 3600.
                * problem.mesh.dt[j];
        }
    }
    most
}

/// `D[k]` for each lake and vertex, m³, and its effect on the terminal value.
pub(crate) fn leads<'m>(
    problem: &PreparedProblem<'_>,
    model: &'m Model,
    master: &Master<'m>,
) -> Result<(Vec<Vec<Expr<'m>>>, Expr<'m>), Error> {
    let nt = problem.mesh.dt.len();
    let mut value = master.zero;
    let mut lakes = Vec::new();
    for (r, inlets) in inlets(problem).iter().enumerate() {
        let mut leads = vec![master.zero; nt + 1];
        for (k, lead) in leads.iter_mut().enumerate().skip(1) {
            let most = greatest_lead(problem, inlets, &master.column_bounds, k);
            if most <= 0. {
                continue;
            }
            let share = column(model, Bounds::new(-1., 1.))?;
            let mut released = master.zero;
            for inlet in inlets {
                for j in under_way(problem, inlet, problem.mesh.grid[k]) {
                    released = released
                        + master.tunnel[[inlet.tunnel, j]]
                            * (master.flow_scale * 3600. * problem.mesh.dt[j] / most);
                }
            }
            constraint!(model, share <= released);
            constraint!(model, share * -1. <= released);
            *lead = share * most;
            if k == nt {
                // Water that arrives early leaves the river, whose value of
                // water lies between those of the reaches on its way.
                let river = inlets.iter().fold(inlets[0].value, |v, i| {
                    Bounds::new(v.min.min(i.value.min), v.max.max(i.value.max))
                });
                let gain = problem.data.terminal.linear[r] - 0.5 * (river.min + river.max);
                value = value + *lead * gain + released * (most * 0.5 * (river.max - river.min));
            }
        }
        lakes.push(leads);
    }
    Ok((lakes, value))
}
