//! Temporal aggregation for cold commitment proposals. The dispatch and
//! independent replay always run on the original operating grid.
use super::commitment::{self, Proposal};
use crate::{
    Attribute, Error, Object, PreparedProblem, ScheduleCase, deadline::Deadline,
    numerics::time_grid::TimeDiscretization,
};

// Widths in operating intervals from the cold-start experiments in
// docs/solver-experiments.md. Require at least 24 price blocks.
const PRICE_WIDTH: usize = 5;
const REGULAR_WIDTH: usize = 4;
const CHUNK: usize = 96 * PRICE_WIDTH;
pub(crate) const MIN_INTERVALS: usize = 24 * PRICE_WIDTH;

/// Partition contiguous price intervals into k blocks by minimizing
/// duration-weighted squared error. For a final block [j,end) the cost is
/// its within-block sum of squares plus the best prefix cost ending at j.
/// Weighted Welford updates avoid subtracting large raw price moments.
fn price_edges(
    grid: &[f64],
    prices: &[f64],
    k: usize,
    deadline: Deadline,
) -> Result<Vec<usize>, Error> {
    let n = prices.len();
    let mut costs = vec![f64::INFINITY; n + 1];
    costs[0] = 0.;
    let mut parents = vec![vec![0; n + 1]; k];
    for (i, row) in parents.iter_mut().enumerate() {
        deadline.check()?;
        let mut next = vec![f64::INFINITY; n + 1];
        for end in i + 1..=n - (k - i - 1) {
            let (mut weight, mut mean, mut error) = (0., 0., 0.);
            for j in (end.saturating_sub(3 * PRICE_WIDTH).max(i)..end).rev() {
                let dt = grid[j + 1] - grid[j];
                let deviation = prices[j] - mean;
                weight += dt;
                mean += dt / weight * deviation;
                error += dt * deviation * (prices[j] - mean);
                if costs[j] + error < next[end] {
                    next[end] = costs[j] + error;
                    row[end] = j;
                }
            }
        }
        costs = next;
    }
    if !costs[n].is_finite() {
        return Err(Error::Solver("nonfinite price partition cost".into()));
    }
    let mut end = n;
    let mut edges = vec![n];
    for row in parents.iter().rev() {
        end = row[end];
        edges.push(end);
    }
    edges.reverse();
    Ok(edges)
}

#[derive(Clone, Copy)]
pub(crate) enum Partition {
    Price,
    Regular,
}

/// Use two different alignments of the switching times. Retain all
/// operational restrictions at their original change times.
fn aggregate(
    problem: &PreparedProblem<'_>,
    partition: Partition,
    deadline: Deadline,
) -> Result<Option<(ScheduleCase, TimeDiscretization)>, Error> {
    let case = problem.case();
    let n = case.prices.len();
    let mut coarse = case.clone();
    let mut edges = match partition {
        Partition::Regular => (0..n).step_by(REGULAR_WIDTH).chain([n]).collect(),
        Partition::Price => {
            // Bound the dynamic program's workspace on multi-season horizons.
            let mut edges = vec![0];
            for (chunk, prices) in case.prices.chunks(CHUNK).enumerate() {
                let first = chunk * CHUNK;
                let part = price_edges(
                    &case.grid[first..],
                    prices,
                    prices.len().div_ceil(PRICE_WIDTH),
                    deadline,
                )?;
                edges.extend(part[1..].iter().map(|i| first + i));
            }
            edges
        }
    };
    for op in &mut coarse.operations {
        if op.attribute == Attribute::Inflow {
            continue;
        }
        // Repeated samples of the same rule need only one timestamp.
        (op.times, op.values) = op
            .times
            .iter()
            .copied()
            .zip(op.values.iter().copied())
            .enumerate()
            .filter_map(|(i, sample)| (i == 0 || sample.1 != op.values[i - 1]).then_some(sample))
            .unzip();
        for &t in &op.times {
            if let Ok(i) = case.grid.binary_search_by(|a| a.total_cmp(&t)) {
                edges.push(i);
            }
        }
    }
    edges.sort_unstable();
    edges.dedup();
    if edges.len() >= case.grid.len() {
        return Ok(None);
    }
    coarse.grid = edges.iter().map(|&i| case.grid[i]).collect();
    let mesh = TimeDiscretization::new(&coarse.grid, &case.grid)?;
    coarse.prices = mesh.mean_row(&case.prices, 0.)?;
    for flow in coarse.inflows.values_mut() {
        *flow = mesh.mean_row(flow, 0.)?;
    }
    // Use resolved values, including the default before the first sample.
    for op in coarse
        .operations
        .iter_mut()
        .filter(|s| s.attribute == Attribute::Inflow)
    {
        let operating = &problem.data.operating;
        let rate = match &op.object {
            Object::Reservoir(name) => case
                .system
                .reservoirs
                .iter()
                .position(|r| r.name == *name)
                .map(|r| &operating.reservoirs[r].inflow),
            Object::River(name) => case
                .system
                .rivers
                .iter()
                .position(|r| r.name == *name)
                .map(|r| &operating.river_inflow[r]),
            _ => None,
        };
        let Some(rate) = rate else { return Ok(None) };
        op.values = mesh.mean_row(rate, 0.)?;
        op.times = coarse.grid[..coarse.prices.len()].to_vec();
    }
    deadline.check()?;
    Ok(Some((coarse, mesh)))
}

pub(crate) fn proposal(
    problem: &PreparedProblem<'_>,
    partition: Partition,
    deadline: Deadline,
) -> Result<Option<Proposal>, Error> {
    let Some((coarse, mesh)) = aggregate(problem, partition, deadline)? else {
        return Ok(None);
    };
    let case = problem.case();
    let reduced = PreparedProblem::new(&coarse)?;
    deadline.check()?;
    let Some(seed) = commitment::propose(&reduced, None, &[], deadline.remaining(), 1)?.pop()
    else {
        return Ok(None);
    };
    deadline.check()?;
    let mut full = seed.on_grid(&case.grid)?.into_owned();
    full.controls.unit_on = mesh.hold(&seed.controls.unit_on)?;
    full.controls.gate_position = mesh.hold(&seed.controls.gate_position)?;
    for (e, row) in full.controls.gate_position.iter().enumerate() {
        for (t, &position) in row.iter().enumerate() {
            let opening =
                reduced.data.operating.tunnels[e][mesh.interval[t]].positions[position].opening;
            if problem.data.operating.tunnels[e][t]
                .positions
                .get(position)
                .is_none_or(|p| p.opening != opening)
            {
                return Ok(None);
            }
        }
    }
    if !seed.controls.river_on.is_empty() {
        return Ok(None);
    }
    Ok(Some(full))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::OperationalSeries;

    #[test]
    fn price_partition_matches_exhaustive_weighted_fit() {
        let grid = [0., 0.25, 1., 4., 4.5, 5., 7.];
        let prices = [-20., 4., 11., 36., 15., 8.];
        let cost = |a: usize, b: usize| {
            let weight = |i: usize| grid[i + 1] - grid[i];
            let mean = (a..b).map(|i| weight(i) * prices[i]).sum::<f64>() / (grid[b] - grid[a]);
            (a..b)
                .map(|i| weight(i) * (prices[i] - mean).powi(2))
                .sum::<f64>()
        };
        let mut minimum = f64::INFINITY;
        for i in 1..5 {
            for j in i + 1..6 {
                minimum = minimum.min(cost(0, i) + cost(i, j) + cost(j, 6));
            }
        }
        for offset in [0., 1e9] {
            let edges =
                price_edges(&grid, &prices.map(|p| p + offset), 3, Deadline::default()).unwrap();
            let actual: f64 = edges.windows(2).map(|e| cost(e[0], e[1])).sum();
            assert!((actual - minimum).abs() < 1e-10);
        }
    }

    #[test]
    fn blocks_preserve_volume_price_integrals_and_rule_changes() {
        let mut case: ScheduleCase =
            serde_json::from_str(include_str!("../../examples/data/cascade.json")).unwrap();
        let series = |attribute, times, values| OperationalSeries {
            object: Object::Reservoir("Upper A".into()),
            attribute,
            times,
            values,
        };
        case.operations = vec![
            series(Attribute::Inflow, vec![0.5], vec![11.]),
            series(
                Attribute::StorageMin,
                vec![0., 0.5, 2.],
                vec![3e6, 3e6, 3.1e6],
            ),
        ];
        let problem = PreparedProblem::new(&case).unwrap();
        let (coarse, _) = aggregate(&problem, Partition::Regular, Deadline::default())
            .unwrap()
            .unwrap();
        assert_eq!(coarse.grid, [0., 2., 3.]);
        assert_eq!(coarse.prices, [78.75, 90.]);
        assert_eq!(coarse.inflows["Upper B"], [2.5, 3.]);
        assert_eq!(coarse.operations[1].times, [0., 2.]);
        let reduced = PreparedProblem::new(&coarse).unwrap();
        assert_eq!(reduced.data.operating.reservoirs[0].inflow, [9.5, 11.]);
    }
}
