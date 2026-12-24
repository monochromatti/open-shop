//! Complete a replayed trajectory to a point of the nonlinear program.
//!
//! Replay gives the storages, flows and pressure heads that follow from the
//! controls. The equations define every other variable from them: a power
//! output by `P − P(q, h) = 0`, or the pressure of a junction inside a control
//! interval together with the flows of its tunnels. Ordered so that each block
//! of `k` equations `c_B(x) = l_B` has `k` unknowns `x_B`, they are solved by
//!
//! ```text
//! x_B ← x_B + (∂c_B/∂x_B)⁻¹ (l_B − c_B(x)),
//! ```
//!
//! with derivatives at the current point (Newton's method).
//!
//! What then remains violated is an operating limit. Variables without an
//! equation, such as the shortfall of a soft limit, keep their value unless a
//! constraint requires a change.

use super::{NlpStructure, SqpProblem};
use crate::numerics::accuracy::LINEAR;
use nalgebra::{DMatrix, DVector};
use pounce_nlp::tnlp::SparsityRequest;
use std::collections::{BTreeMap, BTreeSet};

/// Largest number of iterations through all equations. Close to a solution
/// each doubles the correct digits. Far from one, a flow that follows from a
/// friction loss `r q |q|` approaches it by half the distance each time.
const MAX_SWEEPS: usize = 30;

/// Equations that together determine as many variables.
struct Block {
    rows: Vec<usize>,
    columns: Vec<usize>,
    /// Row and column within the block, and position, of each derivative.
    derivatives: Vec<(usize, usize, usize)>,
}

impl Block {
    fn new(s: &NlpStructure, rows: Vec<usize>, columns: Vec<usize>) -> Self {
        let derivatives = rows
            .iter()
            .enumerate()
            .flat_map(|(r, &row)| s.row_jac_map[row].iter().map(move |&(k, j)| (r, j, k)))
            .filter_map(|(r, j, k)| Some((r, columns.iter().position(|&c| c == j)?, k)))
            .collect();
        Self {
            rows,
            columns,
            derivatives,
        }
    }

    /// The change of its variables that satisfies the linearized equations.
    fn step(&self, s: &NlpStructure, jacobian: &[f64], g: &[f64]) -> Option<DVector<f64>> {
        let n = self.rows.len();
        let error = self.rows.iter().map(|&i| s.g_l[i] - g[i]);
        let step = if let [(_, _, k)] = self.derivatives[..] {
            DVector::from_iterator(1, error.map(|e| e / jacobian[k]))
        } else {
            let mut matrix = DMatrix::zeros(n, n);
            for &(r, c, k) in &self.derivatives {
                matrix[(r, c)] += jacobian[k];
            }
            matrix.lu().solve(&DVector::from_iterator(n, error))?
        };
        step.iter().all(|v| v.is_finite()).then_some(step)
    }
}

/// Independent blocks, with all their rows.
struct Group {
    rows: Vec<usize>,
    blocks: Vec<Block>,
}

pub(super) struct Definitions {
    /// In order of solution.
    groups: Vec<Group>,
    /// Constraint, derivative and column of the variables without an equation.
    free: Vec<(usize, usize, usize)>,
}

impl Definitions {
    pub fn new(s: &NlpStructure, states: impl Iterator<Item = usize>) -> Self {
        let mut known: Vec<bool> = s.x_l.iter().zip(&s.x_u).map(|(l, u)| l == u).collect();
        states.for_each(|j| known[j] = true);
        let mut equations: Vec<usize> = (0..s.m).filter(|&i| s.is_eq[i]).collect();
        let mut groups = Vec::new();
        loop {
            let unknowns = |row: usize| {
                let entries = s.row_jac_map[row].iter().map(|&(_, j)| j);
                entries.filter(|&j| !known[j]).collect::<Vec<_>>()
            };
            equations.retain(|&row| !unknowns(row).is_empty());
            // One equation per variable where possible, else coupled ones.
            let mut single = BTreeMap::new();
            for &row in &equations {
                if let [column] = unknowns(row)[..] {
                    single.entry(column).or_insert(row);
                }
            }
            let blocks: Vec<_> = if single.is_empty() {
                coupled(&equations, unknowns)
                    .into_iter()
                    .filter(|(rows, columns)| rows.len() == columns.len())
                    .map(|(rows, columns)| Block::new(s, rows, columns))
                    .collect()
            } else {
                let blocks = single.into_iter();
                blocks
                    .map(|(j, i)| Block::new(s, vec![i], vec![j]))
                    .collect()
            };
            if blocks.is_empty() {
                break;
            }
            let columns = blocks.iter().flat_map(|block| &block.columns);
            columns.for_each(|&j| known[j] = true);
            let rows = blocks.iter().flat_map(|b| &b.rows).copied().collect();
            groups.push(Group { rows, blocks });
        }
        let free = (0..s.m)
            .flat_map(|row| s.row_jac_map[row].iter().map(move |&(k, j)| (row, k, j)))
            .filter(|&(_, _, j)| !known[j])
            .collect();
        Self { groups, free }
    }

    /// Solve for the variables that replay does not give. `jacobian` is a
    /// buffer. `None` when a function has no finite value there.
    pub fn complete(
        &self,
        problem: &mut dyn SqpProblem,
        s: &NlpStructure,
        jacobian: &mut [f64],
        x: &mut [f64],
        g: &mut [f64],
    ) -> Option<()> {
        for _ in 0..MAX_SWEEPS {
            let values = SparsityRequest::Values { values: jacobian };
            problem.eval_jac_g(Some(x), true, values).then_some(())?;
            let mut change = 0_f64;
            for group in &self.groups {
                problem.eval_rows(x, &group.rows, g).then_some(())?;
                for block in &group.blocks {
                    // A flat equation keeps its variables.
                    let Some(step) = block.step(s, jacobian, g) else {
                        continue;
                    };
                    for (&j, dx) in block.columns.iter().zip(&step) {
                        x[j] += dx;
                        change = change.max(dx.abs());
                    }
                }
            }
            if change <= LINEAR {
                break;
            }
        }
        problem.eval_g(x, true, g).then_some(())?;
        // The changes of each free variable that satisfy all its constraints.
        let mut range = BTreeMap::new();
        for &(row, k, j) in &self.free {
            let a = jacobian[k];
            if a != 0. {
                let ends = [s.g_l[row], s.g_u[row]].map(|limit| (limit - g[row]) / a);
                let bounds = (s.x_l[j] - x[j], s.x_u[j] - x[j]);
                let (low, high) = range.entry(j).or_insert(bounds);
                *low = low.max(ends[0].min(ends[1]));
                *high = high.min(ends[0].max(ends[1]));
            }
        }
        for (j, (low, high)) in range {
            if low <= high {
                x[j] += 0_f64.clamp(low, high);
            }
        }
        Some(())
    }
}

/// Groups of `equations` connected by shared unknowns, with those unknowns.
fn coupled(
    equations: &[usize],
    unknowns: impl Fn(usize) -> Vec<usize>,
) -> Vec<(Vec<usize>, Vec<usize>)> {
    let mut rows_of = BTreeMap::<usize, Vec<usize>>::new();
    for &row in equations {
        let columns = unknowns(row);
        columns
            .iter()
            .for_each(|&j| rows_of.entry(j).or_default().push(row));
    }
    let mut parts = Vec::new();
    while let Some((&first, _)) = rows_of.first_key_value() {
        let (mut rows, mut columns, mut next) = (BTreeSet::new(), Vec::new(), vec![first]);
        while let Some(column) = next.pop() {
            let Some(new) = rows_of.remove(&column) else {
                continue;
            };
            columns.push(column);
            new.iter().for_each(|&row| next.extend(unknowns(row)));
            rows.extend(new);
        }
        parts.push((rows.into_iter().collect(), columns));
    }
    parts
}
