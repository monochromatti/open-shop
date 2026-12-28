//! Ranges of columns, and what linear rows leave of them.
//!
//! In a row `lower ≤ Σ a x ≤ upper` with every column in its range, the others
//! limit each column:
//!
//! ```text
//!   a_j x_j ≤ upper − Σ_{k≠j} min(a_k x_k)
//!   a_j x_j ≥ lower − Σ_{k≠j} max(a_k x_k)
//! ```
//!
//! A tighter range can tighten others through the rows that share the column.

use crate::numerics::accuracy::{PHYSICAL, ROUNDING};
use oximo::expr::LinearTerms;
use std::collections::VecDeque;

/// `lower ≤ Σ terms ≤ upper`. Subtracting a constant can round two limits
/// to one value, so an equality is marked as such.
#[derive(Clone)]
pub(super) struct Row {
    pub terms: Vec<(usize, f64)>,
    pub lower: f64,
    pub upper: f64,
    pub equality: bool,
}

impl Row {
    /// `0 = 0`, to which terms can be added.
    pub fn zero() -> Self {
        Self {
            terms: vec![],
            lower: 0.,
            upper: 0.,
            equality: true,
        }
    }

    /// `factor · Σ terms ≤ factor · value`, from `Σ terms = value`.
    pub fn at_most(mut self, factor: f64) -> Self {
        for (_, a) in &mut self.terms {
            *a *= factor;
        }
        self.upper *= factor;
        (self.lower, self.equality) = (f64::NEG_INFINITY, false);
        self
    }

    /// `Σ a x ≤ limit`.
    pub fn below(terms: Vec<(usize, f64)>, limit: f64) -> Self {
        Self::between(terms, f64::NEG_INFINITY, limit)
    }

    /// `lower ≤ Σ a x ≤ upper`.
    pub fn between(terms: Vec<(usize, f64)>, lower: f64, upper: f64) -> Self {
        let mut row = Self {
            terms,
            lower,
            upper,
            equality: false,
        };
        row.merge();
        row
    }

    /// `Σ terms − upper` at a point.
    pub fn excess(&self, point: &[f64]) -> f64 {
        self.terms.iter().map(|&(j, a)| a * point[j]).sum::<f64>() - self.upper
    }

    /// Give each column a single term, and none where it has no effect.
    pub fn merge(&mut self) {
        self.terms.sort_unstable_by_key(|&(j, _)| j);
        self.terms.dedup_by(|next, kept| {
            let same = next.0 == kept.0;
            if same {
                kept.1 += next.1;
            }
            same
        });
        self.terms.retain(|&(_, a)| a != 0.);
    }

    /// Add `factor (expression − reference)` to the terms.
    pub fn add_change(&mut self, factor: f64, expression: &LinearTerms<'_>, reference: f64) {
        let terms = expression.coeffs.iter();
        self.terms
            .extend(terms.map(|&(v, a)| (v.index(), a * factor)));
        let constant = factor * (reference - expression.constant);
        self.lower += constant;
        self.upper += constant;
    }

    /// Least and greatest value of one term.
    fn ends(&(j, a): &(usize, f64), lb: &[f64], ub: &[f64]) -> (f64, f64) {
        let (p, q) = (a * lb[j], a * ub[j]);
        (p.min(q), p.max(q))
    }

    /// Least and greatest value of the row.
    pub fn range(&self, lb: &[f64], ub: &[f64]) -> (f64, f64) {
        let ends = self.terms.iter().map(|term| Self::ends(term, lb, ub));
        ends.fold((0., 0.), |(least, most), (l, u)| (least + l, most + u))
    }

    /// Largest amount in a row with this range. `PHYSICAL` of it is the
    /// accuracy to which the row holds.
    fn size(&self, least: f64, most: f64) -> f64 {
        [least, most, self.lower, self.upper]
            .into_iter()
            .filter(|v| v.is_finite())
            .fold(0., |size: f64, v| size.max(v.abs()))
    }

    /// Whether the row holds, within its accuracy, at every point of the ranges.
    pub fn redundant(&self, lb: &[f64], ub: &[f64]) -> bool {
        let (least, most) = self.range(lb, ub);
        let error = PHYSICAL * self.size(least, most);
        least >= self.lower - error && most <= self.upper + error
    }
}

/// The rows of a program and the rows in which each column occurs.
#[derive(Clone)]
pub(super) struct Rows {
    pub list: Vec<Row>,
    pub of_column: Vec<Vec<usize>>,
    pub whole: Vec<bool>,
}

impl Rows {
    /// Range tightening divides by each coefficient, so none may be zero.
    pub fn new(mut rows: Vec<Row>, whole: Vec<bool>) -> Self {
        let mut of_column = vec![vec![]; whole.len()];
        for (i, row) in rows.iter_mut().enumerate() {
            row.merge();
            for &(j, _) in &row.terms {
                of_column[j].push(i);
            }
        }
        Self {
            list: rows,
            of_column,
            whole,
        }
    }

    /// Tighten variable ranges from each row alone: in `l ≤ Σ a x ≤ u` every
    /// term must leave room for the extremes of the others. Ranges of
    /// whole-valued columns shrink to whole values. A row is examined again
    /// when the range of one of its columns changes. Every feasible point is
    /// kept. If a row leaves none, that row is the error. `work.changes` lists
    /// the changes in order.
    pub fn propagate(
        &self,
        start: impl IntoIterator<Item = usize>,
        lb: &mut [f64],
        ub: &mut [f64],
        work: &mut Propagation,
    ) -> Result<(), usize> {
        work.changes.clear();
        let result = self.tighten(start, lb, ub, work);
        for &i in &work.examined {
            (work.visits[i], work.queued[i]) = (0, false);
        }
        work.examined.clear();
        work.queue.clear();
        result
    }

    fn tighten(
        &self,
        start: impl IntoIterator<Item = usize>,
        lb: &mut [f64],
        ub: &mut [f64],
        work: &mut Propagation,
    ) -> Result<(), usize> {
        let Propagation {
            visits,
            queued,
            examined,
            queue,
            changes,
        } = work;
        queue.clear();
        for i in start {
            if !queued[i] {
                queued[i] = true;
                examined.push(i);
                queue.push_back(i);
            }
        }
        while let Some(i) = queue.pop_front() {
            queued[i] = false;
            visits[i] += 1;
            let row = &self.list[i];
            let (mut least, mut most) = row.range(lb, ub);
            let size = row.size(least, most);
            if least > row.upper + PHYSICAL * size || most < row.lower - PHYSICAL * size {
                return Err(i);
            }
            let pad = ROUNDING * size;
            for term in &row.terms {
                let (j, a) = *term;
                let (old_lb, old_ub) = (lb[j], ub[j]);
                if old_lb == old_ub && !self.whole[j] {
                    continue;
                }
                let (l, u) = Row::ends(term, lb, ub);
                // Limits of `a x`, padded against rounding.
                let high = row.upper - (least - l) + pad;
                let low = row.lower - (most - u) - pad;
                let (mut min, mut max) = if a > 0. {
                    (low / a, high / a)
                } else {
                    (high / a, low / a)
                };
                if self.whole[j] {
                    min = (min - PHYSICAL).ceil();
                    max = (max + PHYSICAL).floor();
                    if min > old_ub || max < old_lb || min > max {
                        return Err(i);
                    }
                }
                let width = old_ub - old_lb;
                let mut changed = false;
                // Small gains are not worth another visit.
                if min > lb[j] + GAIN * width {
                    lb[j] = min.min(ub[j]);
                    changed = true;
                }
                if max < ub[j] - GAIN * width {
                    ub[j] = max.max(lb[j]);
                    changed = true;
                }
                if !changed {
                    continue;
                }
                let mut before = (old_lb, old_ub);
                for after in [(lb[j], old_ub), (lb[j], ub[j])] {
                    if after != before {
                        changes.push(Change {
                            column: j,
                            before,
                            after,
                            row: Some(i),
                        });
                    }
                    before = after;
                }
                let (l1, u1) = Row::ends(term, lb, ub);
                least += l1 - l;
                most += u1 - u;
                for &k in &self.of_column[j] {
                    if !queued[k] && visits[k] < VISITS {
                        queued[k] = true;
                        examined.push(k);
                        queue.push_back(k);
                    }
                }
            }
        }
        Ok(())
    }

    /// Add a row and return its index.
    pub fn push(&mut self, row: Row) -> usize {
        let i = self.list.len();
        for &(j, _) in &row.terms {
            self.of_column[j].push(i);
        }
        self.list.push(row);
        i
    }
}

/// A smaller range of one column, and the row it follows from. A decision
/// follows from none. A row moves one end only, because the two ends follow
/// from different ranges of its other columns.
#[derive(Clone, Copy)]
pub(super) struct Change {
    pub column: usize,
    pub before: (f64, f64),
    pub after: (f64, f64),
    pub row: Option<usize>,
}

/// Work arrays of `Rows::propagate`. One call examines few rows, so the
/// arrays are kept and only the entries used are cleared.
#[derive(Clone)]
pub(super) struct Propagation {
    visits: Vec<usize>,
    queued: Vec<bool>,
    examined: Vec<usize>,
    queue: VecDeque<usize>,
    /// Changes of the last call.
    pub changes: Vec<Change>,
}

impl Propagation {
    pub fn new(rows: usize) -> Self {
        Self {
            visits: vec![0; rows],
            queued: vec![false; rows],
            examined: vec![],
            queue: VecDeque::new(),
            changes: vec![],
        }
    }

    /// Make room for added rows.
    pub fn grow(&mut self, rows: usize) {
        self.visits.resize(rows, 0);
        self.queued.resize(rows, false);
    }
}

/// Times that one row may tighten the ranges.
const VISITS: usize = 4;
/// Share of its range that a tightening must remove.
const GAIN: f64 = 0.05;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_term_without_effect_limits_no_column() {
        let row = Row {
            terms: vec![(0, 0.), (1, 1.)],
            lower: 0.,
            upper: f64::INFINITY,
            equality: false,
        };
        let rows = Rows::new(vec![row], vec![false; 2]);
        let (mut lb, mut ub) = ([0.; 2], [1.; 2]);
        let mut work = Propagation::new(1);
        assert!(rows.propagate(0..1, &mut lb, &mut ub, &mut work).is_ok());
        assert_eq!((lb, ub), ([0.; 2], [1.; 2]));
    }

    #[test]
    fn range_tightening_keeps_every_feasible_point_and_fixes_impossible_states() {
        // A forebay with 5 units of water and a unit that needs 4 per step
        // when on, up to 6. It cannot run twice; discharge stays below 5.
        let rows = vec![
            Row {
                terms: vec![(0, 1.), (1, 1.)],
                lower: 0.,
                upper: 5.,
                equality: false,
            },
            Row {
                terms: vec![(0, 1.), (2, -4.)],
                lower: 0.,
                upper: f64::INFINITY,
                equality: false,
            },
            Row {
                terms: vec![(0, 1.), (2, -6.)],
                lower: f64::NEG_INFINITY,
                upper: 0.,
                equality: false,
            },
            Row {
                terms: vec![(1, 1.), (3, -7.)],
                lower: 0.,
                upper: f64::INFINITY,
                equality: false,
            },
        ];
        let rows = Rows::new(rows, vec![false, false, true, true]);
        let (start_lb, start_ub) = ([0.; 4], [6., 6., 1., 1.]);
        let (mut lb, mut ub) = (start_lb, start_ub);
        let mut work = Propagation::new(rows.list.len());
        assert!(rows.propagate(0..4, &mut lb, &mut ub, &mut work).is_ok());
        // The second unit needs 7 units of water, which are not there.
        assert_eq!(ub[3], 0.);
        assert!(ub[0] < 5.001 && ub[1] < 5.001);
        // Water for both units at once is not there either.
        let both = rows.propagate(
            0..4,
            &mut [0., 0., 1., 1.],
            &mut start_ub.clone(),
            &mut work,
        );
        assert!(both.is_err());
        for i in 0..=60 {
            for j in 0..=60 {
                for states in 0..4 {
                    let x = [
                        f64::from(i) / 10.,
                        f64::from(j) / 10.,
                        f64::from(states & 1),
                        f64::from(states >> 1),
                    ];
                    let feasible = rows.list.iter().all(|row| {
                        let sum: f64 = row.terms.iter().map(|&(k, a)| a * x[k]).sum();
                        (row.lower..=row.upper).contains(&sum)
                    });
                    if feasible {
                        assert!((0..4).all(|k| lb[k] <= x[k] && x[k] <= ub[k]), "{x:?}");
                    }
                }
            }
        }
    }
}
