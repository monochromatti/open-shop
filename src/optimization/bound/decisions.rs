//! Whole decisions taken one after another, and what their failures teach.
//!
//! Each decision shrinks the ranges of other columns, row by row. Decisions
//! can contradict each other: some row `Σ a x ≤ b` then has no point within
//! the ranges. That row holds for every plan, so the ranges are to blame, and
//! each of them follows from an earlier row and earlier ranges. Going back
//! along these reasons gives a set of decisions `D₁` (on) and `D₀` (off) that
//! cannot be taken together:
//!
//! ```text
//! Σ_{D₁} x − Σ_{D₀} x ≤ |D₁| − 1
//! ```
//!
//! This row is learned. It excludes no plan of the program, and prevents the
//! same contradiction from here on. Then the decisions are withdrawn back to
//! where the new row settles one of them the other way. This is conflict
//! analysis as in Achterberg, "Conflict analysis in mixed integer
//! programming" (2007). There are finitely many such sets, so the search ends
//! with a plan or with the proof that the program has none.

use super::{
    program::Program,
    ranges::{Change, Propagation, Row},
};
use crate::deadline::Deadline;
use oximo::prelude::VarId;
use std::{cmp::Reverse, collections::BTreeSet};

/// One change of a range since the start.
struct Step {
    change: Change,
    /// Number of decisions taken so far.
    level: usize,
    /// The step before it that changed the same column.
    previous: Option<usize>,
}

/// What the program says once every state is decided.
pub(super) enum Outcome {
    /// Its solution.
    Plan(Vec<f64>),
    /// No point obeys the decisions, and all are withdrawn. The point nearest
    /// to them that obeys what this contradiction taught.
    Restart(Vec<f64>),
}

/// Decide the states that `next` returns until none is left, then `solve`.
pub(super) struct Decisions {
    program: Program,
    steps: Vec<Step>,
    /// Last step of each column.
    last: Vec<Option<usize>>,
    level: usize,
    /// For each column, the number of the last learned row that contains it.
    blamed: Vec<usize>,
    learned: usize,
    work: Propagation,
}

impl Decisions {
    pub fn new(program: Program) -> Self {
        Self {
            steps: vec![],
            last: vec![None; program.lb.len()],
            level: 0,
            blamed: vec![0; program.lb.len()],
            learned: 0,
            work: Propagation::new(program.rows.list.len()),
            program,
        }
    }

    /// The first undecided state. States of the latest contradiction come before
    /// all others. Learning withdraws decisions and moves others to the front,
    /// so this looks at all of them each time.
    pub fn next(&self, states: &[(VarId, f64)]) -> Option<(VarId, f64)> {
        let open = states
            .iter()
            .filter(|(state, _)| !self.program.fixed(*state));
        open.min_by_key(|(state, _)| Reverse(self.blamed[state.index()]))
            .copied()
    }

    /// Solve the program once every one of `states` is decided. `None` if it
    /// has no plan at all, or could not be solved.
    pub fn solve(&mut self, states: &[(VarId, f64)], deadline: Deadline) -> Option<Outcome> {
        let contradiction = match self.program.point(deadline) {
            Ok(point) => return Some(Outcome::Plan(point)),
            Err(row) => row,
        };
        if deadline.check().is_err() {
            return None;
        }
        let decided = |&(state, _): &(VarId, f64)| (state, self.program.lb[state.index()]);
        let rejected: Vec<_> = states.iter().map(decided).collect();
        if !self.reject(contradiction) {
            return None;
        }
        self.program
            .nearest(&rejected, deadline)
            .map(Outcome::Restart)
    }

    /// Set an undecided column. False if the program has no plan at all.
    pub fn decide(&mut self, column: VarId, value: f64) -> bool {
        let column = column.index();
        self.level += 1;
        let before = (self.program.lb[column], self.program.ub[column]);
        let after = (value, value);
        (self.program.lb[column], self.program.ub[column]) = after;
        self.record(Change {
            column,
            before,
            after,
            row: None,
        });
        match self.follow(self.program.rows.of_column[column].clone()) {
            Ok(()) => true,
            Err(row) => self.learn(&row),
        }
    }

    /// No point of the program obeys the decisions in force. Learn from the
    /// row that shows it, or exclude just these decisions if there is none,
    /// and withdraw them all. False if the program has no plan at all.
    fn reject(&mut self, contradiction: Option<Row>) -> bool {
        let row = contradiction.map_or_else(
            || {
                let decided = self.steps.iter().map(|s| &s.change);
                excluded(decided.filter(|c| c.row.is_none()))
            },
            |row| self.essential(&row),
        );
        // The learned row excludes these decisions. The row it follows from is
        // stricter, because it also limits flows and storage.
        let possible = self.learn(&row);
        self.withdraw(0);
        possible && self.add(row).is_ok()
    }

    /// The terms of a violated row that its violation needs. With `min` over
    /// the ranges without decisions,
    ///
    /// ```text
    /// Σ_all a x ≤ b   gives   Σ_kept a x ≤ b − Σ_dropped min(a x)
    /// ```
    ///
    /// A dropped term gives up what the decisions added to its least value.
    /// Drop the cheapest until half the violation is given up.
    fn essential(&self, row: &Row) -> Row {
        let (least, _) = row.range(&self.program.lb, &self.program.ub);
        let mut spare = 0.5 * (least - row.upper);
        let mut limit = row.upper;
        let mut terms: Vec<_> = row
            .terms
            .iter()
            .map(|&(j, a)| {
                let now = (self.program.lb[j], self.program.ub[j]);
                let min = |(l, u): (f64, f64)| (a * l).min(a * u);
                let undecided = min(self.undecided(j));
                (min(now) - undecided, undecided, (j, a))
            })
            .collect();
        terms.sort_by(|a, b| a.0.total_cmp(&b.0));
        let kept = terms.into_iter().skip_while(|&(cost, undecided, _)| {
            let drop = cost <= spare;
            if drop {
                spare -= cost;
                limit -= undecided;
            }
            drop
        });
        let kept = kept.map(|(_, _, term)| term).collect();
        Row::below(kept, limit)
    }

    /// Range of a column before the first decision.
    fn undecided(&self, column: usize) -> (f64, f64) {
        let mut range = (self.program.lb[column], self.program.ub[column]);
        let mut at = self.last[column];
        while let Some(step) = at.map(|k| &self.steps[k]).filter(|s| s.level > 0) {
            (range, at) = (step.change.before, step.previous);
        }
        range
    }

    /// Learn rows and withdraw decisions until the ranges are consistent.
    fn learn(&mut self, contradiction: &Row) -> bool {
        let mut contradiction = contradiction.clone();
        while let Some((row, level)) = self.explain(&contradiction) {
            self.withdraw(level);
            self.learned += 1;
            for &(j, _) in &row.terms {
                self.blamed[j] = self.learned;
            }
            match self.add(row) {
                Ok(()) => return true,
                Err(row) => contradiction = row,
            }
        }
        false
    }

    /// Add a row and shrink the ranges to what it leaves.
    fn add(&mut self, row: Row) -> Result<(), Row> {
        let i = self.program.rows.push(row);
        self.work.grow(i + 1);
        self.follow(vec![i])
    }

    /// Shrink the ranges, starting from some rows. The error is a row without
    /// a point within the ranges.
    fn follow(&mut self, rows: Vec<usize>) -> Result<(), Row> {
        let Program {
            rows: all, lb, ub, ..
        } = &mut self.program;
        let result = all.propagate(rows, lb, ub, &mut self.work);
        for change in std::mem::take(&mut self.work.changes) {
            self.record(change);
        }
        result.map_err(|i| self.program.rows.list[i].clone())
    }

    fn record(&mut self, change: Change) {
        let previous = self.last[change.column].replace(self.steps.len());
        self.steps.push(Step {
            change,
            level: self.level,
            previous,
        });
    }

    /// Return to the ranges after the first `level` decisions.
    fn withdraw(&mut self, level: usize) {
        while let Some(step) = self.steps.pop_if(|s| s.level > level) {
            let j = step.change.column;
            (self.program.lb[j], self.program.ub[j]) = step.change.before;
            self.last[j] = step.previous;
        }
        self.level = level;
    }

    /// The decisions that together violate `row`, as a new row, and the level
    /// at which that row settles the last of them. `None` if the row is
    /// violated without any decision.
    fn explain(&self, row: &Row) -> Option<(Row, usize)> {
        let (least, most) = row.range(&self.program.lb, &self.program.ub);
        let mut open = BTreeSet::new();
        if least > row.upper {
            // Half the excess keeps the explanation clear of rounding.
            let spare = 0.5 * (least - row.upper);
            self.causes(&row.terms, 1., self.steps.len(), spare, &mut open);
        } else {
            let spare = 0.5 * (row.lower - most).max(0.);
            self.causes(&row.terms, -1., self.steps.len(), spare, &mut open);
        }
        let level = open.iter().map(|&k| self.steps[k].level).max()?;
        let mut kept = vec![];
        while let Some(k) = open.pop_last() {
            let Step {
                change, level: l, ..
            } = &self.steps[k];
            if *l == 0 {
                continue;
            }
            let alone = || {
                let next = open.last().map(|&next| self.steps[next].level);
                next.is_none_or(|next| next < level)
            };
            // Of the latest level only one state may remain, so that the new
            // row settles it once that level is withdrawn.
            let Some(reason) = change
                .row
                .filter(|_| !self.program.rows.whole[change.column] || *l == level && !alone())
            else {
                kept.push(k);
                continue;
            };
            let terms = &self.program.rows.list[reason].terms;
            let (_, a) = terms
                .iter()
                .find(|t| t.0 == change.column)
                .expect("a reason contains the column it changed");
            let raised = change.after.0 > change.before.0;
            // A lower limit of `a x`, a > 0, follows from the greatest values
            // of the other terms.
            let sign = if (*a > 0.) == raised { -1. } else { 1. };
            let others: Vec<_> = terms
                .iter()
                .copied()
                .filter(|t| t.0 != change.column)
                .collect();
            self.causes(&others, sign, k, 0., &mut open);
        }
        let levels = kept.iter().map(|&k| self.steps[k].level);
        let latest = levels.clone().max()?;
        let settled = levels.filter(|&l| l < latest).max().unwrap_or(0);
        let changes = kept.iter().map(|&k| &self.steps[k].change);
        Some((excluded(changes), settled))
    }

    /// Steps before `end` that make the least value of `Σ sign a x` what it
    /// is, or lower by at most `spare`.
    fn causes(
        &self,
        terms: &[(usize, f64)],
        sign: f64,
        end: usize,
        mut spare: f64,
        steps: &mut BTreeSet<usize>,
    ) {
        for &(j, a) in terms {
            let a = sign * a;
            let mut at = self.last[j];
            while let Some(k) = at {
                let Step {
                    change, previous, ..
                } = &self.steps[k];
                let moved = if a > 0. {
                    change.after.0 - change.before.0
                } else {
                    change.before.1 - change.after.1
                };
                if k < end && moved > 0. {
                    if a.abs() * moved > spare {
                        steps.insert(k);
                        break;
                    }
                    spare -= a.abs() * moved;
                }
                at = *previous;
            }
        }
    }
}

/// The row that excludes these states together.
fn excluded<'c>(changes: impl Iterator<Item = &'c Change>) -> Row {
    let on = |c: &Change| c.after.0 > 0.5;
    let states: Vec<_> = changes.map(|c| (c.column, on(c))).collect();
    let count = states.iter().filter(|s| s.1).count() as f64;
    let terms = states
        .iter()
        .map(|&(j, on)| (j, if on { 1. } else { -1. }))
        .collect();
    Row::below(terms, count - 1.)
}

#[cfg(test)]
mod tests {
    use super::*;
    use oximo::prelude::*;

    /// Three states share a little water, and two of them need the third.
    /// The rows contradict most decisions only together.
    #[test]
    fn learned_rows_keep_every_plan_and_the_search_ends_with_one() {
        let feasible = |x: [f64; 4]| {
            let [a, b, c, d] = x;
            a + b + c + d >= 2. && 3. * a + 2. * b + 2. * c + d <= 4. && a <= d && b + c >= a + d
        };
        let model = Model::new("states");
        variable!(model, x[i in 0..4usize], Bin);
        constraint!(model, x[0] + x[1] + x[2] + x[3] >= 2.);
        constraint!(model, 3. * x[0] + 2. * x[1] + 2. * x[2] + x[3] <= 4.);
        constraint!(model, x[0] - x[3] <= 0.);
        constraint!(model, x[1] + x[2] - x[0] - x[3] >= 0.);
        objective!(model, Max, 5. * x[0] + 2. * x[1] + x[2] + x[3]);
        let ids: Vec<_> = (0..4).map(|i| VarId(i as u32)).collect();
        let plans: Vec<[f64; 4]> = (0..16_u32)
            .map(|n| std::array::from_fn(|i| f64::from(n >> i & 1)))
            .filter(|&x| feasible(x))
            .collect();
        assert!(!plans.is_empty());
        // Ask for every combination in turn, most of which are impossible.
        for wanted in 0..16_u32 {
            let mut decisions = Decisions::new(Program::new(&model, &[], 1e-6).unwrap());
            let wish = |&v: &VarId| (v, f64::from(wanted >> v.index() & 1));
            let states: Vec<_> = ids.iter().map(wish).collect();
            let found = loop {
                if let Some((state, value)) = decisions.next(&states) {
                    assert!(decisions.decide(state, value));
                } else if let Outcome::Plan(point) =
                    decisions.solve(&states, Deadline::default()).unwrap()
                {
                    break point;
                }
            };
            assert!(plans.contains(&std::array::from_fn(|i| found[i].round())));
            for plan in &plans {
                for row in &decisions.program.rows.list {
                    let value: f64 = row.terms.iter().map(|&(j, a)| a * plan[j]).sum();
                    assert!(value <= row.upper + 1e-9 && value >= row.lower - 1e-9);
                }
            }
        }
    }

    /// The balance `x = u + w` moves both ends of `x` at once. All three
    /// decisions cause the contradiction, two of them alone do not.
    #[test]
    fn a_row_that_moves_both_ends_of_a_range_blames_the_causes_of_both() {
        let model = Model::new("balance");
        variable!(model, s[i in 0..5usize], Bin);
        variable!(model, 0. <= u <= 5.);
        variable!(model, 0. <= w <= 5.);
        variable!(model, 0. <= x <= 10.);
        let [a, b, c, d, g] = std::array::from_fn(|i| s[i]);
        constraint!(model, u - 3. * a - 3. * c >= -3.);
        constraint!(model, w + 5. * b + 5. * c <= 10.);
        constraint!(model, g + c <= 1.);
        constraint!(model, x - u - w == 0.);
        constraint!(model, d + g >= 1.);
        constraint!(model, x - 6. * d >= 0.);
        objective!(model, Max, x);
        let mut decisions = Decisions::new(Program::new(&model, &[], 1e-6).unwrap());
        for state in 0..3 {
            assert!(decisions.decide(VarId(state), 1.));
        }
        let plan = [1., 0., 1., 1., 0., 5., 5., 10.];
        for row in &decisions.program.rows.list {
            let value: f64 = row.terms.iter().map(|&(j, a)| a * plan[j]).sum();
            assert!(
                value <= row.upper + 1e-9 && value >= row.lower - 1e-9,
                "{:?}",
                row.terms
            );
        }
    }

    /// Fractions satisfy these rows, whole states do not.
    #[test]
    fn a_program_without_a_plan_is_recognized() {
        let model = Model::new("odd cycle");
        variable!(model, x[i in 0..3usize], Bin);
        for (i, j) in [(0, 1), (1, 2), (0, 2)] {
            constraint!(model, x[i] + x[j] == 1.);
        }
        objective!(model, Max, x[0]);
        let mut decisions = Decisions::new(Program::new(&model, &[], 1e-6).unwrap());
        assert!(!decisions.decide(VarId(0), 1.));
    }
}
