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
//! This clause is learned. It excludes no plan of the program, and prevents
//! the same contradiction from here on. Then the decisions are withdrawn back
//! to where the new clause settles one of them the other way. This is conflict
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

/// Why a range changed.
#[derive(Clone, Copy)]
enum Reason {
    Decision,
    Row(usize),
    Clause(usize),
}

/// One change of a range since the start.
struct Step {
    change: Change,
    reason: Reason,
    /// Number of decisions taken so far.
    level: usize,
    /// The step before it that changed the same column.
    previous: Option<usize>,
}

/// A learned contradiction over binary columns: not all `(column, forbidden)`
/// values may hold at once. The first two literals are watched.
struct Clause {
    literals: Vec<(usize, bool)>,
}

/// What contradicted the current ranges.
enum Conflict {
    Row(Row),
    Clause(usize),
}

/// What the program says once every state is decided.
pub(super) enum Outcome {
    /// Its solution.
    Plan(Vec<f64>),
    /// No point obeys the decisions, and all are withdrawn. The point nearest
    /// to them that obeys what this contradiction taught.
    Restart(Vec<f64>),
}

fn watch_key(column: usize, value: bool) -> usize {
    2 * column + usize::from(value)
}

fn lit_falsified(lb: &[f64], ub: &[f64], (col, forbidden): (usize, bool)) -> bool {
    lb[col] == ub[col] && (lb[col] > 0.5) == forbidden
}

fn lit_satisfied(lb: &[f64], ub: &[f64], (col, forbidden): (usize, bool)) -> bool {
    lb[col] == ub[col] && (lb[col] > 0.5) != forbidden
}

/// Decide the states that `next` returns until none is left, then `solve`.
pub(super) struct Decisions {
    program: Program,
    steps: Vec<Step>,
    /// Last step of each column.
    last: Vec<Option<usize>>,
    level: usize,
    /// For each column, the number of the last learned clause that contains it.
    blamed: Vec<usize>,
    learned: usize,
    work: Propagation,
    clauses: Vec<Clause>,
    /// Learned clauses watching `(column, value)`.
    watches: Vec<Vec<usize>>,
    seed_rows: Vec<usize>,
}

impl Decisions {
    pub fn new(program: Program) -> Self {
        let ncols = program.lb.len();
        Self {
            steps: vec![],
            last: vec![None; ncols],
            level: 0,
            blamed: vec![0; ncols],
            learned: 0,
            work: Propagation::new(program.rows.list.len()),
            clauses: vec![],
            watches: vec![vec![]; 2 * ncols],
            seed_rows: vec![],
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

    /// Set an undecided column and propagate without learning from conflicts.
    fn try_decide(&mut self, column: VarId, value: f64) -> Result<(), Conflict> {
        let column = column.index();
        self.level += 1;
        let before = (self.program.lb[column], self.program.ub[column]);
        let after = (value, value);
        (self.program.lb[column], self.program.ub[column]) = after;
        let scan_from = self.steps.len();
        self.record(
            Change {
                column,
                before,
                after,
                row: None,
            },
            Reason::Decision,
        );
        self.propagate(&[], scan_from)
    }

    /// Set an undecided column. False if the program has no plan at all.
    pub fn decide(&mut self, column: VarId, value: f64) -> bool {
        match self.try_decide(column, value) {
            Ok(()) => true,
            Err(conflict) => self.learn(conflict),
        }
    }

    /// Round `wanted` decisions via propagation only, returning `point` with
    /// those columns fixed to their propagated values, or `None` on the first
    /// conflict without running conflict analysis.
    pub fn round_without_conflict(
        program: Program,
        point: &[f64],
        wanted: &[(VarId, f64)],
    ) -> Option<Vec<f64>> {
        let mut decisions = Self::new(program);
        while let Some((column, value)) = decisions.next(wanted) {
            decisions.try_decide(column, value).ok()?;
        }
        let mut rounded = point.to_vec();
        for &(state, _) in wanted {
            rounded[state.index()] = decisions.program.lb[state.index()];
        }
        Some(rounded)
    }

    /// No point of the program obeys the decisions in force. Learn from the
    /// row that shows it, or exclude just these decisions if there is none,
    /// and withdraw them all. False if the program has no plan at all.
    fn reject(&mut self, contradiction: Option<Row>) -> bool {
        let row = contradiction.map_or_else(
            || {
                let decided = self
                    .steps
                    .iter()
                    .filter(|s| s.level > 0 && matches!(s.reason, Reason::Decision))
                    .map(|s| &s.change);
                excluded(decided)
            },
            |row| self.essential(&row),
        );
        // The learned clause excludes these decisions. The row it follows from is
        // stricter, because it also limits flows and storage.
        let possible = self.learn(Conflict::Row(row.clone()));
        self.withdraw(0);
        possible && self.add_row(row).is_ok()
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

    /// Learn clauses and withdraw decisions until the ranges are consistent.
    fn learn(&mut self, mut conflict: Conflict) -> bool {
        while let Some((literals, level)) = self.explain(&conflict) {
            self.withdraw(level);
            self.learned += 1;
            for &(j, _) in &literals {
                self.blamed[j] = self.learned;
            }
            match self.add_clause(literals) {
                Ok(()) => return true,
                Err(next) => conflict = next,
            }
        }
        false
    }

    /// Add a linear row to the program and shrink the ranges to what it leaves.
    fn add_row(&mut self, row: Row) -> Result<(), Conflict> {
        let i = self.program.rows.push(row);
        self.work.grow(i + 1);
        let scan_from = self.steps.len();
        self.propagate(&[i], scan_from)
    }

    /// Add a learned clause (with `literals[0]` asserting at the current level)
    /// and propagate the forced value.
    fn add_clause(&mut self, literals: Vec<(usize, bool)>) -> Result<(), Conflict> {
        let (col, forbidden) = literals[0];
        debug_assert!(
            self.program.lb[col] != self.program.ub[col],
            "asserting literal must be unfixed after backtracking"
        );
        debug_assert!(
            literals[1..]
                .iter()
                .all(|&lit| lit_falsified(&self.program.lb, &self.program.ub, lit)),
            "all non-asserting literals must be falsified at the backtrack level"
        );
        let forced = if forbidden { 0. } else { 1. };
        let reason = if literals.len() == 1 {
            // Level-0 unit clause: fixed permanently, no watch needed.
            Reason::Decision
        } else {
            let ci = self.clauses.len();
            self.watches[watch_key(literals[0].0, literals[0].1)].push(ci);
            self.watches[watch_key(literals[1].0, literals[1].1)].push(ci);
            self.clauses.push(Clause { literals });
            Reason::Clause(ci)
        };
        let before = (self.program.lb[col], self.program.ub[col]);
        let after = (forced, forced);
        (self.program.lb[col], self.program.ub[col]) = after;
        let scan_from = self.steps.len();
        self.record(
            Change {
                column: col,
                before,
                after,
                row: None,
            },
            reason,
        );
        self.propagate(&[], scan_from)
    }

    /// Propagate watched clauses and linear rows to a fixed point.
    fn propagate(&mut self, initial_rows: &[usize], scan_from: usize) -> Result<(), Conflict> {
        let mut next_clause_step = scan_from;
        let mut next_row_step = scan_from;
        self.seed_rows.clear();
        self.seed_rows.extend_from_slice(initial_rows);
        loop {
            if next_clause_step < self.steps.len() {
                self.propagate_clauses(next_clause_step)
                    .map_err(Conflict::Clause)?;
                next_clause_step = self.steps.len();
            }
            for s in next_row_step..self.steps.len() {
                if !matches!(self.steps[s].reason, Reason::Row(_)) {
                    let col = self.steps[s].change.column;
                    self.seed_rows
                        .extend_from_slice(&self.program.rows.of_column[col]);
                }
            }
            if self.seed_rows.is_empty() {
                return Ok(());
            }
            let Program {
                rows: all, lb, ub, ..
            } = &mut self.program;
            let result = all.propagate(self.seed_rows.drain(..), lb, ub, &mut self.work);
            let changes = std::mem::take(&mut self.work.changes);
            for &change in &changes {
                let row = change.row.expect("propagated change comes from a row");
                self.record(change, Reason::Row(row));
            }
            self.work.changes = changes;
            self.work.changes.clear();
            if let Err(i) = result {
                return Err(Conflict::Row(self.program.rows.list[i].clone()));
            }
            next_row_step = self.steps.len();
            if next_clause_step == self.steps.len() {
                return Ok(());
            }
        }
    }

    /// Two-watched-literal propagation for binary columns fixed from `from_step` onward.
    fn propagate_clauses(&mut self, from_step: usize) -> Result<(), usize> {
        let mut s = from_step;
        while s < self.steps.len() {
            let col = self.steps[s].change.column;
            s += 1;
            if !self.program.rows.whole[col] || self.program.lb[col] != self.program.ub[col] {
                continue;
            }
            let val = self.program.lb[col] > 0.5;
            let key = watch_key(col, val);
            let mut i = 0;
            while i < self.watches[key].len() {
                let ci = self.watches[key][i];
                let clause = &mut self.clauses[ci];
                if clause.literals[0] == (col, val) {
                    clause.literals.swap(0, 1);
                }
                let other = clause.literals[0];
                if lit_satisfied(&self.program.lb, &self.program.ub, other) {
                    i += 1;
                    continue;
                }
                if let Some(k) = (2..clause.literals.len()).find(|&k| {
                    !lit_falsified(&self.program.lb, &self.program.ub, clause.literals[k])
                }) {
                    clause.literals.swap(1, k);
                    let new_lit = clause.literals[1];
                    self.watches[key].swap_remove(i);
                    self.watches[watch_key(new_lit.0, new_lit.1)].push(ci);
                    continue;
                }
                i += 1;
                if lit_falsified(&self.program.lb, &self.program.ub, other) {
                    return Err(ci);
                }
                let (ucol, forbidden) = other;
                let forced = if forbidden { 0. } else { 1. };
                let before = (self.program.lb[ucol], self.program.ub[ucol]);
                let after = (forced, forced);
                (self.program.lb[ucol], self.program.ub[ucol]) = after;
                self.record(
                    Change {
                        column: ucol,
                        before,
                        after,
                        row: None,
                    },
                    Reason::Clause(ci),
                );
            }
        }
        Ok(())
    }

    fn record(&mut self, change: Change, reason: Reason) {
        let previous = self.last[change.column].replace(self.steps.len());
        self.steps.push(Step {
            change,
            reason,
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

    /// The decisions that together cause `conflict`, as a clause with the
    /// asserting literal first and a second-highest-level literal second, and
    /// the level at which that clause settles the asserting literal. `None` if
    /// the conflict holds without any decision.
    fn explain(&self, conflict: &Conflict) -> Option<(Vec<(usize, bool)>, usize)> {
        let mut open = BTreeSet::new();
        match conflict {
            Conflict::Row(row) => {
                let (least, most) = row.range(&self.program.lb, &self.program.ub);
                if least > row.upper {
                    // Half the excess keeps the explanation clear of rounding.
                    let spare = 0.5 * (least - row.upper);
                    self.causes(&row.terms, None, 1., self.steps.len(), spare, &mut open);
                } else {
                    let spare = 0.5 * (row.lower - most).max(0.);
                    self.causes(&row.terms, None, -1., self.steps.len(), spare, &mut open);
                }
            }
            Conflict::Clause(ci) => {
                for &(j, _) in &self.clauses[*ci].literals {
                    if let Some(k) = self.last[j] {
                        open.insert(k);
                    }
                }
            }
        }
        let mut kept = vec![];
        while let Some(k) = open.pop_last() {
            let Step {
                change,
                reason,
                level: l,
                ..
            } = &self.steps[k];
            if *l == 0 {
                continue;
            }
            // `open.pop_last()` visits steps in non-increasing decision level.
            // Keep resolving until a single binary step remains at the highest
            // surviving level (`kept[0]`), so backtracking to `settled` leaves
            // only that literal unfixed and immediately asserts it.
            let alone = || {
                let next = open.last().map(|&next| self.steps[next].level);
                next.is_none_or(|next| next < *l)
            };
            let resolve = !self.program.rows.whole[change.column] || kept.is_empty() && !alone();
            match (*reason, resolve) {
                (Reason::Row(row_idx), true) => {
                    let terms = &self.program.rows.list[row_idx].terms;
                    let (_, a) = terms
                        .iter()
                        .find(|t| t.0 == change.column)
                        .expect("a reason contains the column it changed");
                    let raised = change.after.0 > change.before.0;
                    // A lower limit of `a x`, a > 0, follows from the greatest values
                    // of the other terms.
                    let sign = if (*a > 0.) == raised { -1. } else { 1. };
                    self.causes(terms, Some(change.column), sign, k, 0., &mut open);
                }
                (Reason::Clause(ci), true) => {
                    for &(j, _) in &self.clauses[ci].literals {
                        if j == change.column {
                            continue;
                        }
                        let mut at = self.last[j];
                        while let Some(s) = at {
                            if s < k {
                                open.insert(s);
                                break;
                            }
                            at = self.steps[s].previous;
                        }
                    }
                }
                _ => kept.push(k),
            }
        }
        let levels = kept.iter().map(|&k| self.steps[k].level);
        let latest = levels.clone().max()?;
        let settled = levels.filter(|&l| l < latest).max().unwrap_or(0);
        // `kept[0]` is already the unique literal at `latest`; place a
        // `settled`-level literal at `kept[1]` so 2-watched literals hold
        // across backtracks.
        debug_assert_eq!(self.steps[kept[0]].level, latest);
        if kept.len() >= 2
            && let Some(pos) = kept[1..]
                .iter()
                .position(|&k| self.steps[k].level == settled)
        {
            kept.swap(1, pos + 1);
        }
        let literals = kept
            .iter()
            .map(|&k| {
                let c = &self.steps[k].change;
                (c.column, c.after.0 > 0.5)
            })
            .collect();
        Some((literals, settled))
    }

    /// Steps before `end` that make the least value of `Σ sign a x` what it
    /// is, or lower by at most `spare`.
    fn causes(
        &self,
        terms: &[(usize, f64)],
        skip: Option<usize>,
        sign: f64,
        end: usize,
        mut spare: f64,
        steps: &mut BTreeSet<usize>,
    ) {
        for &(j, a) in terms {
            if Some(j) == skip {
                continue;
            }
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
                for clause in &decisions.clauses {
                    assert!(
                        clause
                            .literals
                            .iter()
                            .any(|&(j, forbidden)| (plan[j] > 0.5) != forbidden),
                        "{:?}",
                        clause.literals
                    );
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
        for clause in &decisions.clauses {
            assert!(
                clause
                    .literals
                    .iter()
                    .any(|&(j, forbidden)| (plan[j] > 0.5) != forbidden),
                "{:?}",
                clause.literals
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

    /// A continuous change at level 2 whose causes all lie at level 1 must
    /// still resolve down to a single literal at level 1 before backtracking.
    #[test]
    fn conflict_resolving_below_current_level_produces_valid_asserting_clause() {
        let model = Model::new("lower-level conflict");
        variable!(model, a, Bin);
        variable!(model, b, Bin);
        variable!(model, c, Bin);
        variable!(model, 0. <= y <= 10.);
        // At level 1: a=1 forces b=1 via row 0.
        constraint!(model, a - b <= 0.);
        // Row 1 links a, b, y: y >= 4*a + 4*b (so y >= 8 when a=b=1).
        constraint!(model, y - 4. * a - 4. * b >= 0.);
        // Row 2 forbids y >= 8 when c = 1, or even unconditionally if tight.
        constraint!(model, y <= 7.);
        objective!(model, Max, a + b + c);
        let mut decisions = Decisions::new(Program::new(&model, &[], 1e-6).unwrap());
        // Simulate level 1 (a=1, b=1 propagated) and level 2 (c=1, with a
        // continuous step at level 2 whose causes are at level 1).
        decisions.level = 1;
        let fix = |d: &mut Decisions, col: usize, val: f64, reason: Reason| {
            let before = (d.program.lb[col], d.program.ub[col]);
            (d.program.lb[col], d.program.ub[col]) = (val, val);
            d.record(
                Change {
                    column: col,
                    before,
                    after: (val, val),
                    row: None,
                },
                reason,
            );
        };
        fix(&mut decisions, 0, 1., Reason::Decision);
        fix(&mut decisions, 1, 1., Reason::Row(0));
        decisions.level = 2;
        fix(&mut decisions, 2, 1., Reason::Decision);
        let before_y = (decisions.program.lb[3], decisions.program.ub[3]);
        decisions.program.lb[3] = 8.;
        decisions.record(
            Change {
                column: 3,
                before: before_y,
                after: (8., 10.),
                row: Some(1),
            },
            Reason::Row(1),
        );
        // Row 2 (y <= 7) is violated by the level-2 continuous step on y, whose
        // causes are both at level 1 (a and b). `explain` must resolve b into a
        // so only one literal at level 1 remains (`[(a, true)]`, settled = 0).
        let (literals, settled) = decisions
            .explain(&Conflict::Row(decisions.program.rows.list[2].clone()))
            .unwrap();
        assert_eq!(literals, vec![(0, true)]);
        assert_eq!(settled, 0);
    }

    /// Multi-level backtracking with watched clauses moving across literals and
    /// triggering clause-based conflicts and resolutions.
    #[test]
    fn watched_clauses_keep_every_plan_across_multi_level_backtracks() {
        let model = Model::new("pigeonhole-like");
        variable!(model, x[i in 0..6usize], Bin);
        // Require at least 3 variables on, with overlapping pair/triple limits.
        constraint!(model, sum!(x[i] for i in 0..6usize) >= 3.);
        constraint!(model, x[0] + x[1] + x[2] <= 1.);
        constraint!(model, x[1] + x[2] + x[3] <= 1.);
        constraint!(model, x[2] + x[3] + x[4] <= 1.);
        constraint!(model, x[3] + x[4] + x[5] <= 2.);
        constraint!(model, x[0] + x[5] <= 1.);
        objective!(model, Max, sum!(x[i] for i in 0..6usize));
        let feasible = |x: [f64; 6]| {
            x.iter().sum::<f64>() >= 3.
                && x[0] + x[1] + x[2] <= 1.
                && x[1] + x[2] + x[3] <= 1.
                && x[2] + x[3] + x[4] <= 1.
                && x[3] + x[4] + x[5] <= 2.
                && x[0] + x[5] <= 1.
        };
        let plans: Vec<[f64; 6]> = (0..64_u32)
            .map(|n| std::array::from_fn(|i| f64::from(n >> i & 1)))
            .filter(|&x| feasible(x))
            .collect();
        assert!(!plans.is_empty());
        let ids: Vec<_> = (0..6).map(|i| VarId(i as u32)).collect();
        let mut decisions = Decisions::new(Program::new(&model, &[], 1e-6).unwrap());
        for wanted in [0b111_111_u32, 0b101_010, 0b010_101, 0b110_011, 0b000_111] {
            decisions.withdraw(0);
            let states: Vec<_> = ids
                .iter()
                .map(|&v| (v, f64::from(wanted >> v.index() & 1)))
                .collect();
            while let Some((state, value)) = decisions.next(&states) {
                assert!(decisions.decide(state, value));
            }
            let found: [f64; 6] = std::array::from_fn(|i| decisions.program.lb[i].round());
            assert!(plans.contains(&found), "invalid plan {found:?}");
            for plan in &plans {
                for clause in &decisions.clauses {
                    assert!(
                        clause
                            .literals
                            .iter()
                            .any(|&(j, forbidden)| (plan[j] > 0.5) != forbidden),
                        "clause {:?} excluded feasible plan {plan:?}",
                        clause.literals
                    );
                }
            }
        }
    }
}
