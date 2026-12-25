//! An upper bound before branch and bound. PIQP proposes row multipliers
//! for the continuous master. Only the support-function calculation below
//! determines their value, independently of LP feasibility or convergence.

use crate::numerics::accuracy::{LINEAR, PHYSICAL, ROUNDING};
use crate::{
    Bounds,
    optimization::nlp::piqp::{CscMatrix, PiqpConfig, PiqpSolver, PiqpStatus, QUICK_PROOF},
};
use oximo::{
    Model,
    core::ObjectiveSense,
    expr::{LinearTerms, extract_linear},
    prelude::VarId,
};
use std::collections::VecDeque;

/// The end of a column's range that the row prices favour, the other end,
/// and the income lost per unit away from the first.
pub(super) struct Priced {
    pub best: f64,
    pub worst: f64,
    pub loss: f64,
}

/// Evaluate sup_x c'x + c0 - y'(Ax + a) + sup_b y'b for x in its
/// variable box and b in the row intervals. Integrality can only reduce it.
/// The columns say how much less a point away from the supremum earns.
fn certificate(
    model: &Model,
    lb: &[f64],
    ub: &[f64],
    multipliers: impl Iterator<Item = f64>,
) -> Option<(f64, Vec<Priced>)> {
    let arena = model.arena();
    let objective = model.try_objective().ok()?;
    if objective.sense != ObjectiveSense::Maximize {
        return None;
    }
    let cost = extract_linear(&arena, objective.expr)?;
    let mut residual = vec![Bounds::new(0., 0.); model.num_variables()];
    let mut upper = cost.constant;
    for &(v, c) in cost.coeffs.iter() {
        residual[v.index()] = residual[v.index()].add_scaled(1., Bounds::new(c, c));
    }
    let mut prices = multipliers;
    for row in model.constraints().algebraic().iter().filter(|r| r.active) {
        let y = prices.next()?;
        if !y.is_finite() {
            return None;
        }
        if y == 0. {
            continue;
        }
        let linear = extract_linear(&arena, row.lhs)?;
        let rhs = if y > 0. {
            (row.upper - linear.constant).next_up()
        } else {
            (row.lower - linear.constant).next_down()
        };
        upper = (upper + (y * rhs).next_up()).next_up();
        for &(v, a) in linear.coeffs.iter() {
            let r = &mut residual[v.index()];
            *r = r.add_scaled(-y, Bounds::new(a, a));
        }
    }
    let mut columns = Vec::with_capacity(residual.len());
    for (j, r) in residual.iter().enumerate() {
        if !r.min.is_finite() || !r.max.is_finite() || !lb[j].is_finite() || !ub[j].is_finite() {
            return None;
        }
        let domain = Bounds::new(lb[j], ub[j]);
        let sum = Bounds::new(upper, upper);
        upper = sum
            .add_scaled(r.min, domain)
            .max
            .max(sum.add_scaled(r.max, domain).max);
        let (best, worst) = if r.min > 0. {
            (ub[j], lb[j])
        } else {
            (lb[j], ub[j])
        };
        columns.push(Priced {
            best,
            worst,
            loss: r.min.max(-r.max).max(0.),
        });
    }
    upper.is_finite().then_some((upper, columns))
}

/// `lower ≤ Σ terms ≤ upper`. Subtracting a constant can round two limits
/// to one value, so an equality is marked as such.
#[derive(Clone)]
pub(super) struct Row {
    pub terms: Vec<(usize, f64)>,
    pub lower: f64,
    pub upper: f64,
    equality: bool,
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
    fn merge(&mut self) {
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
}

/// The rows of a program and the rows in which each column occurs.
#[derive(Clone)]
pub(super) struct Rows {
    pub rows: Vec<Row>,
    pub of_column: Vec<Vec<usize>>,
    pub whole: Vec<bool>,
}

impl Rows {
    fn new(rows: Vec<Row>, whole: Vec<bool>) -> Self {
        let mut of_column = vec![vec![]; whole.len()];
        for (i, row) in rows.iter().enumerate() {
            for &(j, _) in &row.terms {
                of_column[j].push(i);
            }
        }
        Self {
            rows,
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
            changes,
        } = work;
        let mut queue: VecDeque<usize> = start.into_iter().collect();
        for &i in &queue {
            queued[i] = true;
        }
        examined.extend(&queue);
        while let Some(i) = queue.pop_front() {
            queued[i] = false;
            visits[i] += 1;
            let row = &self.rows[i];
            let (mut least, mut most) = row.range(lb, ub);
            let size = [least, most, row.lower, row.upper]
                .into_iter()
                .filter(|v| v.is_finite())
                .fold(0., |size: f64, v| size.max(v.abs()));
            if least > row.upper + PHYSICAL * size || most < row.lower - PHYSICAL * size {
                return Err(i);
            }
            for term in &row.terms {
                let (l, u) = Row::ends(term, lb, ub);
                let (j, a) = *term;
                // Limits of `a x`, padded against rounding.
                let pad = ROUNDING * size;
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
                    if min > ub[j] || max < lb[j] {
                        return Err(i);
                    }
                }
                let (old_lb, old_ub) = (lb[j], ub[j]);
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
        let i = self.rows.len();
        for &(j, _) in &row.terms {
            self.of_column[j].push(i);
        }
        self.rows.push(row);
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
    /// Changes of the last call.
    pub changes: Vec<Change>,
}

impl Propagation {
    pub fn new(rows: usize) -> Self {
        Self {
            visits: vec![0; rows],
            queued: vec![false; rows],
            examined: vec![],
            changes: vec![],
        }
    }
}

/// Times that one row may tighten the ranges.
const VISITS: usize = 20;
/// Share of its range that a tightening must remove.
const GAIN: f64 = 0.01;

/// The continuous master as plain rows, which another thread can solve
/// again with some columns fixed.
#[derive(Clone)]
pub(super) struct Program {
    cost: Vec<f64>,
    pub rows: Rows,
    pub lb: Vec<f64>,
    pub ub: Vec<f64>,
    /// Relative accuracy of the optimal value.
    accuracy: f64,
}

/// A point and the multiplier of every row.
pub(super) struct Solution {
    pub point: Vec<f64>,
    prices: Vec<f64>,
}

impl Solution {
    /// An upper bound on `model` within the column ranges, valid whatever the
    /// accuracy of the solution.
    pub fn bound(&self, model: &Model, ranges: &(Vec<f64>, Vec<f64>)) -> Option<f64> {
        self.priced(model, ranges).map(|(upper, _)| upper)
    }

    /// The same bound with the income each column loses away from its best end.
    pub fn priced(
        &self,
        model: &Model,
        (lb, ub): &(Vec<f64>, Vec<f64>),
    ) -> Option<(f64, Vec<Priced>)> {
        certificate(model, lb, ub, self.prices.iter().copied())
    }
}

impl Program {
    /// A program solved to relative accuracy `accuracy`.
    /// `None` if the model has an unbounded column, a nonlinear row or
    /// inconsistent rows.
    pub fn new(model: &Model, implied_upper: &[(usize, f64)], accuracy: f64) -> Option<Self> {
        let vars = model.resolved_variables();
        let n = vars.len();
        let (mut lb, mut ub): (Vec<_>, Vec<_>) = vars.iter().map(|v| (v.lb, v.ub)).unzip();
        for &(j, max) in implied_upper {
            ub[j] = ub[j].min(max);
        }
        if lb.iter().chain(&ub).any(|b| !b.is_finite()) {
            return None;
        }
        let arena = model.arena();
        let mut cost = vec![0.; n];
        for &(v, c) in extract_linear(&arena, model.try_objective().ok()?.expr)?
            .coeffs
            .iter()
        {
            cost[v.index()] -= c;
        }
        let mut rows = Vec::new();
        for row in model.constraints().algebraic().iter().filter(|r| r.active) {
            let linear = extract_linear(&arena, row.lhs)?;
            rows.push(Row {
                terms: linear.coeffs.iter().map(|&(v, a)| (v.index(), a)).collect(),
                lower: row.lower - linear.constant,
                upper: row.upper - linear.constant,
                equality: row.lower == row.upper,
            });
        }
        let whole: Vec<_> = vars.iter().map(|v| v.domain.is_integer()).collect();
        let all = 0..rows.len();
        let rows = Rows::new(rows, whole);
        let mut work = Propagation::new(rows.rows.len());
        rows.propagate(all, &mut lb, &mut ub, &mut work).ok()?;
        Some(Self {
            cost,
            rows,
            lb,
            ub,
            accuracy,
        })
    }

    /// Add rows and the columns that only they contain.
    pub fn impose(&mut self, columns: &[Bounds], added: &[Row]) {
        let mut rows = std::mem::take(&mut self.rows.rows);
        let mut whole = std::mem::take(&mut self.rows.whole);
        for range in columns {
            self.cost.push(0.);
            self.lb.push(range.min);
            self.ub.push(range.max);
            whole.push(false);
        }
        for row in added {
            let mut row = row.clone();
            row.merge();
            rows.push(row);
        }
        self.rows = Rows::new(rows, whole);
    }

    pub fn ranges(&self) -> (Vec<f64>, Vec<f64>) {
        (self.lb.clone(), self.ub.clone())
    }

    /// The continuous optimum, as near as the solver came.
    pub fn optimum(&self) -> Option<Solution> {
        self.solve(0., QUICK_PROOF).map(|(solution, _)| solution)
    }

    /// An optimum that keeps a distance above the solver's error from every
    /// limit, so that the resulting schedule respects them. If the ranges leave
    /// no point, the error is a row that shows it, when the solver found one.
    pub fn point(&self) -> Result<Vec<f64>, Option<Row>> {
        // Small errors in every column can outweigh a contradiction, so a
        // quick proof need not hold.
        for proof in [QUICK_PROOF, PHYSICAL] {
            let (solution, solved) = self.solve(PHYSICAL, proof).ok_or(None)?;
            if solved {
                return Ok(solution.point);
            }
            if let Some(row) = self.contradiction(&solution.prices) {
                return Err(Some(row));
            }
        }
        Err(None)
    }

    /// The point with states nearest to those of a plan,
    /// `min Σ_{on} (1 − x) + Σ_{off} x`.
    pub fn nearest(&mut self, plan: &[(VarId, f64)]) -> Option<Vec<f64>> {
        let mut distance = vec![0.; self.cost.len()];
        for &(state, value) in plan {
            distance[state.index()] = 1. - 2. * value;
        }
        let cost = std::mem::replace(&mut self.cost, distance);
        let point = self.point();
        self.cost = cost;
        point.ok()
    }

    pub fn fixed(&self, column: VarId) -> bool {
        self.lb[column.index()] == self.ub[column.index()]
    }

    /// Solve with every range narrowed by `margin` at both ends. Also says
    /// whether the solver reached the optimum. Without one, the prices are
    /// multipliers that may show why. `proof` is the error at which the solver
    /// takes them for a proof.
    ///
    /// Ranges differ by many orders of magnitude: a bypass can be a thousand
    /// times as wide as a turbine. The solver therefore works with each
    /// column's position in its range and with rows whose largest term is one,
    ///
    /// ```text
    /// x = l + (u − l) y,   0 ≤ y ≤ 1,   Σ_j s_i a_ij (u_j − l_j) y_j
    /// ```
    ///
    /// so its accuracy and `margin` are shares of what a column or row can do.
    ///
    /// Columns whose range is below the solver's accuracy are constants. A
    /// row that no point within the ranges can violate has zero price. The
    /// solver receives neither.
    fn solve(&self, margin: f64, proof: f64) -> Option<(Solution, bool)> {
        let narrow = |l: f64, u: f64| {
            if u - l > 4. * margin {
                (l + margin, u - margin)
            } else {
                (l, u)
            }
        };
        let width = |j: usize| self.ub[j] - self.lb[j];
        let mut free = Vec::new();
        let mut place = vec![None; self.cost.len()];
        let mut point = vec![0.; self.cost.len()];
        for (j, (&l, &u)) in self.lb.iter().zip(&self.ub).enumerate() {
            if u - l > LINEAR {
                place[j] = Some(free.len());
                free.push(j);
                point[j] = l;
            } else {
                point[j] = 0_f64.clamp(l, u);
            }
        }
        let mut equalities = vec![vec![]; free.len()];
        let mut inequalities = vec![vec![]; free.len()];
        let (mut rhs, mut lower, mut upper) = (vec![], vec![], vec![]);
        // Row and scale of each equality and inequality passed to the solver.
        let (mut equal, mut ranged) = (vec![], vec![]);
        for (i, row) in self.rows.rows.iter().enumerate() {
            let (least, most) = row.range(&self.lb, &self.ub);
            if least >= row.lower && most <= row.upper
                || row.terms.iter().all(|&(j, _)| place[j].is_none())
            {
                continue;
            }
            let constant: f64 = row.terms.iter().map(|&(j, a)| a * point[j]).sum();
            let terms = || {
                let terms = row.terms.iter();
                terms.filter_map(|&(j, a)| place[j].map(|c| (c, a * width(j))))
            };
            let scale = 1. / terms().fold(0., |largest: f64, (_, a)| largest.max(a.abs()));
            let (columns, k) = if row.equality {
                rhs.push((row.lower - constant) * scale);
                equal.push((i, scale));
                (&mut equalities, rhs.len() - 1)
            } else {
                let (l, u) = narrow(
                    (row.lower - constant) * scale,
                    (row.upper - constant) * scale,
                );
                lower.push(l);
                upper.push(u);
                ranged.push((i, scale));
                (&mut inequalities, lower.len() - 1)
            };
            for (c, a) in terms() {
                columns[c].push((k, a * scale));
            }
        }
        let mut prices = vec![0.; self.rows.rows.len()];
        if free.is_empty() {
            return Some((Solution { point, prices }, true));
        }
        let cost: Vec<_> = free.iter().map(|&j| self.cost[j] * width(j)).collect();
        let (lb, ub): (Vec<_>, Vec<_>) = free.iter().map(|_| narrow(0., 1.)).unzip();
        let solution = PiqpSolver::new()
            .solve_qp(
                &CscMatrix::zeros(free.len(), free.len()),
                &cost,
                &CscMatrix::from_columns(rhs.len(), equalities),
                &rhs,
                &CscMatrix::from_columns(lower.len(), inequalities),
                &lower,
                &upper,
                &lb,
                &ub,
                PiqpConfig {
                    // The bound holds for any multipliers, and dispatch solves
                    // the equations of a plan again. Rows need no more than
                    // the accuracy of the replay.
                    eps_abs: PHYSICAL,
                    eps_rel: PHYSICAL,
                    eps_duality_gap_abs: PHYSICAL,
                    eps_duality_gap_rel: self.accuracy,
                    eps_infeasible: proof,
                    max_iter: 200,
                },
            )
            .ok()?;
        let solved = solution.status == PiqpStatus::Solved;
        for (&j, y) in free.iter().zip(solution.x) {
            point[j] += width(j) * y;
        }
        for (&(i, scale), y) in equal.iter().zip(solution.y) {
            prices[i] = y * scale;
        }
        for (&(i, scale), (hi, lo)) in ranged.iter().zip(solution.z_u.iter().zip(&solution.z_l)) {
            prices[i] = (hi - lo) * scale;
        }
        Some((Solution { point, prices }, solved))
    }

    /// The rows added up with the multipliers `y` of an infeasible solve,
    ///
    /// ```text
    /// Σ_i y_i row_i ≤ Σ_i y_i limit_i     upper limit if y_i > 0, else lower
    /// ```
    ///
    /// Every point of the program obeys this row for any `y` (Farkas). It is
    /// returned only if no point within the present ranges does.
    fn contradiction(&self, multipliers: &[f64]) -> Option<Row> {
        let largest = multipliers.iter().fold(0., |m: f64, y| m.max(y.abs()));
        let (mut terms, mut limit) = (vec![], 0.);
        for (row, y) in self.rows.rows.iter().zip(multipliers) {
            let y = y / largest;
            let side = if y > 0. { row.upper } else { row.lower };
            if y != 0. && side.is_finite() {
                limit += y * side;
                terms.extend(row.terms.iter().map(|&(j, a)| (j, a * y)));
            }
        }
        let sum = Row::below(terms, limit);
        let (least, _) = sum.range(&self.lb, &self.ub);
        (least > sum.upper).then_some(sum)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use oximo::prelude::*;

    #[test]
    fn arbitrary_prices_cover_negative_domains_offsets_and_stationarity_error() {
        let model = Model::new("support");
        variable!(model, -3. <= x <= -1.);
        variable!(model, y, Bin);
        constraint!(model, 2. * x + y + 4. <= 3.);
        constraint!(model, x - y >= -3.);
        objective!(model, Max, 7. - x + 2. * y);
        // x=-2, y=1 attains 11. Neither price vector is stationary.
        for prices in [[0., 0.], [0.25, -0.5], [3., -4.]] {
            let bound = certificate(&model, &[-3., 0.], &[-1., 1.], prices.into_iter()).unwrap();
            assert!(bound.0 >= 11.);
        }
        assert!(certificate(&model, &[-3., 0.], &[-1., 1.], [-1., 0.].into_iter()).is_none());
        assert!(certificate(&model, &[-3., 0.], &[-1., 1.], [0., f64::NAN].into_iter()).is_none());
    }

    #[test]
    fn continuous_bound_prices_equalities_and_both_inequality_sides() {
        let model = Model::new("fractional optimum");
        variable!(model, 0. <= x <= 1.);
        variable!(model, 0. <= y <= 2.);
        variable!(model, -2. <= z <= 2.);
        constraint!(model, y <= 1.5);
        constraint!(model, 2. * x == y);
        constraint!(model, z >= -1.);
        objective!(model, Max, 2. * x - z + 5.);
        let program = Program::new(&model, &[], PHYSICAL).unwrap();
        let optimum = program.optimum().unwrap();
        let bound = optimum.bound(&model, &program.ranges()).unwrap();
        assert!((7.5..7.50001).contains(&bound), "{bound}");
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
        let mut work = Propagation::new(rows.rows.len());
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
                    let feasible = rows.rows.iter().all(|row| {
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

    #[test]
    fn missing_domain_cannot_hide_even_a_small_residual() {
        let model = Model::new("unbounded box");
        variable!(model, x >= 0.);
        constraint!(model, x <= 1.);
        objective!(model, Max, x);
        assert!(
            certificate(
                &model,
                &[0.],
                &[f64::INFINITY],
                [1_f64.next_down()].into_iter()
            )
            .is_none()
        );
        assert!(Program::new(&model, &[], 0.).is_none());
    }
}
