//! The continuous master as a linear program that another thread can solve
//! again with some columns fixed. If it has no point, the multipliers of the
//! solver are turned into a row that shows it.

use super::{
    cuts::Cut,
    dual::Solution,
    fans::{Line, compact},
    ranges::{Propagation, Row, Rows},
};
use crate::{
    Bounds,
    numerics::accuracy::{LINEAR, PHYSICAL, SHARE},
    optimization::nlp::quadratic::{CscMatrix, QUICK_PROOF, QpConfig, QpSolver, QpStatus},
};
use oximo::{Model, expr::extract_linear, prelude::VarId};

/// `min Σ c x` within the rows and ranges.
#[derive(Clone)]
pub(super) struct Program {
    cost: Vec<f64>,
    pub rows: Rows,
    pub lb: Vec<f64>,
    pub ub: Vec<f64>,
    /// Relative accuracy of the optimal value.
    accuracy: f64,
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
        let mut work = Propagation::new(rows.list.len());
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
        let mut rows = std::mem::take(&mut self.rows.list);
        let mut whole = std::mem::take(&mut self.rows.whole);
        for range in columns {
            self.cost.push(0.);
            self.lb.push(range.min);
            self.ub.push(range.max);
            whole.push(false);
        }
        rows.extend_from_slice(added);
        self.rows = Rows::new(rows, whole);
    }

    /// Leave the plan out that `other` cuts off.
    pub fn exclude(&mut self, other: Cut) {
        let terms = other.terms.iter().map(|&(v, a)| (v.index(), a));
        self.rows.push(Row::below(terms.collect(), other.upper));
    }

    pub fn ranges(&self) -> (Vec<f64>, Vec<f64>) {
        (self.lb.clone(), self.ub.clone())
    }

    /// Accuracy of the rows, by enough finer than that of the optimal value
    /// that their errors do not show in it. The solver improves both together,
    /// so exact rows would cost time even for a rough optimum.
    fn residual(&self) -> f64 {
        (SHARE * SHARE * self.accuracy).max(PHYSICAL)
    }

    /// The continuous optimum, as near as the solver came.
    pub fn optimum(&self) -> Option<Solution> {
        let solution = self.solve(0., self.residual(), QUICK_PROOF);
        solution.map(|(solution, _)| solution)
    }

    /// An optimum that keeps a distance above the solver's error from every
    /// limit, so that the resulting schedule respects them. If the ranges leave
    /// no point, the error is a row that shows it, when the solver found one.
    pub fn point(&self) -> Result<Vec<f64>, Option<Row>> {
        // Small errors in every column can outweigh a contradiction, so a
        // quick proof need not hold.
        for (error, proof) in [(self.residual(), QUICK_PROOF), (PHYSICAL, PHYSICAL)] {
            let (solution, status) = self.solve(error, error, proof).ok_or(None)?;
            // Rounding can keep the solver from proving that a good point is
            // the optimum, so check the point itself.
            if status == QpStatus::Solved || self.obeyed(&solution.point) {
                return Ok(solution.point);
            }
            if let Some(row) = self.contradiction(&solution.prices) {
                return Err(Some(row));
            }
            // Only a doubtful proof ends differently with a stricter one.
            if status != QpStatus::PrimalInfeasible {
                break;
            }
        }
        Err(None)
    }

    /// Whether a point obeys every row and range.
    fn obeyed(&self, point: &[f64]) -> bool {
        let mut ranges = self.lb.iter().zip(&self.ub).zip(point);
        ranges.all(|((l, u), x)| (l - x).max(x - u) <= PHYSICAL * (u - l).max(LINEAR))
            && self.rows.list.iter().all(|row| row.redundant(point, point))
    }

    /// The point with states nearest to those of a plan,
    /// `min Σ_{on} (1 − x) + Σ_{off} x`.
    pub fn nearest(&mut self, plan: &[(VarId, f64)]) -> Option<Vec<f64>> {
        let mut distance = vec![0.; self.cost.len()];
        for &(state, value) in plan {
            distance[state.index()] = 1. - 2. * value;
        }
        let cost = std::mem::replace(&mut self.cost, distance);
        let nearest = self.optimum();
        self.cost = cost;
        let nearest = nearest?;
        let possible = self.contradiction(&nearest.prices).is_none();
        possible.then_some(nearest.point)
    }

    /// The objective of the master at a point, less its constant.
    pub fn income(&self, point: &[f64]) -> f64 {
        -self.cost.iter().zip(point).map(|(c, x)| c * x).sum::<f64>()
    }

    /// Relative accuracy of an optimum.
    pub fn accuracy(&self) -> f64 {
        self.accuracy
    }

    /// The optimum with every state within `reach` of a plan and, together,
    /// at most `reach · switches` from it.
    pub fn near(
        &self,
        states: &[VarId],
        plan: &[f64],
        reach: f64,
        switches: Option<f64>,
    ) -> Option<Vec<f64>> {
        let mut near = self.clone();
        near.rows.whole.fill(false);
        // |x − 0| = x and |x − 1| = 1 − x
        let (mut distance, mut on) = (vec![], 0.);
        for state in states {
            let j = state.index();
            let now = plan[j].round();
            near.lb[j] = near.lb[j].max(now - reach);
            near.ub[j] = near.ub[j].min(now + reach);
            distance.push((j, 1. - 2. * now));
            on += now;
        }
        if let Some(switches) = switches {
            near.rows.push(Row::below(distance, reach * switches - on));
        }
        let mut work = Propagation::new(near.rows.list.len());
        let all = 0..near.rows.list.len();
        near.rows
            .propagate(all, &mut near.lb, &mut near.ub, &mut work)
            .ok()?;
        near.optimum().map(|solution| solution.point)
    }

    pub fn fixed(&self, column: VarId) -> bool {
        self.lb[column.index()] == self.ub[column.index()]
    }

    /// Solve with every range narrowed by `margin` at both ends and rows that
    /// hold to `residual`. Also says whether the solver reached the optimum.
    /// Without one, the prices are multipliers that may show why. `proof` is
    /// the error at which the solver takes them for a proof.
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
    /// solver receives neither. Decisions can determine a column up to
    /// rounding, and stretching such a range to one would turn the rounding
    /// into a contradiction. Rows around one curve take their shortest form
    /// (`fans.rs`).
    fn solve(&self, margin: f64, residual: f64, proof: f64) -> Option<(Solution, QpStatus)> {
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
        // The rows passed to the solver, each with its number and scale.
        let (mut equalities, mut equal) = (vec![], vec![]);
        let (mut inequalities, mut ranged) = (vec![], vec![]);
        for (i, row) in self.rows.list.iter().enumerate() {
            if row.redundant(&self.lb, &self.ub)
                || row.terms.iter().all(|&(j, _)| place[j].is_none())
            {
                continue;
            }
            let constant: f64 = row.terms.iter().map(|&(j, a)| a * point[j]).sum();
            let terms = row.terms.iter();
            let terms = terms.filter_map(|&(j, a)| place[j].map(|c| (c, a * width(j))));
            let mut terms: Vec<_> = terms.collect();
            let scale = 1. / terms.iter().fold(0., |m: f64, (_, a)| m.max(a.abs()));
            for (_, a) in &mut terms {
                *a *= scale;
            }
            let [lower, upper] = [row.lower, row.upper].map(|limit| (limit - constant) * scale);
            if row.equality {
                equalities.push((terms, lower));
                equal.push((i, scale));
            } else {
                let (lower, upper) = narrow(lower, upper);
                inequalities.push(Line {
                    terms,
                    lower,
                    upper,
                });
                ranged.push((i, scale));
            }
        }
        let mut prices = vec![0.; self.rows.list.len()];
        if free.is_empty() {
            return Some((Solution { point, prices }, QpStatus::Solved));
        }
        let sums = compact(&mut inequalities, free.len());
        let count = free.len() + sums.len();
        for (column, mut terms) in (free.len()..).zip(sums) {
            terms.push((column, -1.));
            equalities.push((terms, 0.));
        }
        let mut remain = inequalities.iter().map(Line::limits);
        ranged.retain(|_| remain.next() == Some(true));
        inequalities.retain(Line::limits);

        let mut cost: Vec<_> = free.iter().map(|&j| self.cost[j] * width(j)).collect();
        cost.resize(count, 0.);
        let (low, high) = narrow(0., 1.);
        let (mut lb, mut ub) = (vec![low; free.len()], vec![high; free.len()]);
        lb.resize(count, f64::NEG_INFINITY);
        ub.resize(count, f64::INFINITY);
        let rhs: Vec<_> = equalities.iter().map(|&(_, value)| value).collect();
        let limits = inequalities.iter().map(|line| (line.lower, line.upper));
        let (lower, upper): (Vec<_>, Vec<_>) = limits.unzip();
        let solution = QpSolver::new()
            .solve_qp(
                &CscMatrix::zeros(count, count),
                &cost,
                &CscMatrix::from_rows(count, equalities.iter().map(|(terms, _)| &terms[..])),
                &rhs,
                &CscMatrix::from_rows(count, inequalities.iter().map(|line| &line.terms[..])),
                &lower,
                &upper,
                &lb,
                &ub,
                QpConfig {
                    // The bound holds for any multipliers, and dispatch solves
                    // the equations of a plan again. Rows never need more than
                    // the accuracy of the replay.
                    residual,
                    gap_abs: PHYSICAL,
                    gap_rel: self.accuracy,
                    infeasible: proof,
                    // Solves that converge need about 50. Others stop at
                    // rounding, and more iterations change nothing.
                    max_iter: 100,
                    ..QpConfig::default()
                },
            )
            .ok()?;
        for (&j, y) in free.iter().zip(solution.x) {
            // A limit that the solver left out holds to a multiple of the
            // residual.
            point[j] = (point[j] + width(j) * y).clamp(self.lb[j], self.ub[j]);
        }
        for (&(i, scale), y) in equal.iter().zip(solution.y) {
            prices[i] = y * scale;
        }
        for (&(i, scale), (hi, lo)) in ranged.iter().zip(solution.z_u.iter().zip(&solution.z_l)) {
            prices[i] = (hi - lo) * scale;
        }
        Some((Solution { point, prices }, solution.status))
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
        for (row, y) in self.rows.list.iter().zip(multipliers) {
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
    fn a_column_known_up_to_rounding_is_no_contradiction() {
        // Two pipes at rest give one junction head twice.
        let model = Model::new("known head");
        variable!(model, 0. <= flow <= 1.);
        variable!(model, 0.5 <= head <= 0.5 + 1e-8);
        constraint!(model, flow + 10. * head <= 5.5);
        constraint!(model, 10. * head == 5. + 2e-8);
        constraint!(model, 16. * head == 8. + 1e-7);
        objective!(model, Max, flow);
        let mut program = Program::new(&model, &[], PHYSICAL).unwrap();
        (program.lb[1], program.ub[1]) = (0.5, 0.5 + 1e-8);
        let point = program.point().ok().unwrap();
        assert!((point[0] - 0.5).abs() < 1e-5);
    }

    #[test]
    fn an_unlimited_column_gives_no_program() {
        let model = Model::new("unbounded box");
        variable!(model, x >= 0.);
        constraint!(model, x <= 1.);
        objective!(model, Max, x);
        assert!(Program::new(&model, &[], 0.).is_none());
    }
}
