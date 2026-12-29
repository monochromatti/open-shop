//! Sequential quadratic programming (SQP) on simulated trajectories.
//!
//! The problem is `min f(x)` subject to `l ≤ c(x) ≤ u` and `x_l ≤ x ≤ x_u`,
//! where `f` is negative income. Every point is the trajectory that physically
//! follows from its controls, the first one included. Water balances and
//! pressure laws thus hold everywhere, and `v(x)`, the sum of all violations,
//! contains operating limits only. Each iteration at `xₖ`:
//!
//! ```text
//! 1. derivatives   ∇f, ∇c and a convex model H⁺ ⪰ ∇²L(xₖ, λₖ) that takes the
//!                  positive semidefinite part of each physical law's
//!                  curvature (`constitutive.rs`)
//! 2. reduce        eliminate fixed variables and well-conditioned local
//!                  equalities, d = c + T s (`reduce.rs`)
//! 3. step          min ∇fᵀd + ½ dᵀH⁺d  s.t.  l − c ≤ ∇c d ≤ u − c, ‖s‖∞ ≤ Δ.
//!                  Limits out of reach within Δ are priced instead
//! 4. simulate      replace x + d by the trajectory of its controls. It
//!                  exceeds the limits by the curvature of the laws, ∝ ‖d‖²
//! 5. judge         accept the step if it realizes a fair share of what the
//!                  model predicts. Otherwise shrink Δ and return to 3
//! ```
//!
//! A step *earns* if the model predicts more income than the current violation
//! `v(xₖ)`, and is then judged by income. Otherwise it *restores* and is judged
//! by the violation. An earning step may leave the limits, but not by more than
//! a bound that each restoring step lowers. This is the funnel method of
//! Kiessling, Leyffer and Vanaret (2025). Violations and income add up because
//! both are dimensionless: a violation of 1 is the whole range of a quantity,
//! an income of 1 the energy of the largest machine in one interval.
//!
//! If the limits cannot be restored from where a step left them, the solve
//! returns to its last point within them and halves that bound. It thus never
//! ends with less than its best schedule.
//!
//! The solve ends when the best step changes income and violation by at most
//! `gain`. It then *lands*: further steps make the smallest change that obeys
//! the limits. The laws are linearized anew each time, so that the violation
//! is about squared and one or two steps suffice.

mod definitions;
pub(crate) mod tangent;

use crate::numerics::accuracy::{INCOME, LINEAR, ROUNDING, linear};
use crate::{
    Error, SolveOptions,
    deadline::Deadline,
    optimization::nlp::{
        NlpSolution, Replay, SolverStatus, quadratic,
        reduce::{
            EqualityRow, InequalityRow, NEARBY, QpProblem, ReducedQp, ReductionHints, reduce_qp,
        },
    },
};
use definitions::Definitions;
use piqp::{CscMatrix, Problem, Settings, Solution, Solver, Status};
use pounce_nlp::tnlp::{BoundsInfo, SparsityRequest, StartingPoint, TNLP};
use std::{
    collections::{BTreeMap, HashSet},
    time::Instant,
};

/// A nearby knot of a piecewise-linear law: the discharge of a turbine table,
/// or the head of a spillway rating.
///
/// The law's input `z = Σ a x + constant` is one variable, or a combination such
/// as the mean level over a step. The knot sits at `Σ a x = target`, which is
/// `delta` above the current value, and `coeff` is the left slope less the right slope:
/// - `delta <= 0`: local Jacobian uses the right slope; crossing left adds
///   `coeff * min(Σ a d - delta, 0)` to constraint `row`.
/// - `delta > 0`: local Jacobian uses the left slope; crossing right adds
///   `coeff * min(delta - Σ a d, 0)` to constraint `row`.
#[derive(Clone, Debug)]
pub(crate) struct Kink {
    pub(crate) row: usize,
    /// Columns and `a`, with `Σ |a| = 1`.
    pub(crate) input: Vec<(usize, f64)>,
    pub(crate) delta: f64,
    pub(crate) target: f64,
    pub(crate) coeff: f64,
    /// Whether the law is a release rating. Its slope can change from zero to
    /// hundreds of m³/s per metre, and a step that ignores this creates water.
    pub(crate) release: bool,
}

impl Kink {
    /// Divide `Σ a x` by `Σ |a|`. The knot is then within reach of steps up to
    /// `Δ` in every column where `|delta| ≤ Δ`.
    pub(crate) fn normalize(&mut self) {
        let sum: f64 = self.input.iter().map(|(_, a)| a.abs()).sum();
        for (_, a) in &mut self.input {
            *a /= sum;
        }
        self.delta /= sum;
        self.target /= sum;
        self.coeff *= sum;
    }

    /// The column that is the input itself. A step can land on a knot of one
    /// column exactly, and the optimality test then takes any slope between
    /// those at its sides. Neither is done for a combination.
    fn single_column(&self) -> Option<usize> {
        match self.input[..] {
            [(column, 1.)] => Some(column),
            _ => None,
        }
    }
}

pub(crate) trait SqpProblem: TNLP {
    /// Positive semidefinite model `H⁺ ⪰ ∇²L(x, λ)` of the Lagrangian Hessian
    /// as lower-triangular triplets, possibly repeated. A law whose second
    /// derivative is infinite at `x` contributes no curvature.
    fn convex_hessian(&mut self, x: &[f64], lambda: &[f64]) -> Vec<(usize, usize, f64)>;

    /// Write the values of the constraints `rows` at `x` into `g`, and leave the
    /// other entries as they are. False if one of the values is not finite.
    fn eval_rows(&mut self, x: &[f64], rows: &[usize], g: &mut [f64]) -> bool;

    /// Set each adjustable gate in `x` to the position that passes the flow of
    /// `x` under its heads, within the bounds `lower` and `upper`.
    fn position_gates(&self, _x: &mut [f64], _lower: &[f64], _upper: &[f64]) {}

    /// Rows in metres of head whose slopes can all vanish.
    fn metre_rows(&self) -> Vec<usize> {
        Vec::new()
    }

    fn nearby_kinks(&self, _x: &[f64], _radius: f64) -> Result<Vec<Kink>, Error> {
        Ok(Vec::new())
    }
}

/// Persistent sparse sparsity structure cached once per NLP.
struct NlpStructure {
    n: usize,
    m: usize,
    x_l: Vec<f64>,
    x_u: Vec<f64>,
    g_l: Vec<f64>,
    g_u: Vec<f64>,
    is_eq: Vec<bool>,
    jac_rows: Vec<i32>,
    jac_cols: Vec<i32>,
    /// For each constraint row `r`, the list of `(jac_val_idx, col)` entries.
    row_jac_map: Vec<Vec<(usize, usize)>>,
}

impl NlpStructure {
    fn from_evaluator(evaluator: &mut dyn TNLP) -> Result<(Self, Vec<f64>), Error> {
        let info = evaluator
            .get_nlp_info()
            .ok_or_else(|| Error::Model("invalid nonlinear dimensions".into()))?;
        let (n, m) = (info.n as usize, info.m as usize);
        let (mut x_l, mut x_u) = (vec![0.0; n], vec![0.0; n]);
        let (mut g_l, mut g_u) = (vec![0.0; m], vec![0.0; m]);
        if !evaluator.get_bounds_info(BoundsInfo {
            x_l: &mut x_l,
            x_u: &mut x_u,
            g_l: &mut g_l,
            g_u: &mut g_u,
        }) {
            return Err(Error::Model("invalid nonlinear bounds".into()));
        }
        let is_eq: Vec<bool> = (0..m)
            .map(|i| {
                g_l[i].is_finite() && g_u[i].is_finite() && (g_u[i] - g_l[i]).abs() <= ROUNDING
            })
            .collect();

        let (mut x0, mut zl, mut zu, mut lam) =
            (vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; m]);
        if !evaluator.get_starting_point(StartingPoint {
            init_x: true,
            x: &mut x0,
            init_z: false,
            z_l: &mut zl,
            z_u: &mut zu,
            init_lambda: false,
            lambda: &mut lam,
        }) {
            return Err(Error::Model("invalid nonlinear start".into()));
        }
        let nnz_jac = info.nnz_jac_g.max(0) as usize;
        let mut jac_rows = vec![0i32; nnz_jac];
        let mut jac_cols = vec![0i32; nnz_jac];
        if nnz_jac > 0
            && !evaluator.eval_jac_g(
                None,
                false,
                SparsityRequest::Structure {
                    irow: &mut jac_rows,
                    jcol: &mut jac_cols,
                },
            )
        {
            return Err(Error::Model("failed to query Jacobian sparsity".into()));
        }
        let mut row_jac_map: Vec<Vec<(usize, usize)>> = vec![Vec::new(); m];
        for (k, (&r, &c)) in jac_rows.iter().zip(&jac_cols).enumerate() {
            row_jac_map[r as usize].push((k, c as usize));
        }

        Ok((
            Self {
                n,
                m,
                x_l,
                x_u,
                g_l,
                g_u,
                is_eq,
                jac_rows,
                jac_cols,
                row_jac_map,
            },
            x0,
        ))
    }

    /// `∇f + ∇cᵀ λ`
    fn lagrangian_gradient(&self, derivatives: &Derivatives, lambda: &[f64]) -> Vec<f64> {
        let mut gradient = derivatives.grad.clone();
        let entries = self.jac_rows.iter().zip(&self.jac_cols);
        for ((&row, &column), a) in entries.zip(&derivatives.jac) {
            gradient[column as usize] += a * lambda[row as usize];
        }
        gradient
    }

    /// Sums of the stationarity and complementarity residuals, as in
    /// `InflowValues::prices`. `kinks` is the range of the gradient below a
    /// change of slope. `None` if a value is not finite or a multiplier
    /// belongs to an absent limit.
    fn optimality_residuals(
        &self,
        it: &Iterate,
        lambda: &[f64],
        derivatives: &Derivatives,
        kinks: &[f64],
        tolerance: f64,
    ) -> Option<(f64, f64)> {
        let (mut stationarity, mut complementarity) = (0., 0.);
        for (i, &multiplier) in lambda.iter().enumerate() {
            if !multiplier.is_finite() {
                return None;
            }
            if !self.is_eq[i] {
                complementarity +=
                    complementary_gap(it.g[i], self.g_l[i], self.g_u[i], multiplier)?;
            }
        }
        let gradient = self.lagrangian_gradient(derivatives, lambda);
        for (j, slope) in gradient.into_iter().enumerate() {
            let (x, lo, hi) = (it.x[j], self.x_l[j], self.x_u[j]);
            if (hi - lo).abs() <= ROUNDING {
                continue;
            }
            if !slope.is_finite() {
                return None;
            }
            let kink = kinks.get(j).copied().unwrap_or(0.);
            // The multiplier of an active bound balances the slope.
            if slope > 0. && (x - lo).abs() <= tolerance {
                complementarity += (slope * (x - lo)).abs();
            } else if slope < 0. && (hi - x).abs() <= tolerance {
                complementarity += (slope * (hi - x)).abs();
            } else if slope > 0. {
                stationarity += (slope - kink).max(0.);
            } else {
                stationarity += slope.abs();
            }
        }
        Some((stationarity, complementarity))
    }

    /// The point `x + d`, exactly on a bound or knot that it misses by no more
    /// than the error of the quadratic program.
    fn trial_step(&self, x: &[f64], d: &[f64], knots: &[(usize, f64)], trial: &mut [f64]) {
        for (j, value) in trial.iter_mut().enumerate() {
            *value = x[j] + d[j];
            let (lo, hi) = (self.x_l[j], self.x_u[j]);
            if lo <= hi && *value >= lo - LINEAR && *value <= hi + LINEAR {
                *value = value.clamp(lo, hi);
            }
        }
        for &(j, knot) in knots {
            if (trial[j] - knot).abs() <= LINEAR && (self.x_l[j]..=self.x_u[j]).contains(&knot) {
                trial[j] = knot;
            }
        }
    }

    /// Largest violation of a bound or constraint, and the sum of all.
    fn violations(&self, x: &[f64], g: &[f64]) -> (f64, f64) {
        let bounds = x.iter().zip(&self.x_l).zip(&self.x_u);
        let rows = g.iter().zip(&self.g_l).zip(&self.g_u);
        let outside = |((v, lo), hi): ((&f64, &f64), &f64)| (lo - v).max(v - hi).max(0.);
        bounds
            .chain(rows)
            .map(outside)
            .fold((0., 0.), |(largest, sum), v| (v.max(largest), sum + v))
    }
}

/// `P + shift I`, with an entry for each diagonal element.
fn add_diagonal(p: &CscMatrix, shift: f64) -> Result<CscMatrix, Error> {
    let n = p.ncols();
    let entries = p.entries().chain((0..n).map(|k| (k, k, shift)));
    CscMatrix::from_triplets(n, n, entries).map_err(quadratic::failure)
}

/// PIQP uses upper minus lower multipliers. A nonzero multiplier must
/// correspond to a finite bound; returns the complementarity product
/// `|multiplier * (value - bound)|`, or `None` if the active bound is infinite.
fn complementary_gap(value: f64, lower: f64, upper: f64, multiplier: f64) -> Option<f64> {
    if multiplier == 0.0 {
        return Some(0.0);
    }
    let bound = if multiplier > 0.0 { upper } else { lower };
    bound
        .is_finite()
        .then(|| (multiplier * (value - bound)).abs())
}

/// `½ sᵀP s` for the upper triangle of `P`.
fn quad_form_upper(p: &CscMatrix, s: &[f64]) -> f64 {
    p.entries()
        .map(|(row, col, v)| if row == col { 0.5 * v } else { v } * s[row] * s[col])
        .sum()
}

/// Reusable elastic reduced-QP workspace for one linearization.
///
/// Solves the exact L1 + L2 elastic reduced QP:
///
/// `min  0.5 s^T P s + c^T s + sum_i (mu w_i r_i + 0.5 gamma w_i r_i^2)`
/// `s.t. A s + r_a^+ - r_a^- = b`,
/// `     h_l <= G s + r_{gl} - r_{gu} <= h_u`,
/// `     s_l <= s <= s_u`, `r >= 0`.
///
/// Equations that `s = 0` satisfies to the accuracy of the solver get no
/// slack `r_a`.
///
/// Limits exceeded by less than the step's reach can usually be obeyed at once.
/// The program is then solved without the slacks, which return if it has no
/// solution.
///
/// Few rows of `G` limit a step. The solve starts from the rows close to
/// their limit and those that limited the previous step. While the optimum
/// crosses another row, the rows close to their limit there are added. The
/// result is the optimum for all rows.
///
/// The elimination order of the solver is reused while the rows stay the same.
struct ElasticQp {
    active: Vec<bool>,
    ws_rows: Vec<usize>,
    g_s: Vec<f64>,
    /// Rows whose multiplier exceeds their slack at the last optimum.
    binding: Vec<bool>,
    /// Distance to a limit that counts as close.
    margin: f64,
    /// Whether the rows have slacks.
    slack: bool,
    /// The last program, while its rows and slacks stay the same.
    program: Option<Problem>,
}

impl ElasticQp {
    fn new(
        reduced: &ReducedQp,
        trust_radius: f64,
        previous: &HashSet<usize>,
        within_reach: bool,
    ) -> Self {
        let m_g = reduced.h_l.len();
        let mut active = vec![false; m_g];
        let margin = NEARBY * trust_radius;
        let mut n_active = 0usize;
        for (r, is_active) in active.iter_mut().enumerate() {
            if (reduced.h_l[r].is_finite() && reduced.h_l[r] > -margin)
                || (reduced.h_u[r].is_finite() && reduced.h_u[r] < margin)
                || reduced.origins(r).any(|row| previous.contains(&row))
            {
                *is_active = true;
                n_active += 1;
            }
        }
        if n_active >= (3 * m_g) / 4 {
            active.fill(true);
        }
        Self {
            active,
            ws_rows: Vec::with_capacity(n_active.min(m_g)),
            g_s: vec![0.0; m_g],
            binding: vec![false; m_g],
            margin,
            slack: !within_reach,
            program: None,
        }
    }

    /// The program with the active rows and, if wanted, their slacks.
    fn assemble(&mut self, reduced: &ReducedQp, model: &LocalModel) -> Result<Problem, Error> {
        let (mu, gamma) = (model.penalty, 2. * model.penalty);
        self.ws_rows.clear();
        self.ws_rows
            .extend((0..self.active.len()).filter(|&r| self.active[r]));
        let mut place = vec![None; self.active.len()];
        for (row, &r) in self.ws_rows.iter().enumerate() {
            place[r] = Some(row);
        }
        let mut p: Vec<_> = model.hessian.entries().collect();
        let mut a: Vec<_> = reduced.a_mat.entries().collect();
        let g = reduced.g_mat.entries();
        let mut g: Vec<_> = g
            .filter_map(|(r, column, v)| place[r].map(|row| (row, column, v)))
            .collect();
        let mut cost = reduced.g_red.clone();
        if self.slack {
            // `scale` converts a slack of the reduced row back to the violation
            // of the row it came from, which the penalty prices.
            let mut add_slack = |scale: f64| {
                let column = cost.len();
                cost.push(mu * scale);
                p.push((column, column, gamma * scale));
                column
            };
            // An equation that holds without a step keeps holding. With a price,
            // the program would break a law of physics to obey a limit.
            for (row, &scale) in reduced.eq_row_scales.iter().enumerate() {
                if reduced.b_red[row].abs() > model.settings.eps_abs {
                    a.extend([1., -1.].map(|sign| (row, add_slack(scale), sign)));
                }
            }
            for (row, &r) in self.ws_rows.iter().enumerate() {
                for (limit, sign) in [(reduced.h_l[r], 1.), (reduced.h_u[r], -1.)] {
                    if limit.is_finite() {
                        g.push((row, add_slack(reduced.ineq_scales[r]), sign));
                    }
                }
            }
        }
        let n = cost.len();
        let matrix =
            |rows, entries| CscMatrix::from_triplets(rows, n, entries).map_err(quadratic::failure);
        let limits = |h: &[f64]| self.ws_rows.iter().map(|&r| h[r]).collect();
        let (mut x_l, mut x_u) = (reduced.s_l.clone(), reduced.s_u.clone());
        x_l.resize(n, 0.);
        x_u.resize(n, f64::INFINITY);
        Ok(Problem::new(matrix(n, p)?, cost)
            .equalities(matrix(reduced.b_red.len(), a)?, reduced.b_red.clone())
            .inequalities(
                matrix(self.ws_rows.len(), g)?,
                limits(&reduced.h_l),
                limits(&reduced.h_u),
            )
            .bounds(x_l, x_u))
    }

    /// Map a previous active-limit pass's solution into the expanded problem,
    /// zero-padding newly added rows and any elastic slack columns. Both
    /// `old_rows` and `new_rows` must be strictly ascending.
    fn warm_start_guess(
        old_rows: &[usize],
        old_sol: &Solution,
        new_rows: &[usize],
        n_red: usize,
        n_vars: usize,
    ) -> Solution {
        debug_assert!(old_rows.windows(2).all(|w| w[0] < w[1]));
        debug_assert!(new_rows.windows(2).all(|w| w[0] < w[1]));
        let mut x = vec![0.0; n_vars];
        let mut x_lower_z = vec![0.0; n_vars];
        let mut x_upper_z = vec![0.0; n_vars];
        let k = n_red.min(old_sol.x.len());
        x[..k].copy_from_slice(&old_sol.x[..k]);
        x_lower_z[..k].copy_from_slice(&old_sol.x_lower_z[..k]);
        x_upper_z[..k].copy_from_slice(&old_sol.x_upper_z[..k]);
        let mut z_lower = vec![0.0; new_rows.len()];
        let mut z_upper = vec![0.0; new_rows.len()];
        let mut i_old = 0usize;
        for (i_new, &r_new) in new_rows.iter().enumerate() {
            while i_old < old_rows.len() && old_rows[i_old] < r_new {
                i_old += 1;
            }
            if i_old < old_rows.len() && old_rows[i_old] == r_new {
                z_lower[i_new] = old_sol.z_lower[i_old];
                z_upper[i_new] = old_sol.z_upper[i_old];
            }
        }
        Solution {
            status: old_sol.status,
            x,
            y: old_sol.y.clone(),
            z_lower,
            z_upper,
            x_lower_z,
            x_upper_z,
            info: old_sol.info,
        }
    }

    /// The optimum for all rows, without the slacks.
    fn solve(
        &mut self,
        solver: &mut Option<Solver>,
        reduced: &ReducedQp,
        model: &LocalModel,
    ) -> Result<Solution, Error> {
        let (h_l, h_u) = (&reduced.h_l, &reduced.h_u);
        let (m_g, tolerance) = (h_l.len(), model.settings.eps_abs);
        let mut prev: Option<(Vec<usize>, Solution)> = None;

        // Each pass adds the slacks or a row, so the loop ends.
        loop {
            let mut program = match self.program.take() {
                Some(program) => program,
                None => self.assemble(reduced, model)?,
            };
            // Only the trust radius differs from the previous solve.
            program.x_lower[..reduced.n_red].copy_from_slice(&reduced.s_l);
            program.x_upper[..reduced.n_red].copy_from_slice(&reduced.s_u);
            let guess = prev.as_ref().map(|(old_rows, old_sol)| {
                Self::warm_start_guess(
                    old_rows,
                    old_sol,
                    &self.ws_rows,
                    reduced.n_red,
                    program.c.len(),
                )
            });
            let mut res =
                quadratic::solve_similar(solver, &program, model.settings, guess.as_ref())?;

            if res.status == Status::TimeLimit {
                return Ok(res);
            }
            if res.status != Status::Solved && !self.slack {
                self.slack = true;
                prev = None;
                continue;
            }
            res.x.truncate(reduced.n_red);
            res.x_lower_z.truncate(reduced.n_red);
            res.x_upper_z.truncate(reduced.n_red);

            if res.status == Status::Solved {
                self.g_s.fill(0.0);
                for (r, column, v) in reduced.g_mat.entries() {
                    self.g_s[r] += v * res.x[column];
                }
                let crossed =
                    |r: usize| self.g_s[r] < h_l[r] - tolerance || self.g_s[r] > h_u[r] + tolerance;
                let n_crossed = (0..m_g).filter(|&r| !self.active[r] && crossed(r)).count();
                if n_crossed > 0 {
                    // The next optimum may cross rows close to this one.
                    for (r, active) in self.active.iter_mut().enumerate() {
                        let distance = (self.g_s[r] - h_l[r]).min(h_u[r] - self.g_s[r]);
                        *active |= distance < self.margin;
                    }
                    // Warm-start only when newly crossed rows are a small share
                    // of the active set; a larger jump causes PIQP's warm start
                    // to stall and fall back to cold start.
                    prev = (n_crossed.saturating_mul(WARM_START_GROWTH_DIVISOR)
                        <= self.ws_rows.len())
                    .then(|| (self.ws_rows.clone(), res));
                    continue;
                }
            }
            self.program = Some(program);

            for z in [&mut res.z_lower, &mut res.z_upper] {
                let mut all = vec![0.0; m_g];
                for (&r, &z) in self.ws_rows.iter().zip(&*z) {
                    all[r] = z;
                }
                *z = all;
            }
            for (r, binding) in self.binding.iter_mut().enumerate() {
                *binding =
                    res.z_lower[r] > self.g_s[r] - h_l[r] || res.z_upper[r] > h_u[r] - self.g_s[r];
            }
            return Ok(res);
        }
    }
}

// ---------------------------------------------------------------------------
// Algorithm parameters. Trust radii and steps are ∞-norms in scaled
// coordinates; violations are absolute constraint residuals.
// ---------------------------------------------------------------------------

/// Share of predicted objective or violation reduction required to accept a step.
const SUFFICIENT_GAIN: f64 = 0.1;
/// Weight of `½ ‖s‖²` in the local model, which makes its optimum unique. At
/// the largest step it is worth this share of a machine's energy per variable.
const PROXIMAL: f64 = SUFFICIENT_GAIN * INCOME;
/// Price of a violation relative to the steepest income. A price above every
/// multiplier makes the program obey each limit that it can.
const PENALTY: f64 = 10.;
/// Steps for which time is kept to land. Each about squares the violation.
const LANDING_STEPS: f64 = 3.;
/// PIQP iteration limit per subproblem.
const QP_MAX_ITERATIONS: usize = 250;
/// Warm-start the next active-limit pass only when newly crossed rows are at
/// most `1 / WARM_START_GROWTH_DIVISOR` (5%) of the current active rows.
const WARM_START_GROWTH_DIVISOR: usize = 20;

/// Current point `x` with objective `f`, constraint values `g = c(x)`, the
/// ∞- and 1-norms of the bound and constraint violation, and the constraint
/// multipliers `λ` of the last accepted step.
#[derive(Clone)]
struct Iterate {
    x: Vec<f64>,
    f: f64,
    g: Vec<f64>,
    v_inf: f64,
    v_l1: f64,
    lambda: Option<Vec<f64>>,
}

impl Iterate {
    fn feasible(&self, tolerance: f64) -> bool {
        self.v_inf <= tolerance
    }
}

/// Exact first derivatives at `x`: `∇f` and the nonzeros of `∇c`.
struct Derivatives {
    grad: Vec<f64>,
    jac: Vec<f64>,
}

/// The point under trial, its constraint values, and whether its replay obeys
/// every operating limit.
#[derive(Clone)]
struct Trial {
    x: Vec<f64>,
    g: Vec<f64>,
    /// Nonzeros of `∇c` while its replay is completed.
    jac: Vec<f64>,
    physical: bool,
}

impl Trial {
    /// `None` where a function has no finite value.
    fn evaluate(&mut self, problem: &mut dyn SqpProblem, s: &NlpStructure) -> Option<Merit> {
        let f = problem.eval_f(&self.x, true).filter(|f| f.is_finite())?;
        let evaluated = problem.eval_g(&self.x, false, &mut self.g);
        let (v_inf, v_l1) = s.violations(&self.x, &self.g);
        evaluated.then_some(Merit { f, v_inf, v_l1 })
    }
}

/// Objective of a trial point and the ∞- and 1-norms of its violation.
#[derive(Clone, Copy)]
struct Merit {
    f: f64,
    v_inf: f64,
    v_l1: f64,
}

/// Local quadratic model at `x`: the reduced Hessian `P`, the price `μ` of a
/// violation and the accuracy of the solution.
struct LocalModel {
    hessian: CscMatrix,
    penalty: f64,
    settings: Settings,
}

/// Outcome of one trust-region step.
enum Step {
    Accepted,
    /// The program gave the first multipliers. Its model lacked the curvature
    /// of the constraints, so renew it at the same point.
    Renewed,
    /// The best step changes income and violation by no more than asked for.
    Settled,
    /// No acceptable step at this linearization.
    Rejected,
    Stop(SolverStatus),
}

struct Sqp<'a, 'f> {
    structure: NlpStructure,
    evaluator: &'a mut dyn SqpProblem,
    replay: Option<&'a mut Replay<'f>>,
    /// Share of income that the solve may leave.
    gain: f64,
    tolerance: f64,
    deadline: Deadline,
    iterate: Iterate,
    /// `Δ`, a share of the range of each variable.
    trust_radius: f64,
    /// Greatest violation `v` that an earning step may leave.
    funnel: f64,
    /// Once only the limits matter: how the solve ends when they are obeyed.
    landing: Option<SolverStatus>,
    trial: Trial,
    /// Equations that complete a replayed trajectory.
    definitions: Option<Definitions>,
    /// The last iterate that obeys every limit, in the simulation too.
    verified: Option<Iterate>,
    /// Solver of the last program, for the next one with the same nonzeros.
    qp_solver: Option<Solver>,
    knots: Vec<(usize, f64)>,
    /// Inequalities that limited the last step.
    binding: HashSet<usize>,
    iterations: usize,
    iteration_seconds: f64,
}

/// Minimize `f` until at most the share `gain` of it is left, as far as the
/// local model shows. With an infinite `gain`, make the smallest change that
/// obeys the limits.
pub(crate) fn solve<'a, 'f>(
    evaluator: &'a mut dyn SqpProblem,
    options: &SolveOptions,
    deadline: Deadline,
    gain: f64,
    replay: Option<&'a mut Replay<'f>>,
    hints: Option<&ReductionHints>,
) -> Result<NlpSolution, Error> {
    let mut sqp = Sqp::new(evaluator, options, deadline, gain, replay)?;
    let (n, m) = (sqp.structure.n, sqp.structure.m);
    let mut derivatives = Derivatives {
        grad: vec![0.0; n],
        jac: vec![0.0; sqp.structure.jac_rows.len()],
    };
    sqp.simulate_start();
    let max_iterations = options.max_iterations.max(0) as usize;
    let status = loop {
        if sqp.iterations >= max_iterations {
            break SolverStatus::IterationLimit;
        }
        if sqp.out_of_time() {
            break SolverStatus::TimeLimit;
        }
        let iteration_started = Instant::now();

        // 1. Exact first derivatives and the convex Hessian model at x.
        if !sqp.differentiate(&mut derivatives) {
            break SolverStatus::EvaluationError;
        }
        let hessian = sqp.curvature();

        // 2. Linearize: min ∇fᵀd + ½dᵀHd  s.t.  l ≤ c + ∇c d ≤ u,  x_l ≤ x + d ≤ x_u,
        //    plus exact concave epigraph variables for nearby turbine discharge knots.
        let to = |bound: &[f64]| -> Vec<f64> {
            let x = &sqp.iterate.x;
            bound.iter().zip(x).map(|(b, x)| b - x).collect()
        };
        let (mut d_l, mut d_u) = (to(&sqp.structure.x_l), to(&sqp.structure.x_u));
        let (mut equalities, mut inequalities) = sqp.linearized_rows(&derivatives.jac);
        let mut grad_qp = derivatives.grad.clone();
        sqp.knots.clear();
        let num_kinks = if sqp.landing.is_none() {
            sqp.augment_concave_kinks(
                &mut grad_qp,
                &mut d_l,
                &mut d_u,
                &mut equalities,
                &mut inequalities,
            )?
        } else {
            0
        };
        let n_qp = n + num_kinks;
        let m_qp = m + num_kinks;
        let qp = QpProblem {
            n: n_qp,
            grad: &grad_qp,
            hessian: &hessian,
            equalities: &equalities,
            inequalities: &inequalities,
            d_l: &d_l,
            d_u: &d_u,
            trust_radius: Some(sqp.trust_radius),
            hints,
            n_aux: num_kinks,
        };

        // 3. Eliminate fixed variables and local equalities.
        let mut reduced = reduce_qp(&qp)?;
        if reduced.n_red == 0 {
            match sqp.determined_step(&reduced) {
                Some(status) => break status,
                None => continue,
            }
        }

        // 4. Take a trust-region step.
        let feasible = sqp.iterate.feasible(sqp.tolerance);
        let step = if reduced.detected_infeasible && !feasible {
            // No step changes a constraint that is violated.
            Step::Rejected
        } else {
            sqp.trust_region_step(&qp, m_qp, &derivatives, &mut reduced)?
        };
        match step {
            Step::Accepted | Step::Renewed => {}
            Step::Settled if sqp.iterate.feasible(sqp.tolerance) => {
                if !sqp.differentiate(&mut derivatives) {
                    break SolverStatus::EvaluationError;
                }
                break if sqp.stationary(&derivatives) {
                    SolverStatus::Optimal
                } else {
                    SolverStatus::Acceptable
                };
            }
            Step::Settled => sqp.landing = Some(SolverStatus::Acceptable),
            Step::Stop(status) => break status,
            Step::Rejected if feasible => break SolverStatus::Stalled,
            Step::Rejected if sqp.return_to_verified() => {}
            Step::Rejected => break SolverStatus::LocalInfeasibility,
        }
        sqp.iteration_seconds = iteration_started.elapsed().as_secs_f64();
    };
    Ok(sqp.solution(status))
}

impl<'a, 'f> Sqp<'a, 'f> {
    fn new(
        evaluator: &'a mut dyn SqpProblem,
        options: &SolveOptions,
        deadline: Deadline,
        gain: f64,
        replay: Option<&'a mut Replay<'f>>,
    ) -> Result<Self, Error> {
        let started = Instant::now();
        let (structure, mut x) = NlpStructure::from_evaluator(evaluator)?;
        // Only the optimizer needs a projected starting point. Sensitivity
        // analysis checks the supplied trajectory in its original coordinates.
        for ((value, &lo), &hi) in x.iter_mut().zip(&structure.x_l).zip(&structure.x_u) {
            if lo <= hi {
                *value = value.clamp(lo, hi);
            }
        }
        let (n, m) = (structure.n, structure.m);
        let mut g = vec![0.0; m];
        let f = evaluator
            .eval_f(&x, true)
            .filter(|v| v.is_finite())
            .ok_or_else(|| Error::Numerical("initial objective evaluation failed".into()))?;
        if !evaluator.eval_g(&x, false, &mut g) {
            return Err(Error::Numerical(
                "initial constraint evaluation failed".into(),
            ));
        }
        let (v_inf, v_l1) = structure.violations(&x, &g);
        Ok(Self {
            evaluator,
            replay,
            definitions: None,
            gain,
            tolerance: options.tolerance,
            deadline: deadline.within(started, options.time_limit),
            trust_radius: 1.,
            funnel: f64::INFINITY,
            landing: gain.is_infinite().then_some(SolverStatus::Acceptable),
            knots: Vec::new(),
            verified: None,
            binding: HashSet::new(),
            trial: Trial {
                x: vec![0.0; n],
                g: vec![0.0; m],
                jac: vec![0.0; structure.jac_rows.len()],
                physical: false,
            },
            qp_solver: None,
            iterations: 0,
            iteration_seconds: 0.0,
            iterate: Iterate {
                x,
                f,
                g,
                v_inf,
                v_l1,
                lambda: None,
            },
            structure,
        })
    }

    /// Move the starting point to the trajectory that follows from its controls.
    /// A point without one stays, and the first step has to restore it.
    fn simulate_start(&mut self) {
        self.trial.x.copy_from_slice(&self.iterate.x);
        if let Some(merit) = self.evaluate_trial() {
            self.move_to_trial(merit);
        }
        self.funnel = self.iterate.v_l1.max(1.);
    }

    fn move_to_trial(&mut self, merit: Merit) {
        let it = &mut self.iterate;
        it.x.copy_from_slice(&self.trial.x);
        it.g.copy_from_slice(&self.trial.g);
        (it.f, it.v_inf, it.v_l1) = (merit.f, merit.v_inf, merit.v_l1);
        if (self.trial.physical || self.replay.is_none()) && it.feasible(self.tolerance) {
            self.verified = Some(it.clone());
        }
    }

    /// Return to the last point within the limits, from one where no step
    /// approaches them, and let later steps leave them half as far.
    fn return_to_verified(&mut self) -> bool {
        let Some(verified) = self.verified.clone() else {
            return false;
        };
        let distance = verified
            .x
            .iter()
            .zip(&self.iterate.x)
            .map(|(a, b)| (a - b).abs());
        self.trust_radius = SUFFICIENT_GAIN * distance.fold(0., f64::max);
        self.funnel = 0.5 * self.iterate.v_l1;
        self.iterate = verified;
        true
    }

    /// Whether to stop for time. Lands while that is still possible, and starts
    /// no iteration that could not be half finished.
    fn out_of_time(&mut self) -> bool {
        let left = self.deadline.remaining();
        let feasible = self.iterate.feasible(self.tolerance);
        if !feasible && self.landing.is_none() && left < LANDING_STEPS * self.iteration_seconds {
            self.landing = Some(SolverStatus::TimeLimit);
        }
        left <= 0. || (feasible && left < 0.5 * self.iteration_seconds)
    }

    /// Whether a trial with objective `f` gains a fair share of the reduction
    /// `predicted` by the model. Points may violate the constraints by the
    /// tolerance, so smaller changes of the objective carry no information.
    fn gains(&self, f: f64, predicted: f64) -> bool {
        let gain = self.iterate.f - f;
        let resolution = self.tolerance * (1. + self.iterate.f.abs());
        gain >= SUFFICIENT_GAIN * predicted || (predicted <= resolution && gain >= -resolution)
    }

    /// Change of income that the solve may leave.
    fn sufficient(&self) -> f64 {
        self.gain * (1. + self.iterate.f.abs())
    }

    /// Bound on the predicted gain of the best step of any length, relative to
    /// that of the step `s`, which is best within `Δ`. The gain is concave in
    /// the radius and zero without a step, so it grows at most in proportion
    /// to the radius. It stays the same if `Δ` did not limit `s`.
    fn reach(&self, s_inf: f64) -> f64 {
        if s_inf < self.trust_radius - self.tolerance {
            1.
        } else {
            1. / self.trust_radius
        }
    }

    /// Replace the trial point by the trajectory that physically follows from
    /// its controls, and evaluate it. `None` when there is none.
    ///
    /// The step obeys the pressure equation of a gate only to first order. A
    /// position that differs a little costs nothing, but a flow that differs
    /// moves water, so the position takes the error.
    fn evaluate_trial(&mut self) -> Option<Merit> {
        let (trial, s) = (&mut self.trial, &self.structure);
        trial.physical = false;
        if let Some(replay) = self.replay.as_deref_mut() {
            self.evaluator.position_gates(&mut trial.x, &s.x_l, &s.x_u);
            let replayed = replay(&trial.x)?;
            trial.physical = replayed.feasible;
            let definitions = self.definitions.get_or_insert_with(|| {
                Definitions::new(s, replayed.states.iter().map(|&(j, _)| j))
            });
            for (j, value) in replayed.states {
                trial.x[j] = value;
            }
            let Trial { x, g, jac, .. } = trial;
            definitions.complete(self.evaluator, s, jac, x, g)?;
        }
        trial.evaluate(self.evaluator, s)
    }

    /// Evaluate `∇f` and `∇c`. False when a derivative is not finite.
    fn differentiate(&mut self, derivatives: &mut Derivatives) -> bool {
        let x = &self.iterate.x;
        let Derivatives { grad, jac } = derivatives;
        let finite = |values: &[f64]| values.iter().all(|v| v.is_finite());
        self.evaluator.eval_grad_f(x, true, grad)
            && finite(grad)
            && (jac.is_empty()
                || (self.evaluator.eval_jac_g(
                    Some(x),
                    false,
                    SparsityRequest::Values { values: jac },
                ) && finite(jac)))
    }

    /// The convex model of `∇²L(x, λ)` as triplets, unless the solve lands.
    fn curvature(&mut self) -> Vec<(usize, usize, f64)> {
        if self.landing.is_some() {
            return Vec::new();
        }
        let zeros;
        let lambda = match &self.iterate.lambda {
            Some(lambda) => lambda.as_slice(),
            None => {
                zeros = vec![0.0; self.structure.m];
                &zeros
            }
        };
        self.evaluator.convex_hessian(&self.iterate.x, lambda)
    }

    fn exact_kink_slacks(&self, x: &[f64], lambda: &[f64]) -> Vec<f64> {
        let Ok(kinks) = self.evaluator.nearby_kinks(x, 0.0) else {
            return Vec::new();
        };
        if kinks.is_empty() {
            return Vec::new();
        }
        let mut by_column_and_row = BTreeMap::<(usize, usize), f64>::new();
        for k in kinks {
            if let Some(column) = k.single_column()
                && k.delta == 0.0
                && k.row < lambda.len()
            {
                *by_column_and_row.entry((column, k.row)).or_default() += k.coeff;
            }
        }
        let mut slacks = vec![0.0; self.structure.n];
        for ((column, row), coeff) in by_column_and_row {
            let s = -lambda[row] * coeff;
            if s > 0.0 && s.is_finite() {
                slacks[column] += s;
            }
        }
        slacks
    }

    /// Whether the iterate meets the first-order optimality conditions.
    fn stationary(&self, derivatives: &Derivatives) -> bool {
        let (it, tolerance) = (&self.iterate, self.tolerance);
        let residuals = it.lambda.as_ref().and_then(|lambda| {
            let kinks = self.exact_kink_slacks(&it.x, lambda);
            let s = &self.structure;
            s.optimality_residuals(it, lambda, derivatives, &kinks, tolerance)
        });
        residuals.is_some_and(|(s, c)| s <= tolerance && c <= tolerance)
    }

    /// Append auxiliary variables `w <= 0` and inequalities for nearby knots
    /// whose slope change costs income, so that the multipliers push `w` tight:
    /// lower efficiency past a turbine's best point, or spill above a crest.
    /// Before the first multipliers, spill is taken to be costly.
    fn augment_concave_kinks(
        &mut self,
        grad_qp: &mut Vec<f64>,
        d_l: &mut Vec<f64>,
        d_u: &mut Vec<f64>,
        equalities: &mut [EqualityRow],
        inequalities: &mut Vec<InequalityRow>,
    ) -> Result<usize, Error> {
        let lambda = self.iterate.lambda.as_deref();
        let kinks = self
            .evaluator
            .nearby_kinks(&self.iterate.x, self.trust_radius)?;
        if kinks.is_empty() {
            return Ok(0);
        }
        let mut eq_pos = BTreeMap::<usize, usize>::new();
        for (idx, (orig_row, _, _)) in equalities.iter().enumerate() {
            eq_pos.insert(*orig_row, idx);
        }
        // Cells or equations that share one knot share a single auxiliary `w`.
        type Knot = (Vec<(usize, u64)>, bool, u64);
        let mut groups = BTreeMap::<Knot, (Kink, BTreeMap<usize, f64>)>::new();
        for k in kinks {
            if !eq_pos.contains_key(&k.row) || (lambda.is_none() && !k.release) {
                continue;
            }
            let input = k.input.iter().map(|&(j, a)| (j, a.to_bits())).collect();
            let key = (input, k.delta > 0.0, k.target.to_bits());
            let (row, coeff) = (k.row, k.coeff);
            let (_, rows) = groups.entry(key).or_insert((k, BTreeMap::new()));
            *rows.entry(row).or_default() += coeff;
        }
        let n = self.structure.n;
        let m = self.structure.m;
        let mut added = 0usize;
        for ((_, is_right, _), (kink, row_coeffs)) in groups {
            let sigma = lambda.map_or(f64::NEG_INFINITY, |lambda| {
                row_coeffs
                    .iter()
                    .map(|(&row, &coeff)| lambda[row] * coeff)
                    .sum()
            });
            if sigma.is_nan() || sigma >= -ROUNDING {
                continue;
            }
            let var = n + added;
            let ineq_id = m + added;
            grad_qp.push(0.0);
            d_l.push(-2.0 * self.trust_radius);
            d_u.push(0.0);
            // A head step can change spill by many times the outlet's capacity.
            // Then `w = unit v`, where `v` counts in units of the row's other
            // variables and has the same trust radius.
            let unit = row_coeffs
                .iter()
                .map(|(row, coeff)| {
                    let terms = equalities[eq_pos[row]].1.iter();
                    terms.map(|(_, a)| a.abs()).fold(0., f64::max) / coeff.abs()
                })
                .fold(1., f64::min);
            for (row, coeff) in row_coeffs {
                if coeff != 0.0 {
                    equalities[eq_pos[&row]].1.push((var, coeff * unit));
                }
            }
            let side = if is_right { 1. } else { -1. };
            let mut entries = vec![(var, unit)];
            entries.extend(kink.input.iter().map(|&(j, a)| (j, side * a)));
            inequalities.push((ineq_id, entries, f64::NEG_INFINITY, side * kink.delta));
            if let Some(column) = kink.single_column() {
                self.knots.push((column, kink.target));
            }
            added += 1;
        }
        Ok(added)
    }

    /// Linearized constraint rows `l − c(x) ≤ ∇cᵢ d ≤ u − c(x)`.
    fn linearized_rows(&self, jac: &[f64]) -> (Vec<EqualityRow>, Vec<InequalityRow>) {
        let s = &self.structure;
        let (mut equalities, mut inequalities) = (Vec::new(), Vec::new());
        for (i, &value) in self.iterate.g.iter().enumerate() {
            let entries = s.row_jac_map[i].iter().map(|&(k, column)| (column, jac[k]));
            let entries = entries.filter(|&(_, a)| a != 0.).collect();
            let (lo, hi) = (s.g_l[i] - value, s.g_u[i] - value);
            if s.is_eq[i] {
                equalities.push((i, entries, lo));
            } else {
                inequalities.push((i, entries, lo, hi));
            }
        }
        (equalities, inequalities)
    }

    /// The reduction fixed every coordinate, so the step `d` solves the
    /// linearized equations. Take the longest of `d, d/2, d/4, …` that reduces
    /// the violation. Returns `None` to iterate again.
    fn determined_step(&mut self, reduced: &ReducedQp) -> Option<SolverStatus> {
        const HALVINGS: i32 = 12;
        let tol = self.tolerance;
        let d = reduced.expand_primal(&[]);
        let length = d.iter().fold(0.0_f64, |max, v| max.max(v.abs()));
        self.trial.physical = false;
        for alpha in (0..HALVINGS).map(|k| 0.5_f64.powi(k)) {
            let point = self.iterate.x.iter().zip(&d);
            for (value, (x, d)) in self.trial.x.iter_mut().zip(point) {
                *value = x + alpha * d;
            }
            let merit = self.trial.evaluate(self.evaluator, &self.structure);
            let it = &self.iterate;
            let better = |m: &Merit| m.v_inf < it.v_inf || (m.v_inf <= tol && m.f < it.f);
            if let Some(merit) = merit.filter(better) {
                self.move_to_trial(merit);
                self.iterations += 1;
                if merit.v_inf > tol && alpha * length > tol * 0.1 {
                    return None;
                }
                break;
            }
        }
        Some(if self.iterate.feasible(tol) {
            SolverStatus::Optimal
        } else {
            SolverStatus::LocalInfeasibility
        })
    }

    /// The local model `½ sᵀP s + gᵀs`. A landing takes the shortest step,
    /// `P = I` and `g = 0`.
    fn local_model(
        &self,
        reduced: &mut ReducedQp,
        derivatives: &Derivatives,
    ) -> Result<LocalModel, Error> {
        let slopes = derivatives.grad.iter().chain(&reduced.g_red);
        let penalty = PENALTY * slopes.fold(1.0_f64, |max, v| max.max(v.abs()));
        // A storage sums the errors of hundreds of balances, and must still
        // obey its limits within the tolerance.
        let accuracy = linear(linear(self.tolerance));
        let (hessian, gap) = if self.landing.is_some() {
            reduced.g_red.fill(0.0);
            reduced.offset = 0.;
            let none = CscMatrix::zeros(reduced.n_red, reduced.n_red);
            (add_diagonal(&none, 1.)?, linear(self.tolerance))
        } else {
            // The solve ends by what this program predicts.
            (
                add_diagonal(&reduced.p_upper, PROXIMAL)?,
                (SUFFICIENT_GAIN * self.sufficient()).max(linear(self.tolerance)),
            )
        };
        Ok(LocalModel {
            hessian,
            penalty,
            settings: Settings {
                eps_abs: accuracy,
                eps_rel: accuracy,
                eps_gap_abs: gap,
                eps_gap_rel: gap,
                max_iter: QP_MAX_ITERATIONS,
                deadline: self.deadline.instant(),
                ..quadratic::settings()
            },
        })
    }

    /// Find a step that realizes a fair share of what the model predicts,
    /// shortening it until it does.
    fn trust_region_step(
        &mut self,
        qp: &QpProblem,
        m: usize,
        derivatives: &Derivatives,
        reduced: &mut ReducedQp,
    ) -> Result<Step, Error> {
        let tol = self.tolerance;
        let model = self.local_model(reduced, derivatives)?;
        let within_reach = self.iterate.v_inf <= self.trust_radius;
        let mut elastic = ElasticQp::new(reduced, self.trust_radius, &self.binding, within_reach);
        while self.trust_radius > linear(tol) {
            if self.deadline.check().is_err() {
                return Ok(Step::Stop(SolverStatus::TimeLimit));
            }
            reduced.limit_step(qp, self.trust_radius);
            let sol = match elastic.solve(&mut self.qp_solver, reduced, &model) {
                Err(Error::TimeLimit) => return Ok(Step::Stop(SolverStatus::TimeLimit)),
                sol => sol?,
            };
            if sol.status == Status::TimeLimit {
                return Ok(Step::Stop(SolverStatus::TimeLimit));
            }
            if sol.status != Status::Solved {
                self.trust_radius *= 0.5;
                continue;
            }
            let rows = (0..elastic.binding.len()).filter(|&r| elastic.binding[r]);
            self.binding = rows.flat_map(|r| reduced.origins(r)).collect();
            let s = &sol.x;
            let s_inf = reduced.step_length(qp, s);
            let mut expanded = reduced.expand_and_recover_duals(qp, m, &sol);
            expanded.lambda.truncate(self.structure.m);
            // What the linearized limits still exceed after the step. Without a
            // step this is the present violation.
            let (left_inf, left_l1) = qp.violations(&expanded.d);
            let obeyed = left_inf <= tol;
            let earning = obeyed && self.landing.is_none();
            if earning && self.iterate.lambda.is_none() {
                self.iterate.lambda = Some(expanded.lambda);
                return Ok(Step::Renewed);
            }

            let it = &self.iterate;
            let slope: f64 = reduced.g_red.iter().zip(s).map(|(g, v)| g * v).sum();
            let gain = -(reduced.offset + slope + quad_form_upper(&model.hessian, s));
            // The gain can be a loss where limits are to be restored.
            let excess = if it.feasible(tol) { 0. } else { it.v_l1 };
            let change = gain.abs() * self.reach(s_inf) + excess;
            // A step below the error of the equations says nothing more.
            let settled = earning && (change <= self.sufficient() || s_inf <= linear(tol));
            if settled && self.gain > 0. && it.feasible(tol) {
                return Ok(Step::Settled);
            }

            // The last step to full accuracy still squares the error.
            let d = &expanded.d[..self.structure.n];
            self.structure
                .trial_step(&it.x, d, &self.knots, &mut self.trial.x);
            let Some(merit) = self.evaluate_trial() else {
                self.trust_radius = 0.25 * s_inf;
                continue;
            };
            let it = &self.iterate;
            let earns = earning && gain > excess;
            let (accepted, ratio) = if earns {
                (
                    merit.v_l1 <= self.funnel && self.gains(merit.f, gain),
                    (it.f - merit.f) / gain,
                )
            } else {
                // Where no reduction is predicted, any reduction is accepted.
                let ratio = (it.v_l1 - merit.v_l1) / (it.v_l1 - left_l1).max(0.);
                (merit.v_inf <= tol || ratio >= SUFFICIENT_GAIN, ratio)
            };
            if !accepted {
                if settled {
                    return Ok(Step::Settled);
                }
                self.trust_radius = 0.25 * s_inf;
                continue;
            }
            if !earns {
                self.funnel = self.funnel.min(0.5 * (it.v_l1 + merit.v_l1));
            }
            // Expand the radius when the model predicted the step well.
            if ratio >= 0.75 && s_inf >= 0.8 * self.trust_radius {
                self.trust_radius = (2. * self.trust_radius).min(1.);
            } else if ratio < 0.25 {
                self.trust_radius = 0.25 * s_inf;
            }
            self.iterations += 1;
            self.move_to_trial(merit);
            self.iterate.lambda = Some(expanded.lambda);
            return Ok(match self.landing {
                _ if settled => Step::Settled,
                _ if !self.iterate.feasible(tol) => Step::Accepted,
                Some(status) => Step::Stop(status),
                // The point obeys every limit of this problem but not of the
                // simulation, so the problem lacks an observation where a limit
                // is crossed. The caller has to add it.
                None if self.replay.is_some() && !self.trial.physical => {
                    Step::Stop(SolverStatus::Acceptable)
                }
                None => Step::Accepted,
            });
        }
        Ok(Step::Rejected)
    }

    fn solution(self, status: SolverStatus) -> NlpSolution {
        let x = self.iterate.x;
        NlpSolution {
            verified: self.verified.map(|v| v.x).filter(|v| *v != x),
            x,
            status,
            iterations: self.iterations,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::optimization::nlp::tests::{index, solve_model};
    use crate::optimization::nlp::{NlpSolution, Replay, Replayed, prepare, solve as solve_nlp};
    use oximo::prelude::*;

    fn solve_with_replay(m: &Model, options: &SolveOptions, replay: &mut Replay) -> NlpSolution {
        let problem = prepare(m, vec![]).unwrap();
        solve_nlp(problem, options, Deadline::default(), 0., Some(replay)).unwrap()
    }

    #[test]
    fn signed_multipliers_require_the_corresponding_active_bound() {
        assert_eq!(complementary_gap(1., 1., 3., -2.), Some(0.));
        assert_eq!(complementary_gap(3., 1., 3., 2.), Some(0.));
        assert_eq!(complementary_gap(1., 1., 3., 2.), Some(4.));
        assert_eq!(complementary_gap(2., 1., 3., -2.), Some(2.));
        assert_eq!(complementary_gap(1., 1., f64::INFINITY, 2.), None);
        assert_eq!(complementary_gap(2., 1., f64::INFINITY, 0.), Some(0.));
    }

    #[test]
    fn a_singular_trial_does_not_rule_out_shorter_feasible_steps() {
        // The constraint is flat at the origin and at x=1/2. The first
        // tangent allows x=1/2, where no linearized correction exists.
        // On [0, 1/2] the feasible interval is exactly [0, 1/4].
        let m = Model::new("singular trial");
        variable!(m, 0.0 <= x <= 0.5, initial = 0.0);
        let margin = 1.0 - 4.0 * x.square();
        constraint!(m, margin.square().square() >= 0.75_f64.powi(4));
        objective!(m, Max, x);
        let point = solve_model(&m, &SolveOptions::default());
        let flow = point.x[index(x)];
        assert!((flow - 0.25).abs() < 1e-7, "{flow} {:?}", point.status);
    }

    #[test]
    fn rejected_trials_do_not_establish_convergence_at_a_feasible_point() {
        // At zero the quadratic model predicts a unit marginal gain. The
        // actual gain is negative for every positive trial above 1e-9.
        let m = Model::new("narrow profitable interval");
        variable!(m, 0.0 <= x <= 1.0, initial = 0.0);
        objective!(m, Max, x - 1e27 * x.square().square());
        let point = solve_model(&m, &SolveOptions::default());
        assert_eq!(point.x[index(x)], 0.);
        assert!(!point.status.converged());
    }

    #[test]
    fn rejected_steps_shrink_until_the_model_predicts_the_gain() {
        // At the origin the model overlooks the quartic loss and the cost of
        // y >= x², so its first steps lose income. The optimum is near 1/16.
        let m = Model::new("overlooked curvature");
        variable!(m, 0.0 <= x <= 1.0, initial = 0.0);
        variable!(m, 0.0 <= y <= 1.0, initial = 0.0);
        constraint!(m, 0.001 * x.square() <= 0.001 * y);
        objective!(m, Max, x - 16.0 * x.square().square() - 8.0 * y);
        let point = solve_model(
            &m,
            &SolveOptions {
                max_iterations: 5,
                tolerance: 1e-11,
                ..Default::default()
            },
        );
        let u = point.x[index(x)];
        let v = point.x[index(y)];
        assert!(u * u <= v + 1e-8);
        assert!(
            u - 16.0 * u.powi(4) - 8.0 * v > 0.03,
            "{u} {v} {:?}",
            point.status
        );
    }

    #[test]
    fn a_step_is_priced_after_correction_for_a_curved_limit() {
        // At the origin the tangent allows x=0.5 at y=0. Correcting y=x²
        // consumes the entire apparent gain at that step length. The
        // profitable feasible maximum is x=1/4, y=1/16.
        let m = Model::new("curved operating limit");
        variable!(m, 0.0 <= x <= 1.0, initial = 0.0);
        variable!(m, 0.0 <= y <= 1.0, initial = 0.0);
        constraint!(m, x.square() <= y);
        objective!(m, Max, x - 2.0 * y);
        let point = solve_model(&m, &SolveOptions::default());
        let u = point.x[index(x)];
        let cost = point.x[index(y)];
        assert!(u * u <= cost + 1e-8);
        assert!(
            (u - 2. * cost - 0.125).abs() < 1e-6,
            "{u} {cost} {:?}",
            point.status
        );
    }

    #[test]
    fn a_limit_missing_from_the_problem_ends_the_solve_where_it_is_violated() {
        // Replay enforces x <= 1/2, which the problem does not contain.
        let m = Model::new("limit observed only in replay");
        variable!(m, 0.0 <= x <= 2.0, initial = 0.0);
        variable!(m, 0.0 <= y <= 1.0, initial = 1.0);
        constraint!(m, x.square() + y.square() <= 1.0);
        objective!(m, Max, x + 0.1 * y);
        let ix = index(x);
        let mut replay = |x: &[f64]| {
            Some(Replayed {
                feasible: x[ix] <= 0.5,
                states: vec![(ix, x[ix])],
            })
        };
        let point = solve_with_replay(&m, &SolveOptions::default(), &mut replay);
        assert_eq!(point.status, SolverStatus::Acceptable);
        assert!(
            point.x[ix] > 0.5,
            "return the violating point for observation"
        );
    }

    #[test]
    fn replay_of_the_total_flow_determines_merging_tunnels() {
        // Two tunnels from levels 3 and 2 meet at pressure h. Replay gives
        // only their total flow q, so h and both flows follow from three
        // coupled equations. The best q balances its value against q²/2.
        // The second start is far from the flows that q implies.
        for [q0, a0, b0] in [[1.5, 1.0, 0.5], [3.0, 0.1, 0.1]] {
            let m = Model::new("merging tunnels");
            variable!(m, 0.0 <= q <= 3.0, initial = q0);
            variable!(m, 0.1 <= a <= 3.0, initial = a0);
            variable!(m, 0.1 <= b <= 3.0, initial = b0);
            variable!(m, 0.0 <= h <= 3.0, initial = 2.0);
            constraint!(m, a + b == q);
            constraint!(m, h + a.square() == 3.0);
            constraint!(m, h + b.square() == 2.0);
            objective!(m, Max, 2.0 * q - 0.5 * q.square());
            let [iq, ia, ib, ih] = [q, a, b, h].map(|v| index(v));
            let mut replay = |x: &[f64]| {
                Some(Replayed {
                    feasible: true,
                    states: vec![(iq, x[iq])],
                })
            };
            let point = solve_with_replay(
                &m,
                &SolveOptions {
                    max_iterations: 10,
                    ..Default::default()
                },
                &mut replay,
            );
            let [q, a, b, h] = [iq, ia, ib, ih].map(|i| point.x[i]);
            assert!((q - 2.).abs() < 1e-3, "{q} {:?}", point.status);
            assert!((a + b - q).abs() < 1e-7);
            assert!((h + a * a - 3.).abs() < 1e-7 && (h + b * b - 2.).abs() < 1e-7);
        }
    }

    #[test]
    fn an_overfilled_pond_returns_to_its_limits_in_a_few_steps() {
        // Each hour a flow of 1 moves 1000 times the volume of the pond.
        // Starting with inflow only, it ends 4000 volumes above its limit.
        let m = Model::new("small pond");
        variable!(m, 0.2 <= inflow[t in 0..4_usize] <= 1.0);
        variable!(m, 0.0 <= outflow[t in 0..4_usize] <= 1.0);
        variable!(m, 0.0 <= volume[t in 0..4_usize] <= 1.0);
        let mut value = 0.0 * inflow[0];
        for (t, price) in [1.0, 3.0, 2.0, 4.0].into_iter().enumerate() {
            for (variable, start) in [(inflow[t], 1.), (outflow[t], 0.), (volume[t], 1.)] {
                m.set_initial(variable, start).unwrap();
            }
            let net = 1000.0 * inflow[t] - 1000.0 * outflow[t];
            if t == 0 {
                constraint!(m, volume[0] == 0.5 + net);
            } else {
                constraint!(m, volume[t] == volume[t - 1] + net);
            }
            value = value + price * outflow[t] - 2.5 * inflow[t];
        }
        objective!(m, Max, value);
        let index = |t: usize| [inflow[t], outflow[t], volume[t]].map(|v| index(v));
        let hours: Vec<_> = (0..4).map(index).collect();
        let mut replay = |x: &[f64]| {
            let mut volume = 0.5;
            let mut states = Vec::new();
            for &[inflow, outflow, end] in &hours {
                volume += 1000. * (x[inflow] - x[outflow]);
                states.push((end, volume));
            }
            let feasible = states.iter().all(|(_, v)| (-1e-7..=1. + 1e-7).contains(v));
            Some(Replayed { feasible, states })
        };
        let point = solve_with_replay(
            &m,
            &SolveOptions {
                max_iterations: 10,
                ..Default::default()
            },
            &mut replay,
        );
        // The pond holds next to nothing, so the inflow runs at its most
        // where the price exceeds its cost, and at its least elsewhere.
        for (&[inflow, outflow, _], best) in hours.iter().zip([0.2, 1., 0.2, 1.]) {
            let [inflow, outflow] = [inflow, outflow].map(|i| point.x[i]);
            assert!((inflow - best).abs() < 2e-3, "{inflow} {:?}", point.status);
            assert!((outflow - best).abs() < 2e-3, "{outflow}");
        }
    }

    #[test]
    fn sqp_converges_on_curved_nonlinear_equality_and_inequality() {
        // Minimize f(x, y) = (1 - x)^2 + 10 (y - x^2)^2 subject to x^2 + y^2 == 1 and x + y <= 1.2.
        let m = Model::new("curved equality and inequality");
        variable!(m, -2.0 <= x <= 2.0, initial = -0.5);
        variable!(m, -2.0 <= y <= 2.0, initial = 0.8);
        constraint!(m, x.square() + y.square() == 1.0);
        constraint!(m, x + y <= 1.2);
        objective!(
            m,
            Min,
            (1.0 - x).square() + 10.0 * (y - x.square()).square()
        );
        let ix = index(x);
        let iy = index(y);
        let opts = SolveOptions {
            time_limit: 5.0,
            tolerance: 1e-8,
            ..Default::default()
        };
        let sol = solve_model(&m, &opts);

        assert_eq!(sol.status, SolverStatus::Optimal);
        let (xs, ys) = (sol.x[ix], sol.x[iy]);
        assert!((xs * xs + ys * ys - 1.0).abs() < 1e-8);
        assert!(xs + ys <= 1.2 + 1e-8);

        // Verify analytical KKT stationarity at the optimum:
        // grad f = [2(x-1) - 40 x (y - x^2), 20(y - x^2)],
        // grad c_eq = [2x, 2y], grad c_ineq = [1, 1].
        let gx = 2.0 * (xs - 1.0) - 40.0 * xs * (ys - xs * xs);
        let gy = 20.0 * (ys - xs * xs);
        if (xs + ys - 1.2).abs() < 1e-5 {
            // Solve [2x 1; 2y 1] [lam_eq; lam_ineq] = -[gx; gy] and check lam_ineq >= 0.
            let det = 2.0 * (xs - ys);
            assert!(det.abs() > 1e-6);
            let lam_ineq = -(2.0 * xs * gy - 2.0 * ys * gx) / det;
            assert!(lam_ineq >= -1e-6, "dual feasibility violated: {lam_ineq}");
        } else {
            // Inactive inequality: grad f must be parallel to [2x, 2y].
            let cross = gx * ys - gy * xs;
            assert!(
                cross.abs() < 1e-6 * (1.0 + gx.hypot(gy)),
                "KKT tangent residual {cross}"
            );
        }
    }

    #[test]
    fn sqp_conserves_coupled_balance_with_linear_objective() {
        // Linear objective (revenue = p + 0.5 * s_end) with a nonlinear
        // production relation p == q * (1.0 + 0.2 * s_end) - 0.5 * q^2 coupled
        // to a reservoir balance s_end == 1.0 - q and operating limit q + 0.2 * s_end <= 0.95.
        let m = Model::new("coupled nonlinear production and balance");
        variable!(m, 0.0 <= q <= 1.0, initial = 0.1);
        variable!(m, 0.0 <= s_end <= 1.0, initial = 0.9);
        variable!(m, 0.0 <= p <= 2.0, initial = 0.1 * (1.0 + 0.2 * 0.9) - 0.005);
        constraint!(m, s_end + q == 1.0);
        constraint!(m, p == q * (1.0 + 0.2 * s_end) - 0.5 * q.square());
        constraint!(m, q + 0.2 * s_end <= 0.95);
        objective!(m, Max, p + 0.5 * s_end);

        let iq = index(q);
        let is = index(s_end);
        let ip = index(p);
        let sol = solve_model(
            &m,
            &SolveOptions {
                time_limit: 5.0,
                tolerance: 1e-8,
                ..Default::default()
            },
        );

        assert_eq!(sol.status, SolverStatus::Optimal);
        let (qv, sv, pv) = (sol.x[iq], sol.x[is], sol.x[ip]);
        assert!((sv + qv - 1.0).abs() < 1e-8, "water balance violated");
        assert!(
            (pv - (qv * (1.0 + 0.2 * sv) - 0.5 * qv * qv)).abs() < 1e-8,
            "production equation violated"
        );
        assert!(qv + 0.2 * sv <= 0.95 + 1e-8, "operating limit violated");
        // Analytical optimum: f(q) = q*(1.2 - 0.2 q) - 0.5 q^2 + 0.5*(1 - q)
        // = 0.5 + 0.7 q - 0.7 q^2 => q* = 0.5, s* = 0.5, p* = 0.425, f* = 0.675.
        assert!((qv - 0.5).abs() < 1e-6, "q={qv}");
        assert!((sv - 0.5).abs() < 1e-6, "s_end={sv}");
        assert!((pv - 0.425).abs() < 1e-6, "p={pv}");
    }
}
