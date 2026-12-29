//! First-order sensitivity on the active constraints of a fixed dispatch.
use super::*;
use crate::optimization::nlp::dimensionless::Dimensionless;
use std::collections::BTreeMap;

/// A column `x` whose loss and gain have different slopes, with a column `w` in
/// place of `min(dx, 0)`. The inequality at `row` is `w ≤ 0`, and the next one
/// is `w ≤ dx`. One of them is tight in every actual direction.
#[derive(Clone)]
struct OneSided {
    /// Column of `x`.
    column: usize,
    /// Column of `w`.
    part: usize,
    row: usize,
}

#[derive(Clone)]
pub(crate) struct Tangent {
    /// Currency per unit of the scaled objective.
    income_unit: f64,
    tolerance: f64,
    gradient: Vec<f64>,
    equalities: Vec<EqualityRow>,
    inequalities: Vec<InequalityRow>,
    fixed: Vec<usize>,
    slack: Vec<(f64, f64)>,
    one_sided: Vec<OneSided>,
}

/// Stationarity residual up to which a dispatch has prices, relative to the
/// tolerance of its equations. Up to ten times this residual, prices agreed with
/// those of the converged dispatch to six digits. Beyond, some were wrong by
/// several per cent.
const RESIDUAL: f64 = 100.;

/// Distance from a limit within which it can bind. The dispatch stops short of a
/// limit where the income at stake is within its tolerance. If the limits within
/// that tolerance do not explain a dispatch, those within this distance may. One of
/// them binds if its multiplier exceeds its slack.
const NEAR: f64 = 1e-4;

/// Sides that one search may compare before it gives up.
const NODES: usize = 100;

struct Sensitivity {
    /// Improvement of the objective by the best direction.
    gain: f64,
    direction: Vec<f64>,
    lambda: Vec<f64>,
    /// `∇f + ∇cᵀλ`, whose absolute sum is the stationarity residual.
    residual: Vec<f64>,
    stationarity: f64,
    complementarity: f64,
}

impl Tangent {
    pub(crate) fn new(
        problem: &mut crate::optimization::constitutive::Nlp,
        tol: f64,
    ) -> Result<(Self, Vec<f64>), Error> {
        problem.slopes = crate::optimization::constitutive::Slopes::Sensitivity;
        let income_unit = problem.income_unit();
        let mut scaled = Dimensionless::new(problem, income_unit)?;
        let model = &mut scaled;
        let (s, point) = NlpStructure::from_evaluator(model)?;
        let x = &point[..];
        let mut gradient = vec![0.; s.n];
        let mut values = vec![0.; s.m];
        let mut jac = vec![0.; s.jac_rows.len()];
        if !model.eval_grad_f(x, true, &mut gradient)
            || !model.eval_g(x, false, &mut values)
            || !model.eval_jac_g(Some(x), false, SparsityRequest::Values { values: &mut jac })
            || gradient
                .iter()
                .chain(&values)
                .chain(&jac)
                .chain(x)
                .any(|v| !v.is_finite())
        {
            return Err(Error::Model("undefined dispatch linearization".into()));
        }
        let kinks = model.one_sided_slopes(x)?;
        let mut negative_parts = BTreeMap::new();
        let mut equalities = Vec::new();
        let mut inequalities = Vec::new();
        let mut fixed = vec![usize::MAX; s.n];
        let mut slack = Vec::new();
        for (i, (&v, (&lo, &hi))) in values
            .iter()
            .chain(x)
            .zip(s.g_l.iter().chain(&s.x_l).zip(s.g_u.iter().chain(&s.x_u)))
            .enumerate()
        {
            let (l, u) = (v - lo <= NEAR, hi - v <= NEAR);
            if !l && !u && lo != hi {
                continue;
            }
            let mut row: Vec<_> = if i < s.m {
                s.row_jac_map[i].iter().map(|&(k, j)| (j, jac[k])).collect()
            } else {
                vec![(i - s.m, 1.)]
            };
            if let Some(changes) = kinks.get(&i) {
                for (&column, &coefficient) in changes {
                    let part = negative_parts.entry(column).or_insert_with(|| {
                        gradient.push(0.);
                        gradient.len() - 1
                    });
                    row.push((*part, coefficient));
                }
            }
            if lo == hi {
                if i >= s.m {
                    fixed[i - s.m] = equalities.len();
                }
                equalities.push((equalities.len(), row, 0.));
            } else {
                slack.push((if l { v - lo } else { 0. }, if u { hi - v } else { 0. }));
                inequalities.push((
                    inequalities.len(),
                    row,
                    if l { 0. } else { f64::NEG_INFINITY },
                    if u { 0. } else { f64::INFINITY },
                ));
            }
        }
        // This outer approximation can only increase the stationarity residual.
        // `best` looks for actual directions.
        let mut one_sided = Vec::new();
        for (&column, &part) in &negative_parts {
            let row = inequalities.len();
            one_sided.push(OneSided { column, part, row });
            for row in [vec![(part, 1.)], vec![(part, 1.), (column, -1.)]] {
                inequalities.push((inequalities.len(), row, f64::NEG_INFINITY, 0.));
                slack.push((0., 0.));
            }
        }
        for (id, ..) in &mut inequalities {
            *id += equalities.len();
        }
        Ok((
            Self {
                income_unit: model.income_unit(),
                tolerance: tol,
                gradient,
                equalities,
                inequalities,
                fixed,
                slack,
                one_sided,
            },
            model.point(&point),
        ))
    }

    /// The best direction in a unit box, or the best one for a `change` of a fixed
    /// column, with its multipliers. The inequalities listed in `tight` hold with
    /// equality. Returns none if they exclude the change.
    fn solve(
        &self,
        change: Option<(usize, f64)>,
        tight: &[usize],
    ) -> Result<Option<Sensitivity>, Error> {
        let mut equalities = std::borrow::Cow::Borrowed(self.equalities.as_slice());
        if let Some((col, sign)) = change {
            equalities.to_mut()[self.fixed[col]].2 = sign;
        }
        for &i in tight {
            let (id, row, ..) = &self.inequalities[i];
            equalities.to_mut().push((*id, row.clone(), 0.));
        }
        let n = self.gradient.len();
        let radius = if change.is_none() { 1. } else { f64::INFINITY };
        // Keep the box in original coordinates, including eliminated
        // states. A box on retained coordinates would change the norm.
        // In a unit box, include each active inequality's nonnegative feasibility
        // slack so the dual LP minimizes stationarity + complementarity rather
        // than splitting multipliers across strictly inactive parallel rows.
        let relax = if change.is_none() { 1. } else { 0. };
        let rows = self.inequalities.iter().zip(&self.slack).enumerate();
        let inequalities: Vec<_> = rows
            .filter(|(i, ((_, _, lo, hi), _))| {
                !tight.contains(i) && (lo.is_finite() || hi.is_finite())
            })
            .map(|(_, ((id, row, lo, hi), &(below, above)))| {
                let (lo, hi) = (lo - relax * below.max(0.), hi + relax * above.max(0.));
                (*id, row.clone(), lo, hi)
            })
            .collect();
        let qp = QpProblem {
            n,
            grad: &self.gradient,
            hessian: &[],
            equalities: &equalities,
            inequalities: &inequalities,
            d_l: &vec![-radius; n],
            d_u: &vec![radius; n],
            trust_radius: None,
            hints: None,
            n_aux: 0,
        };
        let r = reduce_qp(&qp)?;
        if r.detected_infeasible {
            return Ok(None);
        }
        let sol = quadratic::solve(
            &r.program(),
            Settings {
                eps_abs: self.tolerance * 0.01,
                eps_rel: self.tolerance * 0.01,
                eps_gap_abs: self.tolerance * 0.01,
                eps_gap_rel: self.tolerance * 0.01,
                max_iter: 1000,
                ..quadratic::settings()
            },
        )?;
        if change.is_some() && sol.status == Status::PrimalInfeasible {
            return Ok(None);
        }
        // Near a stationary schedule the least residual can lie above the
        // tolerance of the program, which then runs to its iteration limit.
        // The residuals below hold for any multipliers, so they judge these.
        // A direction must be optimal as well.
        let judged = change.is_none() && sol.status == Status::MaxIterations;
        if sol.status != Status::Solved && !judged {
            return Err(Error::Model(format!(
                "no reliable dispatch sensitivity ({:?})",
                sol.status
            )));
        }
        let expanded =
            r.expand_and_recover_duals(&qp, self.equalities.len() + self.inequalities.len(), &sol);
        let lambda = expanded.lambda;
        let mut residual = self.gradient.clone();
        for (i, row) in self
            .equalities
            .iter()
            .map(|(i, r, _)| (*i, r))
            .chain(self.inequalities.iter().map(|(i, r, _, _)| (*i, r)))
        {
            for &(j, v) in row {
                residual[j] += v * lambda[i];
            }
        }
        let stationarity: f64 = residual.iter().map(|x| x.abs()).sum();
        // Income at stake in the slacks. A limit exceeded by what replay accepts
        // leaves none.
        let multipliers = &lambda[self.equalities.len()..];
        let slack = self.slack.iter().zip(multipliers);
        let complementarity: f64 = slack
            .map(|(&(l, u), &z)| {
                if z < 0. {
                    -z * l.max(0.)
                } else {
                    z * u.max(0.)
                }
            })
            .sum();
        let gain = match change {
            Some((col, sign)) => sign * lambda[self.fixed[col]],
            None => stationarity + complementarity,
        };
        Ok(Some(Sensitivity {
            gain,
            direction: expanded.d,
            lambda,
            residual,
            stationarity,
            complementarity,
        }))
    }

    /// Improvement by the best direction in which every `w` equals `min(dx, 0)`,
    /// in a unit box or for a `change` of a fixed column. Returns none if no
    /// direction allows the change. Without one, any improvement will do.
    ///
    /// Leaving the side of a column open bounds the improvement from above. The
    /// sides of the relaxed direction usually attain that bound. Where they do
    /// not, compare both sides of one column after the other (branch and bound).
    fn best(&self, change: Option<(usize, f64)>) -> Result<Option<f64>, Error> {
        // Without a change, standing still is a direction.
        let mut best = change.is_none().then_some(0.);
        // Bounds on the improvement, and per one-sided column whether it falls, or
        // none while that is open.
        let mut nodes = vec![(f64::INFINITY, vec![None; self.one_sided.len()])];
        // Sides without an answer matter only if they could improve on the others.
        let mut failures = Vec::new();
        for _ in 0..NODES {
            let improves = |gain: f64| best.is_none_or(|b| gain > b + self.tolerance);
            nodes.retain(|(bound, _)| improves(*bound));
            let Some((bound, sides)) = nodes.pop() else {
                failures.retain(|(bound, _)| improves(*bound));
                return failures.pop().map_or(Ok(best), |(_, error)| Err(error));
            };
            let columns = self.one_sided.iter().zip(&sides);
            let tight = columns.filter_map(|(x, falls)| Some(x.row + usize::from((*falls)?)));
            let s = match self.solve(change, &tight.collect::<Vec<_>>()) {
                Ok(None) => continue,
                Ok(Some(s)) if !improves(s.gain) => continue,
                Ok(Some(s)) => Some(s),
                // With a side open the improvement can be unbounded.
                Err(_) if sides.contains(&None) => None,
                Err(error) => {
                    failures.push((bound, error));
                    continue;
                }
            };
            let moves = |j: usize| s.as_ref().map_or(0., |s| s.direction[j]);
            let falls = |x: &OneSided| moves(x.column) < 0.;
            // Split where `w` lies furthest below `min(dx, 0)`.
            let excess = |x: &OneSided| moves(x.column).min(0.) - moves(x.part);
            let split = (0..sides.len())
                .filter(|&i| sides[i].is_none())
                .max_by(|&i, &j| excess(&self.one_sided[i]).total_cmp(&excess(&self.one_sided[j])));
            if let Some(i) = split {
                let bound = s.as_ref().map_or(bound, |s| s.gain);
                let likely = falls(&self.one_sided[i]);
                for side in [!likely, likely] {
                    let mut child = sides.clone();
                    child[i] = Some(side);
                    nodes.push((bound, child));
                }
                let columns = self.one_sided.iter().zip(sides);
                let all = columns.map(|(x, side)| side.or(Some(falls(x)))).collect();
                nodes.push((bound, all));
            } else if let Some(s) = s {
                if change.is_none() {
                    // One improvement is enough to know that there is one.
                    return Ok(Some(s.gain));
                } else if s.stationarity + s.complementarity <= self.tolerance {
                    best = Some(s.gain);
                } else {
                    let error = Error::Model(format!(
                        "directional sensitivity failed (stationarity {}, complementarity {})",
                        s.stationarity, s.complementarity
                    ));
                    failures.push((s.gain, error));
                }
            }
        }
        Err(Error::Model("too many one-sided slopes to compare".into()))
    }

    /// Greatest stationarity residual of a dispatch with prices. Where a loss and a
    /// gain have different slopes, a much smaller residual can hide a difference of
    /// several per cent between the two.
    pub(crate) fn allowed_residual(&self) -> f64 {
        if self.one_sided.is_empty() {
            RESIDUAL * self.tolerance
        } else {
            self.tolerance
        }
    }

    /// Change of the objective in currency per unit of each fixed variable,
    /// with the residuals of stationarity and complementarity.
    ///
    /// A directional change has no limit, so even the least residual would let it
    /// improve income forever. An allowed one is therefore taken out of the
    /// gradient. The dispatch is then exactly stationary for these multipliers.
    /// Only the limits that bind remain for the directions.
    pub(crate) fn adjoint(&mut self) -> Result<(Vec<f64>, f64, f64), Error> {
        let mut wider = self.clone();
        self.release(None);
        let mut s = self.solve(None, &[])?.ok_or_else(inconsistent)?;
        // Where a loss and a gain have different slopes, events are simultaneous
        // within the tolerance, and so are the limits there.
        if s.stationarity > self.allowed_residual()
            && self.one_sided.is_empty()
            && let Ok(Some(near)) = wider.solve(None, &[])
            && near.stationarity <= self.allowed_residual()
            && near.complementarity <= self.tolerance
        {
            wider.release(Some(&near.lambda));
            (*self, s) = (wider, near);
        }
        if s.stationarity <= self.allowed_residual() {
            for (gradient, residual) in self.gradient.iter_mut().zip(&s.residual) {
                *gradient -= residual;
            }
        }
        Ok((
            self.fixed
                .iter()
                .map(|&row| self.income_unit * s.lambda.get(row).copied().unwrap_or(0.))
                .collect(),
            s.stationarity,
            s.complementarity,
        ))
    }

    /// Drop the limits whose slack exceeds the tolerance, and their multiplier if
    /// the multipliers are known.
    fn release(&mut self, lambda: Option<&[f64]>) {
        let first = self.equalities.len();
        let rows = self.inequalities.iter_mut().zip(&mut self.slack);
        for (i, ((_, _, lo, hi), (below, above))) in rows.enumerate() {
            let z = lambda.map_or(0., |lambda| lambda[first + i]);
            if *below > self.tolerance.max(-z) {
                (*lo, *below) = (f64::NEG_INFINITY, 0.);
            }
            if *above > self.tolerance.max(z) {
                (*hi, *above) = (f64::INFINITY, 0.);
            }
        }
    }

    /// Whether no actual direction improves the objective.
    pub(crate) fn is_stationary(&self) -> Result<bool, Error> {
        Ok(self.best(None)? == Some(0.))
    }

    /// Change of the objective in currency per unit of a fixed variable that
    /// increases or decreases.
    pub(crate) fn directional(&self, col: usize, sign: f64) -> Result<f64, Error> {
        let gain = self.best(Some((col, sign)))?.ok_or_else(inconsistent)?;
        Ok(self.income_unit * sign * gain)
    }
}

fn inconsistent() -> Error {
    Error::Model("inconsistent dispatch tangent".into())
}

#[test]
fn stationarity_keeps_the_box_on_dependent_states() {
    // d₂ = 100 d₁. The best unit-box direction has d₁ = 0.01.
    let mut tangent = Tangent {
        income_unit: 1.,
        tolerance: 1e-8,
        gradient: vec![-1., 0.],
        equalities: vec![(0, vec![(1, 1.), (0, -100.)], 0.)],
        inequalities: vec![],
        fixed: vec![usize::MAX; 2],
        slack: vec![],
        one_sided: vec![],
    };
    let (_, residual, _) = tangent.adjoint().unwrap();
    assert!((residual - 0.01).abs() < 1e-8, "{residual}");
}

#[test]
fn a_change_has_a_value_despite_a_residual_within_the_tolerance() {
    // d₁ + d₂ = d₀, where one unit of d₁ earns 1 and one of d₂ earns 10⁻⁹ more.
    // Moving from d₁ to d₂ without limit would earn any amount.
    let mut tangent = Tangent {
        income_unit: 1.,
        tolerance: 1e-8,
        gradient: vec![0., -1., -1. - 1e-9],
        equalities: vec![
            (0, vec![(0, 1.)], 0.),
            (1, vec![(1, 1.), (2, 1.), (0, -1.)], 0.),
        ],
        inequalities: vec![],
        fixed: vec![0, usize::MAX, usize::MAX],
        slack: vec![],
        one_sided: vec![],
    };
    let (_, residual, _) = tangent.adjoint().unwrap();
    assert!(residual > 0. && residual <= 1e-8, "{residual}");
    for sign in [-1., 1.] {
        let value = tangent.directional(0, sign).unwrap();
        assert!((value - 1.).abs() < 1e-6, "{value}");
    }
}

#[test]
fn a_small_residual_does_not_hide_a_difference_between_loss_and_gain() {
    // d₁ = d₀ earns 1 per unit, and a loss costs 5·10⁻⁷ less than a gain earns.
    let kink = 5e-7;
    let mut tangent = Tangent {
        income_unit: 1.,
        tolerance: 1e-8,
        gradient: vec![0., -1., kink],
        equalities: vec![(0, vec![(0, 1.)], 0.), (1, vec![(1, 1.), (0, -1.)], 0.)],
        inequalities: vec![
            (2, vec![(2, 1.)], f64::NEG_INFINITY, 0.),
            (3, vec![(2, 1.), (1, -1.)], f64::NEG_INFINITY, 0.),
        ],
        fixed: vec![0, usize::MAX, usize::MAX],
        slack: vec![(0., 0.); 2],
        one_sided: vec![OneSided {
            column: 1,
            part: 2,
            row: 0,
        }],
    };
    let (_, residual, _) = tangent.adjoint().unwrap();
    assert!(residual > tangent.allowed_residual(), "{residual}");
    let [loss, gain] = [-1., 1.].map(|sign| tangent.directional(0, sign).unwrap());
    assert!((gain - loss - kink).abs() < 0.1 * kink, "{loss} {gain}");
}

#[test]
fn a_limit_just_out_of_reach_binds_only_with_a_multiplier() {
    // d₁ = d₀ earns 10⁻³ per unit, and d₂ earns nothing. The dispatch stopped
    // 10⁻⁶ short of the largest value of each.
    let mut tangent = Tangent {
        income_unit: 1.,
        tolerance: 1e-8,
        gradient: vec![0., -1e-3, 0.],
        equalities: vec![(0, vec![(0, 1.)], 0.)],
        inequalities: vec![
            (1, vec![(1, 1.), (0, -1.)], f64::NEG_INFINITY, 0.),
            (2, vec![(2, 1.), (0, -1.)], f64::NEG_INFINITY, 0.),
        ],
        fixed: vec![0, usize::MAX, usize::MAX],
        slack: vec![(0., 1e-6); 2],
        one_sided: vec![],
    };
    let (_, residual, at_stake) = tangent.adjoint().unwrap();
    assert!(
        residual <= 1e-8 && at_stake <= 1e-8,
        "{residual} {at_stake}"
    );
    let bounds = tangent.inequalities.iter().map(|(.., hi)| *hi);
    assert_eq!(bounds.collect::<Vec<_>>(), [0., f64::INFINITY]);
    let gain = tangent.directional(0, 1.).unwrap();
    assert!((gain - 1e-3).abs() < 1e-8, "{gain}");
}
