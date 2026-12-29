//! First-order sensitivity on the active constraints of a fixed dispatch.
use super::*;
use crate::optimization::nlp::dimensionless::Dimensionless;
use std::collections::BTreeMap;

/// A column `x` whose loss and gain have different slopes, with a column `w` in
/// place of `min(dx, 0)`. The inequality at `row` is `w ≤ 0`, and the next one
/// is `w ≤ dx`. One of them is tight in every actual direction.
struct OneSided {
    column: usize,
    row: usize,
}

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

struct Sensitivity {
    direction: Vec<f64>,
    lambda: Vec<f64>,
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
            || s.violations(x, &values).0 > tol
        {
            return Err(Error::Model(
                "infeasible or undefined dispatch linearization".into(),
            ));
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
            let (l, u) = (v - lo <= tol, hi - v <= tol);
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
        // `directional` also asks for an actual direction.
        let mut one_sided = Vec::new();
        for (&column, &part) in &negative_parts {
            let row = inequalities.len();
            one_sided.push(OneSided { column, row });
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

    /// Multipliers of the best direction in a unit box, or of the best one for a
    /// `change` of a fixed column. Given `sides`, every one-sided column moves
    /// the way it does there, with the slope of that side.
    fn solve(
        &self,
        change: Option<(usize, f64)>,
        sides: Option<&[f64]>,
    ) -> Result<Sensitivity, Error> {
        let mut equalities = std::borrow::Cow::Borrowed(self.equalities.as_slice());
        if let Some((col, sign)) = change {
            equalities.to_mut()[self.fixed[col]].2 = sign;
        }
        let tight: Vec<_> = sides.map_or(vec![], |d| {
            let row = |x: &OneSided| x.row + usize::from(d[x.column] < 0.);
            self.one_sided.iter().map(row).collect()
        });
        for &i in &tight {
            let (id, row, ..) = &self.inequalities[i];
            equalities.to_mut().push((*id, row.clone(), 0.));
        }
        let n = self.gradient.len();
        let radius = if change.is_none() { 1. } else { f64::INFINITY };
        // Keep the box in original coordinates, including eliminated
        // states. A box on retained coordinates would change the norm.
        let inequalities: Vec<_> = if change.is_none() {
            // Include each active inequality's nonnegative feasibility slack
            // so the dual LP minimizes stationarity + complementarity rather
            // than splitting multipliers across strictly inactive parallel rows.
            self.inequalities
                .iter()
                .zip(&self.slack)
                .map(|((id, row, lo, hi), &(sl, su))| {
                    (
                        *id,
                        row.clone(),
                        if *lo == 0. { -sl.max(0.) } else { *lo },
                        if *hi == 0. { su.max(0.) } else { *hi },
                    )
                })
                .collect()
        } else {
            let rows = self.inequalities.iter().enumerate();
            let free = rows.filter(|(i, _)| !tight.contains(i));
            free.map(|(_, row)| row.clone()).collect()
        };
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
            return Err(Error::Model("inconsistent dispatch tangent".into()));
        }
        let sol = quadratic::solve(
            &r.program(),
            Settings {
                eps_abs: self.tolerance * 0.01,
                eps_rel: self.tolerance * 0.01,
                max_iter: 1000,
                ..quadratic::settings()
            },
        )?;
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
        let stationarity = residual.iter().map(|x| x.abs()).sum();
        let complementarity = self
            .slack
            .iter()
            .zip(&lambda[self.equalities.len()..])
            .map(|(&(l, u), &z)| if z < 0. { -z * l.abs() } else { z * u.abs() })
            .sum();
        Ok(Sensitivity {
            direction: expanded.d,
            lambda,
            stationarity,
            complementarity,
        })
    }

    /// Change of the objective in currency per unit of each fixed variable,
    /// with the residuals of stationarity and complementarity.
    pub(crate) fn adjoint(&self) -> Result<(Vec<f64>, f64, f64), Error> {
        let s = self.solve(None, None)?;
        Ok((
            self.fixed
                .iter()
                .map(|&row| self.income_unit * s.lambda.get(row).copied().unwrap_or(0.))
                .collect(),
            s.stationarity,
            s.complementarity,
        ))
    }
    pub(crate) fn directional(&self, col: usize, sign: f64) -> Result<f64, Error> {
        let change = Some((col, sign));
        let s = self.solve(change, None)?;
        if s.complementarity > self.tolerance || s.stationarity > self.tolerance {
            return Err(Error::Model(format!(
                "directional sensitivity failed (stationarity {}, complementarity {})",
                s.stationarity, s.complementarity
            )));
        }
        // The relaxation bounds the gain from above. Ask for a direction that
        // attains it with the actual slope of each side.
        let gain = |s: &Sensitivity| s.lambda[self.fixed[col]];
        if !self.one_sided.is_empty()
            && (gain(&self.solve(change, Some(&s.direction))?) - gain(&s)).abs() > self.tolerance
        {
            return Err(Error::Model("no matching one-sided direction".into()));
        }
        Ok(self.income_unit * gain(&s))
    }
}

#[test]
fn stationarity_keeps_the_box_on_dependent_states() {
    // d₂ = 100 d₁. The best unit-box direction has d₁ = 0.01.
    let tangent = Tangent {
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
