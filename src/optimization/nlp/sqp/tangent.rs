//! First-order sensitivity on the active constraints of a fixed dispatch.
use super::*;
use crate::optimization::nlp::dimensionless::Dimensionless;
use std::collections::BTreeMap;

pub(crate) struct Tangent {
    /// Currency per unit of the scaled objective.
    income_unit: f64,
    tolerance: f64,
    gradient: Vec<f64>,
    equalities: Vec<EqualityRow>,
    inequalities: Vec<InequalityRow>,
    fixed: Vec<usize>,
    slack: Vec<(f64, f64)>,
    negative_parts: BTreeMap<usize, usize>,
}

struct Sensitivity {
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
        let kinks = model.discharge_kinks(x)?;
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
                for (&flow, &coefficient) in changes {
                    let part = negative_parts.entry(flow).or_insert_with(|| {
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
        // w = min(dq, 0) lies in the two half-spaces w <= dq, w <= 0.
        // This outer approximation can only increase the stationarity
        // residual. A directional optimum also needs a physical witness.
        for (&flow, &part) in &negative_parts {
            for row in [vec![(part, 1.)], vec![(part, 1.), (flow, -1.)]] {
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
                negative_parts,
            },
            model.point(&point),
        ))
    }

    fn solve(&self, change: Option<(usize, f64)>) -> Result<Sensitivity, Error> {
        let mut equalities = std::borrow::Cow::Borrowed(self.equalities.as_slice());
        if let Some((col, sign)) = change {
            equalities.to_mut()[self.fixed[col]].2 = sign;
        }
        let n = self.gradient.len();
        let radius = if change.is_none() { 1. } else { f64::INFINITY };
        // Keep the box in original coordinates, including eliminated
        // states. A box on retained coordinates would change the norm.
        let inequalities: std::borrow::Cow<'_, [_]> = if change.is_none() {
            // Include each active inequality's nonnegative feasibility slack
            // so the dual LP minimizes stationarity + complementarity rather
            // than splitting multipliers across strictly inactive parallel rows.
            std::borrow::Cow::Owned(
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
                    .collect(),
            )
        } else {
            std::borrow::Cow::Borrowed(self.inequalities.as_slice())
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
        let r = reduce_qp(&qp);
        if r.detected_infeasible {
            return Err(Error::Model("inconsistent dispatch tangent".into()));
        }
        let sol = PiqpSolver::new().solve_qp(
            &r.p_upper,
            &r.g_red,
            &r.a_mat,
            &r.b_red,
            &r.g_mat,
            &r.h_l,
            &r.h_u,
            &r.s_l,
            &r.s_u,
            PiqpConfig {
                eps_abs: self.tolerance * 0.01,
                eps_rel: self.tolerance * 0.01,
                max_iter: 1000,
                ..PiqpConfig::default()
            },
        )?;
        // Near a stationary schedule the least residual can lie above the
        // tolerance of the program, which then runs to its iteration limit.
        // The residuals below hold for any multipliers, so they judge these.
        // A direction must be optimal as well.
        let judged = change.is_none() && sol.status == PiqpStatus::MaxIterReached;
        if sol.status != PiqpStatus::Solved && !judged {
            return Err(Error::Model(format!(
                "no reliable dispatch sensitivity ({:?})",
                sol.status
            )));
        }
        let expanded = r.expand_and_recover_duals(
            &qp,
            equalities.len() + self.inequalities.len(),
            &sol.x,
            &sol.y,
            &sol.z_l,
            &sol.z_u,
            &sol.z_bl,
            &sol.z_bu,
        );
        let lambda = expanded.lambda;
        if let Some((col, sign)) = change
            && !self.negative_parts.is_empty()
        {
            self.check_direction(expanded.d, &equalities, sign * lambda[self.fixed[col]])?;
        }
        let mut residual = self.gradient.clone();
        for (i, row) in equalities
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
            .zip(&lambda[equalities.len()..])
            .map(|(&(l, u), &z)| if z < 0. { -z * l.abs() } else { z * u.abs() })
            .sum();
        Ok(Sensitivity {
            lambda,
            stationarity,
            complementarity,
        })
    }

    /// The relaxation bounds the gain from above. Restore each actual
    /// one-sided slope and require a feasible direction attaining that bound.
    fn check_direction(
        &self,
        mut d: Vec<f64>,
        equalities: &[EqualityRow],
        gain: f64,
    ) -> Result<(), Error> {
        for (&flow, &part) in &self.negative_parts {
            d[part] = d[flow].min(0.);
        }
        let dot = |row: &[(usize, f64)]| row.iter().map(|&(j, a)| a * d[j]).sum::<f64>();
        let objective = self
            .gradient
            .iter()
            .zip(&d)
            .map(|(g, v)| g * v)
            .sum::<f64>();
        let tol = self.tolerance;
        let feasible = equalities
            .iter()
            .all(|(_, row, rhs)| (dot(row) - rhs).abs() <= tol)
            && self.inequalities.iter().all(|(_, row, l, u)| {
                let v = dot(row);
                v >= l - tol && v <= u + tol
            });
        if feasible && (objective + gain).abs() <= tol {
            Ok(())
        } else {
            Err(Error::Model(
                "no matching one-sided turbine direction".into(),
            ))
        }
    }

    /// Change of the objective in currency per unit of each fixed variable,
    /// with the residuals of stationarity and complementarity.
    pub(crate) fn adjoint(&self) -> Result<(Vec<f64>, f64, f64), Error> {
        let s = self.solve(None)?;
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
        let s = self.solve(Some((col, sign)))?;
        if s.complementarity <= self.tolerance && s.stationarity <= self.tolerance {
            Ok(self.income_unit * s.lambda[self.fixed[col]])
        } else {
            Err(Error::Model(format!(
                "directional sensitivity failed (stationarity {}, complementarity {})",
                s.stationarity, s.complementarity
            )))
        }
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
        negative_parts: BTreeMap::new(),
    };
    let (_, residual, _) = tangent.adjoint().unwrap();
    assert!((residual - 0.01).abs() < 1e-8, "{residual}");
}
