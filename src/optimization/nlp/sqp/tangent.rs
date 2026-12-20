//! First-order sensitivity on the active constraints of a fixed dispatch.
use super::*;

pub(crate) struct Tangent {
    tolerance: f64,
    gradient: Vec<f64>,
    equalities: Vec<EqualityRow>,
    inequalities: Vec<InequalityRow>,
    fixed: Vec<usize>,
    slack: Vec<(f64, f64)>,
}

struct Sensitivity {
    lambda: Vec<f64>,
    stationarity: f64,
    complementarity: f64,
}

impl Tangent {
    pub(crate) fn new(model: &mut dyn TNLP, tol: f64) -> Result<(Self, Vec<f64>), Error> {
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
            let row = if i < s.m {
                s.row_jac_map[i].iter().map(|&(k, j)| (j, jac[k])).collect()
            } else {
                vec![(i - s.m, 1.)]
            };
            if lo == hi {
                if i >= s.m {
                    fixed[i - s.m] = equalities.len();
                }
                equalities.push((equalities.len(), row, 0.));
            } else {
                slack.push((
                    if l { (v - lo).abs() } else { 0. },
                    if u { (hi - v).abs() } else { 0. },
                ));
                inequalities.push((
                    inequalities.len(),
                    row,
                    if l { 0. } else { f64::NEG_INFINITY },
                    if u { 0. } else { f64::INFINITY },
                ));
            }
        }
        for (id, ..) in &mut inequalities {
            *id += equalities.len();
        }
        Ok((
            Self {
                tolerance: tol,
                gradient,
                equalities,
                inequalities,
                fixed,
                slack,
            },
            point,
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
        let qp = QpProblem {
            n,
            grad: &self.gradient,
            hessian: &[],
            equalities: &equalities,
            inequalities: &self.inequalities,
            d_l: &vec![-radius; n],
            d_u: &vec![radius; n],
            trust_radius: None,
            hints: None,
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
                ..PiqpConfig::default()
            },
        )?;
        if sol.status != PiqpStatus::Solved {
            return Err(Error::Model(format!(
                "no reliable dispatch sensitivity ({:?})",
                sol.status
            )));
        }
        let lambda = r
            .expand_and_recover_duals(
                &qp,
                equalities.len() + self.inequalities.len(),
                &sol.x,
                &sol.y,
                &sol.z_l,
                &sol.z_u,
                &sol.z_bl,
                &sol.z_bu,
            )
            .lambda;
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
            .map(|(&(l, u), &z)| if z < 0. { -z * l } else { z * u })
            .sum();
        Ok(Sensitivity {
            lambda,
            stationarity,
            complementarity,
        })
    }

    pub(crate) fn adjoint(&self) -> Result<(Vec<f64>, f64, f64), Error> {
        let s = self.solve(None)?;
        Ok((
            self.fixed
                .iter()
                .map(|&row| s.lambda.get(row).copied().unwrap_or(0.))
                .collect(),
            s.stationarity,
            s.complementarity,
        ))
    }
    pub(crate) fn directional(&self, col: usize, sign: f64) -> Result<f64, Error> {
        let s = self.solve(Some((col, sign)))?;
        if s.complementarity <= self.tolerance && s.stationarity <= self.tolerance {
            Ok(s.lambda[self.fixed[col]])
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
        tolerance: 1e-8,
        gradient: vec![-1., 0.],
        equalities: vec![(0, vec![(1, 1.), (0, -100.)], 0.)],
        inequalities: vec![],
        fixed: vec![usize::MAX; 2],
        slack: vec![],
    };
    let (_, residual, _) = tangent.adjoint().unwrap();
    assert!((residual - 0.01).abs() < 1e-8, "{residual}");
}
