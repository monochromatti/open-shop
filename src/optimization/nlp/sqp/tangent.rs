//! First-order sensitivity on the active constraints of a fixed dispatch.
use super::*;

pub(crate) struct Tangent {
    gradient: Vec<f64>,
    equalities: CscMatrix,
    inequalities: CscMatrix,
    lower: Vec<f64>,
    upper: Vec<f64>,
    fixed: Vec<usize>,
    // Distances before the active faces were translated to the origin.
    slack: Vec<(f64, f64)>,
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
        let mut eq = Vec::new();
        let mut ineq = Vec::new();
        let mut fixed = vec![usize::MAX; s.n];
        let mut lower = Vec::new();
        let mut upper = Vec::new();
        let mut slack = Vec::new();
        let mut count = 0;
        // Fixed variables and equalities are free of sign restrictions on
        // their multipliers. Only binding inequality faces enter the cone.
        for (i, (&v, (&lo, &hi))) in values
            .iter()
            .chain(x)
            .zip(s.g_l.iter().chain(&s.x_l).zip(s.g_u.iter().chain(&s.x_u)))
            .enumerate()
        {
            let (entries, row) = if lo == hi {
                count += 1;
                if i >= s.m {
                    fixed[i - s.m] = count - 1;
                }
                (&mut eq, count - 1)
            } else {
                let (l, u) = (v - lo <= tol, hi - v <= tol);
                if !l && !u {
                    continue;
                }
                slack.push((
                    if l { (v - lo).abs() } else { 0. },
                    if u { (hi - v).abs() } else { 0. },
                ));
                lower.push(if l { 0. } else { f64::NEG_INFINITY });
                upper.push(if u { 0. } else { f64::INFINITY });
                (&mut ineq, lower.len() - 1)
            };
            if i < s.m {
                entries.extend(s.row_jac_map[i].iter().map(|&(k, j)| (row, j, jac[k])));
            } else {
                entries.push((row, i - s.m, 1.));
            }
        }
        Ok((
            Self {
                gradient,
                equalities: CscMatrix::from_triplets(count, s.n, eq),
                inequalities: CscMatrix::from_triplets(lower.len(), s.n, ineq),
                lower,
                upper,
                fixed,
                slack,
            },
            point,
        ))
    }

    // min ∇fᵀd subject to A d = b, G d in the active half-spaces.
    // At b=0 the unit infinity box gives the L1 distance from stationarity
    // by LP duality, even for a feasible but unfinished dispatch.
    // Varying a single RHS selects an extreme multiplier at a kink.
    fn solve(&self, change: Option<(usize, f64)>) -> Result<PiqpSolution, Error> {
        let n = self.gradient.len();
        let mut b = vec![0.; self.equalities.nrows];
        if let Some((col, sign)) = change {
            b[self.fixed[col]] = sign;
        }
        let radius = if change.is_none() { 1. } else { f64::INFINITY };
        let result = PiqpSolver::new().solve_qp(
            &CscMatrix::zeros(n, n),
            &self.gradient,
            &self.equalities,
            &b,
            &self.inequalities,
            &self.lower,
            &self.upper,
            &vec![-radius; n],
            &vec![radius; n],
            PiqpConfig::default(),
        )?;
        if result.status != PiqpStatus::Solved {
            return Err(Error::Model(format!(
                "no reliable dispatch sensitivity ({:?})",
                result.status
            )));
        }
        Ok(result)
    }

    // A face close enough to enter the tangent cone may still carry a
    // large multiplier. Test the products at the original dispatch point.
    fn complementarity(&self, solution: &PiqpSolution) -> f64 {
        self.slack
            .iter()
            .enumerate()
            .map(|(i, &(l, u))| l * solution.z_l[i].abs() + u * solution.z_u[i].abs())
            .sum()
    }

    pub(crate) fn adjoint(&self) -> Result<(Vec<f64>, f64, f64), Error> {
        let solution = self.solve(None)?;
        let residual = solution.z_bl.iter().chain(&solution.z_bu).sum();
        Ok((
            self.fixed
                .iter()
                .map(|&row| solution.y.get(row).copied().unwrap_or(0.))
                .collect(),
            residual,
            self.complementarity(&solution),
        ))
    }
    pub(crate) fn directional(&self, col: usize, sign: f64, tolerance: f64) -> Result<f64, Error> {
        let solution = self.solve(Some((col, sign)))?;
        if self.complementarity(&solution) <= tolerance {
            Ok(solution.y[self.fixed[col]])
        } else {
            Err(Error::Model(
                "directional multipliers fail complementary slackness".into(),
            ))
        }
    }
}
