//! Integration of reservoir level over a hydraulic step. A straight volume
//! segment uses the curve's analytic divided difference. For polynomial
//! trajectories the same function at equal arguments evaluates a point,
//! including its derivatives along the diagonal.

#[derive(Clone, Default)]
pub(crate) enum HeadRule {
    #[default]
    Chords,
    Points(Vec<f64>),
}

impl HeadRule {
    /// Every term is a pair of volume indices and its share of the step.
    pub(crate) fn terms<'a, T>(
        &'a self,
        path: &'a [(f64, T)],
    ) -> impl Iterator<Item = (usize, usize, f64)> + 'a {
        let count = match self {
            Self::Chords => path.len() - 1,
            Self::Points(weights) => {
                debug_assert_eq!(weights.len(), path.len());
                weights.len()
            }
        };
        (0..count).map(move |i| match self {
            Self::Chords => (i, i + 1, path[i + 1].0 - path[i].0),
            Self::Points(weights) => (i, i, weights[i]),
        })
    }
}

/// Gauss–Lobatto on [0,1]. With n+1 nodes the exactness degree is 2n-1.
/// Choose even n to retain the midpoint observation. Interior nodes are
/// roots of P'_n, hence eigenvalues of the Jacobi (1,1) recurrence matrix.
pub(super) fn lobatto(degree: usize) -> Vec<(f64, f64)> {
    if degree <= 3 {
        return vec![(0., 1. / 6.), (0.5, 2. / 3.), (1., 1. / 6.)];
    }
    let n = 2 * (degree + 1).div_ceil(4);
    let mut jacobi = nalgebra::DMatrix::<f64>::zeros(n - 1, n - 1);
    for i in 1..n - 1 {
        let k = (i + 1) as f64;
        let off = ((k * k - 1.) / (4. * k * k - 1.)).sqrt();
        jacobi[(i, i - 1)] = off;
        jacobi[(i - 1, i)] = off;
    }
    let mut roots = jacobi.symmetric_eigenvalues();
    roots.as_mut_slice().sort_by(f64::total_cmp);
    roots[n / 2 - 1] = 0.;
    let endpoint = 1. / (n * (n + 1)) as f64;
    let mut rule = vec![(0., endpoint)];
    for &x in roots.iter() {
        let (mut a, mut b) = (1., x);
        for j in 2..=n {
            let k = j as f64;
            (a, b) = (b, ((2. * k - 1.) * x * b - (k - 1.) * a) / k);
        }
        rule.push(((1. + x) / 2., endpoint / (b * b)));
    }
    rule.push((1., endpoint));
    rule
}

#[cfg(test)]
mod tests {
    #[test]
    fn integrates_storage_moments_through_the_requested_degree() {
        for degree in 2..=24 {
            let rule = super::lobatto(degree);
            for j in 0..=degree {
                let value: f64 = rule.iter().map(|(x, w)| w * x.powi(j as i32)).sum();
                assert!((value - 1. / (j + 1) as f64).abs() < 1e-13);
            }
        }
    }
}
