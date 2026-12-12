//! Sparse affine expressions in physical rates or numerical variables.

use std::collections::BTreeMap;

#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct LinearForm {
    pub constant: f64,
    pub coefficients: BTreeMap<usize, f64>,
}

impl LinearForm {
    pub fn variable(index: usize, coefficient: f64) -> Self {
        Self {
            constant: 0.,
            coefficients: BTreeMap::from([(index, coefficient)]),
        }
    }
    pub fn scaled(mut self, scale: f64) -> Self {
        self.constant *= scale;
        for a in self.coefficients.values_mut() {
            *a *= scale;
        }
        self
    }

    pub(crate) fn add_scaled(&mut self, other: &Self, scale: f64) {
        if scale == 0. {
            return;
        }
        self.constant += scale * other.constant;
        for (&i, &a) in &other.coefficients {
            let value = self.coefficients.get(&i).copied().unwrap_or(0.) + scale * a;
            if value == 0. {
                self.coefficients.remove(&i);
            } else {
                self.coefficients.insert(i, value);
            }
        }
    }
    pub fn value(&self, x: &[f64]) -> f64 {
        self.constant
            + self
                .coefficients
                .iter()
                .map(|(&i, &a)| a * x[i])
                .sum::<f64>()
    }

    pub(crate) fn bounds(&self, box_bounds: &[crate::Bounds]) -> crate::Bounds {
        self.coefficients.iter().fold(
            crate::Bounds::new(self.constant, self.constant),
            |b, (&i, &a)| b.add_scaled(a, box_bounds[i]),
        )
    }
}

/// Contiguous sparse affine expression `constant + sum_k coeff_k * x[col_k]`
/// used for direct numerical NLP assembly without expression-tree overhead.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct Affine {
    pub constant: f64,
    pub terms: Vec<(usize, f64)>,
}

impl Affine {
    #[inline]
    pub fn zero() -> Self {
        Self::default()
    }

    #[inline]
    pub fn constant(constant: f64) -> Self {
        Self {
            constant,
            terms: Vec::new(),
        }
    }

    #[inline]
    pub fn var(col: usize, coeff: f64) -> Self {
        if coeff == 0. {
            Self::zero()
        } else {
            Self {
                constant: 0.,
                terms: vec![(col, coeff)],
            }
        }
    }

    #[inline]
    pub fn add_const(&mut self, value: f64) {
        self.constant += value;
    }

    #[inline]
    pub fn add_var(&mut self, col: usize, coeff: f64) {
        if coeff != 0. {
            self.terms.push((col, coeff));
        }
    }

    #[inline]
    pub fn add_scaled(&mut self, other: &Self, scale: f64) {
        if scale == 0. {
            return;
        }
        self.constant += scale * other.constant;
        self.terms.reserve(other.terms.len());
        for &(col, coeff) in &other.terms {
            let v = scale * coeff;
            if v != 0. {
                self.terms.push((col, v));
            }
        }
    }

    #[inline]
    pub fn scaled(mut self, scale: f64) -> Self {
        if scale == 0. {
            self.constant = 0.;
            self.terms.clear();
            return self;
        }
        self.constant *= scale;
        for &mut (_, ref mut c) in &mut self.terms {
            *c *= scale;
        }
        self
    }

    /// Combine a prepared `LinearForm` over symbolic column expressions into one `Affine`.
    pub fn from_linear_form(form: &LinearForm, columns: &[Self]) -> Self {
        let mut out = Self::constant(form.constant);
        out.terms.reserve(form.coefficients.len());
        for (&i, &a) in &form.coefficients {
            out.add_scaled(&columns[i], a);
        }
        out
    }

    /// Sort terms by column index, sum duplicates, and drop exact zeros.
    pub fn compress(&mut self) {
        if self.terms.len() <= 1 {
            if self.terms.first().is_some_and(|&(_, c)| c == 0.) {
                self.terms.clear();
            }
            return;
        }
        self.terms.sort_unstable_by_key(|&(col, _)| col);
        let mut write = 0;
        let mut i = 0;
        while i < self.terms.len() {
            let col = self.terms[i].0;
            let mut sum = self.terms[i].1;
            i += 1;
            while i < self.terms.len() && self.terms[i].0 == col {
                sum += self.terms[i].1;
                i += 1;
            }
            if sum != 0. {
                self.terms[write] = (col, sum);
                write += 1;
            }
        }
        self.terms.truncate(write);
    }

    pub fn into_linear_form(mut self) -> LinearForm {
        self.compress();
        LinearForm {
            constant: self.constant,
            coefficients: self.terms.into_iter().collect(),
        }
    }
}

impl std::ops::Add for Affine {
    type Output = Self;
    fn add(mut self, rhs: Self) -> Self {
        self.add_scaled(&rhs, 1.);
        self
    }
}

impl std::ops::Add<&Self> for Affine {
    type Output = Self;
    fn add(mut self, rhs: &Self) -> Self {
        self.add_scaled(rhs, 1.);
        self
    }
}

impl std::ops::Add<f64> for Affine {
    type Output = Self;
    fn add(mut self, rhs: f64) -> Self {
        self.constant += rhs;
        self
    }
}

impl std::ops::Sub for Affine {
    type Output = Self;
    fn sub(mut self, rhs: Self) -> Self {
        self.add_scaled(&rhs, -1.);
        self
    }
}

impl std::ops::Sub<&Self> for Affine {
    type Output = Self;
    fn sub(mut self, rhs: &Self) -> Self {
        self.add_scaled(rhs, -1.);
        self
    }
}

impl std::ops::Sub<f64> for Affine {
    type Output = Self;
    fn sub(mut self, rhs: f64) -> Self {
        self.constant -= rhs;
        self
    }
}

impl std::ops::Mul<f64> for Affine {
    type Output = Self;
    fn mul(self, rhs: f64) -> Self {
        self.scaled(rhs)
    }
}

impl std::ops::Div<f64> for Affine {
    type Output = Self;
    fn div(self, rhs: f64) -> Self {
        self.scaled(1. / rhs)
    }
}

impl std::ops::Neg for Affine {
    type Output = Self;
    fn neg(self) -> Self {
        self.scaled(-1.)
    }
}
