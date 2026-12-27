//! Solver-independent numerical primitives.

pub(crate) mod accuracy;
pub(crate) mod curve;
pub(crate) mod time_grid;

/// Sparse affine expression `c + Σᵢ aᵢ xᵢ` in physical rates or numerical variables.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct LinearForm {
    pub constant: f64,
    pub coefficients: std::collections::BTreeMap<usize, f64>,
}

impl LinearForm {
    pub fn variable(index: usize, coefficient: f64) -> Self {
        Self {
            constant: 0.,
            coefficients: std::collections::BTreeMap::from([(index, coefficient)]),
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
