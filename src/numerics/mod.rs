//! Solver-independent numerical primitives.

pub(crate) mod accuracy;
pub(crate) mod curve;
pub(crate) mod time_grid;

use std::{collections::BTreeMap, marker::PhantomData};

/// `xᵢ` is a discharge in m³/s, a column of `river::DischargeColumns` or a
/// transfer after them.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct Discharge;

/// `xᵢ` is a variable of an optimization model, in the units of the model.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct ModelVariable;

/// Sparse affine expression `c + Σᵢ aᵢ xᵢ`. `X` tells what `xᵢ` is, so that
/// expressions of different kinds cannot be mixed. Whoever builds one chooses `X`
/// to match the indices.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct LinearForm<X = Discharge> {
    pub constant: f64,
    pub coefficients: BTreeMap<usize, f64>,
    over: PhantomData<X>,
}

pub(crate) type VariableForm = LinearForm<ModelVariable>;

impl<X> LinearForm<X> {
    pub fn new(constant: f64, coefficients: BTreeMap<usize, f64>) -> Self {
        Self {
            constant,
            coefficients,
            over: PhantomData,
        }
    }
    pub fn constant(value: f64) -> Self {
        Self::new(value, BTreeMap::new())
    }
    pub fn variable(index: usize, coefficient: f64) -> Self {
        Self::new(0., [(index, coefficient)].into())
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

/// Upper bound on the maximum of a scalar function over `[range.min, range.max]`
/// by best-first interval halving.
///
/// `cell_upper(a, fa, b, fb)` must return a valid upper bound on the function
/// over `[a, b]` given endpoint data `fa = eval(a)` and `fb = eval(b)`.
/// `point(x, fx)` returns an achievable value at `x` (a lower bound on the
/// maximum). Halving stops once the global upper bound is within `tolerance` of
/// the best point value, the top cell is narrower than `x_tolerance`, or
/// `max_halvings` splits have been performed. Both halves are always kept in
/// the heap so the returned value is a valid global upper bound wherever
/// halving stops.
pub(crate) fn interval_upper_bound<T: Copy>(
    range: crate::Bounds,
    tolerance: f64,
    x_tolerance: f64,
    max_halvings: usize,
    mut eval: impl FnMut(f64) -> T,
    mut cell_upper: impl FnMut(f64, T, f64, T) -> f64,
    mut point: impl FnMut(f64, T) -> f64,
) -> f64 {
    #[derive(Clone, Copy)]
    struct Cell<T> {
        upper: f64,
        a: f64,
        fa: T,
        b: f64,
        fb: T,
    }
    impl<T> Ord for Cell<T> {
        fn cmp(&self, other: &Self) -> std::cmp::Ordering {
            self.upper.total_cmp(&other.upper)
        }
    }
    impl<T> PartialOrd for Cell<T> {
        fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
            Some(self.cmp(other))
        }
    }
    impl<T> PartialEq for Cell<T> {
        fn eq(&self, other: &Self) -> bool {
            self.cmp(other).is_eq()
        }
    }
    impl<T> Eq for Cell<T> {}

    let fa = eval(range.min);
    let fb = eval(range.max);
    let initial = cell_upper(range.min, fa, range.max, fb);
    if range.max - range.min <= x_tolerance {
        return initial;
    }
    let mut best = point(range.min, fa).max(point(range.max, fb));
    let mut open = std::collections::BinaryHeap::new();
    open.push(Cell {
        upper: initial,
        a: range.min,
        fa,
        b: range.max,
        fb,
    });
    for _ in 0..max_halvings {
        let Some(&top) = open.peek() else {
            break;
        };
        if top.upper <= best + tolerance || top.b - top.a <= x_tolerance {
            return top.upper;
        }
        let cell = open.pop().unwrap();
        let mid = 0.5 * (cell.a + cell.b);
        let fm = eval(mid);
        best = best.max(point(mid, fm));
        for (a, fa, b, fb) in [(cell.a, cell.fa, mid, fm), (mid, fm, cell.b, cell.fb)] {
            let upper = cell_upper(a, fa, b, fb);
            open.push(Cell {
                upper,
                a,
                fa,
                b,
                fb,
            });
        }
    }
    open.peek().unwrap().upper
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interval_upper_bound_encloses_a_sharp_monotone_deviation() {
        // f(x) = x^(1/4) on [0, 1] deviates most from the chord y = x at
        // x = (1/4)^(4/3), where f(x) - x = 3 * 4^(-4/3).
        let exact = 3. * 4_f64.powf(-4. / 3.);
        let bound = interval_upper_bound(
            crate::Bounds::new(0., 1.),
            1e-6,
            1e-9,
            256,
            |x| x.powf(0.25),
            |a, _fa, _b, fb| fb - a,
            |x, fx| fx - x,
        );
        assert!(bound >= exact, "bound {bound} below exact {exact}");
        assert!(
            bound <= exact + 5e-4,
            "bound {bound} too loose above exact {exact}"
        );

        // When the maximum lies at an endpoint, best-first halving converges
        // exponentially to machine tolerance within 64 splits.
        let endpoint = interval_upper_bound(
            crate::Bounds::new(0., 1.),
            1e-9,
            1e-9,
            64,
            |x| x * x,
            |_a, _fa, _b, fb| fb,
            |_x, fx| fx,
        );
        assert!((1. ..=1. + 1e-8).contains(&endpoint));

        // Zero-width range and zero-halving cap both return valid upper bounds.
        let point = interval_upper_bound(
            crate::Bounds::new(0.5, 0.5),
            1e-9,
            1e-9,
            64,
            |x| -x * x,
            |_a, fa, _b, fb| fa.max(fb),
            |_x, fx| fx,
        );
        assert_eq!(point, -0.25);
        let unsplit = interval_upper_bound(
            crate::Bounds::new(0., 1.),
            1e-9,
            1e-9,
            0,
            |x| x.powf(0.25),
            |a, _fa, _b, fb| fb - a,
            |x, fx| fx - x,
        );
        assert!(unsplit >= exact);
    }
}
