//! Algebraic optimization formulations and the nonlinear solver interface.

pub(crate) mod bound;
pub(crate) mod commitment;
pub(crate) mod constitutive;
pub(crate) mod dispatch;
pub(crate) mod master;
pub(crate) mod nlp;
pub(crate) mod start;

/// A variable, or a multiple of one.
type Var<'m> = oximo::prelude::Expr<'m, oximo::prelude::Affine>;

/// Views into a batch of variables, with one contiguous interval range per object.
fn rows<T: Copy>(lengths: &[usize], mut element: impl FnMut(usize) -> T) -> Vec<Vec<T>> {
    let mut first = 0;
    lengths
        .iter()
        .map(|&n| {
            let row = (first..first + n).map(&mut element).collect();
            first += n;
            row
        })
        .collect()
}
