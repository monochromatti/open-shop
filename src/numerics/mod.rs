//! Solver-independent numerical primitives.

mod affine;
pub(crate) use affine::LinearForm;
pub(crate) mod curve;
pub(crate) mod time_grid;
