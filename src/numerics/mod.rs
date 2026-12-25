//! Solver-independent numerical primitives.

pub(crate) mod accuracy;
mod affine;
pub(crate) use affine::LinearForm;
pub(crate) mod curve;
pub(crate) mod time_grid;
