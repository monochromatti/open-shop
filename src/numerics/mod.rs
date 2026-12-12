//! Solver-independent numerical primitives.

mod affine;
pub(crate) use affine::{Affine, LinearForm};
pub(crate) mod curve;
pub(crate) mod time_grid;
