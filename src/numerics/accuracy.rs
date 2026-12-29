//! The accuracy of every calculation, from two quantities.
//!
//! **Physical limits.** A schedule may exceed a scaled limit by `PHYSICAL`.
//! Each calculation is ten times as accurate as the one that uses its
//! result, so that its error cannot decide the outcome there:
//!
//! ```text
//!   PHYSICAL   replay accepts or rejects a schedule
//!   EQUATION   dispatch solves the hydraulic equations
//!   LINEAR     linear and quadratic programs supply its steps and plans
//! ```
//!
//! A distance that must exceed the error of one level is the next level up.
//!
//! **Income.** A search is asked for a relative gap. Its approximations are
//! refined until each kind overstates income by at most a `TENTH` of that gap.
//! The amount is divided equally over the places where the kind occurs.

/// Greatest violation of a scaled limit in an accepted schedule.
pub(crate) const PHYSICAL: f64 = 1e-7;
/// Quantities to which replay relates `PHYSICAL` where a limit has no range of
/// its own. They state the accepted errors, a hundredth of a millimetre and a
/// hundredth of a litre per second, and scale no solver.
pub(crate) const HEAD: f64 = 100.;
pub(crate) const FLOW: f64 = 100.;
/// Residual of the nonlinear equations in dispatch, by default.
pub(crate) const EQUATION: f64 = TENTH * PHYSICAL;
/// Residual of linear and quadratic programs.
pub(crate) const LINEAR: f64 = TENTH * EQUATION;
/// Residual of a linear or quadratic program that serves a calculation with
/// accuracy `tolerance`.
pub(crate) fn linear(tolerance: f64) -> f64 {
    TENTH * tolerance
}
/// Income at stake from limits exceeded by `PHYSICAL`, relative to all
/// income. A scarce resource can be worth many times its share.
pub(crate) const INCOME: f64 = 100. * PHYSICAL;

/// Relative rounding error of a sum of several terms. Smaller differences
/// carry no information.
pub(crate) const ROUNDING: f64 = 64. * f64::EPSILON;

/// One tenth: the factor between successive accuracy levels, and the share of
/// a requested gap or predicted gain used in acceptance checks.
pub(crate) const TENTH: f64 = 0.1;

/// Income that one kind of approximation may overstate. It cannot be
/// resolved below the accuracy of the limits.
pub(crate) fn budget(gap: f64, income: f64) -> f64 {
    (TENTH * gap).max(PHYSICAL) * income.abs()
}
