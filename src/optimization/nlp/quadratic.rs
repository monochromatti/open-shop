//! Convex quadratic programs, solved by the proximal interior-point method of
//! the `piqp` crate. This module sets the accuracy and reuses solvers.
//! The crate documents the program and the signs of the multipliers.

use crate::Error;
use crate::numerics::accuracy::{EQUATION, LINEAR};
use piqp::{CscMatrix, Problem, Settings, Solution, Solver};

/// Error at which multipliers count as a proof that no point exists, unless a
/// caller asks for a stricter one.
pub(crate) const QUICK_PROOF: f64 = 1e-4;

pub(crate) fn settings() -> Settings {
    Settings {
        eps_abs: EQUATION,
        eps_rel: LINEAR,
        eps_gap_abs: EQUATION,
        eps_gap_rel: LINEAR,
        eps_primal_infeasible: QUICK_PROOF,
        ..Settings::default()
    }
}

/// Assemble a matrix from the `(row, value)` entries of each column. Entries
/// at the same place are added.
pub(crate) fn matrix(nrows: usize, columns: &[Vec<(usize, f64)>]) -> Result<CscMatrix, Error> {
    let entries = columns
        .iter()
        .enumerate()
        .flat_map(|(j, column)| column.iter().map(move |&(i, v)| (i, j, v)));
    CscMatrix::from_triplets(nrows, columns.len(), entries).map_err(failure)
}

pub(crate) fn failure(error: piqp::Error) -> Error {
    match error {
        piqp::Error::TimeLimit => Error::TimeLimit,
        other => Error::Solver(other.to_string()),
    }
}

/// Solve one program.
pub(crate) fn solve(problem: &Problem, settings: Settings) -> Result<Solution, Error> {
    solve_similar(&mut None, problem, settings, None)
}

/// Solve a program with the elimination order of the previous one if their
/// nonzeros are in the same places, optionally starting from a primal/dual `guess`.
pub(crate) fn solve_similar(
    previous: &mut Option<Solver>,
    problem: &Problem,
    settings: Settings,
    guess: Option<&Solution>,
) -> Result<Solution, Error> {
    let reused = previous.take().and_then(|mut solver| {
        solver.set_settings(settings).ok()?;
        solver.update(problem).ok()?;
        Some(solver)
    });
    let solver = match reused {
        Some(solver) => solver,
        None => Solver::new(problem, settings).map_err(failure)?,
    };
    let solver = previous.insert(solver);
    match guess {
        Some(guess) => solver.solve_from(guess).cloned().map_err(failure),
        None => Ok(solver.solve().clone()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use piqp::Status;

    #[test]
    fn programs_with_vanishing_and_returning_derivatives_can_share_a_solver() {
        // Project the origin onto x + a*y = 1. The y coefficient
        // disappears at a = 0, then returns with opposite sign.
        let mut solver = None;
        for a in [2., 0., -1.] {
            let problem = Problem::new(CscMatrix::from_rows(&[[1., 0.], [0., 1.]]), vec![0.; 2])
                .equalities(CscMatrix::from_rows(&[[1., a]]), vec![1.])
                .bounds(vec![-10.; 2], vec![10.; 2]);
            let solution = solve_similar(&mut solver, &problem, settings(), None).unwrap();
            assert_eq!(solution.status, Status::Solved);
            let x = 1. / (1. + a * a);
            assert!((solution.x[0] - x).abs() < 1e-7);
            assert!((solution.x[1] - a * x).abs() < 1e-7);
        }
    }

    #[test]
    fn warm_starting_after_adding_a_binding_inequality_finds_the_new_optimum() {
        let mut solver = None;
        // Minimize (x0 - 1)^2 + (x1 - 2)^2 subject to x0 + x1 <= 2.2:
        // optimum is (0.6, 1.6).
        let first = Problem::new(CscMatrix::from_rows(&[[2., 0.], [0., 2.]]), vec![-2., -4.])
            .inequalities(CscMatrix::from_rows(&[[1., 1.]]), vec![-10.], vec![2.2])
            .bounds(vec![0., 0.], vec![10., 10.]);
        let cold = solve_similar(&mut solver, &first, settings(), None).unwrap();
        assert_eq!(cold.status, Status::Solved);

        // Add a binding inequality x0 <= 0.5 violated by (0.6, 1.6) and
        // warm-start by zero-padding the new row's duals; optimum moves to (0.5, 1.7).
        let second = Problem::new(CscMatrix::from_rows(&[[2., 0.], [0., 2.]]), vec![-2., -4.])
            .inequalities(
                CscMatrix::from_rows(&[[1., 1.], [1., 0.]]),
                vec![-10., -10.],
                vec![2.2, 0.5],
            )
            .bounds(vec![0., 0.], vec![10., 10.]);
        let mut guess = cold;
        guess.z_lower.push(0.);
        guess.z_upper.push(0.);
        let warm = solve_similar(&mut solver, &second, settings(), Some(&guess)).unwrap();
        assert_eq!(warm.status, Status::Solved);
        assert!((warm.x[0] - 0.5).abs() < 1e-6, "x0={}", warm.x[0]);
        assert!((warm.x[1] - 1.7).abs() < 1e-6, "x1={}", warm.x[1]);
    }

    #[test]
    fn expired_deadline_during_setup_returns_time_limit() {
        let problem = Problem::new(CscMatrix::from_rows(&[[1., 0.], [0., 1.]]), vec![0.; 2])
            .bounds(vec![-1.; 2], vec![1.; 2]);
        let expired = Settings {
            deadline: Some(std::time::Instant::now() - std::time::Duration::from_secs(1)),
            ..settings()
        };
        assert!(matches!(solve(&problem, expired), Err(Error::TimeLimit)));
    }
}
