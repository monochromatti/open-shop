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
    Error::Solver(error.to_string())
}

/// Solve one program.
pub(crate) fn solve(problem: &Problem, settings: Settings) -> Result<Solution, Error> {
    solve_similar(&mut None, problem, settings)
}

/// Solve a program with the elimination order of the previous one if their
/// nonzeros are in the same places.
pub(crate) fn solve_similar(
    previous: &mut Option<Solver>,
    problem: &Problem,
    settings: Settings,
) -> Result<Solution, Error> {
    solve_similar_from(previous, problem, settings, None)
}

/// Like [`solve_similar`], optionally starting from a primal/dual `guess`.
pub(crate) fn solve_similar_from(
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
            let solution = solve_similar(&mut solver, &problem, settings()).unwrap();
            assert_eq!(solution.status, Status::Solved);
            let x = 1. / (1. + a * a);
            assert!((solution.x[0] - x).abs() < 1e-7);
            assert!((solution.x[1] - a * x).abs() < 1e-7);
        }
    }

    #[test]
    fn warm_starting_from_a_nearby_solution_reaches_the_same_optimum() {
        let mut solver = None;
        let first = Problem::new(CscMatrix::from_rows(&[[2., 0.], [0., 2.]]), vec![-2., -4.])
            .inequalities(CscMatrix::from_rows(&[[1., 1.]]), vec![-10.], vec![2.5])
            .bounds(vec![0., 0.], vec![10., 10.]);
        let cold = solve_similar_from(&mut solver, &first, settings(), None).unwrap();
        assert_eq!(cold.status, Status::Solved);

        // Add a second inequality and warm-start by padding the dual vectors.
        let second = Problem::new(CscMatrix::from_rows(&[[2., 0.], [0., 2.]]), vec![-2., -4.])
            .inequalities(
                CscMatrix::from_rows(&[[1., 1.], [1., 0.]]),
                vec![-10., -10.],
                vec![2.5, 1.0],
            )
            .bounds(vec![0., 0.], vec![10., 10.]);
        let mut guess = cold;
        guess.z_lower.push(0.);
        guess.z_upper.push(0.);
        let warm = solve_similar_from(&mut solver, &second, settings(), Some(&guess)).unwrap();
        assert_eq!(warm.status, Status::Solved);
        assert!((warm.x[0] - 0.75).abs() < 1e-6);
        assert!((warm.x[1] - 1.75).abs() < 1e-6);
    }
}
