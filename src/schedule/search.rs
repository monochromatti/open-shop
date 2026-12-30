//! A search for the best schedule, with the choices that a caller may leave
//! out.

use super::{
    continuation::Start,
    outcome::{SearchEvent, Solution, SolveError},
};
use crate::{Error, PreparedProblem, SolveOptions};

/// A search that has not begun. [`Problem::search`](crate::Problem::search)
/// makes one and [`run`](Self::run) carries it out.
#[must_use = "a search does nothing until `run`"]
pub struct SearchBuilder<'p> {
    problem: &'p PreparedProblem<'p>,
    options: &'p SolveOptions,
    start: Option<Result<Start, Error>>,
    observer: Option<Observer<'p>>,
}

pub(super) type Observer<'p> = Box<dyn FnMut(&SearchEvent) + Send + 'p>;

impl<'p> SearchBuilder<'p> {
    pub(super) fn new(problem: &'p PreparedProblem<'p>, options: &'p SolveOptions) -> Self {
        Self {
            problem,
            options,
            start: None,
            observer: None,
        }
    }

    /// Begin from the decisions of a schedule of this case, from [`Controls`],
    /// or from a [`Start`] that was moved from another case.
    ///
    /// They are adapted to the unit states and gate positions that the case
    /// allows, reconstructed with its inputs, and repaired by dispatch if they
    /// break limits. Every decision remains free where the case permits, and a
    /// better schedule replaces them. A start of other objects or times than
    /// the case is an input error of [`run`](Self::run).
    ///
    /// [`Controls`]: crate::Controls
    pub fn start<S>(mut self, start: S) -> Self
    where
        S: TryInto<Start>,
        S::Error: Into<Error>,
    {
        self.start = Some(start.try_into().map_err(Into::into));
        self
    }

    /// Hear of each step as it finishes, whether or not the search succeeds.
    /// The search waits for `observer`, which runs on one of its threads.
    pub fn observe(mut self, observer: impl FnMut(&SearchEvent) + Send + 'p) -> Self {
        self.observer = Some(Box::new(observer));
        self
    }

    /// Carry out the search.
    ///
    /// It ends at the time limit, or when the gap to an upper bound is small
    /// enough. The bound holds for the time steps of the case, and the gap
    /// compares it with the schedule's controls on the same steps. The schedule
    /// itself can need finer ones. See
    /// [`ObjectiveBound::value_on_case_steps`](crate::ObjectiveBound::value_on_case_steps).
    /// A schedule outside the requested gap is returned too, so check `bound`.
    pub fn run(self) -> Result<Solution, SolveError> {
        let start = self.start.transpose()?;
        if let Some(start) = &start {
            start.controls.validate_shape(self.problem)?;
        }
        let start = start.as_ref().map(Start::parts);
        self.problem.solve_case(start, self.options, self.observer)
    }
}
