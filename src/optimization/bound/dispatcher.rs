//! Dispatch threads for the search. SCIP and its callbacks own their data, so
//! nonlinear dispatch runs on other threads, one plan on each.
//!
//! The solutions of the master lead to plans in three ways, in this order:
//!
//! ```text
//!   round      decide every state by propagation alone
//!   station    hold the units of all other stations as in the best schedule,
//!              solve the master and round the units left free
//!   complete   find the nearest plan that also obeys the laws near a
//!              simulation                                   (completion.rs)
//! ```
//!
//! Rounding takes the least time. If many units run at a fraction, rounding all
//! of them gives a poor plan, so in a search from a schedule the stations take
//! turns until each has tried the best one. Completion takes the longest, but
//! finds plans where rounding meets a contradiction. The masters grow closer to
//! the physics as cuts are added, so the latest comes first, and only the latest
//! is completed. A complete plan that the search has reached goes before all of
//! these. One worker is reserved for complete plans from the search, so a
//! long heuristic completion cannot prevent such a plan from being dispatched.

use super::{
    completion,
    income::CaseIncome,
    linearized::Linearization,
    master::{Candidate, CommandColumns},
    program::Program,
};
use crate::{
    Controls, Error, deadline::Deadline, numerics::accuracy::GAP_SHARE,
    optimization::start::DiscreteControls,
};
use std::{
    collections::BTreeSet,
    sync::{Arc, Condvar, Mutex, MutexGuard},
};

/// Greatest incomes of verified schedules. `None` without one.
#[derive(Clone, Copy, Default)]
pub(crate) struct Value {
    /// On the steps of each schedule, which can be finer than those of the case,
    /// in currency.
    pub income: Option<f64>,
    pub on_case: Option<CaseIncome>,
}

impl Value {
    /// The income that better schedules exceed. It is the one that the bound
    /// concerns, if there is one, as a higher one makes the bound looser.
    pub fn to_exceed(self) -> Option<f64> {
        self.on_case.map(CaseIncome::income).or(self.income)
    }

    pub fn max(self, other: Self) -> Self {
        fn greatest<T: PartialOrd>(a: T, b: T) -> T {
            if a < b { b } else { a }
        }
        Self {
            income: greatest(self.income, other.income),
            on_case: greatest(self.on_case, other.on_case),
        }
    }
}

/// Value of a plan.
pub(crate) type Dispatch<'a> = dyn Fn(&Candidate) -> Value + Sync + 'a;

/// Tunnel and unit laws near the trajectory that follows from controls.
pub(super) type Laws<'a> = dyn Fn(&Controls) -> Option<Linearization> + Sync + 'a;

/// A continuous master and its solution.
pub(super) struct Start {
    pub program: Program,
    pub point: Vec<f64>,
}

/// Relative accuracy of the master in a station's turn, which decides whether
/// its plan is worth dispatching.
const TURN: f64 = GAP_SHARE * GAP_SHARE * GAP_SHARE;

/// Work for a dispatch thread.
enum Task {
    /// Value a complete plan of the search.
    Value(Candidate),
    Round(Start),
    /// Improve the units of one station and hold the others as in a plan.
    Station {
        program: Arc<Program>,
        plan: Arc<DiscreteControls>,
        station: usize,
    },
    Complete(Start),
}

/// The turns of the stations to improve the best schedule.
#[derive(Default)]
struct Turns {
    /// The master with the cuts so far, in a search from a schedule.
    program: Option<Arc<Program>>,
    /// The plan of the best schedule.
    plan: Option<Arc<DiscreteControls>>,
    stations: usize,
    /// The station whose turn is next, and how many turns are left until every
    /// station has tried the best schedule.
    next: usize,
    left: usize,
}

impl Turns {
    fn take(&mut self) -> Option<Task> {
        let (program, plan) = (self.program.as_ref()?, self.plan.as_ref()?);
        self.left = self.left.checked_sub(1)?;
        let station = self.next;
        self.next = (station + 1) % self.stations;
        Some(Task::Station {
            program: Arc::clone(program),
            plan: Arc::clone(plan),
            station,
        })
    }
}

#[derive(Default)]
struct Queue {
    values: Vec<Candidate>,
    rounds: Vec<Start>,
    turns: Turns,
    /// The latest start that has been rounded.
    complete: Option<Start>,
    /// Threads at work on anything but a station.
    busy: usize,
    closed: bool,
    best: Value,
    /// The same plan can appear in several parts of the tree.
    dispatched: BTreeSet<DiscreteControls>,
}

impl Queue {
    fn next(&mut self, exact_only: bool) -> Option<Task> {
        let value = self.values.pop().map(Task::Value);
        if exact_only {
            return value;
        }
        value
            .or_else(|| self.rounds.pop().map(Task::Round))
            .or_else(|| self.turns.take())
            .or_else(|| self.complete.take().map(Task::Complete))
    }

    /// Plans of the search and starts that wait or are at work.
    fn pending(&self) -> usize {
        self.values.len() + self.rounds.len() + usize::from(self.complete.is_some()) + self.busy
    }
}

struct Work {
    queue: Mutex<Queue>,
    changed: Condvar,
}

impl Work {
    /// Change the queue and wake every thread that waits for a change.
    fn update(&self, change: impl FnOnce(&mut Queue)) {
        change(&mut self.lock());
        self.changed.notify_all();
    }

    fn lock(&self) -> MutexGuard<'_, Queue> {
        self.queue.lock().unwrap()
    }

    /// Wait for the next task. `None` once the queue is closed.
    fn take(&self, exact_only: bool) -> Option<Task> {
        let mut queue = self.lock();
        while !queue.closed {
            if let Some(task) = queue.next(exact_only) {
                queue.busy += usize::from(!matches!(task, Task::Station { .. }));
                return Some(task);
            }
            queue = self.changed.wait(queue).unwrap();
        }
        None
    }
}

/// Closes the queue if its thread panics, so that no one waits for its answer.
struct Worker(Arc<Work>);

impl Drop for Worker {
    fn drop(&mut self) {
        if std::thread::panicking() {
            self.0.update(|queue| queue.closed = true);
        }
    }
}

/// What a dispatch thread needs besides its tasks.
#[derive(Clone)]
struct Planner<'a> {
    dispatch: &'a Dispatch<'a>,
    laws: &'a Laws<'a>,
    columns: CommandColumns,
    /// Units that are decided together.
    stations: Vec<Vec<usize>>,
    deadline: Deadline,
    /// Currency per unit of the master's objective.
    scale: f64,
}

impl Planner<'_> {
    /// Dispatch a plan that is new.
    fn value(&self, work: &Work, candidate: &Candidate) {
        let mut queue = work.lock();
        if queue.closed || !queue.dispatched.insert(candidate.plan.clone()) {
            return;
        }
        drop(queue);
        let value = (self.dispatch)(candidate);
        work.update(|queue| {
            if value.income > queue.best.income {
                queue.turns.plan = Some(Arc::new(candidate.plan.clone()));
                queue.turns.left = queue.turns.stations;
            }
            queue.best = queue.best.max(value);
        });
    }

    /// Find the plan of a task. A start is rounded first, then waits to be
    /// completed.
    fn plan(&self, work: &Work, task: Task) -> Option<Candidate> {
        let (columns, deadline) = (&self.columns, self.deadline);
        deadline.check().ok()?;
        match task {
            Task::Value(candidate) => Some(candidate),
            Task::Round(mut start) => {
                // Many points are near the same plan, so ask for another one.
                for plan in &work.lock().dispatched {
                    start.program.exclude(columns.another_plan(plan));
                }
                let plan = completion::rounded(&start.program, &start.point, columns);
                work.lock().complete = Some(start);
                plan
            }
            Task::Station {
                program,
                plan,
                station,
            } => {
                let units = &self.stations[station];
                let mut program = Program::clone(&program);
                program.refine(TURN);
                if !program.hold(&columns.held(&plan, units)) || columns.settled(&program, units) {
                    return None;
                }
                let point = program.optimum(deadline)?.point;
                let income = program.value(&point) * self.scale;
                let better = Some(income) > work.lock().best.income;
                better
                    .then(|| completion::rounded(&program, &point, columns))
                    .flatten()
            }
            Task::Complete(start) => {
                let abandon = || work.lock().closed || deadline.check().is_err();
                let near = |laws: &Laws<'_>| {
                    let (program, point) = (&start.program, start.point.clone());
                    completion::nearest(program, point, columns, laws, deadline, abandon)
                };
                // The laws hold near one trajectory. Plans that contradict them
                // can be far from it.
                near(self.laws).or_else(|| near(&|_| None))
            }
        }
    }
}

/// Nonlinear dispatch of several plans at once, each on its own thread.
/// Bounding and tree search submit plans and continue; values arrive when they
/// are ready.
pub(super) struct Dispatcher {
    work: Arc<Work>,
    heuristic_threads: usize,
}

impl Dispatcher {
    /// Dispatch until the returned handle is dropped. Leave a processor for
    /// the search, but always keep one exact worker and one general worker,
    /// even if they have to share a processor. A schedule already known sets
    /// the first value to exceed, and its plan takes the first turns.
    pub fn start<'scope, 'env>(
        scope: &'scope std::thread::Scope<'scope, 'env>,
        dispatch: &'env Dispatch<'env>,
        laws: &'env Laws<'env>,
        columns: CommandColumns,
        deadline: Deadline,
        known: Option<(Value, DiscreteControls)>,
        scale: f64,
    ) -> Self {
        let processors = std::thread::available_parallelism().map_or(1, |n| n.get());
        let heuristic_threads = processors.saturating_sub(2).max(1);
        let (found, plan) = known.unzip();
        let stations = columns.stations();
        let queue = Queue {
            best: found.unwrap_or_default(),
            turns: Turns {
                plan: plan.map(Arc::new),
                stations: stations.len(),
                ..Default::default()
            },
            ..Default::default()
        };
        let work = Arc::new(Work {
            queue: Mutex::new(queue),
            changed: Condvar::new(),
        });
        let planner = Planner {
            dispatch,
            laws,
            columns,
            stations,
            deadline,
            scale,
        };
        for exact_only in std::iter::once(true).chain(std::iter::repeat_n(false, heuristic_threads))
        {
            let (worker, planner) = (Worker(Arc::clone(&work)), planner.clone());
            scope.spawn(move || {
                let work = &*worker.0;
                while let Some(task) = work.take(exact_only) {
                    let station = matches!(task, Task::Station { .. });
                    if let Some(plan) = planner.plan(work, task) {
                        planner.value(work, &plan);
                    }
                    work.update(|queue| queue.busy -= usize::from(!station));
                }
            });
        }
        Self {
            work,
            heuristic_threads,
        }
    }

    /// Queue a plan to be valued.
    pub fn submit(&self, candidate: Candidate) {
        self.work.update(|queue| queue.values.push(candidate));
    }

    /// Queue a point of the master, near which to find plans.
    pub fn plan_near(&self, start: Start) {
        self.work.update(|queue| queue.rounds.push(start));
    }

    /// Let every station try the best schedule with the cuts of `program`.
    pub fn renew(&self, program: &Program) {
        let program = Arc::new(program.clone());
        self.work.update(|Queue { turns, .. }| {
            (turns.program, turns.left) = (Some(program), turns.stations);
        });
    }

    /// Whether a general worker has room for another heuristic plan.
    pub fn idle(&self) -> bool {
        self.work.lock().pending() < self.heuristic_threads
    }

    /// Greatest incomes so far.
    pub fn found(&self) -> Value {
        self.work.lock().best
    }

    /// Wait for all work but the turns of stations, or until the incomes are
    /// `enough`.
    pub fn finish(&self, enough: impl Fn(Value) -> bool) -> Result<(), Error> {
        let busy = |q: &mut Queue| !q.closed && q.pending() > 0 && !enough(q.best);
        let queue = self.work.changed.wait_while(self.work.lock(), busy);
        if queue.unwrap().closed {
            return Err(Error::Solver("a dispatch thread ended".into()));
        }
        Ok(())
    }
}

impl Drop for Dispatcher {
    fn drop(&mut self) {
        self.work.update(|queue| queue.closed = true);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use oximo::prelude::*;

    #[test]
    fn exact_work_can_start_while_heuristic_completions_are_pending() {
        let model = Model::new("dispatch-queue");
        variable!(model, on, Bin);
        objective!(model, Max, on);
        let completion = || Start {
            program: Program::new(&model, &[], 1e-6).unwrap(),
            point: vec![0.5],
        };
        let work = Work {
            queue: Mutex::new(Queue {
                complete: Some(completion()),
                ..Queue::default()
            }),
            changed: Condvar::new(),
        };
        // The only general worker has taken a long completion. The next one
        // can wait without the reserved worker taking it.
        assert!(matches!(work.take(false), Some(Task::Complete(_))));
        let plan = DiscreteControls {
            unit_on: vec![vec![true]],
            gate_position: vec![],
            river_on: vec![],
        };
        work.update(|queue| {
            queue.complete = Some(completion());
            assert!(queue.next(true).is_none());
            queue.values.push(Candidate {
                plan: plan.clone(),
                controls: None,
            });
        });
        match work.take(true) {
            Some(Task::Value(candidate)) => assert_eq!(candidate.plan, plan),
            _ => panic!("reserved worker did not take the exact plan"),
        }
        assert!(work.lock().complete.is_some());
    }
}
