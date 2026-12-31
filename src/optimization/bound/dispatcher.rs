//! Dispatch threads for the search. SCIP and its callbacks own their data, so
//! nonlinear dispatch runs on other threads, which take tasks from one queue.
//!
//! Each solution of the master starts a chain of tasks that find plans near it:
//!
//! ```text
//!   round      decide every state by propagation alone, and value the plan
//!   complete   find the nearest plan that also obeys the laws near a
//!              simulation, and value it                     (completion.rs)
//!   improve    switch states that raise the income of the master, value the
//!              plan and repeat from the better one          (completion.rs)
//! ```
//!
//! Rounding takes the least time and gains the most, and improvement the
//! reverse. The masters grow closer to the physics as cuts are added. So a
//! thread takes the earliest stage first, and in it the latest master, or the
//! plan with the greatest income to improve. A completion gives way if it is
//! the least valuable task that runs and a more valuable one waits.

use super::{
    completion::Completion,
    linearized::Linearization,
    master::{Candidate, CommandColumns},
    program::Program,
};
use crate::{Controls, Error, deadline::Deadline, optimization::start::DiscreteControls};
use std::{
    cmp::Ordering,
    collections::{BTreeMap, BTreeSet, btree_map::Entry},
    sync::{Arc, Condvar, Mutex, MutexGuard},
};

/// Value of a plan's verified schedule in currency.
pub(crate) type Dispatch<'a> = dyn Fn(&Candidate) -> Option<f64> + Sync + 'a;

/// Tunnel and unit laws near the trajectory that follows from controls.
pub(super) type Laws<'a> = dyn Fn(&Controls) -> Option<Linearization> + Sync + 'a;

/// A continuous master and its solution.
pub(super) type Start = Box<(Program, Vec<f64>)>;

/// Work for a dispatch thread.
enum Task {
    /// Take one step from a plan with this income.
    Improve(Box<Completion>, Option<f64>),
    Complete(Start),
    Round(Start),
    /// Value a complete plan of the tree.
    Value(Box<Candidate>),
}

/// The greatest rank is the most valuable.
#[derive(Clone, Copy, PartialEq)]
struct Rank {
    stage: u8,
    /// Income of the plan to improve.
    income: f64,
    /// Number of the master or plan.
    number: usize,
}

impl Eq for Rank {}

impl Ord for Rank {
    fn cmp(&self, other: &Self) -> Ordering {
        (self.stage.cmp(&other.stage))
            .then(self.income.total_cmp(&other.income))
            .then(self.number.cmp(&other.number))
    }
}

impl PartialOrd for Rank {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Task {
    fn rank(&self, number: usize) -> Rank {
        let least = f64::NEG_INFINITY;
        let (stage, income) = match self {
            Task::Improve(_, income) => (0, income.unwrap_or(least)),
            Task::Complete(_) => (1, least),
            Task::Round(_) => (2, least),
            Task::Value(_) => (3, least),
        };
        Rank {
            stage,
            income,
            number,
        }
    }
}

struct Queue {
    waiting: BTreeMap<Rank, Task>,
    running: BTreeSet<Rank>,
    /// Masters and plans received.
    received: usize,
    closed: bool,
    /// Greatest income of a verified schedule, in units of the objective.
    best: f64,
    /// Income of each plan once its dispatch has found a schedule.
    dispatched: BTreeMap<DiscreteControls, Option<f64>>,
}

struct Work {
    queue: Mutex<Queue>,
    changed: Condvar,
}

impl Work {
    fn new(best: f64) -> Self {
        let queue = Queue {
            waiting: BTreeMap::new(),
            running: BTreeSet::new(),
            received: 0,
            closed: false,
            best,
            dispatched: BTreeMap::new(),
        };
        Self {
            queue: Mutex::new(queue),
            changed: Condvar::new(),
        }
    }

    fn lock(&self) -> MutexGuard<'_, Queue> {
        self.queue.lock().unwrap()
    }

    /// Wait for the most valuable task. `None` once the queue is closed.
    fn take(&self) -> Option<(Rank, Task)> {
        let idle = |queue: &mut Queue| !queue.closed && queue.waiting.is_empty();
        let mut queue = self.changed.wait_while(self.lock(), idle).unwrap();
        if queue.closed {
            return None;
        }
        let (rank, task) = queue.waiting.pop_last()?;
        queue.running.insert(rank);
        Some((rank, task))
    }

    /// End a task, and let the one that follows from it wait.
    fn end(&self, rank: Rank, next: Option<Task>) {
        let mut queue = self.lock();
        queue.running.remove(&rank);
        if let Some(task) = next {
            queue.waiting.insert(task.rank(rank.number), task);
        }
        self.changed.notify_all();
    }

    /// Whether a running task should give way to one that waits.
    fn outranked(&self, rank: Rank) -> bool {
        let queue = self.lock();
        let better = queue.waiting.last_key_value().is_some_and(|w| *w.0 > rank);
        queue.closed || better && queue.running.first() == Some(&rank)
    }

    fn close(&self) {
        self.lock().closed = true;
        self.changed.notify_all();
    }
}

/// Closes the queue if its thread panics, so that no one waits for its answer.
struct Worker(Arc<Work>);

impl Drop for Worker {
    fn drop(&mut self) {
        if std::thread::panicking() {
            self.0.close();
        }
    }
}

/// What a dispatch thread needs besides its tasks.
#[derive(Clone)]
struct Planner<'a> {
    dispatch: &'a Dispatch<'a>,
    laws: &'a Laws<'a>,
    columns: CommandColumns,
    deadline: Deadline,
    scale: f64,
}

impl Planner<'_> {
    /// Income of a plan in units of the objective, dispatched if it is new.
    fn value(&self, work: &Work, candidate: &Candidate) -> Option<f64> {
        match work.lock().dispatched.entry(candidate.plan.clone()) {
            Entry::Occupied(known) => return *known.get(),
            Entry::Vacant(new) => new.insert(None),
        };
        let income = (self.dispatch)(candidate)? / self.scale;
        let mut queue = work.lock();
        queue.best = queue.best.max(income);
        queue
            .dispatched
            .insert(candidate.plan.clone(), Some(income));
        Some(income)
    }

    /// Carry out a task and return the one that follows.
    fn run(&self, work: &Work, rank: Rank, task: Task) -> Option<Task> {
        let (columns, deadline) = (&self.columns, self.deadline);
        deadline.check().ok()?;
        let abandon = || work.outranked(rank) || deadline.check().is_err();
        match task {
            Task::Value(candidate) => {
                self.value(work, &candidate);
                None
            }
            Task::Round(mut start) => {
                let (program, point) = &mut *start;
                // Many points are near the same plan, so ask for another one.
                for plan in work.lock().dispatched.keys() {
                    program.exclude(columns.another_plan(plan));
                }
                if let Some(plan) = Completion::quick_candidate(program, point, columns) {
                    self.value(work, &plan);
                }
                Some(Task::Complete(start))
            }
            Task::Complete(start) => {
                let near = |laws| {
                    let (program, point) = (*start).clone();
                    Completion::near(program, point, columns, laws, deadline, abandon)
                };
                // The laws hold near one trajectory. Plans that contradict them
                // can be far from it.
                let plan = near(self.laws).or_else(|| near(&|_| None))?;
                let income = self.value(work, &plan.candidate(plan.plan(), columns));
                Some(Task::Improve(Box::new(plan), income))
            }
            Task::Improve(mut plan, income) => {
                let value =
                    |plan: &Completion, x: &[f64]| self.value(work, &plan.candidate(x, columns));
                let late = || deadline.check().is_err();
                let income = plan.improve(income, value, deadline, late)?;
                Some(Task::Improve(plan, income))
            }
        }
    }
}

/// Nonlinear dispatch of several plans at once, each on its own thread.
/// Bounding and tree search submit work and continue; values arrive when they
/// are ready.
pub(super) struct Dispatcher {
    work: Arc<Work>,
    threads: usize,
    /// Currency per unit of the master's objective.
    pub scale: f64,
    /// Best dispatched value in units of the master's objective.
    pub best: f64,
}

impl Dispatcher {
    /// Dispatch until the returned handle is dropped, on every processor but
    /// the one that searches. A schedule already known sets the first value
    /// to exceed.
    pub fn start<'scope, 'env>(
        scope: &'scope std::thread::Scope<'scope, 'env>,
        dispatch: &'env Dispatch<'env>,
        laws: &'env Laws<'env>,
        columns: CommandColumns,
        deadline: Deadline,
        known: Option<f64>,
        scale: f64,
    ) -> Self {
        let processors = std::thread::available_parallelism().map_or(1, |n| n.get());
        let threads = processors.saturating_sub(1).max(1);
        let best = known.map_or(f64::NEG_INFINITY, |v| v / scale);
        let work = Arc::new(Work::new(best));
        let planner = Planner {
            dispatch,
            laws,
            columns,
            deadline,
            scale,
        };
        for _ in 0..threads {
            let (worker, planner) = (Worker(Arc::clone(&work)), planner.clone());
            scope.spawn(move || {
                let work = &*worker.0;
                while let Some((rank, task)) = work.take() {
                    let next = planner.run(work, rank, task);
                    work.end(rank, next);
                }
            });
        }
        Self {
            work,
            threads,
            scale,
            best,
        }
    }

    /// No plan is valued, and the search ends when its bound reaches `best`.
    pub fn without_dispatch(best: f64) -> Self {
        Self {
            work: Arc::new(Work::new(best)),
            threads: 0,
            scale: 1.,
            best,
        }
    }

    /// Queue a plan to be valued.
    pub fn submit(&mut self, candidate: Candidate) {
        self.send(Task::Value(Box::new(candidate)));
    }

    /// Queue a point of the master, near which to find plans.
    pub fn complete(&mut self, start: Start) {
        self.send(Task::Round(start));
    }

    /// Whether a thread has nothing to do.
    pub fn idle(&self) -> bool {
        let queue = self.work.lock();
        queue.waiting.is_empty() && queue.running.len() < self.threads
    }

    fn send(&self, task: Task) {
        if self.threads == 0 {
            return;
        }
        let mut queue = self.work.lock();
        queue.received += 1;
        let rank = task.rank(queue.received);
        queue.waiting.insert(rank, task);
        self.work.changed.notify_all();
    }

    /// Take note of the schedules found.
    pub fn collect(&mut self) {
        self.best = self.best.max(self.work.lock().best);
    }

    /// Whether a plan gave a verified schedule.
    pub fn found(&self) -> bool {
        self.best.is_finite()
    }

    /// Wait for all work.
    pub fn finish(&mut self) -> Result<(), Error> {
        let busy = |q: &mut Queue| !(q.closed || q.waiting.is_empty() && q.running.is_empty());
        let queue = self.work.changed.wait_while(self.work.lock(), busy);
        if queue.unwrap().closed {
            return Err(Error::Solver("a dispatch thread ended".into()));
        }
        self.collect();
        Ok(())
    }
}

impl Drop for Dispatcher {
    fn drop(&mut self) {
        self.work.close();
    }
}
