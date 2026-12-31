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
//! plan with the greatest income to improve. A complete plan that the search
//! has reached goes before all of these. The last task in this order that runs
//! gives way to an earlier one. An improvement then waits again, while a later
//! master takes the place of a completion.

use super::{
    completion::Completion,
    linearized::Linearization,
    master::{Candidate, CommandColumns},
    program::Program,
};
use crate::{Controls, Error, deadline::Deadline, optimization::start::DiscreteControls};
use std::{
    cell::Cell,
    collections::{BTreeMap, BTreeSet},
    sync::{Arc, Condvar, Mutex, MutexGuard},
};

/// Value of a plan's verified schedule in currency.
pub(crate) type Dispatch<'a> = dyn Fn(&Candidate) -> Option<f64> + Sync + 'a;

/// Tunnel and unit laws near the trajectory that follows from controls.
pub(super) type Laws<'a> = dyn Fn(&Controls) -> Option<Linearization> + Sync + 'a;

/// A continuous master and its solution.
pub(super) struct Start {
    pub program: Program,
    pub point: Vec<f64>,
}

/// Work for a dispatch thread.
enum Task {
    /// Take one step from a plan.
    Improve(Box<Completion>),
    Complete(Box<Start>),
    Round(Box<Start>),
    /// Value a complete plan of the search.
    Value(Box<Candidate>),
}

/// The kinds of tasks, the most valuable last.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Stage {
    Improve,
    Complete,
    Round,
    Value,
}

/// Stage and number of the master or plan. The greatest turn comes first.
type Turn = (Stage, usize);

/// What dispatch has made of a plan.
#[derive(Clone, Copy)]
enum Value {
    Running,
    /// Income in units of the objective, or `None` without a schedule.
    Known(Option<f64>),
}

struct Queue {
    waiting: BTreeMap<Turn, Task>,
    /// Plans to improve when nothing else waits, the best one last, with the
    /// numbers of their masters.
    improving: Vec<(usize, Box<Completion>)>,
    running: BTreeSet<Turn>,
    /// Masters and plans received.
    received: usize,
    closed: bool,
    /// Greatest income of a verified schedule, in units of the objective.
    best: f64,
    dispatched: BTreeMap<DiscreteControls, Value>,
}

impl Queue {
    fn add(&mut self, number: usize, task: Task, threads: usize) {
        let stage = match &task {
            Task::Complete(_) => Stage::Complete,
            Task::Round(_) => Stage::Round,
            Task::Value(_) => Stage::Value,
            Task::Improve(_) => Stage::Improve,
        };
        let Task::Improve(plan) = task else {
            self.waiting.insert((stage, number), task);
            return;
        };
        self.improving.push((number, plan));
        let income = |plan: &Completion| plan.income.unwrap_or(f64::NEG_INFINITY);
        self.improving
            .sort_by(|(i, a), (j, b)| income(a).total_cmp(&income(b)).then(i.cmp(j)));
        // Every plan holds a linear program, and the worst ones hardly get a turn.
        if self.improving.len() > threads {
            self.improving.remove(0);
        }
    }

    fn next(&mut self) -> Option<(Turn, Task)> {
        self.waiting.pop_last().or_else(|| {
            let (number, plan) = self.improving.pop()?;
            Some(((Stage::Improve, number), Task::Improve(plan)))
        })
    }
}

struct Work {
    queue: Mutex<Queue>,
    changed: Condvar,
    threads: usize,
}

impl Work {
    fn new(best: f64, threads: usize) -> Self {
        let queue = Queue {
            waiting: BTreeMap::new(),
            improving: Vec::new(),
            running: BTreeSet::new(),
            received: 0,
            closed: false,
            best,
            dispatched: BTreeMap::new(),
        };
        Self {
            queue: Mutex::new(queue),
            changed: Condvar::new(),
            threads,
        }
    }

    fn lock(&self) -> MutexGuard<'_, Queue> {
        self.queue.lock().unwrap()
    }

    /// Wait for the next task. `None` once the queue is closed.
    fn take(&self) -> Option<(Turn, Task)> {
        let mut queue = self.lock();
        while !queue.closed {
            if let Some((turn, task)) = queue.next() {
                queue.running.insert(turn);
                return Some((turn, task));
            }
            queue = self.changed.wait(queue).unwrap();
        }
        None
    }

    /// End a task, and let the one that follows from it wait.
    fn end(&self, turn: Turn, next: Option<Task>) {
        let mut queue = self.lock();
        queue.running.remove(&turn);
        if let Some(task) = next {
            queue.add(turn.1, task, self.threads);
        }
        self.changed.notify_all();
    }

    /// Whether a running task should give way to one that waits.
    fn outranked(&self, turn: Turn) -> bool {
        let queue = self.lock();
        let earlier = queue.waiting.keys().next_back() > Some(&turn);
        queue.closed || earlier && queue.running.first() == Some(&turn)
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
        let plan = &candidate.plan;
        // Another thread may be dispatching the same plan.
        let running =
            |q: &mut Queue| !q.closed && matches!(q.dispatched.get(plan), Some(Value::Running));
        let mut queue = work.changed.wait_while(work.lock(), running).unwrap();
        if let Some(Value::Known(income)) = queue.dispatched.get(plan) {
            return *income;
        }
        queue.dispatched.insert(plan.clone(), Value::Running);
        drop(queue);
        let income = (self.dispatch)(candidate).map(|v| v / self.scale);
        let mut queue = work.lock();
        queue.best = income.map_or(queue.best, |v| queue.best.max(v));
        queue.dispatched.insert(plan.clone(), Value::Known(income));
        work.changed.notify_all();
        income
    }

    /// Carry out a task and return the one that follows.
    fn run(&self, work: &Work, turn: Turn, task: Task) -> Option<Task> {
        let (columns, deadline) = (&self.columns, self.deadline);
        deadline.check().ok()?;
        let gave_way = Cell::new(false);
        let abandon = || {
            gave_way.set(gave_way.get() || work.outranked(turn));
            gave_way.get() || deadline.check().is_err()
        };
        match task {
            Task::Value(candidate) => {
                self.value(work, &candidate);
                None
            }
            Task::Round(mut start) => {
                // Many points are near the same plan, so ask for another one.
                let dispatched: Vec<_> = work.lock().dispatched.keys().cloned().collect();
                for plan in &dispatched {
                    start.program.exclude(columns.another_plan(plan));
                }
                let plan = Completion::quick_candidate(&start.program, &start.point, columns);
                if let Some(plan) = plan {
                    self.value(work, &plan);
                }
                Some(Task::Complete(start))
            }
            Task::Complete(start) => {
                let near = |laws: &Laws<'_>| {
                    let (program, point) = (start.program.clone(), start.point.clone());
                    Completion::near(program, point, columns, laws, deadline, abandon)
                };
                // The laws hold near one trajectory. Plans that contradict them
                // can be far from it.
                let without = || (!abandon()).then(|| near(&|_| None)).flatten();
                let mut plan = near(self.laws).or_else(without)?;
                plan.income = self.value(work, &plan.candidate(&plan.plan, columns));
                Some(Task::Improve(Box::new(plan)))
            }
            Task::Improve(mut plan) => {
                let value =
                    |plan: &Completion, x: &[f64]| self.value(work, &plan.candidate(x, columns));
                let again = plan.improve(value, deadline, abandon);
                (again || gave_way.get()).then_some(Task::Improve(plan))
            }
        }
    }
}

/// Nonlinear dispatch of several plans at once, each on its own thread.
/// Bounding and tree search submit work and continue; values arrive when they
/// are ready.
pub(super) struct Dispatcher {
    work: Arc<Work>,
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
        let work = Arc::new(Work::new(best, threads));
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
                while let Some((turn, task)) = work.take() {
                    let next = planner.run(work, turn, task);
                    work.end(turn, next);
                }
            });
        }
        Self { work, scale, best }
    }

    /// Queue a plan to be valued.
    pub fn submit(&mut self, candidate: Candidate) {
        self.send(Task::Value(Box::new(candidate)));
    }

    /// Queue a point of the master, near which to find plans.
    pub fn plan_near(&mut self, start: Start) {
        self.send(Task::Round(Box::new(start)));
    }

    /// Whether a thread has nothing better to do than to improve a plan.
    pub fn idle(&self) -> bool {
        let queue = self.work.lock();
        let running = queue.running.iter().filter(|t| t.0 > Stage::Improve);
        queue.waiting.is_empty() && running.count() < self.work.threads
    }

    fn send(&self, task: Task) {
        let mut queue = self.work.lock();
        queue.received += 1;
        let number = queue.received;
        queue.add(number, task, self.work.threads);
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

    /// Wait for all work, or until an income of `enough` is found.
    pub fn finish(&mut self, enough: impl Fn(f64) -> bool) -> Result<(), Error> {
        let busy = |q: &mut Queue| {
            let work = q.waiting.len() + q.improving.len() + q.running.len();
            !q.closed && work > 0 && !enough(q.best)
        };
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
