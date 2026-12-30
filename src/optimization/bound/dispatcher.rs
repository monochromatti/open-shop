//! Dispatch threads for the search. SCIP and its callbacks own their data, so
//! nonlinear dispatch runs on other threads, one plan on each, and exchanges
//! messages with the tree.

use super::{
    completion::Completion,
    linearized::Linearization,
    master::{Candidate, CommandColumns},
    program::Program,
};
use crate::{Controls, Error, deadline::Deadline, optimization::start::DiscreteControls};
use std::{
    collections::{BTreeSet, VecDeque},
    sync::{
        Arc, Condvar, Mutex,
        atomic::{AtomicBool, Ordering},
        mpsc::{Receiver, channel},
    },
};

/// Value of a plan's verified schedule in currency.
pub(crate) type Dispatch<'a> = dyn Fn(&Candidate) -> Option<f64> + Sync + 'a;

/// Tunnel and unit laws near the trajectory that follows from controls.
pub(super) type Laws<'a> = dyn Fn(&Controls) -> Option<Linearization> + Sync + 'a;

/// A continuous master and its solution.
pub(super) type Start = Box<(Program, Vec<f64>)>;

/// Work for a dispatch thread.
enum Request {
    /// Value a plan.
    Plan(Box<Candidate>),
    /// Find a complete plan near a point of the master and value it.
    Complete(Start),
}

/// Requests that no thread has taken yet.
#[derive(Default)]
struct Queue {
    requests: VecDeque<Request>,
    closed: bool,
}

#[derive(Default)]
struct Work {
    queue: Mutex<Queue>,
    changed: Condvar,
}

impl Work {
    fn add(&self, request: Request) {
        self.queue.lock().unwrap().requests.push_back(request);
        self.changed.notify_one();
    }

    /// Wait for a request. `None` once the queue is closed.
    fn take(&self) -> Option<Request> {
        let mut queue = self.queue.lock().unwrap();
        while !queue.closed && queue.requests.is_empty() {
            queue = self.changed.wait(queue).unwrap();
        }
        if queue.closed {
            return None;
        }
        queue.requests.pop_front()
    }

    /// Whether a complete plan waits because every thread is busy.
    fn plan_waits(&self) -> bool {
        let queue = self.queue.lock().unwrap();
        queue.requests.iter().any(|r| matches!(r, Request::Plan(_)))
    }

    fn close(&self) {
        self.queue.lock().unwrap().closed = true;
        self.changed.notify_all();
    }
}

enum Answer {
    /// Income of a verified schedule.
    Income(f64),
    /// A request is finished.
    Done,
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

/// Nonlinear dispatch of several plans at once, each on its own thread.
/// Bounding and tree search submit plans and continue; values arrive when they
/// are ready.
pub(super) struct Dispatcher {
    work: Arc<Work>,
    reply: Receiver<Answer>,
    threads: usize,
    pending: usize,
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
        let work = Arc::new(Work::default());
        // The same plan can appear in several parts of the tree.
        let dispatched = Arc::new(Mutex::new(BTreeSet::<DiscreteControls>::new()));
        let found = Arc::new(AtomicBool::new(known.is_some()));
        let (answer, reply) = channel();
        for _ in 0..threads {
            let (worker, dispatched) = (Worker(Arc::clone(&work)), Arc::clone(&dispatched));
            let (answer, columns) = (answer.clone(), columns.clone());
            let found = Arc::clone(&found);
            scope.spawn(move || {
                let work = &worker.0;
                // Dispatch a plan that is new and report its income at once.
                let value = |c: Candidate| {
                    let new = dispatched.lock().unwrap().insert(c.plan.clone());
                    if let Some(income) = new.then(|| dispatch(&c)).flatten() {
                        found.store(true, Ordering::Relaxed);
                        // The receiver is gone only when the search has ended.
                        let _ = answer.send(Answer::Income(income / scale));
                    }
                };
                while let Some(request) = work.take() {
                    match request {
                        Request::Plan(candidate) => value(*candidate),
                        Request::Complete(start) => {
                            let (mut program, point) = *start;
                            // Many points of the tree are near the same plan.
                            for plan in &*dispatched.lock().unwrap() {
                                program.exclude(columns.another_plan(plan));
                            }
                            // A complete plan from the tree takes precedence.
                            let abandon = || work.plan_waits() || deadline.check().is_err();
                            // Before any schedule is verified, dispatch a conflict-free
                            // rounded plan directly without waiting on the completion LP.
                            // `Completion::near` still runs below so `plan.improve` can
                            // refine it; `dispatched` skips re-dispatching if unchanged.
                            if !found.load(Ordering::Relaxed)
                                && !abandon()
                                && let Some(candidate) =
                                    Completion::quick_candidate(&program, &point, &columns)
                            {
                                value(candidate);
                            }
                            let near = |laws| {
                                let (program, point) = (program.clone(), point.clone());
                                Completion::near(program, point, &columns, laws, deadline, abandon)
                            };
                            // The laws hold near one trajectory. Plans that
                            // contradict them can be far from it.
                            let plan = near(laws).or_else(|| near(&|_| None));
                            if let Some(mut plan) = plan {
                                // A first schedule should not wait for a
                                // better plan.
                                if !found.load(Ordering::Relaxed) {
                                    value(plan.candidate(&columns));
                                }
                                plan.improve(deadline, abandon);
                                value(plan.candidate(&columns));
                            }
                        }
                    }
                    if answer.send(Answer::Done).is_err() {
                        break;
                    }
                }
            });
        }
        Self {
            work,
            reply,
            threads,
            pending: 0,
            scale,
            best: known.map_or(f64::NEG_INFINITY, |v| v / scale),
        }
    }

    /// No plan is valued, and the search ends when its bound reaches `best`.
    pub fn without_dispatch(best: f64) -> Self {
        let (_, reply) = channel();
        Self {
            work: Arc::new(Work::default()),
            reply,
            threads: 0,
            pending: 0,
            scale: 1.,
            best,
        }
    }

    /// Queue a plan to be valued.
    pub fn submit(&mut self, candidate: Candidate) {
        self.send(Request::Plan(Box::new(candidate)));
    }

    /// Queue a point of the master, near which to complete and value a plan.
    pub fn complete(&mut self, start: Start) {
        self.send(Request::Complete(start));
    }

    /// Whether a thread has nothing to do.
    pub fn idle(&mut self) -> bool {
        self.collect();
        self.pending < self.threads
    }

    fn send(&mut self, request: Request) {
        if self.threads == 0 {
            return;
        }
        self.work.add(request);
        self.pending += 1;
    }

    fn receive(&mut self, answer: Answer) {
        match answer {
            Answer::Income(income) => self.best = self.best.max(income),
            Answer::Done => self.pending -= 1,
        }
    }

    pub fn collect(&mut self) {
        while let Ok(answer) = self.reply.try_recv() {
            self.receive(answer);
        }
    }

    /// Whether a plan gave a verified schedule.
    pub fn found(&self) -> bool {
        self.best.is_finite()
    }

    /// Wait for every submitted plan.
    pub fn finish(&mut self) -> Result<(), Error> {
        while self.pending > 0 {
            let answer = self
                .reply
                .recv()
                .map_err(|_| Error::Solver("a dispatch thread ended".into()))?;
            self.receive(answer);
        }
        Ok(())
    }
}

impl Drop for Dispatcher {
    fn drop(&mut self) {
        self.work.close();
    }
}
