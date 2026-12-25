//! Dispatch threads for the search. SCIP and its callbacks own their data, so
//! nonlinear dispatch runs on other threads, one plan on each, and exchanges
//! messages with the tree.

use super::{
    completion::complete,
    dual::Program,
    linearized::Linearization,
    master::{Candidate, CommandColumns},
};
use crate::{Controls, Error, deadline::Deadline, optimization::start::DiscreteControls};
use std::{
    collections::{HashSet, VecDeque},
    sync::{
        Arc, Condvar, Mutex,
        mpsc::{Receiver, channel},
    },
};

/// Value of a plan's verified schedule in currency.
pub(crate) type Dispatch<'a> = dyn Fn(&Candidate) -> Option<f64> + Sync + 'a;

/// Tunnel and unit laws near the trajectory that follows from controls.
pub(super) type Laws<'a> = dyn Fn(&Controls) -> Option<Linearization<'a>> + Sync + 'a;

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

struct Answer {
    value: Option<f64>,
    stop: bool,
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
    /// Whether a dispatch made the rest of the search unnecessary.
    pub stopped: bool,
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
        deadline: Deadline<'env>,
        known: Option<f64>,
        scale: f64,
    ) -> Self {
        let processors = std::thread::available_parallelism().map_or(1, |n| n.get());
        let threads = processors.saturating_sub(1).max(1);
        let work = Arc::new(Work::default());
        // The same plan can appear in several parts of the tree.
        let dispatched = Arc::new(Mutex::new(HashSet::<DiscreteControls>::new()));
        let (answer, reply) = channel();
        for _ in 0..threads {
            let (worker, dispatched) = (Worker(Arc::clone(&work)), Arc::clone(&dispatched));
            let (answer, columns) = (answer.clone(), columns.clone());
            scope.spawn(move || {
                let work = &worker.0;
                while let Some(request) = work.take() {
                    let candidate = match request {
                        Request::Plan(candidate) => Some(*candidate),
                        Request::Complete(start) => {
                            let (program, point) = *start;
                            // A complete plan from the tree takes precedence.
                            let abandon = || work.plan_waits() || deadline.check().is_err();
                            complete(program, point, &columns, laws, abandon)
                        }
                    };
                    let new = |c: &Candidate| dispatched.lock().unwrap().insert(c.plan.clone());
                    let value = candidate.filter(new).and_then(|c| dispatch(&c));
                    let value = value.map(|v| v / scale);
                    let stop = deadline.stopped();
                    if answer.send(Answer { value, stop }).is_err() {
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
            stopped: false,
        }
    }

    /// Use an idle thread to complete and value a plan near a point of the
    /// master. Returns the start if every thread is busy.
    pub fn complete(&mut self, start: Start) -> Option<Start> {
        self.collect();
        if self.pending >= self.threads {
            return Some(start);
        }
        self.send(Request::Complete(start));
        None
    }

    /// Complete and value a plan while the tree is set up.
    pub fn queue(&mut self, start: Start) {
        self.send(Request::Complete(start));
    }

    fn send(&mut self, request: Request) {
        self.work.add(request);
        self.pending += 1;
    }

    /// Queue a plan.
    pub fn submit(&mut self, candidate: Candidate) {
        self.send(Request::Plan(Box::new(candidate)));
    }

    /// Use an idle thread for a start that need not be completed.
    pub fn offer(&mut self, start: impl FnOnce() -> Start) {
        self.collect();
        if self.pending < self.threads {
            self.send(Request::Complete(start()));
        }
    }

    fn receive(&mut self, answer: Answer) {
        self.pending -= 1;
        self.stopped |= answer.stop;
        if let Some(v) = answer.value {
            self.best = self.best.max(v);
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
