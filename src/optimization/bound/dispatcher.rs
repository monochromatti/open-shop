//! Dispatch threads for the search. SCIP and its callbacks own their data, so
//! nonlinear dispatch runs on other threads, one plan on each, and exchanges
//! messages with the tree.
//!
//! Many units run at a fraction in the relaxation, and rounding all of them
//! gives a poor plan. A search from a schedule therefore first improves one
//! station at a time. It solves the master with the units of every other
//! station held as in the best schedule, rounds the units left free and
//! dispatches the plan. If the master earns no more than the schedule, this
//! station alone cannot improve it. The stations take turns until each has tried
//! the best schedule. Fixing most decisions is the neighbourhood search of Danna,
//! Rothberg and Le Pape, "Exploring relaxation induced neighborhoods to improve
//! MIP solutions" (2005).

use super::{
    completion::Completion,
    linearized::Linearization,
    master::{Candidate, CommandColumns},
    program::Program,
};
use crate::{
    Controls, Error, deadline::Deadline, numerics::accuracy::GAP_SHARE,
    optimization::start::DiscreteControls,
};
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

/// Relative accuracy of the master in a turn, which decides whether it is worth
/// dispatching.
const TURN: f64 = GAP_SHARE * GAP_SHARE * GAP_SHARE;

/// Work for a dispatch thread.
enum Request {
    /// Value a plan.
    Plan(Box<Candidate>),
    /// Find a complete plan near a point of the master and value it.
    Complete(Start),
    /// Improve the units of one station and hold the others as in a plan.
    Turn {
        program: Arc<Program>,
        plan: Arc<DiscreteControls>,
        station: usize,
    },
}

/// The best schedule, and what is left to try with it.
#[derive(Default)]
struct Turns {
    /// The master with the cuts so far.
    program: Option<Arc<Program>>,
    /// None in a search without a schedule to start from.
    best: Option<(f64, Arc<DiscreteControls>)>,
    stations: usize,
    /// The station whose turn is next, and how many turns are left until every
    /// station has tried the best schedule.
    next: usize,
    left: usize,
}

impl Turns {
    fn take(&mut self) -> Option<Request> {
        let (program, (_, plan)) = (self.program.as_ref()?, self.best.as_ref()?);
        self.left = self.left.checked_sub(1)?;
        let station = self.next;
        self.next = (station + 1) % self.stations;
        Some(Request::Turn {
            program: Arc::clone(program),
            plan: Arc::clone(plan),
            station,
        })
    }
}

/// Requests that no thread has taken yet.
#[derive(Default)]
struct Queue {
    requests: VecDeque<Request>,
    turns: Turns,
    closed: bool,
}

impl Queue {
    /// A complete plan of the tree comes first. While the best schedule can
    /// improve, that is worth more than another plan near the relaxation.
    fn next(&mut self) -> Option<Request> {
        let plan = self
            .requests
            .iter()
            .position(|r| matches!(r, Request::Plan(_)));
        plan.and_then(|k| self.requests.remove(k))
            .or_else(|| self.turns.take())
            .or_else(|| self.requests.pop_front())
    }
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
        while !queue.closed {
            if let Some(request) = queue.next() {
                return Some(request);
            }
            queue = self.changed.wait(queue).unwrap();
        }
        None
    }

    /// Start the turns again with a program that has more cuts.
    fn renew(&self, program: &Program) {
        let program = Arc::new(program.clone());
        let turns = &mut self.queue.lock().unwrap().turns;
        (turns.program, turns.left) = (Some(program), turns.stations);
        self.changed.notify_all();
    }

    /// Let every station try a schedule that is better than the best so far.
    fn found(&self, income: f64, plan: DiscreteControls) {
        let mut queue = self.queue.lock().unwrap();
        let turns = &mut queue.turns;
        if turns.best.as_ref().is_some_and(|(best, _)| income > *best) {
            turns.best = Some((income, Arc::new(plan)));
            turns.left = turns.stations;
            self.changed.notify_all();
        }
    }

    /// Income that a turn has to exceed.
    fn best(&self) -> f64 {
        let queue = self.queue.lock().unwrap();
        let best = queue.turns.best.as_ref();
        best.map_or(f64::NEG_INFINITY, |(income, _)| *income)
    }

    /// Whether a station waits for its turn.
    fn turn_waits(&self) -> bool {
        let turns = &self.queue.lock().unwrap().turns;
        turns.left > 0 && turns.program.is_some() && turns.best.is_some()
    }

    /// Whether a complete plan waits because every thread is busy, or the search
    /// has ended.
    fn plan_waits(&self) -> bool {
        let queue = self.queue.lock().unwrap();
        queue.closed || queue.requests.iter().any(|r| matches!(r, Request::Plan(_)))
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
    /// to exceed, and its plan takes the first turns.
    pub fn start<'scope, 'env>(
        scope: &'scope std::thread::Scope<'scope, 'env>,
        dispatch: &'env Dispatch<'env>,
        laws: &'env Laws<'env>,
        columns: CommandColumns,
        deadline: Deadline,
        known: Option<(f64, DiscreteControls)>,
        scale: f64,
    ) -> Self {
        let processors = std::thread::available_parallelism().map_or(1, |n| n.get());
        let threads = processors.saturating_sub(1).max(1);
        let work = Arc::new(Work::default());
        let stations = Arc::new(columns.stations());
        let known = known.map(|(value, plan)| (value / scale, Arc::new(plan)));
        let best = known
            .as_ref()
            .map_or(f64::NEG_INFINITY, |(value, _)| *value);
        let found = Arc::new(AtomicBool::new(known.is_some()));
        {
            let turns = &mut work.queue.lock().unwrap().turns;
            (turns.best, turns.stations) = (known, stations.len());
        }
        // The same plan can appear in several parts of the tree.
        let dispatched = Arc::new(Mutex::new(BTreeSet::<DiscreteControls>::new()));
        let (answer, reply) = channel();
        for _ in 0..threads {
            let (worker, dispatched) = (Worker(Arc::clone(&work)), Arc::clone(&dispatched));
            let (answer, columns) = (answer.clone(), columns.clone());
            let (found, stations) = (Arc::clone(&found), Arc::clone(&stations));
            scope.spawn(move || {
                let work = &worker.0;
                // Dispatch a plan that is new and report its income at once.
                let value = |c: Candidate| {
                    let new = dispatched.lock().unwrap().insert(c.plan.clone());
                    if let Some(income) = new.then(|| dispatch(&c)).flatten() {
                        found.store(true, Ordering::Relaxed);
                        work.found(income / scale, c.plan);
                        // The receiver is gone only when the search has ended.
                        let _ = answer.send(Answer::Income(income / scale));
                    }
                };
                while let Some(request) = work.take() {
                    match request {
                        Request::Plan(candidate) => value(*candidate),
                        Request::Turn {
                            program,
                            plan,
                            station,
                        } => {
                            let mut program = Program::clone(&program);
                            program.refine(TURN);
                            let held = columns.held(&plan, &stations[station]);
                            if program.hold(&held)
                                && !columns.settled(&program, &stations[station])
                                && let Some(solution) = program.optimum(deadline)
                                && program.value(&solution.point) > work.best()
                                && !work.plan_waits()
                                && let Some(candidate) =
                                    Completion::quick_candidate(&program, &solution.point, &columns)
                            {
                                value(candidate);
                            }
                            // Nobody waits for this answer.
                            continue;
                        }
                        Request::Complete(start) => {
                            let (mut program, point) = (*start).clone();
                            // Many points of the tree are near the same plan.
                            for plan in &*dispatched.lock().unwrap() {
                                program.exclude(columns.another_plan(plan));
                            }
                            let abandon = || {
                                work.plan_waits() || work.turn_waits() || deadline.check().is_err()
                            };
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
                            let mut complete = plan.is_none() && !work.turn_waits();
                            if let Some(mut plan) = plan {
                                // A first schedule should not wait for a
                                // better plan.
                                if !found.load(Ordering::Relaxed) {
                                    value(plan.candidate(&columns));
                                }
                                plan.improve(deadline, abandon);
                                complete = !work.turn_waits();
                                if !abandon() {
                                    value(plan.candidate(&columns));
                                }
                            }
                            if !complete {
                                // Again after the turns, with no answer yet.
                                work.add(Request::Complete(start));
                                continue;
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

    /// Let every station try the best schedule with the cuts of `program`.
    pub fn renew(&self, program: &Program) {
        self.work.renew(program);
    }

    /// Whether a thread has nothing to do.
    pub fn idle(&mut self) -> bool {
        self.collect();
        self.pending < self.threads
    }

    fn send(&mut self, request: Request) {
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
