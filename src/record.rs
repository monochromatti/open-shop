//! Text copies of the problems that a solve passes to the solvers, to compare
//! two revisions. Only with the feature `record`, see
//! `scripts/compare_problems.py`.
//!
//! Parallel searches take a different path on every run, so this records what
//! one thread does with given input: the linear programs from which the plan
//! search starts, and every nonlinear dispatch of given controls. Numbers have
//! as many digits as tell them apart from every other `f64`. Text after `#`
//! explains things to the reader and is not compared.

use crate::{
    Controls, Error, PreparedProblem, ScheduleCase, SolveOptions,
    deadline::Deadline,
    numerics::VariableForm,
    optimization::{
        bound::{Candidate, Search},
        constitutive::Equation,
        nlp::NlpSolution,
    },
};
use oximo::{Model, expr::extract_linear};
use pounce_nl::nl_reader::{Expr, NlBody, NlProblem};
use rustc_hash::FxBuildHasher;
use std::{
    cell::RefCell,
    f64::consts::{GOLDEN_RATIO, SQRT_2},
    fmt::Debug,
    hash::BuildHasher,
    time::Instant,
};

/// One problem or result as text.
pub struct Record {
    pub name: String,
    pub text: String,
}

thread_local! {
    /// What this thread has recorded, while it records.
    static RECORDS: RefCell<Option<Vec<Record>>> = const { RefCell::new(None) };
}

pub(crate) fn recording() -> bool {
    RECORDS.with_borrow(Option::is_some)
}

fn add(name: &str, text: String) {
    RECORDS.with_borrow_mut(|records| {
        if let Some(records) = records {
            let name = format!("{:03}-{name}", records.len());
            records.push(Record { name, text });
        }
    });
}

/// The records that `run` makes on this thread, named after `folder`, and its
/// result.
fn record<T>(folder: &str, run: impl FnOnce() -> T) -> (Vec<Record>, T) {
    RECORDS.set(Some(Vec::new()));
    let result = run();
    let mut records = RECORDS.take().unwrap_or_default();
    for record in &mut records {
        record.name = format!("{folder}/{}", record.name);
    }
    (records, result)
}

/// The linear program of a search without a starting schedule, and its
/// solutions as cuts are added, up to where the search would branch.
pub fn linear_programs(case: &ScheduleCase) -> Result<Vec<Record>, Error> {
    let problem = PreparedProblem::new(case)?;
    let gap = SolveOptions::default().time_accuracy.relative_objective;
    let (records, result) = record("plan-search", || {
        problem.solve_relaxation(
            Search::Cold(None),
            Deadline::default(),
            gap,
            &|_| None,
            None,
        )
    });
    match result {
        // The search ends once its programs are recorded.
        _ if !records.is_empty() => Ok(records),
        Err(error) => Err(error),
        Ok(_) => Err(Error::NoSolution("the search solved no program".into())),
    }
}

/// Every problem and solution when the decisions of `controls` are dispatched,
/// first as in a search and without a starting trajectory, then to the optimum
/// from the controls. Fails if the clock could have changed the result.
pub fn dispatches(
    case: &ScheduleCase,
    controls: &Controls,
    seconds: f64,
) -> Result<Vec<Record>, Error> {
    let problem = PreparedProblem::new(case)?;
    let plan = Candidate::from_controls(&problem, controls)?.plan;
    let options = SolveOptions {
        time_limit: seconds,
        ..Default::default()
    };
    let mut all = Vec::new();
    for (folder, from_controls) in [("from-plan", false), ("from-controls", true)] {
        let start = Instant::now();
        let (records, result) = record(folder, || {
            let result = if from_controls {
                problem.refine(controls, &options)
            } else {
                let deadline = Deadline::after(start, seconds);
                problem.dispatch_plan(plan.clone(), &options, deadline, &mut |_| {})
            };
            let text = match &result {
                Ok(s) => format!(
                    "objective {:?}\nverified {}\n",
                    s.objective,
                    s.is_verified()
                ),
                Err(error) => format!("no schedule: {}  # {error}\n", kind(error)),
            };
            add("schedule", text);
            result
        });
        // A solve that improves a schedule may use half of the time left. It
        // had more than it needed if everything together took less than a third.
        let expired = matches!(result, Err(Error::TimeLimit));
        if expired || start.elapsed().as_secs_f64() > seconds / 3. {
            return Err(Error::TimeLimit);
        }
        all.extend(records);
    }
    Ok(all)
}

/// Save a case that the tests prepare to the folder `STRAUM_SAVE_CASES`.
pub(crate) fn save_case(case: &ScheduleCase) {
    let Some(folder) = std::env::var_os("STRAUM_SAVE_CASES") else {
        return;
    };
    let json = serde_json::to_string(case).expect("a case is valid JSON");
    let hash = FxBuildHasher.hash_one(&json);
    let thread = std::thread::current();
    let test = thread.name().unwrap_or("case").replace("::", "-");
    let path = std::path::Path::new(&folder).join(format!("{test}-{hash:016x}.json"));
    std::fs::write(&path, json).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
}

/// Record the linear program in `model`, with the `implied_upper` limits of its
/// columns.
pub(crate) fn linear_problem(model: &Model, implied_upper: &[(usize, f64)]) {
    let mut text = String::new();
    for (j, v) in model.resolved_variables().iter().enumerate() {
        let (domain, name) = (v.domain, &v.name);
        let (lower, upper, start) = (v.lb, v.ub, v.initial);
        text +=
            &format!("column {j}: {domain:?} [{lower:?}, {upper:?}] start {start:?}  # {name}\n");
    }
    for (j, upper) in implied_upper {
        text += &format!("implied limit: x{j} <= {upper:?}\n");
    }
    let arena = model.arena();
    let linear = |id| {
        let f = extract_linear(&arena, id).expect("the plan search has linear rows");
        affine(f.constant, f.coeffs.iter().map(|&(v, a)| (v.index(), a)))
    };
    let objective = model
        .try_objective()
        .expect("the plan search has an objective");
    text += &format!("{:?} {}\n", objective.sense, linear(objective.expr));
    let rows = model.constraints();
    for (i, row) in rows.algebraic().iter().filter(|r| r.active).enumerate() {
        let (lower, upper, name) = (row.lower, row.upper, &row.name);
        let f = linear(row.lhs);
        text += &format!("row {i}: {lower:?} <= {f} <= {upper:?}  # {name}\n");
    }
    add("linear-program", text);
}

pub(crate) fn linear_solution(point: &[f64]) {
    add("linear-solution", values("x", point));
}

/// Record a nonlinear dispatch: its algebraic rows, then the physical equations.
pub(crate) fn dispatch_problem(problem: &NlProblem, equations: &[Equation]) {
    if !recording() {
        return;
    }
    let nonlinear = |body: &NlBody| match body {
        NlBody::Tree(Expr::Sum(terms)) if terms.is_empty() => String::new(),
        body => format!(" + {body:?}"),
    };
    let form = |f: &VariableForm| affine(f.constant, f.coefficients.iter().map(|(&j, &a)| (j, a)));
    let mut text = String::new();
    for j in 0..problem.n {
        let (lower, upper, start) = (problem.x_l[j], problem.x_u[j], problem.x0[j]);
        let name = &problem.var_names[j];
        text += &format!("column {j}: [{lower:?}, {upper:?}] start {start:?}  # {name}\n");
    }
    let linear = affine(problem.obj_constant, problem.obj_linear.iter().copied());
    let rest = nonlinear(&problem.obj_nonlinear);
    text += &format!("objective, minimize {}: {linear}{rest}\n", problem.minimize);
    for i in 0..problem.m {
        let (lower, upper, name) = (problem.g_l[i], problem.g_u[i], &problem.con_names[i]);
        let linear = affine(0., problem.con_linear[i].iter().copied());
        let rest = nonlinear(&problem.con_nonlinear[i]);
        text += &format!("row {i}: {lower:?} <= {linear}{rest} <= {upper:?}  # {name}\n");
    }
    let points = points(problem);
    for (i, equation) in equations.iter().enumerate() {
        let (lower, upper) = (equation.bounds.min, equation.bounds.max);
        let linear = form(&equation.linear);
        text += &format!("equation {i}: {lower:?} <= {linear} + terms <= {upper:?}\n");
        for (k, term) in equation.terms.iter().enumerate() {
            let ([a, b, c], weight) = (term.inputs.each_ref().map(form), term.weight);
            let kind = kind(&term.function);
            text += &format!("equation {i} term {k}: {weight:?} f({a}; {b}; {c})  # {kind}\n");
            for x in &points {
                let z = term.inputs.each_ref().map(|input| input.value(x));
                let (value, slopes) = (term.function.value(z), term.function.step_slopes(z));
                text += &format!("  f({z:?}) = {value:?}, slopes {slopes:?}\n");
            }
        }
    }
    add("dispatch-problem", text);
}

pub(crate) fn dispatch_solution(solution: &NlpSolution) {
    if !recording() {
        return;
    }
    let (status, iterations) = (solution.status, solution.iterations);
    let mut text = format!("status {status:?}\niterations {iterations}\n");
    text += &values("x", &solution.x);
    text += &values(
        "verified x",
        solution.verified.as_deref().unwrap_or_default(),
    );
    add("dispatch-solution", text);
}

/// Values of the columns at which to compare the physical functions: the start,
/// and eight points spread over the ranges. They show a changed law however its
/// data are stored, but only near these points.
fn points(problem: &NlProblem) -> [Vec<f64>; 9] {
    std::array::from_fn(|k| {
        let value = |j: usize| {
            let (lower, upper, start) = (problem.x_l[j], problem.x_u[j], problem.x0[j]);
            // Multiples of the golden ratio divide a range evenly. The offset
            // moves the columns apart.
            let share = (k as f64 * GOLDEN_RATIO + j as f64 * SQRT_2).fract();
            if k == 0 {
                start
            } else if (upper - lower).is_finite() {
                lower + (upper - lower) * share
            } else {
                start - 1. + 2. * share
            }
        };
        (0..problem.n).map(value).collect()
    })
}

/// Name of a variant, without its data.
fn kind(variant: &impl Debug) -> String {
    let text = format!("{variant:?}");
    text.split(['(', ' ']).next().unwrap_or_default().into()
}

fn values(name: &str, x: &[f64]) -> String {
    let lines = x.iter().enumerate();
    lines.map(|(j, x)| format!("{name}{j} = {x:?}\n")).collect()
}

/// `constant + Σ a x`
fn affine(constant: f64, terms: impl Iterator<Item = (usize, f64)>) -> String {
    let terms: String = terms.map(|(j, a)| format!(" + {a:?} x{j}")).collect();
    format!("{constant:?}{terms}")
}
