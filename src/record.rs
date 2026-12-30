//! Text copies of the problems that a solve passes to the solvers, to compare
//! two revisions. Only with the feature `record`, see
//! `scripts/compare_problems.py`.
//!
//! Parallel searches take a different path on every run, so this records what
//! one thread does with given input: the first linear program of the plan
//! search, and every nonlinear dispatch from given controls. Numbers have as
//! many digits as tell them apart from every other `f64`. Text after `#` names
//! things for the reader and is not compared.

use crate::{
    Controls, Error, PreparedProblem, ScheduleCase, SolveOptions,
    deadline::Deadline,
    numerics::VariableForm,
    optimization::{
        bound::{Candidate, Search},
        constitutive::{Equation, PhysicalFunction},
        nlp::NlpSolution,
    },
};
use oximo::{Model, expr::extract_linear};
use pounce_nl::nl_reader::{Expr, NlBody, NlProblem};
use std::{
    cell::RefCell,
    fmt::{self, Write},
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

fn recording() -> bool {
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

/// The records that `run` makes on this thread, and its result.
fn record<T>(run: impl FnOnce() -> T) -> (Vec<Record>, T) {
    RECORDS.set(Some(Vec::new()));
    let result = run();
    (RECORDS.take().unwrap_or_default(), result)
}

/// The linear program that a search without a starting schedule solves first.
pub fn first_linear_program(case: &ScheduleCase) -> Result<Vec<Record>, Error> {
    let problem = PreparedProblem::new(case)?;
    let gap = SolveOptions::default().time_accuracy.relative_objective;
    let (records, result) = record(|| {
        problem.solve_relaxation(Search::Cold(None), Deadline::default(), gap, &|_| None)
    });
    match result {
        // The search ends once its program is recorded.
        _ if !records.is_empty() => Ok(records),
        Err(error) => Err(error),
        Ok(_) => Err(Error::NoSolution("the search solved no program".into())),
    }
}

/// Every problem and solution when the decisions of `controls` are dispatched,
/// first without a starting trajectory, then from the controls. Fails if the
/// clock could have changed the result.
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
    for from_controls in [false, true] {
        let start = Instant::now();
        let deadline = Deadline::after(start, seconds);
        let (records, result) = record(|| {
            let found = &mut |_: &_| {};
            if from_controls {
                problem.refine_until(controls, Some(&plan), &options, deadline, found)
            } else {
                problem.dispatch_plan(plan.clone(), &options, deadline, found)
            }
        });
        // A solve that improves a schedule may use half of the time left. It
        // had more than it needed if everything together took less than a third.
        let expired = matches!(result, Err(Error::TimeLimit));
        if expired || start.elapsed().as_secs_f64() > seconds / 3. {
            return Err(Error::TimeLimit);
        }
        let folder = if from_controls {
            "from-controls"
        } else {
            "from-plan"
        };
        all.extend(records.into_iter().map(|r| Record {
            name: format!("{folder}/{}", r.name),
            ..r
        }));
        let text = match result {
            Ok(s) => format!(
                "objective {:?}\nfeasible {}\n",
                s.objective, s.validation.feasible
            ),
            Err(error) => format!("no schedule  # {error}\n"),
        };
        all.push(Record {
            name: format!("{folder}/schedule"),
            text,
        });
    }
    Ok(all)
}

/// Save a case that the tests prepare to the folder `STRAUM_SAVE_CASES`.
pub(crate) fn save_case(case: &ScheduleCase) {
    use std::hash::{DefaultHasher, Hash, Hasher};
    let Some(folder) = std::env::var_os("STRAUM_SAVE_CASES") else {
        return;
    };
    let json = serde_json::to_string(case).expect("a case is valid JSON");
    let mut hash = DefaultHasher::new();
    json.hash(&mut hash);
    let thread = std::thread::current();
    let test = thread.name().unwrap_or("case").replace("::", "-");
    let path = std::path::Path::new(&folder).join(format!("{test}-{:016x}.json", hash.finish()));
    std::fs::write(&path, json).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
}

/// Record the linear program in `model`, with the `implied_upper` limits of its
/// columns. Returns whether this thread records.
pub(crate) fn linear_problem(model: &Model, implied_upper: &[(usize, f64)]) -> bool {
    if !recording() {
        return false;
    }
    let mut text = String::new();
    for (j, v) in model.resolved_variables().iter().enumerate() {
        let (domain, name) = (v.domain, &v.name);
        let (lower, upper, start) = (v.lb, v.ub, v.initial);
        line(
            &mut text,
            format_args!("column {j}: {domain:?} [{lower:?}, {upper:?}] start {start:?}  # {name}"),
        );
    }
    for (j, upper) in implied_upper {
        line(&mut text, format_args!("implied limit: x{j} <= {upper:?}"));
    }
    let arena = model.arena();
    if let Ok(objective) = model.try_objective() {
        let sense = objective.sense;
        match extract_linear(&arena, objective.expr) {
            Some(f) => {
                let terms = Terms(f.constant, f.coeffs.iter().map(|&(v, a)| (v.index(), a)));
                line(&mut text, format_args!("{sense:?} {terms}"));
            }
            None => line(&mut text, format_args!("{sense:?} nonlinear")),
        }
    }
    let rows = model.constraints();
    for (i, row) in rows.algebraic().iter().filter(|r| r.active).enumerate() {
        let (lower, upper, name) = (row.lower, row.upper, &row.name);
        match extract_linear(&arena, row.lhs) {
            Some(f) => {
                let terms = Terms(f.constant, f.coeffs.iter().map(|&(v, a)| (v.index(), a)));
                line(
                    &mut text,
                    format_args!("row {i}: {lower:?} <= {terms} <= {upper:?}  # {name}"),
                );
            }
            None => line(&mut text, format_args!("row {i}: nonlinear  # {name}")),
        }
    }
    add("linear-program", text);
    true
}

/// Record a nonlinear dispatch: its algebraic rows, then the physical equations.
pub(crate) fn dispatch_problem(problem: &NlProblem, equations: &[Equation]) {
    if !recording() {
        return;
    }
    let terms = |row: &[(usize, f64)]| Terms(0., row.iter().copied()).to_string();
    let nonlinear = |body: &NlBody| match body {
        NlBody::Tree(Expr::Sum(terms)) if terms.is_empty() => String::new(),
        body => format!(" + {body:?}"),
    };
    let mut text = String::new();
    for j in 0..problem.n {
        let (lower, upper, start) = (problem.x_l[j], problem.x_u[j], problem.x0[j]);
        let name = &problem.var_names[j];
        line(
            &mut text,
            format_args!("column {j}: [{lower:?}, {upper:?}] start {start:?}  # {name}"),
        );
    }
    let sense = if problem.minimize {
        "Minimize"
    } else {
        "Maximize"
    };
    line(
        &mut text,
        format_args!(
            "{sense} {:?} + {}{}",
            problem.obj_constant,
            terms(&problem.obj_linear),
            nonlinear(&problem.obj_nonlinear)
        ),
    );
    for i in 0..problem.m {
        let (lower, upper) = (problem.g_l[i], problem.g_u[i]);
        let (linear, rest) = (
            terms(&problem.con_linear[i]),
            nonlinear(&problem.con_nonlinear[i]),
        );
        let name = &problem.con_names[i];
        line(
            &mut text,
            format_args!("row {i}: {lower:?} <= {linear}{rest} <= {upper:?}  # {name}"),
        );
    }
    for (i, equation) in equations.iter().enumerate() {
        let (lower, upper) = (equation.bounds.min, equation.bounds.max);
        let linear = form(&equation.linear);
        line(
            &mut text,
            format_args!("equation {i}: {lower:?} <= {linear} + terms <= {upper:?}"),
        );
        for (k, term) in equation.terms.iter().enumerate() {
            let [a, b, c] = term.inputs.each_ref().map(form);
            let (weight, name) = (term.weight, variant(&term.function));
            line(
                &mut text,
                format_args!("equation {i} term {k}: {weight:?} f({a}; {b}; {c})  # {name}"),
            );
            for z in samples(problem, &term.inputs) {
                let (value, gradient) = (term.function.value(z), term.function.gradient(z));
                line(
                    &mut text,
                    format_args!("equation {i} term {k}: f({z:?}) = {value:?}, ∇f = {gradient:?}"),
                );
            }
        }
    }
    add("dispatch-problem", text);
}

pub(crate) fn dispatch_solution(solution: &NlpSolution) {
    if !recording() {
        return;
    }
    let mut text = format!(
        "status {:?}\niterations {}\n",
        solution.status, solution.iterations
    );
    for (j, x) in solution.x.iter().enumerate() {
        line(&mut text, format_args!("x{j} = {x:?}"));
    }
    for (j, x) in solution.verified.iter().flatten().enumerate() {
        line(&mut text, format_args!("verified x{j} = {x:?}"));
    }
    add("dispatch-solution", text);
}

/// Inputs at which to evaluate a physical function: at the start, and spread
/// over what the ranges of the columns allow. The values show a changed law
/// however its data are stored, but only near these points.
fn samples(problem: &NlProblem, inputs: &[VariableForm; 3]) -> [[f64; 3]; 9] {
    // Multiples of these fill a cube evenly (powers of 1 / 1.2207…, the root
    // of x⁴ = x + 1).
    const STEPS: [f64; 3] = [
        0.819_172_513_396_164_4,
        0.671_043_606_703_789_2,
        0.549_700_477_901_970_3,
    ];
    let ranges = inputs.each_ref().map(|input| {
        let mut range = [input.constant; 3];
        for (&j, &a) in &input.coefficients {
            let ends = [a * problem.x_l[j], a * problem.x_u[j]];
            range[0] += ends[0].min(ends[1]);
            range[1] += a * problem.x0[j];
            range[2] += ends[0].max(ends[1]);
        }
        range
    });
    std::array::from_fn(|k| {
        std::array::from_fn(|i| {
            let [lower, start, upper] = ranges[i];
            let (lower, width) = if (upper - lower).is_finite() {
                (lower, upper - lower)
            } else {
                (start - 1., 2.)
            };
            if k == 0 {
                start
            } else {
                lower + width * (k as f64 * STEPS[i]).fract()
            }
        })
    })
}

fn line(text: &mut String, line: fmt::Arguments<'_>) {
    writeln!(text, "{line}").expect("a string takes any text");
}

fn form(form: &VariableForm) -> String {
    let coefficients = form.coefficients.iter();
    Terms(form.constant, coefficients.map(|(&j, &a)| (j, a))).to_string()
}

/// `constant + Σ a x`
struct Terms<I>(f64, I);

impl<I: Iterator<Item = (usize, f64)> + Clone> fmt::Display for Terms<I> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{:?}", self.0)?;
        self.1
            .clone()
            .try_for_each(|(j, a)| write!(f, " + {a:?} x{j}"))
    }
}

/// Name of the kind of function, without its data.
fn variant(function: &PhysicalFunction) -> String {
    struct Name(String);
    impl Write for Name {
        fn write_str(&mut self, part: &str) -> fmt::Result {
            // An error ends the writing before the data.
            if part.starts_with('(') {
                return Err(fmt::Error);
            }
            self.0.push_str(part);
            Ok(())
        }
    }
    let mut name = Name(String::new());
    let _ = write!(name, "{function:?}");
    name.0
}
