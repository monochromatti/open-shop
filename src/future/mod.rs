//! What stored water is worth when later days are uncertain.
//!
//! Prices and inflows of tomorrow are known only in probability, and the plan of a later day
//! can wait until they are known. Let `ω` be the state of a day in an [`Outlook`], and `V`
//! the volumes with which it starts. The best income from then on is
//!
//! ```text
//! J_d(V, ω) = max [ income of day d in ω + W_d(V', ω) ],   V' the volumes that it leaves
//! W_d(V', ω) = Σ_ω' P(ω' | ω) J_{d+1}(V', ω')
//! ```
//!
//! After the last day `W` is what the cases say. We work backward from it. Every maximum is a
//! schedule of one day, solved at sampled volumes, and `W_d(·, ω)` is stated as cuts through the
//! averages. The average over the first day is the value of the water that is left tonight.
//! Only volumes and the state connect the days: whether a unit runs or how a gate stands at
//! midnight is as the case of each day states.
pub(crate) mod chain;
pub(crate) mod cuts;
pub(crate) mod forecast;

use crate::{
    Error, ObjectiveComponents, PriceSlice, Problem, SampledIncome, ScheduleCase, SolveError,
    SolveOptions, TerminalValueGroup, cuts_from_incomes,
};
use chain::Outlook;
use std::collections::BTreeMap;
use std::sync::{
    Mutex,
    atomic::{AtomicBool, AtomicUsize, Ordering},
};

/// Accuracy to which cases must agree on the water in their rivers at the start, m³.
const RIVER_WATER: f64 = 1.;

/// The volumes at which to compute incomes.
#[derive(Clone, Debug, Default)]
pub struct StorageSamples {
    pub reservoirs: Vec<String>,
    /// Volumes of all `reservoirs` in m³, for each sample. Together they should span what
    /// can be reached, because cuts continue linearly beyond them.
    pub volumes: Vec<Vec<f64>>,
    /// River to the sampled reservoir that its water will reach, as in
    /// [`TerminalValueGroup::transit_to`].
    pub transit_to: BTreeMap<String, String>,
}

/// The value of stored water before days that are uncertain.
#[derive(Clone, Debug)]
pub struct FutureValue {
    /// For [`ScheduleCase::terminal_values`] of the day before the outlook.
    pub tonight: TerminalValueGroup,
    /// How far each sample lies below the cuts of `tonight`, in the case currency.
    pub excess: Vec<f64>,
    /// The same after each day but the last, by day and state.
    pub later: Vec<Vec<SampledIncome>>,
    /// Income from the start of a day on, by day, state and sample. It includes the
    /// value of the sampled water after the last day. Other water counts by its change.
    pub incomes: Vec<Vec<Vec<f64>>>,
    /// Largest distance of a schedule to its upper bound, in the case currency.
    pub largest_gap: f64,
    /// Schedules without a known gap, because no bound was found or because the bound is
    /// for coarser time steps.
    pub unknown_gaps: usize,
}

/// Why a value of the future was not found.
#[derive(Debug)]
pub enum FutureError {
    Input(String),
    /// One of the days has no schedule. Without its income there are no valid cuts.
    Solve {
        day: usize,
        state: usize,
        /// By sampled reservoir, m³.
        volumes: BTreeMap<String, f64>,
        error: SolveError,
    },
    /// The caller asked to stop.
    Stopped,
}

impl std::fmt::Display for FutureError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Input(message) => write!(f, "invalid input: {message}"),
            Self::Solve {
                day,
                state,
                volumes,
                error,
            } => {
                write!(f, "day {day} in state {state}")?;
                for (name, volume) in volumes {
                    write!(f, ", {name} at {volume:.0} m³")?;
                }
                write!(f, ": {error}")
            }
            Self::Stopped => write!(f, "stopped by the caller"),
        }
    }
}

impl std::error::Error for FutureError {}

impl From<Error> for FutureError {
    fn from(error: Error) -> Self {
        match error {
            Error::Input(message) => Self::Input(message),
            other => Self::Input(other.to_string()),
        }
    }
}

fn invalid(error: Error) -> SolveError {
    match error {
        Error::Input(message) => SolveError::Input(message),
        other => SolveError::Input(other.to_string()),
    }
}

/// Income from a day on, and what is known of its accuracy.
struct DayIncome {
    income: f64,
    gap: Option<f64>,
}

/// Compute what water is worth tonight, day by day from the last.
///
/// `cases[day][state]` is the case of a day with the prices and inflows of a state, from
/// [`Outlook::courses`]. Each says what water is worth after the last day; on earlier days
/// the computed value takes the place of the value of the sampled reservoirs. Their initial
/// volumes are replaced by the samples. All other parts of a case stay, such as the value and
/// the initial volume of other reservoirs. `options` applies to each schedule. Prefer
/// [`SolveOptions::max_absolute_gap`], small beside the differences between samples.
///
/// `progress` receives the number of finished schedules and of all. Returning `false`
/// stops the computation. The days run one after another, and the schedules of a day at
/// the same time.
pub fn value_future(
    cases: &[Vec<ScheduleCase>],
    outlook: &Outlook,
    samples: &StorageSamples,
    options: &SolveOptions,
    progress: &(dyn Fn(usize, usize) -> bool + Sync),
) -> Result<FutureValue, FutureError> {
    options.validate()?;
    let (days, states) = (outlook.days(), outlook.states());
    if cases.len() != days || cases.iter().any(|day| day.len() != states) {
        return Err(FutureError::Input(format!(
            "expected a case for each of {states} states on {days} days"
        )));
    }
    let count = samples.volumes.len();
    // Find unsuitable samples before hours of work.
    cuts_from_incomes(&samples.reservoirs, &samples.volumes, &vec![0.; count])?;
    outlook.validate()?;
    let mut arriving = Vec::new();
    for (day, states) in cases.iter().enumerate() {
        let mut water: Vec<Vec<f64>> = Vec::new();
        for (state, case) in states.iter().enumerate() {
            let about = |error: FutureError| match error {
                FutureError::Input(message) => {
                    FutureError::Input(format!("day {day} in state {state}: {message}"))
                }
                other => other,
            };
            samples.check(case).map_err(about)?;
            water.push(samples.prepare(case, day + 1 < days).map_err(about)?);
        }
        let differs = |a: &f64, b: &f64| (a - b).abs() > RIVER_WATER;
        if (water.iter()).any(|w| w.iter().zip(&water[0]).any(|(a, b)| differs(a, b))) {
            return Err(FutureError::Input(format!(
                "the states of day {day} start with different water in the rivers"
            )));
        }
        arriving.push(water.swap_remove(0));
    }
    let total = days * states * count;
    let done = AtomicUsize::new(0);
    let mut largest_gap = 0_f64;
    let mut unknown_gaps = 0;
    let mut incomes = Vec::new();
    let mut later: Vec<Vec<SampledIncome>> = Vec::new();
    let mut before: Option<Vec<SampledIncome>> = None;
    for day in (0..days).rev() {
        let solved = schedules_of_day(
            day,
            &cases[day],
            samples,
            before.as_deref(),
            options,
            &|| progress(done.fetch_add(1, Ordering::Relaxed) + 1, total),
        )?;
        for found in solved.iter().flatten() {
            match found.gap {
                Some(gap) => largest_gap = largest_gap.max(gap),
                None => unknown_gaps += 1,
            }
        }
        // The cuts of the day before value a lake with the river water that it will receive.
        let volumes: Vec<Vec<f64>> = (samples.volumes.iter())
            .map(|v| v.iter().zip(&arriving[day]).map(|(v, w)| v + w).collect())
            .collect();
        let of_day: Vec<Vec<f64>> = (solved.iter())
            .map(|row| row.iter().map(|s| s.income).collect())
            .collect();
        let value = |chances: &[f64]| {
            let mean: Vec<f64> = (0..count)
                .map(|n| chances.iter().zip(&of_day).map(|(p, row)| p * row[n]).sum())
                .collect();
            cuts_from_incomes(&samples.reservoirs, &volumes, &mean)
        };
        let values: Vec<_> = if day == 0 {
            vec![value(&outlook.initial)?]
        } else {
            (outlook.transitions[day - 1].iter())
                .map(|chances| value(chances))
                .collect::<Result<_, _>>()?
        };
        incomes.push(of_day);
        later.extend(before.replace(values));
    }
    incomes.reverse();
    later.reverse();
    let tonight = before.expect("a value before the first day").remove(0);
    Ok(FutureValue {
        tonight: samples.group(&tonight),
        excess: tonight.excess,
        later,
        incomes,
        largest_gap,
        unknown_gaps,
    })
}

/// Keeps the other threads from finishing a day whose result nobody will see.
struct StopOnPanic<'a>(&'a AtomicBool);

impl Drop for StopOnPanic<'_> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            self.0.store(true, Ordering::Relaxed);
        }
    }
}

/// Solve a day in every state from every sample.
fn schedules_of_day(
    day: usize,
    cases: &[ScheduleCase],
    samples: &StorageSamples,
    after: Option<&[SampledIncome]>,
    options: &SolveOptions,
    finished: &(dyn Fn() -> bool + Sync),
) -> Result<Vec<Vec<DayIncome>>, FutureError> {
    let count = samples.volumes.len();
    let next = AtomicUsize::new(0);
    let stop = AtomicBool::new(false);
    let found = Mutex::new(Vec::new());
    let failure = Mutex::new(None);
    let solve_one = |state: usize, n: usize| -> Result<DayIncome, FutureError> {
        let failed = |error| FutureError::Solve {
            day,
            state,
            volumes: (samples.reservoirs.iter().cloned())
                .zip(samples.volumes[n].iter().copied())
                .collect(),
            error,
        };
        let case = samples.start_from(&cases[state], n, after.map(|a| &a[state]));
        let problem = Problem::from_owned(case).map_err(|e| failed(invalid(e)))?;
        let solution = problem.solve(options).map_err(failed)?;
        let schedule = &solution.schedule;
        let parts = (problem.objective_components(schedule)).map_err(|e| failed(invalid(e)))?;
        let river_water = |r: usize| schedule.river_storage[r][0];
        Ok(DayIncome {
            income: samples.income(problem.case(), &parts, river_water),
            gap: solution.bound.ok().and_then(|b| b.gap).map(|g| g.absolute),
        })
    };
    let work = || {
        let _guard = StopOnPanic(&stop);
        while !stop.load(Ordering::Relaxed) {
            let task = next.fetch_add(1, Ordering::Relaxed);
            if task >= cases.len() * count {
                return;
            }
            let result = solve_one(task / count, task % count);
            let result = match result {
                Ok(income) if finished() => Ok(income),
                Ok(_) => Err(FutureError::Stopped),
                Err(error) => Err(error),
            };
            match result {
                Ok(income) => found.lock().unwrap().push((task, income)),
                Err(error) => {
                    stop.store(true, Ordering::Relaxed);
                    failure.lock().unwrap().get_or_insert(error);
                }
            }
        }
    };
    // The search of one schedule has threads of its own, which are idle part of the time.
    let processors = std::thread::available_parallelism().map_or(1, |n| n.get());
    std::thread::scope(|scope| {
        for _ in 0..processors.div_ceil(2) {
            scope.spawn(work);
        }
    });
    if let Some(error) = failure.into_inner().unwrap() {
        return Err(error);
    }
    let mut found = found.into_inner().unwrap();
    found.sort_by_key(|(task, _)| *task);
    let mut rows: Vec<Vec<DayIncome>> = cases.iter().map(|_| Vec::new()).collect();
    for (task, income) in found {
        rows[task / count].push(income);
    }
    Ok(rows)
}

impl StorageSamples {
    fn concerns(&self, group: &TerminalValueGroup) -> bool {
        let named = group.slices.iter().flat_map(|s| &s.cuts);
        named
            .flat_map(|cut| cut.storage.keys())
            .any(|name| self.reservoirs.contains(name))
    }

    /// Refuse a case in which the sampled water has no value of its own.
    fn check(&self, case: &ScheduleCase) -> Result<(), FutureError> {
        let invalid = |s: String| Err(FutureError::Input(s));
        for name in &self.reservoirs {
            if !case.system.reservoirs.iter().any(|r| r.name == *name) {
                return invalid(format!("the watercourse has no reservoir {name}"));
            }
        }
        for (river, to) in &self.transit_to {
            if !case.system.rivers.iter().any(|r| r.name == *river) {
                return invalid(format!("the watercourse has no river {river}"));
            }
            if !self.reservoirs.contains(to) {
                return invalid(format!(
                    "{to} receives water from {river}, but has no samples"
                ));
            }
        }
        for group in case.terminal_values.iter().filter(|g| self.concerns(g)) {
            for (river, to) in &group.transit_to {
                if self.transit_to.get(river).is_some_and(|lake| lake != to) {
                    return invalid(format!(
                        "the case and the samples send {river} to different lakes"
                    ));
                }
            }
            let cuts = group.slices.iter().flat_map(|s| &s.cuts);
            for name in cuts.flat_map(|cut| cut.storage.keys()) {
                if !self.reservoirs.contains(name) {
                    return invalid(format!(
                        "the value of sampled water depends on {name} too, so sample it as well"
                    ));
                }
            }
            if let Some(river) = group
                .transit_to
                .keys()
                .find(|r| !self.transit_to.contains_key(*r))
            {
                return invalid(format!(
                    "the samples do not say where the water of {river} goes"
                ));
            }
        }
        Ok(())
    }

    fn group(&self, value: &SampledIncome) -> TerminalValueGroup {
        TerminalValueGroup {
            name: "income of the days ahead".into(),
            slices: vec![PriceSlice {
                price: None,
                cuts: value.cuts.clone(),
            }],
            transit_to: self.transit_to.clone(),
        }
    }

    /// The case that starts from a sample, with the value of its water after the day.
    fn start_from(
        &self,
        case: &ScheduleCase,
        sample: usize,
        after: Option<&SampledIncome>,
    ) -> ScheduleCase {
        let mut case = case.clone();
        for reservoir in &mut case.system.reservoirs {
            if let Some(r) = self
                .reservoirs
                .iter()
                .position(|name| *name == reservoir.name)
            {
                reservoir.initial_storage = self.volumes[sample][r];
            }
        }
        if let Some(value) = after {
            case.terminal_values.retain(|g| !self.concerns(g));
            case.terminal_values.push(self.group(value));
        }
        case
    }

    /// Find all input errors before any schedule is solved. Returns the water at the start
    /// that each sampled reservoir will receive from rivers, m³.
    fn prepare(&self, case: &ScheduleCase, replaced: bool) -> Result<Vec<f64>, FutureError> {
        let count = self.volumes.len();
        let nothing = cuts_from_incomes(&self.reservoirs, &self.volumes, &vec![0.; count])?;
        for sample in 0..count {
            let start = self.start_from(case, sample, replaced.then_some(&nothing));
            if let Err(Error::Input(message)) = Problem::from_owned(start) {
                let volumes = &self.volumes[sample];
                return Err(FutureError::Input(format!(
                    "from the sampled volumes {volumes:.0?} m³: {message}"
                )));
            }
        }
        let problem = Problem::from_owned(self.start_from(case, 0, Some(&nothing)))?;
        let lakes = &problem.case().system.reservoirs;
        let water = |name: &String| {
            let r = lakes.iter().position(|lake| lake.name == *name).unwrap();
            problem.problem.river_water(r, false).constant
        };
        Ok(self.reservoirs.iter().map(water).collect())
    }

    /// Income of a day with the value of all sampled water that it leaves. The objective
    /// counts the change of that value, so we add the value at the start.
    fn income(
        &self,
        case: &ScheduleCase,
        parts: &ObjectiveComponents,
        water: impl Fn(usize) -> f64,
    ) -> f64 {
        let mut income = parts.total();
        let mut grouped = Vec::new();
        let mut destined = Vec::new();
        for (group, found) in case.terminal_values.iter().zip(&parts.terminal_income) {
            if self.concerns(group) {
                income += found.end_value - found.change;
                grouped.extend(
                    group
                        .slices
                        .iter()
                        .flat_map(|s| &s.cuts)
                        .flat_map(|c| c.storage.keys()),
                );
                destined.extend(group.transit_to.keys());
            }
        }
        for lake in &case.system.reservoirs {
            if self.reservoirs.contains(&lake.name) && !grouped.contains(&&lake.name) {
                income += lake.water_value * lake.initial_storage;
            }
        }
        for (r, river) in case.system.rivers.iter().enumerate() {
            if self.transit_to.contains_key(&river.name) && !destined.contains(&&river.name) {
                income += river.water_value * water(r);
            }
        }
        income
    }
}
