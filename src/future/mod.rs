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
pub(crate) mod persistence;

use crate::{
    Error, PriceSlice, Problem, ScheduleCase, SolveError, SolveOptions, StorageCoefficient,
    TerminalValueGroup, WaterValueCut,
};
use chain::{Outlook, expected};
use cuts::{SampledIncome, StorageSamples};
use std::collections::BTreeMap;
use std::sync::{
    Mutex,
    atomic::{AtomicBool, AtomicUsize, Ordering},
};

/// Accuracy to which cases must agree on the water in their rivers at the start, m³.
const RIVER_WATER: f64 = 1.;

/// The value of stored water before days that are uncertain.
#[derive(Clone, Debug)]
pub struct FutureValue {
    /// What the water left tonight is worth, on the day before the outlook.
    pub tonight: SampledIncome,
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
    /// Any other failure outside the schedules.
    Failed(Error),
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
            Self::Failed(error) => write!(f, "{error}"),
            Self::Stopped => write!(f, "stopped by the caller"),
        }
    }
}

impl std::error::Error for FutureError {}

impl From<Error> for FutureError {
    fn from(error: Error) -> Self {
        match error {
            Error::Input(message) => Self::Input(message),
            other => Self::Failed(other),
        }
    }
}

/// A later day, checked before any schedule is solved.
struct Day {
    /// By state.
    cases: Vec<ScheduleCase>,
    /// The samples with the river water at the start that each reservoir will receive. The
    /// cuts of the day before value a lake together with that water.
    with_rivers: StorageSamples,
}

/// Compute what water is worth tonight, day by day from the last.
///
/// `case_of(day, state)` gives the case of a day, both from 0, with the prices and inflows of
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
    outlook: &Outlook,
    case_of: impl Fn(usize, usize) -> Result<ScheduleCase, Error>,
    samples: &StorageSamples,
    options: &SolveOptions,
    progress: &(dyn Fn(usize, usize) -> bool + Sync),
) -> Result<FutureValue, FutureError> {
    options.validate()?;
    let (states, count) = (outlook.states(), samples.volumes.len());
    let days = (0..outlook.days())
        .map(|day| samples.day(day, states, |state| case_of(day, state)))
        .collect::<Result<Vec<_>, _>>()?;
    let total = days.len() * states * count;
    let done = AtomicUsize::new(0);
    let mut largest_gap = 0_f64;
    let mut unknown_gaps = 0;
    // From the last day to the first. The values are those before each day.
    let mut incomes = Vec::new();
    let mut values: Vec<Vec<SampledIncome>> = Vec::new();
    for (k, day) in days.iter().enumerate().rev() {
        let after = values.last();
        let solved = in_parallel(states * count, &|task| {
            let (state, n) = (task / count, task % count);
            let case = samples.start_from(&day.cases[state], n, after.map(|a| &a[state]));
            let found = solve(case, samples, options).map_err(|error| FutureError::Solve {
                day: k,
                state,
                volumes: samples.named(n),
                error,
            })?;
            if progress(done.fetch_add(1, Ordering::Relaxed) + 1, total) {
                Ok(found)
            } else {
                Err(FutureError::Stopped)
            }
        })?;
        for (_, gap) in &solved {
            match gap {
                Some(gap) => largest_gap = largest_gap.max(*gap),
                None => unknown_gaps += 1,
            }
        }
        let of_day: Vec<Vec<f64>> = (solved.chunks(count))
            .map(|row| row.iter().map(|(income, _)| *income).collect())
            .collect();
        let value = |chances: &[f64]| day.with_rivers.value(&expected(chances, &of_day));
        values.push(if k == 0 {
            vec![value(&outlook.probabilities(0))?]
        } else {
            let step = outlook.transitions()[k - 1].iter();
            step.map(|p| value(p)).collect::<Result<_, _>>()?
        });
        incomes.push(of_day);
    }
    incomes.reverse();
    let tonight = values.pop().expect("an outlook has a day").remove(0);
    values.reverse();
    Ok(FutureValue {
        tonight,
        later: values,
        incomes,
        largest_gap,
        unknown_gaps,
    })
}

/// Income from a day on, and the distance to its bound if that is known.
fn solve(
    case: ScheduleCase,
    samples: &StorageSamples,
    options: &SolveOptions,
) -> Result<(f64, Option<f64>), SolveError> {
    let problem = Problem::from_owned(case)?;
    let solution = problem.solve(options)?;
    let parts = problem.objective_components(&solution.schedule)?;
    // The objective counts the change in the value of water. Add that of the sampled water
    // at the start.
    let groups = problem.case().terminal_values.iter();
    let at_start: f64 = (groups.zip(&parts.terminal_income))
        .filter(|(group, _)| samples.concerns(group))
        .map(|(_, income)| income.end_value - income.change)
        .sum();
    let gap = solution.bound.ok().and_then(|b| b.gap).map(|g| g.absolute);
    Ok((parts.total() + at_start, gap))
}

/// Keeps the other threads from finishing tasks whose result nobody will see.
struct StopOnPanic<'a>(&'a AtomicBool);

impl Drop for StopOnPanic<'_> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            self.0.store(true, Ordering::Relaxed);
        }
    }
}

/// The results of `task(0)` to `task(count - 1)`, or the first error, after which no other
/// task starts.
fn in_parallel<T: Send, E: Send>(
    count: usize,
    task: &(dyn Fn(usize) -> Result<T, E> + Sync),
) -> Result<Vec<T>, E> {
    let next = AtomicUsize::new(0);
    let stop = AtomicBool::new(false);
    let found = Mutex::new(Vec::new());
    let failure = Mutex::new(None);
    let work = || {
        let _guard = StopOnPanic(&stop);
        while !stop.load(Ordering::Relaxed) {
            let n = next.fetch_add(1, Ordering::Relaxed);
            if n >= count {
                return;
            }
            match task(n) {
                Ok(result) => found.lock().unwrap().push((n, result)),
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
    found.sort_by_key(|(n, _)| *n);
    Ok(found.into_iter().map(|(_, result)| result).collect())
}

impl StorageSamples {
    /// The cases of a day by state. Finds all input errors before any schedule is solved.
    fn day(
        &self,
        day: usize,
        states: usize,
        case_of: impl Fn(usize) -> Result<ScheduleCase, Error>,
    ) -> Result<Day, FutureError> {
        let mut cases = Vec::new();
        let mut water: Vec<Vec<f64>> = Vec::new();
        for state in 0..states {
            let found = case_of(state)
                .and_then(|case| self.with_cuts(case))
                .and_then(|case| Ok((self.river_water(&case)?, case)));
            let (arriving, case) = found.map_err(|error| match error {
                Error::Input(message) => {
                    FutureError::Input(format!("day {day} in state {state}: {message}"))
                }
                other => other.into(),
            })?;
            water.push(arriving);
            cases.push(case);
        }
        let differs = |a: &f64, b: &f64| (a - b).abs() > RIVER_WATER;
        if (water.iter()).any(|w| w.iter().zip(&water[0]).any(|(a, b)| differs(a, b))) {
            return Err(FutureError::Input(format!(
                "the states of day {day} start with different water in the rivers"
            )));
        }
        Ok(Day {
            cases,
            with_rivers: self.with_more(&water[0]),
        })
    }

    fn named(&self, sample: usize) -> BTreeMap<String, f64> {
        (self.reservoirs.iter().cloned())
            .zip(self.volumes[sample].iter().copied())
            .collect()
    }

    fn concerns(&self, group: &TerminalValueGroup) -> bool {
        lakes_of(group).any(|name| self.reservoirs.contains(name))
    }

    /// The case with cuts for all sampled water, and with no other water in these cuts.
    fn with_cuts(&self, mut case: ScheduleCase) -> Result<ScheduleCase, Error> {
        let invalid = |s: String| Err(Error::Input(s));
        for group in case.terminal_values.iter().filter(|g| self.concerns(g)) {
            if let Some(name) = lakes_of(group).find(|name| !self.reservoirs.contains(name)) {
                return invalid(format!(
                    "the value of sampled water depends on {name} too, so sample it as well"
                ));
            }
            for (river, lake) in &group.transit_to {
                if self.transit_to.get(river) != Some(lake) {
                    return invalid(format!(
                        "the case counts the water of {river} with {lake}, but the samples do not"
                    ));
                }
            }
        }
        for name in &self.reservoirs {
            let Some(lake) = case.system.reservoirs.iter().find(|r| r.name == *name) else {
                return invalid(format!("the watercourse has no reservoir {name}"));
            };
            let groups = &mut case.terminal_values;
            let group = match groups.iter().position(|g| lakes_of(g).any(|n| n == name)) {
                Some(k) => &mut groups[k],
                None => {
                    let slope = StorageCoefficient::per_cubic_metre(0., lake.water_value);
                    let cut = WaterValueCut {
                        rhs: 0.,
                        storage: BTreeMap::from([(name.clone(), slope)]),
                        inflow_per_mm3: BTreeMap::new(),
                    };
                    groups.push(TerminalValueGroup {
                        name: format!("water value of {name}"),
                        slices: vec![PriceSlice {
                            price: None,
                            cuts: vec![cut],
                        }],
                        transit_to: BTreeMap::new(),
                    });
                    groups.last_mut().unwrap()
                }
            };
            for (river, _) in self.transit_to.iter().filter(|(_, to)| *to == name) {
                let Some(reach) = case.system.rivers.iter().find(|r| r.name == *river) else {
                    return invalid(format!("the watercourse has no river {river}"));
                };
                let counted = (group.transit_to.insert(river.clone(), name.clone())).is_some();
                if !counted && reach.water_value != 0. && reach.water_value != lake.water_value {
                    return invalid(format!(
                        "water in {river} counts with {name}, so it cannot have another value"
                    ));
                }
            }
        }
        Ok(case)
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
            case.terminal_values.push(value.value.clone());
        }
        case
    }

    /// The water at the start that each sampled reservoir will receive from rivers, m³.
    /// Checks the case from every sample.
    fn river_water(&self, case: &ScheduleCase) -> Result<Vec<f64>, Error> {
        let mut water = Vec::new();
        for (sample, volumes) in self.volumes.iter().enumerate() {
            let problem = Problem::from_owned(self.start_from(case, sample, None));
            let problem = problem.map_err(|error| match error {
                Error::Input(message) => Error::Input(format!(
                    "from the sampled volumes {volumes:.0?} m³: {message}"
                )),
                other => other,
            })?;
            let lakes = &problem.case().system.reservoirs;
            let arriving = |name: &String| {
                let r = lakes.iter().position(|lake| lake.name == *name).unwrap();
                problem.problem.river_water(r, false).constant
            };
            water = self.reservoirs.iter().map(arriving).collect();
        }
        Ok(water)
    }
}

/// The reservoirs whose water a group values.
fn lakes_of(group: &TerminalValueGroup) -> impl Iterator<Item = &String> {
    let cuts = group.slices.iter().flat_map(|s| &s.cuts);
    cuts.flat_map(|cut| cut.storage.keys())
}
