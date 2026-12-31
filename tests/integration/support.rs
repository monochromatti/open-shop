//! Cases and checks that the test modules share. A module states only what
//! differs from these defaults, so that a test shows the values it depends on.
use straum::*;

/// Level of a lake that does not change with its storage, m.
pub fn flat(elevation: f64) -> StorageCurve {
    sloping(elevation, 0.)
}

/// Level `elevation + slope · V` in m for storage V in m³.
pub fn sloping(elevation: f64, slope: f64) -> StorageCurve {
    StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation,
        slope,
        curvature: 0.,
    }
}

/// A half-full reservoir of 1 hm³ without inflow or water value.
pub fn lake(name: &str, level: StorageCurve) -> Reservoir {
    Reservoir {
        name: name.into(),
        storage: Bounds::new(0., 1e6),
        initial_storage: 5e5,
        level,
        inflow: Default::default(),
        water_value: 0.,
        history: Default::default(),
    }
}

/// The sea at a constant level, m.
pub fn sea(level: f64) -> Boundary {
    Boundary {
        name: "Sea".into(),
        head: level.into(),
    }
}

/// A river without delay, inflow or water value.
pub fn river(name: &str, source: &str, target: &str, capacity: f64) -> River {
    River {
        name: name.into(),
        source: source.into(),
        target: target.into(),
        capacity,
        minimum_flow: 0.,
        switching: Default::default(),
        transport: RiverTransport::Fixed { delay: 0. },
        allocation: 1.,
        inflow: 0.0.into(),
        water_value: 0.,
        history: Default::default(),
    }
}

/// A verified schedule of the case.
pub fn solve(case: &ScheduleCase) -> VerifiedSchedule {
    try_solve(case).unwrap()
}

/// What the solver returns, if a verified schedule was found.
pub fn try_solve(case: &ScheduleCase) -> Result<VerifiedSchedule, SolveError> {
    let solution = Problem::new(case)?.solve(&SolveOptions::default())?;
    Ok(solution.schedule)
}

/// Whether the search ends without a schedule, proven to be impossible or not.
pub fn unsolved(case: &ScheduleCase) -> bool {
    matches!(
        try_solve(case),
        Err(SolveError::Infeasible { .. } | SolveError::NoSolution(_))
    )
}

/// What became of the start of a search.
pub fn warm_start(log: &SearchLog) -> &Trial {
    assert_eq!(log.events[0].step, SearchStep::WarmStart);
    log.events[0].result.as_ref().unwrap()
}

/// The physical response of the case to prescribed controls.
pub fn reconstruct(case: &ScheduleCase, controls: &Controls) -> Schedule {
    let problem = Problem::new(case).unwrap();
    problem.reconstruct(controls).unwrap()
}

/// Replay a schedule on finer time steps, where it has to stay feasible and
/// change by less than the default accuracy.
pub fn replay_finer(problem: &Problem<'_>, schedule: &Schedule) -> Schedule {
    let (fine, error) = problem
        .validate_replay(schedule, &TimeAccuracy::default())
        .unwrap();
    assert!(fine.validation.feasible, "{:?}", fine.validation);
    assert!(error.converged(), "{error:?}");
    fine
}

/// Whether the case is refused before any optimization.
pub fn rejected(case: &ScheduleCase) -> bool {
    matches!(Problem::new(case), Err(Error::Input(_)))
}

/// Give a reservoir one inflow (m³/s) for each operating interval.
pub fn set_inflow(case: &mut ScheduleCase, name: &str, rates: Vec<f64>) {
    let mut lakes = case.system.reservoirs.iter_mut();
    let lake = lakes.find(|r| r.name == name).unwrap();
    lake.inflow = Series::on_grid(&case.grid, rates);
}

/// Keep a unit running, or stopped, throughout.
pub fn held(unit: &str, on: bool) -> Limit {
    let limit = Limit::new(format!("{unit} state"), Quantity::running(unit));
    limit.equal(f64::from(on))
}

/// Prescribe the state of a unit in each interval.
pub fn prescribe(case: &mut ScheduleCase, unit: &str, on: Vec<bool>) {
    let states = on.into_iter().map(f64::from).collect();
    let mut limit = held(unit, true);
    limit = limit.equal(Series::on_grid(&case.grid, states));
    case.limits.retain(|l| l.name != limit.name);
    case.limits.push(limit);
}

/// Leave the states of all units to the search.
pub fn free_units(case: &mut ScheduleCase) {
    case.limits.retain(|l| !l.name.ends_with(" state"));
}

/// Replace all limits but the prescribed states of units, which come last.
pub fn set_limits(case: &mut ScheduleCase, limits: Vec<Limit>) {
    let states = std::mem::replace(&mut case.limits, limits);
    let states = states.into_iter().filter(|l| l.name.ends_with(" state"));
    case.limits.extend(states);
}

/// A unit of 5 to 20 m³/s and 25 MW that falls 80 m from a lake to the sea,
/// and has to run for one hour.
pub fn reservoir_case() -> ScheduleCase {
    ScheduleCase {
        limits: vec![held("Unit", true)],
        ..ScheduleCase::new(
            HydroSystem {
                reservoirs: vec![Reservoir {
                    storage: Bounds::new(1e6, 4e6),
                    initial_storage: 3e6,
                    water_value: 0.001,
                    ..lake("Lake", sloping(40., 20e-6))
                }],
                boundaries: vec![sea(20.)],
                plants: vec![Plant::new("Station", "Lake", "Sea")],
                units: vec![Unit::new(
                    "Unit",
                    "Station",
                    Bounds::new(5., 20.),
                    Bounds::new(1., 25.),
                    Bounds::new(35., 105.),
                    Efficiency::constant(0.9),
                )],
                ..Default::default()
            },
            vec![0., 1.],
            vec![100.],
        )
    }
}

/// A limit on the change per hour.
pub fn rate(name: &str, quantity: Quantity) -> Limit {
    Limit::new(name, quantity).measure(Measure::Rate)
}

/// A verified schedule whose finite bound reached the requested gap.
pub struct ReachedSchedule {
    pub schedule: VerifiedSchedule,
    pub bound: ObjectiveBound,
}

/// A solve with a gap that has to reach it.
pub trait Reached {
    fn reached(self, gap: f64) -> ReachedSchedule;
}
impl Reached for Solution {
    fn reached(self, gap: f64) -> ReachedSchedule {
        let schedule = self.schedule;
        let bound = self.bound.expect("a finite bound");
        assert!(bound.gap.unwrap().relative <= gap, "{bound:?}");
        ReachedSchedule { schedule, bound }
    }
}

/// Default options with a target relative gap.
pub fn with_gap(gap: f64) -> SolveOptions {
    SolveOptions {
        max_relative_gap: Some(gap),
        ..Default::default()
    }
}
