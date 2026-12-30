//! What a search tells of its steps, and leaves behind when it fails.
use crate::support::*;
use straum::*;

fn cascade() -> ScheduleCase {
    serde_json::from_str(include_str!("../../examples/data/cascade.json")).unwrap()
}

/// Objectives of verified schedules produced by the recorded steps.
fn verified_objectives(log: &SearchLog) -> Vec<f64> {
    let trials = log.events.iter().filter_map(|e| e.result.as_ref().ok());
    trials.filter(|t| t.verified).map(|t| t.objective).collect()
}

fn check_log(solution: &Solution, problem: &Problem<'_>) {
    replay_finer(problem, &solution.schedule);

    let log = &solution.log;
    let times: Vec<_> = log.events.iter().map(|e| e.elapsed).collect();
    assert!(times.is_sorted() && times.last().is_none_or(|&t| t <= log.elapsed));
    assert!(times.contains(&log.first_verified().unwrap()));
    // The search returns its best verified step.
    let best = verified_objectives(log)
        .into_iter()
        .fold(f64::NEG_INFINITY, f64::max);
    assert_eq!(best, solution.schedule.objective);
}

#[test]
fn progress_and_log_tell_of_each_step_as_it_finishes() {
    let options = SolveOptions::default();
    let case = cascade();
    let problem = Problem::new(&case).unwrap();

    let started = std::time::Instant::now();
    let mut heard = Vec::new();
    let search = problem.search(&options);
    let search = search.progress(|event| heard.push((started.elapsed(), event.to_string())));
    let cold = search.run().unwrap();
    check_log(&cold, &problem);
    let (times, told): (Vec<_>, Vec<_>) = heard.into_iter().unzip();
    let logged: Vec<_> = cold.log.events.iter().map(|e| e.to_string()).collect();
    assert_eq!(told, logged);
    // Not all at once, at the end.
    assert!(times[0] < cold.log.events.last().unwrap().elapsed);

    let search = problem.search(&options).start(&cold.schedule);
    let warm = search.run().unwrap();
    check_log(&warm, &problem);
    assert!(warm_start(&warm.log).verified);
}

#[test]
fn ordinary_solve_improves_on_its_first_verified_schedule() {
    let case: ScheduleCase =
        serde_json::from_str(include_str!("../../examples/data/tabulated_cascade.json")).unwrap();
    let problem = Problem::new(&case).unwrap();
    let solution = problem.solve(&SolveOptions::default()).unwrap();
    check_log(&solution, &problem);
    assert!(solution.schedule.objective > verified_objectives(&solution.log)[0]);
}

/// A lake that needs its only unit off, which a limit keeps running.
fn drained_case() -> ScheduleCase {
    let mut case = reservoir_case();
    free_units(&mut case);
    prescribe(&mut case, "Unit", vec![true]);
    let lake = &case.system.reservoirs[0];
    let kept = Limit::new("Summer storage", Quantity::storage("Lake"));
    let least = lake.initial_storage - 1000.;
    case.limits.push(kept.always().min(least));
    case
}

#[test]
fn a_failed_search_tells_what_its_nearest_attempt_breaks() {
    let case = drained_case();
    let problem = Problem::new(&case).unwrap();
    let options = SolveOptions::default();
    let controls = Controls {
        commitment: vec![vec![true]],
        unit_flow: vec![vec![10.]],
        ..Default::default()
    };
    let mut heard = 0;
    let search = problem.search(&options).start(controls.clone());
    let error = search.progress(|_| heard += 1).run().unwrap_err();
    let search = error.search().expect("the search began");
    assert_eq!(search.log.events.len(), heard);
    assert!(search.log.first_verified().is_none());

    let nearest = search
        .nearest
        .as_ref()
        .expect("the start was reconstructed");
    let worst = &nearest.violations[0];
    assert_eq!((worst.name.as_str(), worst.unit), ("Summer storage", "m³"));
    let volume = nearest.schedule.storage[0].last().unwrap();
    let least = case.system.reservoirs[0].initial_storage - 1000.;
    assert!((worst.amount - (volume - least)).abs() < 1e-6, "{worst}");
    assert_eq!(worst.time, 1.);
    assert_eq!(
        warm_start(&search.log).worst.as_ref().unwrap().name,
        "Summer storage"
    );
    // No attempt came closer.
    let trials = search
        .log
        .events
        .iter()
        .filter_map(|e| e.result.as_ref().ok());
    for other in trials.filter_map(|t| t.worst.as_ref()) {
        assert!(worst.relative <= other.relative * (1. + 1e-6), "{other}");
    }
    assert!(error.to_string().contains(&worst.to_string()), "{error}");
}

#[test]
fn a_start_of_other_times_or_objects_is_an_input_error() {
    let mut case = reservoir_case();
    case.grid = vec![0., 1., 3.];
    let schedule = solve(&case);
    case.grid = vec![0., 2., 3.];
    let problem = Problem::new(&case).unwrap();
    let options = SolveOptions::default();
    let moved = problem.search(&options).start(&schedule).run();
    assert!(matches!(moved, Err(SolveError::Input(m)) if m.contains("start_for")));
    let mut controls = solve(&case).controls().unwrap();
    controls.reserve_capacity = Some(ReserveCapacity {
        up: vec![vec![vec![1.]]],
        down: vec![],
    });
    let reserved = problem.search(&options).start(controls).run();
    assert!(matches!(reserved, Err(SolveError::Input(_))));
    let empty = problem.search(&options).start(Controls::default()).run();
    assert!(matches!(empty, Err(SolveError::Input(_))));
}
