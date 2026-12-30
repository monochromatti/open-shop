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
    let first = log.first_verified.expect("a verified schedule");
    assert!(first <= log.elapsed);
    let times: Vec<_> = log.events.iter().map(|e| e.elapsed).collect();
    assert!(times.is_sorted() && times.last().is_none_or(|&t| t <= log.elapsed));
    // The first verified time is that of the first verified step.
    let verified = |e: &&SearchEvent| e.result.as_ref().is_ok_and(|t| t.verified);
    let first_step = log.events.iter().find(verified).unwrap();
    assert_eq!(first, first_step.elapsed);
    // The search returns its best verified step.
    let best = verified_objectives(log)
        .into_iter()
        .fold(f64::NEG_INFINITY, f64::max);
    assert_eq!(best, solution.schedule.objective);
}

#[test]
fn cold_and_warm_logs_time_the_returned_verified_schedule() {
    let options = SolveOptions::default();
    let case = cascade();
    let problem = Problem::new(&case).unwrap();

    let cold = problem.solve(&options).unwrap();
    check_log(&cold, &problem);

    let search = problem.search(&options).start(&cold.schedule);
    let warm = search.run().unwrap();
    check_log(&warm, &problem);
    let first = &warm.log.events[0];
    assert_eq!(first.step, SearchStep::WarmStart);
    assert!(first.result.as_ref().unwrap().verified, "{first}");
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

#[test]
fn an_observer_hears_of_every_step_as_it_finishes() {
    let case = cascade();
    let problem = Problem::new(&case).unwrap();
    let options = SolveOptions::default();
    let started = std::time::Instant::now();
    let mut heard = Vec::new();
    let solution = problem
        .search(&options)
        .observe(|event| heard.push((started.elapsed(), event.to_string())))
        .run()
        .unwrap();
    let logged: Vec<_> = solution.log.events.iter().map(|e| e.to_string()).collect();
    let (times, told): (Vec<_>, Vec<_>) = heard.into_iter().unzip();
    assert_eq!(told, logged);
    // Not all at once, at the end.
    assert!(times[0] < solution.log.events[1].elapsed || logged.len() < 3);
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
    let error = search.observe(|_| heard += 1).run().unwrap_err();
    let search = error.search().expect("the search began");
    assert_eq!(search.log.events.len(), heard);
    assert!(search.log.first_verified.is_none());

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
    let start = search.log.events[0].result.as_ref().unwrap();
    assert_eq!(start.worst.as_ref().unwrap().name, "Summer storage");
    // The message carries the same evidence.
    let message = error.to_string();
    assert!(message.contains("Summer storage is"), "{message}");
    assert!(message.contains("below its limit at hour 1"), "{message}");
    assert!(format!("{error:?}").len() < 1000);
    assert!(matches!(
        Error::from(error),
        Error::Infeasible(_) | Error::NoSolution(_)
    ));
}

#[test]
fn an_invalid_start_is_an_input_error() {
    let case = reservoir_case();
    let problem = Problem::new(&case).unwrap();
    let options = SolveOptions::default();
    let result = problem.search(&options).start(Controls::default()).run();
    assert!(matches!(result, Err(SolveError::Input(_))));
}
