use openshop::{ScheduleCase, SchedulingProblem, SearchStep, SolveOptions, SolveReport};

fn cascade() -> ScheduleCase {
    serde_json::from_str(include_str!("../../examples/data/cascade.json")).unwrap()
}

/// Objectives of verified schedules produced by the recorded steps.
fn verified_objectives(report: &SolveReport) -> Vec<f64> {
    report
        .events
        .iter()
        .filter_map(|event| match &event.step {
            SearchStep::WarmStart(trial)
            | SearchStep::InitialPlan(trial)
            | SearchStep::Dispatch(trial)
            | SearchStep::Refinement(trial) => trial.filter(|t| t.verified).map(|t| t.objective),
            SearchStep::Proposal { .. } => None,
        })
        .collect()
}

fn check_report(report: &SolveReport, options: &SolveOptions, problem: &SchedulingProblem<'_>) {
    let schedule = &report.schedule;
    assert!(schedule.validation.feasible, "{:?}", schedule.validation);
    let (fine, error) = problem
        .validate_replay(schedule, &options.time_accuracy)
        .unwrap();
    assert!(fine.validation.feasible && error.converged());

    let first = report
        .first_verified
        .expect("a verified schedule was returned");
    assert!(first <= report.elapsed);
    let times: Vec<_> = report.events.iter().map(|e| e.elapsed).collect();
    assert!(times.is_sorted() && times.last().is_none_or(|&t| t <= report.elapsed));
    // The first verified time is that of the first verified step.
    let first_step = report
        .events
        .iter()
        .find(|e| {
            matches!(&e.step,
            SearchStep::WarmStart(Some(t)) | SearchStep::InitialPlan(Some(t))
            | SearchStep::Dispatch(Some(t)) | SearchStep::Refinement(Some(t)) if t.verified)
        })
        .unwrap();
    assert_eq!(first_step.elapsed, first);
    // The search returns its best verified step.
    let best = verified_objectives(report)
        .into_iter()
        .fold(f64::NEG_INFINITY, f64::max);
    assert_eq!(best, schedule.objective);
}

#[test]
fn cold_and_warm_reports_time_the_returned_verified_schedule() {
    let options = SolveOptions {
        time_limit: 10.,
        ..Default::default()
    };
    let case = cascade();
    let mut problem = SchedulingProblem::new(&case).unwrap();

    let cold = problem.solve_report(&options).unwrap();
    check_report(&cold, &options, &problem);
    assert!(
        cold.events
            .iter()
            .any(|e| matches!(e.step, SearchStep::Proposal { .. })),
        "{:#?}",
        cold.events
    );

    let warm = problem.solve_report(&options).unwrap();
    check_report(&warm, &options, &problem);
    assert!(
        matches!(warm.events[0].step, SearchStep::WarmStart(Some(t)) if t.verified),
        "{:#?}",
        warm.events
    );
}

#[test]
fn ordinary_solve_refines_the_first_verified_water_plan() {
    let case: ScheduleCase =
        serde_json::from_str(include_str!("../../examples/data/tabulated_cascade.json")).unwrap();
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let options = SolveOptions::default();
    let report = problem.solve_report(&options).unwrap();
    check_report(&report, &options, &problem);
    let first = verified_objectives(&report)[0];
    // The full-grid assignment meets the limits after restoration, and
    // refinement still strictly improves revenue with those same turbines running.
    assert!(report.schedule.objective > first);
    assert!(report.events.iter().any(|e| matches!(
        e.step, SearchStep::Dispatch(Some(t)) | SearchStep::Refinement(Some(t))
            if t.verified && t.objective > first
    )));
}
