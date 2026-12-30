//! A limit without bounds reads a schedule in any window, as limits do.
use crate::support::*;
use Quantity::{Level, Storage};
use straum::*;

fn read(quantity: Quantity) -> Limit {
    Limit::new(format!("{quantity:?}"), quantity)
}

fn flow(through: &[&str]) -> Quantity {
    let through = through.iter().map(|n| n.to_string()).collect();
    let inflow = Series::Constant(0.);
    Quantity::Flow {
        through,
        arriving: vec![],
        inflow,
    }
}

fn cascade() -> ScheduleCase {
    serde_json::from_str(include_str!("../../examples/data/cascade.json")).unwrap()
}

#[test]
fn a_schedule_with_a_changed_grid_is_not_read() {
    let case = cascade();
    let problem = SchedulingProblem::new(&case).unwrap();
    let mut schedule = solve(&case).into_inner();
    let end = schedule.grid.len() - 1;
    schedule.grid[end - 1] = (schedule.grid[end - 1] + schedule.grid[end]) / 2.;
    let level = [read(Level("Upper A".into()))];
    assert!(problem.observe(&schedule, &level).is_err());
}

#[test]
fn readings_equal_what_limits_report() {
    let mut case = cascade();
    let periods = Window::Periods(vec![0., 1., 2., 3.]);
    case.limits = vec![
        read(Quantity::Power(vec!["Station A".into(), "B".into()])),
        read(flow(&["Main", "River B"])).window(periods.clone()),
        read(flow(&["River A", "Lower"]))
            .measure(Measure::Change)
            .window(periods),
        read(Storage("Forebay".into()))
            .measure(Measure::Change)
            .window(Window::Intervals),
        read(Storage("Upper B".into())).measure(Measure::Rate),
        read(Level("Upper A".into())).at(2.),
        read(flow(&["A"])).measure(Measure::Rate),
    ];
    let schedule = solve(&case);
    let problem = SchedulingProblem::new(&case).unwrap();
    let seen = problem.observe(&schedule, &case.limits).unwrap();
    for (seen, limit) in seen.iter().zip(&schedule.limits) {
        assert!(
            !limit.windows.is_empty() && seen.windows == limit.windows,
            "{}",
            limit.name
        );
        for (a, b) in seen.values.iter().zip(&limit.values) {
            assert!(
                (a - b).abs() <= 1e-6 * b.abs().max(1.),
                "{}: {a} {b}",
                limit.name
            );
        }
    }
}

#[test]
fn a_course_is_read_on_the_steps_of_the_schedule() {
    let case = cascade();
    let (problem, schedule) = (SchedulingProblem::new(&case).unwrap(), solve(&case));
    let level = read(Level("Forebay".into())).always();
    let range = read(Level("Forebay".into()))
        .measure(Measure::Range)
        .between(0., 3.);
    let readings = [
        read(Storage("Forebay".into())),
        read(flow(&["Main"])).always(),
        level,
        range,
    ];
    let [storage, tunnel, level, range] = problem
        .observe(&schedule, &readings)
        .unwrap()
        .try_into()
        .unwrap();
    assert_eq!(storage.values, schedule.storage[2]);
    assert!(storage.windows.iter().all(|[a, b]| a == b));
    assert_eq!(tunnel.values, schedule.tunnel_flow[0]);
    assert!(tunnel.windows.windows(2).all(|w| w[0][1] == w[1][0]));
    let highest = level
        .values
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    let lowest = level.values.iter().copied().fold(f64::INFINITY, f64::min);
    assert!((range.values[0] - (highest - lowest)).abs() < 1e-9);
    // A held state changes from one interval to the next, and not within one.
    let running = read(Quantity::Running("A".into()));
    let change = running.clone().measure(Measure::Change);
    let still = running.clone().measure(Measure::Range);
    let [running, change, still] = problem
        .observe(&schedule, &[running, change, still])
        .unwrap()
        .try_into()
        .unwrap();
    assert_eq!(change.windows, running.windows[1..]);
    let steps = running.values.windows(2).map(|v| v[1] - v[0]);
    assert!(steps.eq(change.values) && still.values.iter().all(|v| *v == 0.));
    for limit in [
        read(Storage("Forebay".into())).between(0., 4.),
        read(Storage("Pond".into())),
    ] {
        assert!(matches!(
            problem.observe(&schedule, &[limit]),
            Err(Error::Input(_))
        ));
    }
}

#[test]
fn head_is_the_mean_level_difference_in_each_interval() {
    // The tide rises at hour 1, while the level of the lake falls.
    let mut case = reservoir_case();
    (case.grid, case.prices) = (vec![0., 1., 2.], Series::Constant(100.));
    case.system.boundaries[0].head = Series::steps(vec![0., 1.], vec![20., 22.]);
    let (problem, schedule) = (SchedulingProblem::new(&case).unwrap(), solve(&case));
    let head = read(Quantity::Head {
        from: "Lake".into(),
        to: "Sea".into(),
    });
    let level = read(Level("Lake".into())).always();
    let [head, level] = problem
        .observe(&schedule, &[head, level])
        .unwrap()
        .try_into()
        .unwrap();
    let points: Vec<(f64, f64)> = level
        .windows
        .iter()
        .map(|w| w[0])
        .zip(level.values)
        .collect();
    for ([a, b], (value, tide)) in head.windows.iter().zip(head.values.iter().zip([20., 22.])) {
        let inside = points.windows(2).filter(|p| *a <= p[0].0 && p[1].0 <= *b);
        let area: f64 = inside
            .map(|p| (p[1].0 - p[0].0) * (p[0].1 + p[1].1) / 2.)
            .sum();
        assert!((value - (area / (b - a) - tide)).abs() < 1e-9, "{head:?}");
    }
}
