//! A reading measures a schedule as a limit with the same reading does.
use crate::support::*;
use openshop::*;

fn cascade() -> ScheduleCase {
    serde_json::from_str(include_str!("../../examples/data/cascade.json")).unwrap()
}

fn names(names: &[&str]) -> Vec<String> {
    names.iter().map(|n| n.to_string()).collect()
}

fn flow(through: &[&str], arriving: &[&str]) -> Quantity {
    Quantity::Flow {
        through: names(through),
        arriving: names(arriving),
        inflow: Series::Constant(0.),
    }
}

#[test]
fn readings_equal_what_limits_report() {
    let readings = [
        Reading::new(Quantity::Power(names(&["Station A", "B"]))),
        Reading::new(flow(&["Main"], &["Combined"])).window(Window::Periods(vec![0., 1., 3.])),
        Reading::new(flow(&["River A", "Lower"], &[]))
            .measure(Measure::Change)
            .window(Window::Periods(vec![0., 1., 2., 3.])),
        Reading::new(Quantity::Storage("Forebay".into()))
            .measure(Measure::Change)
            .window(Window::Intervals),
        Reading::new(Quantity::Storage("Upper B".into())).measure(Measure::Rate),
        Reading::new(Quantity::Level("Upper A".into())).window(Window::At(2.)),
        Reading::new(flow(&["A"], &[])).measure(Measure::Rate),
    ];
    let mut case = cascade();
    case.limits = (readings.iter().enumerate())
        .map(|(k, reading)| Limit {
            reading: reading.clone(),
            ..Limit::new(format!("reading {k}"), reading.quantity.clone())
        })
        .collect();
    let problem = SchedulingProblem::new(&case).unwrap();
    let schedule = solve(&case);
    let observed = problem.observe(&schedule, &readings).unwrap();
    for (k, (seen, limit)) in observed.iter().zip(&schedule.limits).enumerate() {
        assert!(!limit.windows.is_empty(), "reading {k}");
        assert_eq!(seen.windows, limit.windows, "reading {k}");
        for (a, b) in seen.values.iter().zip(&limit.values) {
            assert!(
                (a - b).abs() <= 1e-6 * b.abs().max(1.),
                "reading {k}: {a} and {b}"
            );
        }
    }
}

#[test]
fn a_course_is_read_on_the_steps_of_the_schedule() {
    let case = cascade();
    let problem = SchedulingProblem::new(&case).unwrap();
    let schedule = solve(&case);
    let storage = Reading::new(Quantity::Storage("Forebay".into()));
    let tunnel = Reading::new(flow(&["Main"], &[])).window(Window::Always);
    let [storage, tunnel] = problem
        .observe(&schedule, &[storage, tunnel])
        .unwrap()
        .try_into()
        .unwrap();
    assert_eq!(storage.values, schedule.storage[2]);
    assert!(storage.windows.iter().all(|[a, b]| a == b));
    assert_eq!(tunnel.values, schedule.tunnel_flow[0]);
    // Held flows fill the horizon without gaps.
    assert_eq!(tunnel.windows.first().unwrap()[0], 0.);
    assert_eq!(tunnel.windows.last().unwrap()[1], 3.);
    assert!(tunnel.windows.windows(2).all(|w| w[0][1] == w[1][0]));
}

#[test]
fn head_is_the_mean_level_difference_in_each_interval() {
    // The tide rises at hour 1, in the middle of the falling level of the lake.
    let mut case = reservoir_case();
    case.grid = vec![0., 1., 2.];
    case.prices = Series::Constant(100.);
    case.system.boundaries[0].head = Series::steps(vec![0., 1.], vec![20., 22.]);
    let problem = SchedulingProblem::new(&case).unwrap();
    let schedule = solve(&case);
    let head = Quantity::Head {
        from: "Lake".into(),
        to: "Sea".into(),
    };
    let level = Reading::new(Quantity::Level("Lake".into())).window(Window::Always);
    let [head, level] = problem
        .observe(&schedule, &[Reading::new(head), level])
        .unwrap()
        .try_into()
        .unwrap();
    assert_eq!(head.windows, vec![[0., 1.], [1., 2.]]);
    let points: Vec<(f64, f64)> = level
        .windows
        .iter()
        .map(|w| w[0])
        .zip(level.values)
        .collect();
    for ([a, b], (value, tide)) in head.windows.iter().zip(head.values.iter().zip([20., 22.])) {
        let area: f64 = (points.windows(2))
            .filter(|p| *a <= p[0].0 && p[1].0 <= *b)
            .map(|p| (p[1].0 - p[0].0) * (p[0].1 + p[1].1) / 2.)
            .sum();
        assert!((value - (area / (b - a) - tide)).abs() < 1e-9, "{head:?}");
    }
}

#[test]
fn ranges_and_rolling_means_follow_the_course() {
    let case = cascade();
    let problem = SchedulingProblem::new(&case).unwrap();
    let schedule = solve(&case);
    let level = Quantity::Level("Forebay".into());
    let river = flow(&["Combined"], &[]);
    let readings = [
        Reading::new(level.clone()).window(Window::Always),
        Reading::new(level)
            .measure(Measure::Range)
            .window(Window::Periods(vec![0., 3.])),
        Reading::new(river.clone()).window(Window::Rolling(1.)),
        Reading::new(river).window(Window::Periods(vec![1., 2., 3.])),
    ];
    let [course, range, rolling, periods] = problem
        .observe(&schedule, &readings)
        .unwrap()
        .try_into()
        .unwrap();
    let (low, high) = (course.values.iter())
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), v| {
            (l.min(*v), h.max(*v))
        });
    assert!((range.values[0] - (high - low)).abs() < 1e-9);
    // The rolling windows that end at hours 2 and 3 are those periods.
    for (end, value) in [(2., periods.values[0]), (3., periods.values[1])] {
        let k = rolling
            .windows
            .iter()
            .position(|w| *w == [end - 1., end])
            .unwrap();
        assert!((rolling.values[k] - value).abs() <= 1e-9 * value.abs().max(1.));
    }
}

#[test]
fn a_reading_outside_the_schedule_is_refused() {
    let case = reservoir_case();
    let problem = SchedulingProblem::new(&case).unwrap();
    let schedule = solve(&case);
    let late = Reading::new(Quantity::Storage("Lake".into())).window(Window::Periods(vec![0., 2.]));
    let unknown = Reading::new(Quantity::Storage("Pond".into()));
    for reading in [late, unknown] {
        assert!(matches!(
            problem.observe(&schedule, &[reading]),
            Err(Error::Input(_))
        ));
    }
}
