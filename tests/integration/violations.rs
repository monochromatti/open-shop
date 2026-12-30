//! Names, places and sizes of what a schedule breaks.
use crate::support::*;
use straum::*;

fn violations(case: &ScheduleCase, controls: &Controls) -> (Schedule, Vec<Violation>) {
    let problem = Problem::new(case).unwrap();
    let schedule = problem.reconstruct(controls).unwrap();
    let violations = problem.violations(&schedule).unwrap();
    assert!(violations.is_sorted_by(|a, b| a.relative >= b.relative));
    (schedule, violations)
}

fn run(flows: &[f64]) -> Controls {
    Controls {
        commitment: vec![flows.iter().map(|&q| q > 0.).collect()],
        unit_flow: vec![flows.to_vec()],
        ..Default::default()
    }
}

fn three_hours() -> ScheduleCase {
    let mut case = reservoir_case();
    free_units(&mut case);
    case.grid = vec![0., 1., 2., 3.];
    case.prices = 50.0.into();
    case
}

fn named<'v>(violations: &'v [Violation], name: &str) -> &'v Violation {
    let found = violations.iter().find(|v| v.name == name);
    found.unwrap_or_else(|| panic!("{name} is not in {violations:?}"))
}

#[test]
fn a_schedule_within_its_limits_breaks_nothing() {
    let (schedule, violations) = violations(&three_hours(), &run(&[0., 6., 0.]));
    assert!(schedule.validation.feasible);
    assert!(violations.is_empty(), "{violations:?}");
    // The names belong to one case.
    let case = reservoir_case();
    let other = Problem::new(&case).unwrap();
    assert!(other.violations(&schedule).is_err());
}

#[test]
fn an_own_range_and_a_limit_are_both_named_from_where_they_break() {
    let mut case = three_hours();
    let lake = &mut case.system.reservoirs[0];
    // 21,600 m³ leave in each hour.
    lake.storage.min = lake.initial_storage - 50_000.;
    let least = lake.initial_storage - 30_000.;
    let reserve = Limit::new("Reserve", Quantity::storage("Lake"));
    case.limits = vec![reserve.always().min(least)];
    let (_, found) = violations(&case, &run(&[6., 6., 6.]));
    for (name, since, amount) in [("Reserve", 2., -34_800.), ("Lake.storage", 3., -14_800.)] {
        let broken = named(&found, name);
        assert!((broken.amount - amount).abs() < 1e-6, "{broken}");
        assert_eq!((broken.since, broken.time, broken.unit), (since, 3., "m³"));
    }
    assert_eq!(found.len(), 2, "{found:?}");
    assert_eq!(
        found[0].to_string(),
        "Reserve is 34800 m³ below its limit at hour 3"
    );
}

#[test]
fn a_limit_carries_its_own_name_and_unit() {
    let controls = run(&[6., 10., 0.]);
    let mut case = three_hours();
    let flow = || Quantity::flow("Unit");
    case.limits = vec![
        Limit::new("Quiet", flow()).max(9.),
        Limit::new("Quieter", flow()).max(8.),
        Limit::new("Loose", flow()).max(11.),
        Limit::new("Ramp", flow()).measure(Measure::Rate).max(3.),
        Limit::new("Slow ramp", flow())
            .measure(Measure::Rate)
            .max(5.),
        Limit::new("Maintenance", Quantity::running("Unit"))
            .max(Series::on_grid(&case.grid, vec![1., 0., 1.])),
    ];
    let (_, found) = violations(&case, &controls);
    let expect = |name: &str, time: f64, amount: f64, unit: &str| {
        let broken = named(&found, name);
        assert!((broken.amount - amount).abs() < 1e-6, "{broken:?}");
        assert_eq!((broken.time, broken.unit), (time, unit), "{broken:?}");
    };
    expect("Quiet", 1., 1., "m³/s");
    expect("Quieter", 1., 2., "m³/s");
    expect("Ramp", 1., 1., "m³/s per hour");
    expect("Maintenance", 1., 1., "");
    let names: Vec<_> = found.iter().map(|v| v.name.as_str()).collect();
    assert!(!names.contains(&"Loose") && !names.contains(&"Slow ramp"));
    // The range of the unit itself is not broken.
    assert!(!names.contains(&"Unit.flow"), "{names:?}");
    assert_eq!(names[0], "Maintenance");
}

/// The limit is one of several ranges and rules for the same quantity.
#[test]
fn a_limit_is_named_with_its_own_distance_beside_a_worse_breach() {
    let flow = || Quantity::flow("Unit");
    let expect = |case: &ScheduleCase, flows: &[f64], expected: &[(&str, f64)]| {
        let (_, found) = violations(case, &run(flows));
        assert_eq!(found.len(), expected.len(), "{found:?}");
        for (broken, (name, amount)) in found.iter().zip(expected) {
            assert_eq!(broken.name, *name);
            assert!((broken.amount - amount).abs() < 1e-6, "{broken:?}");
        }
    };
    // The efficiency table ends at 8 m³/s.
    let mut case = three_hours();
    let unit = &mut case.system.units[0];
    let efficiency = TableCurve::new(vec![5., 12., 20.], vec![0.9; 3]).unwrap();
    let heads = vec![unit.head.min, unit.head.max];
    let range = vec![Bounds::new(5., 8.); 2];
    let table = TurbineTable::new(heads, vec![efficiency; 2], range, TurbineOptions::default());
    unit.efficiency = Efficiency::Table(table.unwrap());
    case.limits = vec![Limit::new("Quiet", flow()).max(9.9)];
    let flows = [6., 10., 6.];
    expect(&case, &flows, &[("Unit.flow", 2.), ("Quiet", 0.1)]);
    // A stopped unit cannot meet the minimum, so the limit requires it to run.
    let mut case = three_hours();
    case.limits = vec![Limit::new("Environmental", flow()).min(6.)];
    let flows = [6., 0., 6.];
    expect(
        &case,
        &flows,
        &[("Unit.running", -1.), ("Environmental", -6.)],
    );
    // A rate counts between the middles of the intervals.
    let most = Series::on_grid(&case.grid, vec![3., 5., 5.]);
    case.limits = vec![rate("Ramp", flow()).max(most)];
    expect(&case, &[6., 12., 12.], &[("Ramp", 2.)]);
}

#[test]
fn a_priced_limit_is_no_violation() {
    let mut case = three_hours();
    let flow = || Quantity::flow("Unit");
    case.limits = vec![
        Limit::new("Preferred", flow()).max(LimitValue::priced(8., 5.)),
        Limit::new("Most", flow()).max(9.),
    ];
    let (_, found) = violations(&case, &run(&[0., 10., 0.]));
    assert_eq!(found.len(), 1, "{found:?}");
    assert_eq!(found[0].name, "Most");
}

#[test]
fn the_worst_violation_is_as_large_as_the_validation_says() {
    let text = include_str!("../../examples/data/tabulated_cascade.json");
    let case: ScheduleCase = serde_json::from_str(text).unwrap();
    let problem = Problem::new(&case).unwrap();
    let solution = problem.solve(&SolveOptions::default()).unwrap();
    let base = solution.schedule.controls().unwrap();
    let mut broken = 0;
    for factor in [0.2, 0.6, 0.9, 1.1, 1.4, 2.] {
        let mut controls = base.clone();
        for q in controls.unit_flow.iter_mut().flatten() {
            *q *= factor;
        }
        let Ok(schedule) = problem.reconstruct(&controls) else {
            continue;
        };
        let found = problem.violations(&schedule).unwrap();
        let Validation {
            feasible,
            operating_limits,
            ..
        } = schedule.validation;
        if !feasible {
            broken += 1;
            let worst = found[0].relative;
            assert!(
                worst == operating_limits || (worst / operating_limits - 1.).abs() < 1e-6,
                "{factor}: {operating_limits} {found:?}"
            );
        }
    }
    assert!(broken > 2, "only {broken} schedules break a limit");
}

#[test]
fn limits_on_windows_and_levels_are_named_too() {
    let controls = run(&[8., 8., 8.]);
    let mut case = three_hours();
    let used = Quantity::flow("Unit");
    let level = || Quantity::level("Lake");
    let depth = |storage: f64| case.system.reservoirs[0].level.trial_level(storage);
    let (first, last) = {
        let start = case.system.reservoirs[0].initial_storage;
        (depth(start), depth(start - 24. * 3600.))
    };
    let least = (first + 3. * last) / 4.;
    case.limits = vec![
        Limit::new("Mean flow", used).between(0., 3.).max(7.),
        Limit::new("Bathing", level()).always().min(least),
        Limit::new("Level range", level())
            .measure(Measure::Range)
            .between(0., 3.)
            .max((first - last) / 2.),
    ];
    let (_, found) = violations(&case, &controls);
    let mean = named(&found, "Mean flow");
    assert!((mean.amount - 1.).abs() < 1e-6 && mean.unit == "m³/s");
    // Only at its end is a period known to break the limit.
    assert_eq!(mean.since, 3.);
    let bathing = named(&found, "Bathing");
    assert!((bathing.amount - (last - least)).abs() < 1e-6 && bathing.unit == "m");
    let range = named(&found, "Level range");
    assert!((range.amount - (first - last) / 2.).abs() < 1e-6 && range.unit == "m");
}
