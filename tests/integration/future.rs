use crate::support::*;
use serde_json::json;
use std::collections::BTreeMap;
use straum::*;

/// Release of one hour at full flow, m³.
const HOUR: f64 = 36_000.;
/// Energy of a m³ through 100 m at 90%, MWh.
const ENERGY: f64 = 100. * 0.9 * 0.00981 / 3600.;
const WATER_VALUE: f64 = 0.01;

/// A lake with constant head whose unit takes 10 m³/s. One interval is a "day".
fn case(price: f64, inflow: f64) -> ScheduleCase {
    let mut lake = lake("Lake", flat(100.));
    lake.storage = Bounds::new(0., 1e6);
    lake.water_value = WATER_VALUE;
    let mut case = ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![lake],
            boundaries: vec![sea(0.)],
            plants: vec![Plant::new("Plant", "Lake", "Sea")],
            units: vec![Unit::new(
                "Unit",
                "Plant",
                Bounds::new(0., 10.),
                Bounds::new(0., 20.),
                Bounds::new(100., 100.),
                Efficiency::constant(0.9),
            )],
            ..Default::default()
        },
        vec![0., 1.],
        vec![price],
    );
    set_inflow(&mut case, "Lake", vec![inflow]);
    case
}

fn options() -> SolveOptions {
    SolveOptions {
        max_absolute_gap: Some(0.05),
        ..Default::default()
    }
}

fn ensemble(values: &[f64]) -> DayForecast {
    DayForecast::ensemble(values.iter().map(|v| vec![*v]).collect()).unwrap()
}

fn water_worth(found: &SampledIncome, volume: f64) -> f64 {
    let cut = |c: &WaterValueCut| {
        let (reference, slope) = c.storage["Lake"].in_cubic_metres();
        c.rhs + slope * (volume - reference)
    };
    let cuts = found.value.slices[0].cuts.iter().map(cut);
    cuts.fold(f64::INFINITY, f64::min)
}

/// A forecast that is certain, and samples of one lake.
fn certain(days: &[f64]) -> Outlook {
    let forecasts: Vec<_> = days.iter().map(|v| vec![ensemble(&[*v])]).collect();
    let persistence = Persistence::constant(&[0.], vec![vec![1.]]).unwrap();
    Outlook::new(&forecasts, &[vec![0., 1.]], &persistence).unwrap()
}

fn hours_of_water(hours: &[f64]) -> StorageSamples {
    let volumes = hours.iter().map(|n| vec![n * HOUR]).collect();
    StorageSamples::new(vec!["Lake".into()], volumes, BTreeMap::new()).unwrap()
}

#[test]
fn the_value_of_water_follows_the_recursion_over_uncertain_days() {
    // Income is linear between whole hours of release, so either all or nothing is best. The
    // days have different prices, and high prices tend to be followed by low ones.
    let prices = [[20., 50., 90.], [30., 40., 100.], [10., 60., 80.]];
    let thirds = vec![0., 1. / 3., 2. / 3., 1.];
    let persistence = Persistence::constant(&[-0.6], vec![vec![1.]]).unwrap();
    let forecasts: Vec<_> = prices.iter().map(|p| vec![ensemble(p)]).collect();
    let outlook = Outlook::new(&forecasts, &[thirds], &persistence).unwrap();
    let case_of = |day, state| Ok(case(outlook.courses(day, state)[0][0], 0.));
    let volumes = [0., 1., 2., 3., 4.].map(|n| n * HOUR);
    let samples = hours_of_water(&[0., 1., 2., 3., 4.]);
    let found = value_future(&outlook, case_of, &samples, &options(), &|_, _| true).unwrap();
    let mut after = vec![volumes.map(|v| WATER_VALUE * v); 3];
    for day in (0..3).rev() {
        let income: Vec<[f64; 5]> = (0..3)
            .map(|s| {
                std::array::from_fn(|n| {
                    let run = prices[day][s] * ENERGY * HOUR;
                    let release = if n > 0 { run + after[s][n - 1] } else { 0. };
                    release.max(after[s][n])
                })
            })
            .collect();
        for (mine, theirs) in (income.iter().flatten()).zip(found.incomes[day].iter().flatten()) {
            assert!((mine - theirs).abs() < 0.5, "day {day}: {mine} {theirs}");
        }
        let average = |chances: &[f64]| -> [f64; 5] {
            std::array::from_fn(|n| (0..3).map(|s| chances[s] * income[s][n]).sum())
        };
        let values = if day > 0 {
            let step = &outlook.transitions()[day - 1];
            after = step.iter().map(|chances| average(chances)).collect();
            found.later[day - 1].as_slice()
        } else {
            after = vec![average(&outlook.probabilities(0))];
            std::slice::from_ref(&found.tonight)
        };
        assert_eq!(values.len(), after.len());
        for (value, expected) in values.iter().zip(&after) {
            for (volume, income) in volumes.iter().zip(expected) {
                assert!((water_worth(value, *volume) - income).abs() < 0.5, "{day}");
            }
        }
    }
    assert!(found.largest_gap <= 0.05 && found.unknown_gaps == 0);
    assert_eq!(found.later.len(), 2);
}

#[test]
fn an_income_that_is_not_concave_is_reported_with_every_state() {
    // The unit starts at a cost, so the first hour of water earns less than the second.
    let costly = |_, _| {
        let mut case = case(90., 0.);
        case.system.units[0].switching.startup_cost = 300_f64.into();
        Ok(case)
    };
    let samples = hours_of_water(&[0., 0.5, 1.]);
    let found = value_future(
        &certain(&[90.; 2]),
        costly,
        &samples,
        &options(),
        &|_, _| true,
    );
    let found = found.unwrap();
    // Half an hour earns 397 - 300 and an hour 795 - 300.
    let run = 90. * ENERGY * HOUR;
    let middle = (0.5 * run - 300.).max(WATER_VALUE * 0.5 * HOUR);
    let excess = 0.5 * (run - 300.) - middle;
    assert!(
        excess > 50. && (found.later[0][0].excess[1] - excess).abs() < 0.5,
        "{found:?}"
    );
    assert_eq!(found.later[0][0].excess[0], 0.);
}

/// Two lakes, joined by a river that takes half an hour.
fn valley(hours: usize, price: &[f64]) -> ScheduleCase {
    let mut case = case(0., 0.);
    case.grid = (0..=hours).map(|h| h as f64).collect();
    case.prices = Series::on_grid(&case.grid, price.to_vec());
    let mut upper = case.system.reservoirs[0].clone();
    upper.name = "Upper".into();
    case.system.reservoirs[0].inflow = 0_f64.into();
    upper.inflow = 0_f64.into();
    case.system.reservoirs.push(upper);
    let river = json!({"name":"reach","source":"Upper","target":"Lake","capacity":10.,
        "water_value": WATER_VALUE, "transport":{"kind":"fixed","delay":0.5},
        "history":{"times":[-1.,0.],"values":[2.]}});
    case.system
        .rivers
        .push(serde_json::from_value(river).unwrap());
    // Water in the upper lake is worth less than below, and more than two hours is worthless.
    case.terminal_values = serde_json::from_value(json!([{
        "name":"season","transit_to":{"reach":"Lake"},"slices":[{"cuts":[
            {"rhs":0.,"storage":{"Lake":{"value_per_mm3":1e4},"Upper":{"value_per_mm3":4e3}}},
            {"rhs":1000.,"storage":{"Lake":{"value_per_mm3":1e3},"Upper":{"value_per_mm3":1e3}}}
        ]}]
    }]))
    .unwrap();
    case
}

#[test]
fn a_single_cut_values_water_in_lakes_and_rivers_like_constant_water_values() {
    let mut constant = valley(2, &[30., 90.]);
    for reservoir in &mut constant.system.reservoirs {
        reservoir.initial_storage = 2. * HOUR;
    }
    let mut cut = constant.clone();
    constant.terminal_values.clear();
    cut.terminal_values[0].slices[0].cuts.truncate(1);
    for lake in cut.terminal_values[0].slices[0].cuts[0]
        .storage
        .values_mut()
    {
        *lake = StorageCoefficient::per_cubic_metre(0., WATER_VALUE);
    }
    let [(total, to_go), (expected, expected_to_go)] = [cut, constant].map(|case| {
        let problem = Problem::new(&case).unwrap();
        let found = problem.solve(&options()).unwrap();
        let parts = problem.objective_components(&found.schedule).unwrap();
        (parts.total(), parts.income_to_go())
    });
    assert!((total - expected).abs() < 0.1, "{total} {expected}");
    assert!(
        (to_go - expected_to_go).abs() < 0.1,
        "{to_go} {expected_to_go}"
    );
    assert!(to_go > total + 1000.);
}

#[test]
fn water_counts_only_with_a_lake_that_its_river_reaches() {
    let mut case = valley(1, &[50.]);
    case.terminal_values[0].transit_to = BTreeMap::from([("reach".into(), "Upper".into())]);
    let error = Problem::new(&case).err().unwrap().to_string();
    assert!(error.contains("reach does not lead to Upper"), "{error}");
}

#[test]
fn certain_days_are_worth_what_one_plan_over_all_of_them_earns() {
    let prices = [30., 90., 60.];
    let mut whole = valley(3, &prices);
    let start = [HOUR, 2. * HOUR];
    for (reservoir, volume) in whole.system.reservoirs.iter_mut().zip(start) {
        reservoir.initial_storage = volume;
    }
    let optimum = Problem::new(&whole).unwrap().solve(&options()).unwrap();

    let case_of = |day: usize, _| {
        let mut case = valley(1, &prices[day + 1..day + 2]);
        case.system.rivers[0].history = Default::default();
        Ok(case)
    };
    let grid =
        (0..4).flat_map(|a| (0..4).map(move |b| [a, b].map(|n| f64::from(n) * HOUR).to_vec()));
    let names = vec!["Lake".into(), "Upper".into()];
    let transit = BTreeMap::from([("reach".into(), "Lake".into())]);
    let samples = StorageSamples::new(names, grid.collect(), transit).unwrap();
    let outlook = certain(&prices[1..]);
    let found = value_future(&outlook, case_of, &samples, &options(), &|_, _| true).unwrap();

    let mut first = valley(1, &prices[..1]);
    for (reservoir, volume) in first.system.reservoirs.iter_mut().zip(start) {
        reservoir.initial_storage = volume;
    }
    first.terminal_values = vec![found.tonight.value];
    let problem = Problem::new(&first).unwrap();
    let day = problem.solve(&options()).unwrap();
    let to_go =
        |p: &Problem, s: &Solution| p.objective_components(&s.schedule).unwrap().income_to_go();
    let expected = to_go(&Problem::new(&whole).unwrap(), &optimum);
    let actual = to_go(&problem, &day);
    assert!((actual - expected).abs() < 1., "{actual} {expected}");
}

#[test]
fn a_day_without_a_schedule_stops_the_computation_and_is_named() {
    let outlook = certain(&[50.]);
    let samples = hours_of_water(&[0., 2.]);
    // The unit must run, which an empty lake does not allow.
    let forced = |_, _| {
        let mut case = case(50., 0.);
        case.limits = serde_json::from_value(json!([
            {"name":"firm","quantity":{"power":["Plant"]},"min":5.}
        ]))
        .unwrap();
        Ok(case)
    };
    let error = value_future(&outlook, forced, &samples, &options(), &|_, _| true).unwrap_err();
    assert!(matches!(
        &error,
        FutureError::Solve {
            error: SolveError::Infeasible { .. },
            ..
        }
    ));
    let message = error.to_string();
    assert!(
        message.contains("day 0 in state 0, Lake at 0 m³"),
        "{message}"
    );

    let usual = |_, _| Ok(case(50., 0.));
    let stopped = value_future(&outlook, usual, &samples, &options(), &|_, _| false);
    assert!(matches!(stopped, Err(FutureError::Stopped)));
}

#[test]
fn states_with_different_river_water_are_refused() {
    let forecasts = [vec![ensemble(&[1., 2.])]];
    let persistence = Persistence::constant(&[0.], vec![vec![1.]]).unwrap();
    let outlook = Outlook::new(&forecasts, &[vec![0., 0.5, 1.]], &persistence).unwrap();
    let case_of = |_, state| {
        let mut case = valley(1, &[50.]);
        case.system.rivers[0].history = serde_json::from_value(
            json!({"times":[-1.,0.],"values":[outlook.courses(0, state)[0]]}),
        )
        .unwrap();
        Ok(case)
    };
    let volumes = [[0., 0.], [HOUR, 0.], [0., HOUR]].map(|v| v.to_vec());
    let samples = |lake: &str| {
        let transit = BTreeMap::from([("reach".into(), lake.into())]);
        let names = vec!["Lake".into(), "Upper".into()];
        StorageSamples::new(names, volumes.to_vec(), transit).unwrap()
    };
    let refusal = |lake: &str| {
        let found = value_future(&outlook, case_of, &samples(lake), &options(), &|_, _| true);
        found.unwrap_err().to_string()
    };
    assert!(refusal("Lake").contains("different water in the rivers"));
    assert!(refusal("Upper").contains("reach with Lake"));
}

#[test]
fn a_river_counts_with_its_lake_and_has_no_other_value() {
    let samples = || {
        let transit = BTreeMap::from([("reach".into(), "Lake".into())]);
        let volumes = vec![vec![0.], vec![HOUR]];
        StorageSamples::new(vec!["Lake".into()], volumes, transit).unwrap()
    };
    let value = |river: f64| {
        let case_of = |_, _| {
            let mut case = valley(1, &[0.]);
            case.terminal_values.clear();
            case.system.rivers[0].water_value = river;
            case.system.reservoirs[1].water_value = 1.;
            Ok(case)
        };
        value_future(&certain(&[0.]), case_of, &samples(), &options(), &|_, _| {
            true
        })
    };
    // Half an hour at 2 m³/s.
    let expected = WATER_VALUE * (HOUR + 3600.);
    for river in [0., WATER_VALUE] {
        let found = value(river).unwrap();
        assert!((found.incomes[0][0][1] - expected).abs() < 0.1, "{found:?}");
    }
    let error = value(0.02).unwrap_err().to_string();
    assert!(error.contains("water in reach counts with Lake"), "{error}");
}
