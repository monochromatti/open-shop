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
    DayForecast::Ensemble {
        members: values.iter().map(|v| vec![*v]).collect(),
    }
}

fn water_worth(group: &TerminalValueGroup, volume: f64) -> f64 {
    let cut = |c: &WaterValueCut| {
        let s = c.storage["Lake"];
        c.rhs + s.value_per_mm3 * (volume / 1e6 - s.reference_mm3)
    };
    let cuts = group.slices[0].cuts.iter().map(cut);
    cuts.fold(f64::INFINITY, f64::min)
}

#[test]
fn the_value_of_water_follows_the_recursion_over_uncertain_days() {
    let prices = [20., 50., 90.];
    let thirds = vec![0., 1. / 3., 2. / 3., 1.];
    let days = 3;
    let persistence = Persistence::constant(days, &[0.6], vec![vec![1.]]);
    let forecasts = vec![vec![ensemble(&prices)]; days];
    let outlook = Outlook::new(&forecasts, &[thirds], &persistence).unwrap();
    let cases: Vec<Vec<_>> = (0..days)
        .map(|day| {
            (0..outlook.states())
                .map(|s| case(outlook.courses(day, s)[0][0], 0.))
                .collect()
        })
        .collect();
    let volumes: Vec<f64> = (0..5).map(|n| f64::from(n) * HOUR).collect();
    let samples = StorageSamples {
        reservoirs: vec!["Lake".into()],
        volumes: volumes.iter().map(|v| vec![*v]).collect(),
        transit_to: BTreeMap::new(),
    };
    let found = value_future(&cases, &outlook, &samples, &options(), &|_, _| true).unwrap();
    // Income is linear between whole hours of release, so either all or nothing is best.
    let mut after = vec![volumes.iter().map(|v| WATER_VALUE * v).collect::<Vec<_>>(); 3];
    for day in (0..days).rev() {
        let income: Vec<Vec<f64>> = (0..3)
            .map(|s| {
                (0..5)
                    .map(|n| {
                        let run = prices[s] * ENERGY * HOUR;
                        let release = if n > 0 { run + after[s][n - 1] } else { 0. };
                        release.max(after[s][n])
                    })
                    .collect()
            })
            .collect();
        for (mine, theirs) in income
            .iter()
            .flatten()
            .zip(found.incomes[day].iter().flatten())
        {
            assert!((mine - theirs).abs() < 0.5, "day {day}: {mine} {theirs}");
        }
        let average = |chances: &Vec<f64>| -> Vec<f64> {
            (0..5)
                .map(|n| (0..3).map(|s| chances[s] * income[s][n]).sum())
                .collect()
        };
        after = if day > 0 {
            outlook.transitions[day - 1].iter().map(average).collect()
        } else {
            vec![average(&outlook.initial)]
        };
    }
    for (volume, income) in volumes.iter().zip(&after[0]) {
        assert!((water_worth(&found.tonight, *volume) - income).abs() < 0.5);
    }
    assert!(found.largest_gap <= 0.05 && found.unknown_gaps == 0);
    assert_eq!((found.later.len(), found.later[0].len()), (days - 1, 3));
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
fn certain_days_are_worth_what_one_plan_over_all_of_them_earns() {
    let prices = [30., 90., 60.];
    let mut whole = valley(3, &prices);
    let start = [HOUR, 2. * HOUR];
    for (reservoir, volume) in whole.system.reservoirs.iter_mut().zip(start) {
        reservoir.initial_storage = volume;
    }
    let optimum = Problem::new(&whole).unwrap().solve(&options()).unwrap();

    let certain = Persistence::constant(2, &[0.], vec![vec![1.]]);
    let forecasts = [vec![ensemble(&[90.])], vec![ensemble(&[60.])]];
    let outlook = Outlook::new(&forecasts, &[vec![0., 1.]], &certain).unwrap();
    let empty = |price: f64| {
        let mut case = valley(1, &[price]);
        case.system.rivers[0].history = Default::default();
        case
    };
    let grid =
        (0..4).flat_map(|a| (0..4).map(move |b| [a, b].map(|n| f64::from(n) * HOUR).to_vec()));
    let samples = StorageSamples {
        reservoirs: vec!["Lake".into(), "Upper".into()],
        volumes: grid.collect(),
        transit_to: BTreeMap::from([("reach".into(), "Lake".into())]),
    };
    let cases = [vec![empty(90.)], vec![empty(60.)]];
    let found = value_future(&cases, &outlook, &samples, &options(), &|_, _| true).unwrap();

    let mut first = valley(1, &prices[..1]);
    for (reservoir, volume) in first.system.reservoirs.iter_mut().zip(start) {
        reservoir.initial_storage = volume;
    }
    first.terminal_values = vec![found.tonight];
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
    let outlook = Outlook::new(
        &[vec![ensemble(&[50.])]],
        &[vec![0., 1.]],
        &Persistence::constant(1, &[0.], vec![vec![1.]]),
    )
    .unwrap();
    let samples = StorageSamples {
        reservoirs: vec!["Lake".into()],
        volumes: vec![vec![0.], vec![2. * HOUR]],
        transit_to: BTreeMap::new(),
    };
    // The unit must run, which an empty lake does not allow.
    let mut forced = case(50., 0.);
    forced.limits = serde_json::from_value(json!([
        {"name":"firm","quantity":{"power":["Plant"]},"min":5.}
    ]))
    .unwrap();
    let error = value_future(&[vec![forced]], &outlook, &samples, &options(), &|_, _| {
        true
    });
    let message = error.unwrap_err().to_string();
    assert!(
        message.contains("day 0 in state 0, Lake at 0 m³"),
        "{message}"
    );

    let cases = [vec![case(50., 0.)]];
    let stopped = value_future(&cases, &outlook, &samples, &options(), &|_, _| false);
    assert!(matches!(stopped, Err(FutureError::Stopped)));
}
