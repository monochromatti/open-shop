//! Independent reoptimization references for local water values (#157).
use crate::support::*;
use serde_json::json;
use straum::*;

fn lake(initial: f64, rates: &[f64], prices: &[f64]) -> ScheduleCase {
    let mut case = ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![Reservoir {
                storage: Bounds::new(0., 100_000.),
                initial_storage: initial,
                ..crate::support::lake("Lake", sloping(90., 0.0002))
            }],
            boundaries: vec![sea(0.)],
            plants: vec![Plant::new("Plant", "Lake", "Sea")],
            units: vec![Unit::new(
                "G",
                "Plant",
                Bounds::new(0., 10.),
                Bounds::new(0., 20.),
                Bounds::new(80., 120.),
                Efficiency::constant(0.9),
            )],
            rivers: vec![
                serde_json::from_value(
                    json!({"name":"spill","source":"Lake","target":"Sea","capacity":50}),
                )
                .unwrap(),
            ],
            ..Default::default()
        },
        (0..=rates.len()).map(|i| i as f64).collect(),
        prices.to_vec(),
    );
    case.terminal_values = serde_json::from_value(json!([{"name":"value","slices":[{"cuts":[
        {"rhs":5000,"storage":{"Lake":{"reference_mm3":0.05,"value_per_mm3":40000}}},
        {"rhs":5000,"storage":{"Lake":{"reference_mm3":0.05,"value_per_mm3":10000}}}
    ]}]}]))
    .unwrap();
    set_inflow(&mut case, "Lake", rates.to_vec());
    prescribe(&mut case, "G", vec![true; rates.len()]);
    case
}

/// Differences of incomes for small volumes need more digits than a plan:
/// 1e-8 currency for 1 m³, of an income near 1000.
fn income(case: &ScheduleCase) -> f64 {
    let s = SchedulingProblem::new(case)
        .unwrap()
        .solve(&SolveOptions {
            tolerance: 1e-11,
            ..Default::default()
        })
        .unwrap()
        .schedule
        .unwrap();
    assert!(s.validation.feasible);
    s.objective
}

// Compare the loss from removing water and the gain from adding water separately.
// Within each regime the objective is at most quadratic in the perturbation.
// Extrapolate two secants to remove the linear error in each one-sided slope.
fn check(case: &ScheduleCase, hour: usize, left: f64, right: f64) {
    let mut problem = SchedulingProblem::new(case).unwrap();
    let options = SolveOptions::default();
    let s = problem.solve(&options).unwrap().schedule.unwrap();
    let base = income(case);
    let values = problem.inflow_values(&s, &options).unwrap();
    let (loss, gain) = values.directions(0, hour).unwrap();
    let price = values.prices().unwrap()[0][hour];
    assert!((right - 1e-7..=left + 1e-7).contains(&price));
    assert!(values.directions(0, case.grid.len() - 1).is_err());
    assert!((loss - left).abs() < 1e-7 && (gain - right).abs() < 1e-7);
    check_secants(case, hour, base, left, right);
}

fn check_secants(case: &ScheduleCase, hour: usize, base: f64, left: f64, right: f64) {
    for (direction, expected) in [(-1., left), (1., right)] {
        let slopes = [100., 10., 1.].map(|size| {
            let mut shifted = case.clone();
            let volume = direction * size;
            add_inflow(&mut shifted, "Lake", hour, volume / 3600.);
            (income(&shifted) - base) / volume
        });
        for pair in slopes.windows(2) {
            let observed = (10. * pair[1] - pair[0]) / 9.;
            assert!(
                (observed - expected).abs() < 1e-8,
                "hour {hour}, direction {direction}, expected {expected}, got {observed}, {slopes:?}"
            );
        }
    }
}

const POWER: f64 = 0.00981 * 0.9;

#[test]
fn first_spill_separates_the_two_directions() {
    let case = lake(50_000., &[10. + 50_000. / 3600.], &[100.]);
    check(&case, 0, 0.01 + 100. * POWER * 10. * 0.0001, 0.);
}

#[test]
fn only_water_arriving_after_spill_adds_head_and_storage() {
    let case = lake(80_000., &[20., 2.], &[50., 125.]);
    check(&case, 0, 0., 0.);
    let value = 0.01 + 125. * POWER * 10. * 0.0001;
    check(&case, 1, value, value);
}

#[test]
fn earlier_inflow_increases_head_at_the_terminal_cut_intersection() {
    let case = lake(50_000., &[2., 3.], &[50., 125.]);
    // Generation in hour two releases all inflow, returning to 50,000 m³.
    // Earlier inflow also raises the starting head of hour two.
    for (hour, head) in [100.72 + 5. * 3600. * 0.0001, 100.72]
        .into_iter()
        .enumerate()
    {
        let value = 125. * POWER * head / 3600.;
        check(&case, hour, value, value);
    }
}

fn delayed_lake(initial: f64) -> ScheduleCase {
    let mut case = lake(initial, &[2.], &[0.]);
    prescribe(&mut case, "G", vec![false]);
    case.terminal_values.clear();
    let mut lower = case.system.reservoirs[0].clone();
    lower.name = "Lower".into();
    lower.initial_storage = 20_000.;
    lower.water_value = 0.03;
    case.system.reservoirs.push(lower);
    case.system.reservoirs[0].water_value = 0.05;
    // The hour passes over seven times the entire upstream capacity.
    case.system.reservoirs[0].storage.max = 1_000.;
    let river = &mut case.system.rivers[0];
    river.target = "Lower".into();
    river.water_value = 0.01;
    river.transport = serde_json::from_value(json!({"kind":"fixed","delay":0.25})).unwrap();
    case
}

#[test]
fn overflow_prices_arrivals_and_water_still_in_transit_separately() {
    // Retaining water upstream pays more than releasing it, so precisely
    // the incoming volume must spill from the initially full reservoir.
    let case = delayed_lake(1_000.);
    let value = 0.75 * 0.03 + 0.25 * 0.01;
    check(&case, 0, value, value);
}

#[test]
fn feasible_but_profitable_release_is_not_stationary() {
    let case = lake(70_000., &[0.], &[100.]);
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let options = SolveOptions::default();
    let mut controls = problem
        .solve(&options)
        .unwrap()
        .schedule
        .unwrap()
        .controls()
        .unwrap();
    controls.unit_flow[0][0] = 1.;
    let schedule = problem.reconstruct(&controls).unwrap();
    assert!(schedule.validation.feasible);
    let values = problem.inflow_values(&schedule, &options).unwrap();
    assert!(values.stationarity_residual() > options.tolerance);
    assert!(values.prices().is_none());
    assert!(values.directions(0, 0).is_err());
}

#[test]
fn tabulated_cascade_prices_match_independent_one_cubic_metre_additions() {
    let mut case: ScheduleCase =
        serde_json::from_str(include_str!("../../examples/data/tabulated_cascade.json")).unwrap();
    // Income is known to the solver tolerance times its scale of 7,500. A
    // cubic metre earns so little that the default would hide it.
    let options = SolveOptions {
        tolerance: 1e-10,
        ..Default::default()
    };
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let schedule = problem.solve(&options).unwrap().schedule.unwrap();
    let values = problem.inflow_values(&schedule, &options).unwrap();
    let prices = values.prices().unwrap();
    for (g, on) in schedule.commitment.iter().enumerate() {
        let unit = case.system.units[g].name.clone();
        prescribe(&mut case, &unit, on.clone());
    }
    for (lake, row) in case.system.reservoirs.iter().zip(prices) {
        for (j, price) in row.iter().enumerate() {
            let mut shifted = case.clone();
            let seconds = 3600. * (case.grid[j + 1] - case.grid[j]);
            add_inflow(&mut shifted, &lake.name, j, 1. / seconds);
            let result = SchedulingProblem::new(&shifted)
                .unwrap()
                .solve(&options)
                .unwrap()
                .schedule
                .unwrap();
            assert!(result.validation.feasible);
            assert_eq!(result.commitment, schedule.commitment);
            let gain = result.objective - schedule.objective;
            assert!(
                (price - gain).abs() < 1e-6,
                "{} interval {j}: {price} vs {gain}",
                lake.name
            );
        }
    }
}

#[test]
fn local_storage_and_delayed_arrivals_on_different_grids() {
    let mut case = delayed_lake(500.);
    // The orifice approaches equilibrium at 800 m³. Its changing discharge
    // requires smaller steps upstream than in the receiving reservoir.
    let orifice = Element::reach_with_loss(89.98, Section::rectangle(1., 1e-3).unwrap(), 0.18 / 4.);
    let_fall(&mut case, 0, vec![orifice]);
    let options = SolveOptions::default();
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let schedule = problem.solve(&options).unwrap().schedule.unwrap();
    assert!(schedule.time.node(0).len() > schedule.time.node(1).len());
    let values = problem.inflow_values(&schedule, &options).unwrap();
    let price = values.prices().unwrap()[0][0];
    let (loss, gain) = values.directions(0, 0).unwrap();

    // One-sided secants include curvature. A shifted case can also need other
    // time steps, and then the secant measures their error as well.
    for volume in [100., 10., 1.] {
        let secant = |h: f64| {
            let mut shifted = case.clone();
            add_inflow(&mut shifted, "Lake", 0, h / 3600.);
            let result = SchedulingProblem::new(&shifted)
                .unwrap()
                .solve(&options)
                .unwrap()
                .schedule
                .unwrap();
            assert!(result.validation.feasible);
            assert_eq!(result.commitment, schedule.commitment);
            let same_steps = result.time == schedule.time;
            same_steps.then_some((result.objective - schedule.objective) / h)
        };
        let left = secant(-volume);
        let right = secant(volume);
        let tolerance = volume * 2e-6;
        assert!(left.is_none_or(|left| (left - loss).abs() < tolerance));
        assert!(right.is_none_or(|right| (right - gain).abs() < tolerance));
        if volume == 1. {
            let (left, right) = (left.unwrap(), right.unwrap());
            assert!(((left + right) / 2. - price).abs() < 1e-8);
        }
    }
}

#[test]
fn multi_rate_spill_onset_matches_ten_and_hundred_cubic_metre_secants() {
    let mut case = delayed_lake(500.);
    let orifice = Element::reach_with_loss(89.98, Section::rectangle(1., 1e-3).unwrap(), 0.18 / 4.);
    let_fall(&mut case, 0, vec![orifice]);
    let mut spill = case.system.rivers[0].clone();
    spill.name = "LowerSpill".into();
    spill.source = "Lower".into();
    spill.target = case.system.boundaries[0].name.clone();
    spill.capacity = 100.;
    spill.water_value = 0.;
    spill.transport = serde_json::from_value(json!({"kind":"fixed","delay":0.0})).unwrap();
    case.system.rivers.push(spill);
    set_inflow(&mut case, "Lower", vec![0.]);

    let mut options = SolveOptions::default();
    // A secant over 10 m³ divides the time errors of two solves, each worth
    // 0.03 €/m³, by that volume.
    options.time_accuracy.absolute_storage = 2.5e-3;
    // The first solve places the case at the onset of spill. All solves are
    // more accurate than the residuals that the price check accepts.
    let mut accurate = options.clone();
    accurate.tolerance *= 0.01;
    let base = SchedulingProblem::new(&case)
        .unwrap()
        .solve(&accurate)
        .unwrap()
        .schedule
        .unwrap();
    // Set Lower's inflow so it reaches storage.max (100_000 m³) right at the
    // end of the hour with zero spill (exact spill onset).
    let gap = case.system.reservoirs[1].storage.max - *base.storage[1].last().unwrap();
    set_inflow(&mut case, "Lower", vec![gap / 3600.]);

    let mut problem = SchedulingProblem::new(&case).unwrap();
    let schedule = problem.solve(&accurate).unwrap().schedule.unwrap();
    assert!(schedule.time.node(0).len() > schedule.time.node(1).len());
    let values = problem.inflow_values(&schedule, &options).unwrap();
    assert!(values.prices().is_some());

    // Lower is at exact spill onset: losing water costs 0.03 €/m³, gaining spills (0).
    let (lower_loss, lower_gain) = values.directions(1, 0).unwrap();
    assert!((lower_loss - 0.03).abs() < 1e-8);
    assert!(lower_gain.abs() < 1e-8);

    // Upstream Lake feeds Lower across different hydraulic grids, so its gain
    // and loss directions also separate sharply at Lower's spill onset.
    let (lake_loss, lake_gain) = values.directions(0, 0).unwrap();
    assert!(lake_loss > lake_gain + 1e-3);

    // Each secant solves its own problem, so they run at the same time.
    let secant = |name: &str, h: f64| {
        let mut shifted = case.clone();
        add_inflow(&mut shifted, name, 0, h / 3600.);
        let result = SchedulingProblem::new(&shifted)
            .unwrap()
            .solve(&accurate)
            .unwrap()
            .schedule
            .unwrap();
        assert!(result.validation.feasible);
        assert_eq!(result.commitment, schedule.commitment);
        (result.objective - schedule.objective) / h
    };
    let check = |node: usize, name: &str, volume: f64, loss: f64, gain: f64| {
        let left = secant(name, -volume);
        let right = secant(name, volume);
        let tol = if node == 0 {
            (volume * 2e-6).max(2e-5)
        } else {
            2e-5
        };
        assert!(
            (left - loss).abs() < tol,
            "{name} -{volume}m³: left={left} loss={loss}"
        );
        assert!(
            (right - gain).abs() < tol,
            "{name} +{volume}m³: right={right} gain={gain}"
        );
    };
    std::thread::scope(|scope| {
        let check = &check;
        for (node, name, loss, gain) in [
            (0, "Lake", lake_loss, lake_gain),
            (1, "Lower", lower_loss, lower_gain),
        ] {
            for volume in [100., 10.] {
                scope.spawn(move || check(node, name, volume, loss, gain));
            }
        }
    });
}

#[test]
fn profitable_slack_inside_the_activity_tolerance() {
    let case = lake(70_000., &[10.; 6], &[2000.; 6]);
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let options = SolveOptions::default();
    let mut controls = problem
        .solve(&options)
        .unwrap()
        .schedule
        .unwrap()
        .controls()
        .unwrap();
    // The active cone treats the turbine as fully loaded in each hour. Half a
    // tolerance of unused discharge is negligible once, but not six times.
    controls.unit_flow[0].fill(10. * (1. - 0.5 * options.tolerance));
    let schedule = problem.reconstruct(&controls).unwrap();
    assert!(schedule.validation.feasible);
    let values = problem.inflow_values(&schedule, &options).unwrap();
    assert!(values.stationarity_residual() <= options.tolerance);
    assert!(values.complementarity_residual() > options.tolerance);
    assert!(values.prices().is_none());
    assert!(values.directions(0, 0).is_err());
}

#[test]
fn full_reservoir_at_spill_crest_cannot_generate_from_negative_spill() {
    let mut case = lake(100_000., &[5.], &[100.]);
    case.terminal_values.clear();
    case.system.reservoirs[0].water_value = 0.05;
    let crest = TableCurve::new(vec![90., 110., 111.], vec![0., 0., 50.]).unwrap();
    let_fall(&mut case, 0, vec![Element::rating(crest)]);

    // Storage is more valuable than generation. At full storage the
    // turbine passes the inflow at 110 m of head in both directions.
    let value = 100. * POWER * 110. / 3600.;
    check(&case, 0, value, value);
}

fn turbine_knot() -> (ScheduleCase, Controls) {
    let mut case = lake(100_000., &[5.], &[100.]);
    case.terminal_values.clear();
    case.system.reservoirs[0].water_value = 0.05;
    let name = case.system.rivers[0].name.clone();
    case.limits
        .push(Limit::new("No release", Quantity::flow(name)).equal(0.));
    let curve = TableCurve::new(vec![0., 5., 10.], vec![0.8, 0.9, 0.9]).unwrap();
    case.system.units[0].efficiency = Efficiency::Table(
        TurbineTable::new(
            vec![80., 120.],
            vec![curve; 2],
            vec![Bounds::new(0., 10.); 2],
            TurbineOptions::default(),
        )
        .unwrap(),
    );
    let mut controls = SchedulingProblem::new(&case)
        .unwrap()
        .solve(&SolveOptions::default())
        .unwrap()
        .schedule
        .unwrap()
        .controls()
        .unwrap();
    // Supply the exact breakpoint independently of dispatch rounding.
    controls.unit_flow[0][0] = 5.;
    (case, controls)
}

#[test]
fn marginal_generation_uses_the_correct_side_of_a_turbine_knot() {
    let (case, controls) = turbine_knot();
    let problem = SchedulingProblem::new(&case).unwrap();
    let base = problem.reconstruct(&controls).unwrap();
    assert!(base.validation.feasible);
    let values = problem
        .inflow_values(&base, &SolveOptions::default())
        .unwrap();
    let (loss, gain) = values.directions(0, 0).unwrap();
    // d(qη)/dq = η + qη′. The slope of η drops from 0.02 to zero.
    let factor = 100. * 0.00981 * 110. / 3600.;
    assert!((loss - factor).abs() < 1e-8, "{loss}");
    assert!((gain - 0.9 * factor).abs() < 1e-8, "{gain}");
    assert!((gain - 1e-8..=loss + 1e-8).contains(&values.prices().unwrap()[0][0]));
    check_secants(&case, 0, base.objective, loss, gain);
}

#[test]
fn solve_lands_on_concave_turbine_knot_and_publishes_prices() {
    let (mut case, _) = turbine_knot();
    case.system.reservoirs[0].initial_storage = 50_000.;
    case.system.reservoirs[0].water_value = 0.023;
    let curve = TableCurve::new(vec![0., 5., 10.], vec![0.9, 0.9, 0.7]).unwrap();
    case.system.units[0].efficiency = Efficiency::Table(
        TurbineTable::new(
            vec![80., 120.],
            vec![curve; 2],
            vec![Bounds::new(0., 10.); 2],
            TurbineOptions::default(),
        )
        .unwrap(),
    );
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let options = SolveOptions::default();
    let schedule = problem.solve(&options).unwrap().schedule.unwrap();
    assert!(schedule.validation.feasible);
    assert_eq!(schedule.unit_flow[0][0], 5.0);
    let values = problem.inflow_values(&schedule, &options).unwrap();
    assert!(
        values.prices().is_some(),
        "residual = {}",
        values.stationarity_residual()
    );
}

#[test]
fn a_direction_cannot_discard_power_to_slip_past_a_limit() {
    let (mut case, controls) = turbine_knot();
    // At full storage with the spill gate closed, more water forces
    // more generation. Only the relaxed graph can hold output fixed.
    case.system.units[0].power.max = POWER * 5. * 110.;
    let problem = SchedulingProblem::new(&case).unwrap();
    let base = problem.reconstruct(&controls).unwrap();
    assert!(base.validation.feasible);
    let values = problem
        .inflow_values(&base, &SolveOptions::default())
        .unwrap();
    assert!(values.prices().is_some());
    assert!(values.directions(0, 0).is_err());
}

#[test]
fn pricing_checks_balance_at_the_replayed_storage() {
    // The accumulated inflow is within the storage tolerance. Projecting
    // the endpoint onto the upper bound would lose the entire inflow.
    let mut case = lake(100_000., &[2e-8], &[0.]);
    case.terminal_values.clear();
    case.system.reservoirs[0].water_value = 0.05;
    prescribe(&mut case, "G", vec![false]);
    let name = case.system.rivers[0].name.clone();
    case.limits
        .push(Limit::new("No release", Quantity::flow(name)).equal(0.));
    let problem = SchedulingProblem::new(&case).unwrap();
    let controls = Controls {
        commitment: vec![vec![false]],
        unit_flow: vec![vec![0.]],
        river_withdrawal: vec![vec![0.]],
        ..Default::default()
    };
    let s = problem.reconstruct(&controls).unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!(s.storage[0][1] > 100_000.);
    let options = SolveOptions::default();
    let values = problem.inflow_values(&s, &options).unwrap();
    assert!(values.stationarity_residual() <= options.tolerance);

    // With zero inflow, projection would conceal a balance error.
    set_inflow(&mut case, "Lake", vec![0.]);
    let problem = SchedulingProblem::new(&case).unwrap();
    let mut s = problem.reconstruct(&controls).unwrap();
    problem.inflow_values(&s, &options).unwrap();
    // A share 1e-7 of the reservoir, ten times the tolerance.
    s.storage[0][1] += 0.01;
    assert!(problem.inflow_values(&s, &options).is_err());
}

#[test]
fn a_solved_cascade_has_prices_between_gain_and_loss_everywhere() {
    let case: ScheduleCase =
        serde_json::from_str(include_str!("../../examples/data/cascade.json")).unwrap();
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let options = SolveOptions::default();
    let schedule = problem.solve(&options).unwrap().schedule.unwrap();
    let values = problem.inflow_values(&schedule, &options).unwrap();
    let residual = values.stationarity_residual();
    let prices = values.prices().unwrap_or_else(|| panic!("{residual}"));
    let largest = prices.iter().flatten().fold(0., |a: f64, b| a.max(b.abs()));
    for (r, row) in prices.iter().enumerate() {
        for (j, price) in row.iter().enumerate() {
            let (loss, gain) = values.directions(r, j).unwrap();
            let error = 1e-5 * largest;
            assert!(
                gain - error <= *price && *price <= loss + error,
                "{r} {j}: {gain} {price} {loss}"
            );
        }
    }
}

/// A lake above a small forebay, joined by a river that spreads its flow over
/// half an hour. The forebay is fullest and emptiest within hydraulic steps.
fn forebay_that_fills_within_a_step(extra: [f64; 2]) -> ScheduleCase {
    let level = |elevation, slope, reference| {
        json!({"kind": "polynomial", "elevation": elevation, "slope": slope,
               "reference_volume": reference, "curvature": 0.})
    };
    let unit = |name: &str, flow: [f64; 2], head: [f64; 2], best: [f64; 2]| {
        json!({"name": name, "plant": name, "flow": {"min": flow[0], "max": flow[1]},
               "power": {"min": 1., "max": 50.}, "head": {"min": head[0], "max": head[1]},
               "efficiency": {"kind": "quadratic", "peak": 0.92, "best_flow": best[0],
                              "flow_curvature": best[1]}})
    };
    let inflow = |rate: f64, extra: f64| json!({"times": [0., 1.], "values": [rate + extra, rate]});
    let case = json!({
        "grid": [0., 1., 2., 3., 4.],
        "prices": {"times": [0., 1., 2., 3.], "values": [30., 60., 25., 80.]},
        "system": {
            "reservoirs": [
                {"name": "Lake", "inflow": inflow(6., extra[0]), "initial_storage": 3e6,
                 "storage": {"min": 1e6, "max": 4e6}, "water_value": 0.004,
                 "level": level(450., 2.5e-5, 3e6)},
                {"name": "Forebay", "inflow": inflow(1., extra[1]), "initial_storage": 500.,
                 "storage": {"min": 0., "max": 1000.}, "level": level(100., 0.01, 0.)}],
            "boundaries": [{"name": "Tailwater", "head": 350.}, {"name": "Sea", "head": 20.}],
            "units": [unit("Upper", [5., 15.], [40., 150.], [12., 4e-4]),
                      unit("Lower", [5., 20.], [70., 100.], [30., 1e-4])],
            "plants": [
                {"name": "Upper", "source": "Lake", "target": "Tailwater",
                 "discharge_river": "River"},
                {"name": "Lower", "source": "Forebay", "target": "Sea"}],
            "rivers": [
                {"name": "River", "source": "Outfall", "target": "Forebay", "capacity": 20.,
                 "water_value": 0.002, "history": {"times": [-4., 0.], "values": [10.]},
                 "transport": {"kind": "distributed", "curves": [
                    {"reference_flow": 0., "edges": [0., 0.5], "weights": [1.]}]}}]}
    });
    serde_json::from_value(case).unwrap()
}

#[test]
fn prices_count_limits_that_bind_within_a_hydraulic_step() {
    let options = SolveOptions::default();
    let case = forebay_that_fills_within_a_step([0.; 2]);
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let schedule = problem.solve(&options).unwrap().schedule.unwrap();
    let values = problem.inflow_values(&schedule, &options).unwrap();
    let residual = values.stationarity_residual();
    let prices = values.prices().unwrap_or_else(|| panic!("{residual}"));

    // Dispatch again with a little less and more water in the first hour.
    let rate = 1e-3;
    let income = |reservoir: usize, sign: f64| {
        let mut extra = [0.; 2];
        extra[reservoir] = sign * rate;
        let case = forebay_that_fills_within_a_step(extra);
        let problem = SchedulingProblem::new(&case).unwrap();
        let controls = schedule.controls().unwrap();
        problem.refine(&controls, &options).unwrap().objective
    };
    for (reservoir, price) in prices.iter().enumerate() {
        let (loss, gain) = values.directions(reservoir, 0).unwrap();
        let slope = (income(reservoir, 1.) - income(reservoir, -1.)) / (2. * 3600. * rate);
        for value in [price[0], loss, gain] {
            assert!(
                (value - slope).abs() < 1e-3 * slope.abs(),
                "{reservoir}: {value} {slope}"
            );
        }
    }
}

/// Uniform numbers in ranges, the same for the same seed (SplitMix64).
struct Draw(u64);

impl Draw {
    fn between(&mut self, low: f64, high: f64) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        low + (high - low) * ((z ^ (z >> 31)) >> 11) as f64 / (1_u64 << 53) as f64
    }

    fn chance(&mut self, share: f64) -> bool {
        self.between(0., 1.) < share
    }
}

/// A lake and a small forebay, with levels, arrivals, a tunnel, prices and power
/// limits that differ by seed. The forebay often fills, empties or passes a knot of
/// its level table within a hydraulic step.
fn varied_cascade(seed: u64) -> ScheduleCase {
    let mut draw = Draw(seed);
    let hours = 4 + usize::from(draw.chance(0.5));
    let times: Vec<_> = (0..=hours).collect();
    let prices: Vec<_> = (0..hours).map(|_| draw.between(15., 95.)).collect();
    let level = |draw: &mut Draw, elevation: f64, volume: f64, rise: f64| {
        let slope = rise / volume;
        if draw.chance(0.5) {
            let curvature = draw.between(0., 0.4) * slope / volume;
            return json!({"kind": "polynomial", "elevation": elevation, "slope": slope,
                          "reference_volume": 0., "curvature": curvature});
        }
        let knot = draw.between(0.35, 0.65);
        let below = draw.between(0.6, 1.4) * rise * knot;
        json!({"kind": "table", "x": [0., knot * volume, volume],
               "y": [elevation, elevation + below, elevation + rise.max(below) * 1.2]})
    };
    let (lake, forebay) = (4e6, draw.between(1500., 8000.));
    let lag = draw.between(0.2, 2.5);
    let transport = if draw.chance(0.6) {
        json!({"kind": "distributed", "curves": [
            {"reference_flow": 0., "edges": [0., lag], "weights": [1.]}]})
    } else {
        json!({"kind": "fixed", "delay": lag})
    };
    let mut unit = |name: &str, flow: [f64; 2], head: [f64; 2], best: f64| {
        let largest = if draw.chance(0.5) { 50. } else { 0.75 * best };
        json!({"name": name, "plant": name, "flow": {"min": flow[0], "max": flow[1]},
               "power": {"min": 0.5, "max": largest},
               "head": {"min": head[0], "max": head[1]},
               "efficiency": {"kind": "quadratic", "peak": 0.92, "best_flow": best,
                              "flow_curvature": 4e-4}})
    };
    let units = [
        unit("Upper", [3., 15.], [40., 150.], 12.),
        unit("Lower", [3., 20.], [60., 115.], 15.),
    ];
    let tunnel = draw.chance(0.35);
    let source = if tunnel { "Intake" } else { "Forebay" };
    let mut system = json!({
        "reservoirs": [
            {"name": "Lake", "inflow": draw.between(0., 8.),
             "initial_storage": lake * draw.between(0.4, 0.6),
             "storage": {"min": 0., "max": lake}, "water_value": draw.between(0.003, 0.007),
             "level": level(&mut draw, 440., lake, 40.)},
            {"name": "Forebay", "inflow": draw.between(0., 3.),
             "initial_storage": forebay * draw.between(0.3, 0.7),
             "storage": {"min": 0., "max": forebay},
             "level": level(&mut draw, 100., forebay, 8.)}],
        "boundaries": [{"name": "Tailwater", "head": 350.}, {"name": "Sea", "head": 20.}],
        "units": units,
        "plants": [
            {"name": "Upper", "source": "Lake", "target": "Tailwater",
             "discharge_river": "River"},
            {"name": "Lower", "source": source, "target": "Sea"}],
        "rivers": [
            {"name": "River", "source": "Outfall", "target": "Forebay", "capacity": 20.,
             "water_value": 0.002, "transport": transport,
             "history": {"times": [-4., 0.], "values": [draw.between(6., 12.)]}}]
    });
    if tunnel {
        let factor = draw.between(0.005, 0.02);
        system["tunnels"] = json!([
            {"name": "Headrace", "source": "Forebay", "target": "Intake", "capacity": 25.,
             "passage": [{"kind": "loss", "factor": factor}]}]);
    }
    serde_json::from_value(json!({
        "grid": times,
        "prices": {"times": times[..hours], "values": prices},
        "system": system
    }))
    .unwrap()
}

/// Dispatch and pricing each state the problem of a schedule: one to solve it, the
/// other to differentiate it. If pricing lacks a limit or an instant, it finds more
/// income in a dispatch that is optimal.
///
/// Dispatch locates the time at which a reservoir is fullest or emptiest only to
/// about the square root of its accuracy in storage. That leaves residuals of up to
/// 4·10⁻⁴ in a thousand of these cascades. The limits that pricing once lacked left
/// 5·10⁻³ to 3·10⁻².
#[test]
fn an_optimal_dispatch_is_stationary_for_pricing() {
    let options = SolveOptions::default();
    let (mut optimal, mut priced) = (0, 0);
    for seed in 0..40 {
        let case = varied_cascade(seed);
        let problem = SchedulingProblem::new(&case).unwrap();
        let hours = case.grid.len() - 1;
        let controls = Controls {
            commitment: vec![vec![true; hours]; 2],
            unit_flow: vec![vec![9.; hours]; 2],
            river_withdrawal: vec![vec![0.; hours]],
            tunnel_opening: vec![vec![1.; hours]; case.system.tunnels.len()],
            ..Default::default()
        };
        let schedule = problem.refine(&controls, &options).unwrap();
        if schedule.solver_status != Some(SolverStatus::Optimal) {
            continue;
        }
        let values = problem.inflow_values(&schedule, &options);
        let values = values.unwrap_or_else(|error| panic!("{seed}: {error}"));
        let residual = values.stationarity_residual();
        assert!(residual < 1e-3, "{seed}: {residual}");
        optimal += 1;
        priced += usize::from(values.prices().is_some());
    }
    assert!(optimal >= 15 && priced >= 15, "{optimal} {priced}");
}
