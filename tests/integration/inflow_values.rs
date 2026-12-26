//! Independent reoptimization references for local water values (#157).
use openshop::*;
use serde_json::json;

fn lake(initial: f64, rates: &[f64], prices: &[f64]) -> ScheduleCase {
    let mut case = ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![Reservoir {
                name: "Lake".into(),
                storage: Bounds::new(0., 100_000.),
                initial_storage: initial,
                water_value: 0.,
                level: StorageCurve::Polynomial {
                    reference_volume: 0.,
                    elevation: 90.,
                    slope: 0.0002,
                    curvature: 0.,
                },
                operation: Default::default(),
            }],
            boundaries: vec![Boundary {
                name: "Sea".into(),
                head: 0.,
            }],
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
    case.inflows.insert("Lake".into(), rates.to_vec());
    case.commitment.insert("G".into(), vec![true; rates.len()]);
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
        .unwrap();
    assert!(s.validation.feasible);
    assert_eq!(s.commitment[0], case.commitment["G"]);
    s.objective
}

// Compare the loss from removing water and the gain from adding water separately.
// Within each regime the objective is at most quadratic in the perturbation.
// Extrapolate two secants to remove the linear error in each one-sided slope.
fn check(case: &ScheduleCase, hour: usize, left: f64, right: f64) {
    let mut problem = SchedulingProblem::new(case).unwrap();
    let options = SolveOptions::default();
    let s = problem.solve(&options).unwrap();
    let base = income(case);
    let values = problem.inflow_values(&s, &options).unwrap();
    let (loss, gain) = values.directions(0, hour).unwrap();
    let price = values.prices().unwrap()[0][hour];
    assert!((right - 1e-7..=left + 1e-7).contains(&price));
    assert!(values.directions(0, case.prices.len()).is_err());
    assert!((loss - left).abs() < 1e-7 && (gain - right).abs() < 1e-7);
    check_secants(case, hour, base, left, right);
}

fn check_secants(case: &ScheduleCase, hour: usize, base: f64, left: f64, right: f64) {
    for (direction, expected) in [(-1., left), (1., right)] {
        let slopes = [100., 10., 1.].map(|size| {
            let mut shifted = case.clone();
            let volume = direction * size;
            shifted.inflows.get_mut("Lake").unwrap()[hour] += volume / 3600.;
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
    case.commitment.insert("G".into(), vec![false]);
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
    let mut controls = problem.solve(&options).unwrap().controls().unwrap();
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
    let schedule = problem.solve(&options).unwrap();
    let values = problem.inflow_values(&schedule, &options).unwrap();
    let prices = values.prices().unwrap();
    case.commitment = case
        .system
        .units
        .iter()
        .zip(&schedule.commitment)
        .map(|(unit, on)| (unit.name.clone(), on.clone()))
        .collect();
    for (lake, row) in case.system.reservoirs.iter().zip(prices) {
        for (j, price) in row.iter().enumerate() {
            let mut shifted = case.clone();
            let seconds = 3600. * (case.grid[j + 1] - case.grid[j]);
            shifted
                .inflows
                .entry(lake.name.clone())
                .or_insert_with(|| vec![0.; row.len()])[j] += 1. / seconds;
            let result = SchedulingProblem::new(&shifted)
                .unwrap()
                .solve(&options)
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
    let river = &mut case.system.rivers[0];
    river.gate = Bounds::new(1., 1.);
    river.passage = Some(Passage::new(vec![Element::reach_with_loss(
        89.98,
        Section::rectangle(1., 1e-3).unwrap(),
        0.18 / 4.,
    )]));
    let options = SolveOptions::default();
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let schedule = problem.solve(&options).unwrap();
    assert!(schedule.time.node(0).len() > schedule.time.node(1).len());
    let values = problem.inflow_values(&schedule, &options).unwrap();
    let price = values.prices().unwrap()[0][0];
    let (loss, gain) = values.directions(0, 0).unwrap();

    // One-sided secants include curvature. For larger perturbations the
    // independent solves may also refine on a different partition.
    for volume in [100., 10., 1.] {
        let secant = |h: f64| {
            let mut shifted = case.clone();
            shifted.inflows.get_mut("Lake").unwrap()[0] += h / 3600.;
            let result = SchedulingProblem::new(&shifted)
                .unwrap()
                .solve(&options)
                .unwrap();
            assert!(result.validation.feasible);
            assert_eq!(result.commitment, schedule.commitment);
            (result.objective - schedule.objective) / h
        };
        let left = secant(-volume);
        let right = secant(volume);
        let tolerance = volume * 2e-6;
        assert!((left - loss).abs() < tolerance);
        assert!((right - gain).abs() < tolerance);
        if volume == 1. {
            assert!(((left + right) / 2. - price).abs() < 1e-8);
        }
    }
}

#[test]
fn multi_rate_spill_onset_matches_one_to_hundred_cubic_metre_secants() {
    let mut case = delayed_lake(500.);
    let river = &mut case.system.rivers[0];
    river.gate = Bounds::new(1., 1.);
    river.passage = Some(Passage::new(vec![Element::reach_with_loss(
        89.98,
        Section::rectangle(1., 1e-3).unwrap(),
        0.18 / 4.,
    )]));
    let mut spill = case.system.rivers[0].clone();
    spill.name = "LowerSpill".into();
    spill.source = "Lower".into();
    spill.target = case.system.boundaries[0].name.clone();
    spill.capacity = 100.;
    spill.water_value = 0.;
    spill.gate = Bounds::new(0., 1.);
    spill.passage = None;
    spill.transport = serde_json::from_value(json!({"kind":"fixed","delay":0.0})).unwrap();
    case.system.rivers.push(spill);
    case.inflows.insert("Lower".into(), vec![0.]);

    let mut options = SolveOptions::default();
    // A secant over 1 m³ divides the time errors of two solves, each worth
    // 0.03 €/m³, by that volume.
    options.time_accuracy.absolute_storage = 2.5e-4;
    // The first solve places the case at the onset of spill. All solves are
    // more accurate than the residuals that the price check accepts.
    let mut accurate = options.clone();
    accurate.tolerance *= 0.01;
    let base = SchedulingProblem::new(&case)
        .unwrap()
        .solve(&accurate)
        .unwrap();
    // Set Lower's inflow so it reaches storage.max (100_000 m³) right at the
    // end of the hour with zero spill (exact spill onset).
    let gap = case.system.reservoirs[1].storage.max - *base.storage[1].last().unwrap();
    case.inflows.insert("Lower".into(), vec![gap / 3600.]);

    let mut problem = SchedulingProblem::new(&case).unwrap();
    let schedule = problem.solve(&accurate).unwrap();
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
        shifted.inflows.get_mut(name).unwrap()[0] += h / 3600.;
        let result = SchedulingProblem::new(&shifted)
            .unwrap()
            .solve(&accurate)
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
            for volume in [100., 10., 1.] {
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
    let mut controls = problem.solve(&options).unwrap().controls().unwrap();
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
    let river = &mut case.system.rivers[0];
    river.gate = Bounds::new(1., 1.);
    let crest = TableCurve::new(vec![90., 110., 111.], vec![0., 0., 50.]).unwrap();
    river.passage = Some(Passage::new(vec![Element::rating(crest)]));

    // Storage is more valuable than generation. At full storage the
    // turbine passes the inflow at 110 m of head in both directions.
    let value = 100. * POWER * 110. / 3600.;
    check(&case, 0, value, value);
}

fn turbine_knot() -> (ScheduleCase, Controls) {
    let mut case = lake(100_000., &[5.], &[100.]);
    case.terminal_values.clear();
    case.system.reservoirs[0].water_value = 0.05;
    case.system.rivers[0].gate = Bounds::new(0., 0.);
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
    let schedule = problem.solve(&options).unwrap();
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
    case.commitment.insert("G".into(), vec![false]);
    case.system.rivers[0].gate = Bounds::new(0., 0.);
    let problem = SchedulingProblem::new(&case).unwrap();
    let controls = Controls {
        commitment: vec![vec![false]],
        unit_flow: vec![vec![0.]],
        river_opening: vec![vec![0.]],
        tunnel_opening: vec![],
        reserve_capacity: None,
        head_guess: None,
    };
    let s = problem.reconstruct(&controls).unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!(s.storage[0][1] > 100_000.);
    let options = SolveOptions::default();
    let values = problem.inflow_values(&s, &options).unwrap();
    assert!(values.stationarity_residual() <= options.tolerance);

    // With zero inflow, projection would conceal a balance error.
    case.inflows.insert("Lake".into(), vec![0.]);
    let problem = SchedulingProblem::new(&case).unwrap();
    let mut s = problem.reconstruct(&controls).unwrap();
    problem.inflow_values(&s, &options).unwrap();
    // A share 1e-7 of the reservoir, ten times the tolerance.
    s.storage[0][1] += 0.01;
    assert!(problem.inflow_values(&s, &options).is_err());
}
