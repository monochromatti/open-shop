//! One unit between a lake and the sea: energy, ramps, switching and gates
//! against values worked out by hand.
use crate::support::*;
use straum::*;

#[test]
fn infeasible_start_is_reallocated_to_the_more_valuable_hour() {
    let mut case = reservoir_case();
    case.grid = vec![0., 1., 2.];
    prescribe(&mut case, "Unit", vec![true; 2]);
    let lake = &mut case.system.reservoirs[0];
    lake.level = flat(100.);
    lake.initial_storage = lake.storage.min + 25. * 3600.;
    lake.water_value = 0.;
    let controls = Controls {
        commitment: vec![vec![true; 2]],
        unit_flow: vec![vec![20.; 2]],
        ..Default::default()
    };
    // Both hours must run. The minimum in the cheaper hour leaves just
    // enough water for full output in the more valuable hour.
    for peak in 0..2 {
        let mut prices = vec![10.; 2];
        prices[peak] = 100.;
        case.prices = Series::on_grid(&case.grid, prices);
        let problem = SchedulingProblem::new(&case).unwrap();
        assert!(!problem.reconstruct(&controls).unwrap().validation.feasible);
        let options = SolveOptions::default();
        let plan = problem.refine(&controls, &options).unwrap();
        let expected = 0.00981 * 0.9 * 80. * (100. * 20. + 10. * 5.);
        assert!(
            (plan.objective - expected).abs() < 1e-3,
            "{}",
            plan.objective
        );
        assert_eq!(plan.commitment, controls.commitment);
        assert!(plan.validation.feasible);
        replay_finer(&problem, &plan);
    }
}

#[test]
fn elapsed_time_and_discharge_ramps_are_enforced_on_unequal_intervals() {
    let mut case = reservoir_case();
    case.grid = vec![0., 0.5, 1.5, 3.];
    case.prices = Series::on_grid(&case.grid, vec![-100., 200., 200.]);
    free_units(&mut case);
    case.system.units[0].switching.minimum_up_time = 1.;
    case.system.units[0].history = UnitHistory {
        flow: History::steps(vec![-0.5, 0.], vec![5.]),
        ..Default::default()
    };
    set_limits(
        &mut case,
        vec![rate("Ramp", Quantity::flow("Unit")).min(-3.).max(2.)],
    );
    let result = solve(&case);
    assert_eq!(result.commitment[0], vec![true, true, true]);
    for (&q, expected) in result.unit_flow[0].iter().zip([6., 7.5, 10.]) {
        assert!((q - expected).abs() < 1e-4, "{:?}", result.unit_flow);
    }
}

#[test]
fn power_ramps_use_nonlinear_generation_and_unequal_interval_midpoints() {
    let mut case = reservoir_case();
    case.grid = vec![0., 0.5, 1.5, 3.];
    case.prices = Series::on_grid(&case.grid, vec![200.; 3]);
    free_units(&mut case);
    case.system.units[0].switching.minimum_up_time = 3.;
    case.system.units[0].history = UnitHistory {
        power: History::steps(vec![-0.5, 0.], vec![5.]),
        ..Default::default()
    };
    set_limits(
        &mut case,
        vec![rate("Ramp", Quantity::power("Unit")).min(-3.).max(2.)],
    );
    let result = solve(&case);
    assert_eq!(result.commitment[0], vec![true; 3]);
    for (&power, expected) in result.unit_power[0].iter().zip([6., 7.5, 10.]) {
        assert!((power - expected).abs() < 1e-4, "{:?}", result.unit_power);
    }
}

#[test]
fn minimum_power_is_allowed_at_startup_and_shutdown_with_zero_normal_ramp() {
    let mut case = reservoir_case();
    case.grid = vec![0., 1., 2.];
    case.prices = Series::on_grid(&case.grid, vec![200., -100.]);
    prescribe(&mut case, "Unit", vec![true, false]);
    case.system.reservoirs[0].level = flat(120.);
    let unit = &mut case.system.units[0];
    unit.flow.min = 1.;
    unit.power.min = 0.00981 * 100. * 0.9;
    let minimum_power = unit.power.min;
    set_limits(
        &mut case,
        vec![rate("Ramp", Quantity::power("Unit")).equal(0.)],
    );
    let result = solve(&case);
    assert!((result.unit_power[0][0] - minimum_power).abs() < 1e-6);
    assert!((result.unit_flow[0][0] - 1.).abs() < 1e-6);
    assert_eq!(result.unit_power[0][1], 0.);
}

#[test]
fn historical_output_can_exceed_new_limits_but_transition_must_obey_ramps() {
    let mut case = reservoir_case();
    let unit = &mut case.system.units[0];
    unit.power.max = 8.;
    unit.history = UnitHistory {
        flow: History::steps(vec![-1., 0.], vec![25.]),
        power: History::steps(vec![-1., 0.], vec![15.]),
        ..Default::default()
    };
    let power = |least: f64| rate("Power ramp", Quantity::power("Unit")).min(least);
    set_limits(
        &mut case,
        vec![
            // The instantaneous maximum is eight MW; declining head makes the
            // feasible interval average slightly smaller than eight.
            power(-7.1),
            rate("Flow ramp", Quantity::flow("Unit")).min(-20.),
        ],
    );
    let result = solve(&case);
    assert!((7.9..8.).contains(&result.unit_power[0][0]));
    let initial_power = case.system.units[0]
        .power(result.unit_flow[0][0], 80.)
        .unwrap();
    assert!((initial_power - 8.).abs() < 1e-5);
    case.limits[0] = power(-6.);
    assert!(try_solve(&case).is_err());
}

#[test]
fn a_start_requires_remaining_on_through_the_minimum_up_time() {
    let mut case = reservoir_case();
    case.grid = vec![0., 1., 2., 3., 4.];
    case.prices = Series::on_grid(&case.grid, vec![-100., 200., -100., 200.]);
    free_units(&mut case);
    case.system.units[0].switching.minimum_up_time = 2.;
    let result = solve(&case);
    assert_eq!(result.commitment[0], vec![false, true, true, true]);
    assert!((result.unit_flow[0][2] - 5.).abs() < 1e-4);
}

#[test]
fn initial_down_time_prevents_an_early_start() {
    let mut case = reservoir_case();
    case.grid = vec![0., 0.5, 1.5, 3.];
    case.prices = Series::on_grid(&case.grid, vec![200.; 3]);
    free_units(&mut case);
    case.system.units[0].switching.minimum_down_time = 1.5;
    case.system.units[0].history.on = History::steps(vec![-0.5, 0.], vec![0.]);
    let result = solve(&case);
    assert_eq!(result.commitment[0], vec![false, false, true]);
}

#[test]
fn a_unit_runs_at_a_loss_only_while_stopping_costs_more() {
    // An hour at the least flow of 5 m³/s earns 10 · 0.00981 · 5 · 80 · 0.9 and
    // takes 18 000 m³ worth 0.01 each.
    let loss = 180. - 10. * 0.00981 * 5. * 80. * 0.9;
    for (cost, runs) in [(0.5 * loss, false), (2. * loss, true)] {
        let mut case = reservoir_case();
        case.limits.clear();
        case.prices = 10.0.into();
        let lake = &mut case.system.reservoirs[0];
        lake.level = flat(100.);
        lake.water_value = 0.01;
        let unit = &mut case.system.units[0];
        unit.flow.min = 5.;
        unit.history = UnitHistory::running(0., 1.);
        unit.switching.shutdown_cost = cost.into();
        let lost = if runs { loss } else { cost };
        let result = SchedulingProblem::new(&case)
            .unwrap()
            .solve(&with_gap(1e-4))
            .unwrap()
            .reached(1e-4);
        assert_eq!(result.schedule.commitment[0], [runs]);
        assert!((result.schedule.objective + lost).abs() < 1e-3);
        assert!((result.bound.upper_bound + lost).abs() < 1e-2);
    }
}

#[test]
fn shutdown_is_charged_once_and_prescribed_dwell_violations_are_rejected() {
    let mut case = reservoir_case();
    prescribe(&mut case, "Unit", vec![false]);
    case.system.units[0].history = UnitHistory::running(0., 1.);
    case.system.units[0].switching.shutdown_cost = 137.0.into();
    let result = solve(&case);
    assert!((result.objective - (-137.)).abs() < 1e-6);
    case.system.units[0].switching.minimum_up_time = 2.;
    assert!(rejected(&case));
}

#[test]
fn measured_storage_curve_optimizes_across_a_knot_with_exact_energy() {
    let mut case = reservoir_case();
    case.system.reservoirs[0].level = StorageCurve::Table(
        TableCurve::new(vec![1e6, 2_950_000., 3e6, 4e6], vec![60., 99., 102., 110.]).unwrap(),
    );
    let result = solve(&case);
    assert!((result.unit_flow[0][0] - 20.).abs() < 1e-5);
    let mean = (22000. * (98.56 + 99.) / 2. + 50000. * (99. + 102.) / 2.) / 72000.;
    let expected = 100. * 0.00981 * 20. * 0.9 * (mean - 20.) - 72.;
    assert!((result.head[0][0] - mean).abs() < 1e-6);
    assert!(
        (result.objective - expected).abs() < 0.01,
        "{} vs {expected}",
        result.objective
    );
}

#[test]
fn measured_storage_curve_handles_no_volume_change_at_a_knot() {
    let mut case = reservoir_case();
    case.system.reservoirs[0].level =
        StorageCurve::Table(TableCurve::new(vec![1e6, 3e6, 4e6], vec![60., 100., 105.]).unwrap());
    prescribe(&mut case, "Unit", vec![false]);
    let result = solve(&case);
    assert!((result.storage[0][1] - 3e6).abs() < 0.001);
    assert!((result.head[0][0] - 100.).abs() < 1e-8);
}

#[test]
fn discharge_lands_exactly_on_the_best_point_of_a_turbine_table() {
    let mut case = reservoir_case();
    case.system.reservoirs[0].level = flat(100.);
    let unit = &mut case.system.units[0];
    let heads = vec![unit.head.min, unit.head.max];
    let efficiency = TableCurve::new(vec![0., 12., 40.], vec![0.9, 0.9, 0.5]).unwrap();
    unit.flow = Bounds::new(0., 40.);
    unit.efficiency = Efficiency::Table(
        TurbineTable::new(
            heads,
            vec![efficiency; 2],
            vec![unit.flow; 2],
            TurbineOptions::default(),
        )
        .unwrap(),
    );
    // Below 12 m³/s, water earns 100 · 0.00981 · 80 · 0.9 / 3600 per m³. Just above
    // it, 0.73 / 0.9 of that.
    case.system.reservoirs[0].water_value = 0.0177;
    assert_eq!(solve(&case).unit_flow[0][0], 12.);
}

#[test]
fn a_table_flat_over_the_operating_range_has_the_correct_constant_head() {
    let mut case = reservoir_case();
    case.system.reservoirs[0].level = StorageCurve::Table(
        TableCurve::new(vec![0., 1e6, 4e6, 5e6], vec![50., 100., 100., 110.]).unwrap(),
    );
    let result = solve(&case);
    assert_eq!(result.head[0][0], 100.);
    assert!((result.unit_flow[0][0] - 20.).abs() < 1e-5);
    assert!((result.objective - (100. * 0.00981 * 20. * 80. * 0.9 - 72.)).abs() < 0.01);
}

#[test]
fn complete_reservoir_optimization() {
    let case = reservoir_case();
    let result = solve(&case);
    assert!(
        (result.unit_flow[0][0] - 20.).abs() < 1e-5,
        "{:?}",
        result.unit_flow
    );
    assert!((result.storage[0][1] - 2_928_000.).abs() < 0.05);
    let expected_power = 0.00981 * 20. * 0.9 * (40. + 20e-6 * (3e6 + 2_928_000.) / 2. - 20.);
    let expected = 100. * expected_power + 0.001 * (2_928_000. - 3e6);
    assert!(
        (result.objective - expected).abs() < 0.01,
        "{} vs {expected}",
        result.objective
    );
}

#[test]
fn mean_level_integrates_the_storage_curve_even_for_equal_volumes() {
    let c = StorageCurve::Polynomial {
        reference_volume: 1e6,
        elevation: 75.,
        slope: 2e-5,
        curvature: 1e-11,
    };
    // Over x from 0 to 1 hm³ above the reference, 75 + 20 x + 10 x² has the
    // mean 75 + 10 + 10/3.
    let whole = 85. + 10. / 3.;
    for (a, b, mean) in [
        (1e6, 2e6, whole),
        (2e6, 1e6, whole),
        (2e6, 2e6, 105.),
        (1e6, 1e6 + 1e-5, 75.),
    ] {
        assert!((c.mean_level(a, b).unwrap() - mean).abs() < 1e-9);
    }
}

#[test]
fn cold_commitment_accepts_power_targets_at_the_changing_head() {
    for (power_only, plant_target) in [(false, false), (true, false), (false, true)] {
        let mut case = reservoir_case();
        free_units(&mut case);
        case.system
            .plants
            .push(Plant::new("Other station", "Lake", "Sea"));
        let mut other = case.system.units[0].clone();
        other.name = "Other unit".into();
        other.plant = "Other station".into();
        case.system.units.push(other);
        let flow = if power_only {
            case.system.reservoirs[0].inflow = 100.0.into();
            20.
        } else {
            10.
        };
        let controls = Controls {
            commitment: vec![vec![true], vec![false]],
            unit_flow: vec![vec![flow], vec![0.]],
            ..Default::default()
        };
        let witness = reconstruct(&case, &controls);
        let target = witness.unit_power[0][0];
        let object = if plant_target { "Station" } else { "Unit" };
        case.limits
            .push(Limit::new("Power", Quantity::power(object)).equal(target));
        if !power_only {
            case.limits
                .push(Limit::new("Flow", Quantity::flow(object)).equal(flow));
        }
        let mut problem = SchedulingProblem::new(&case).unwrap();
        assert!(problem.reconstruct(&controls).unwrap().validation.feasible);
        let result = problem
            .solve(&SolveOptions::default())
            .unwrap()
            .schedule
            .unwrap();
        assert!(result.validation.feasible, "{:?}", result.validation);
        assert!((result.unit_power[0][0] - target).abs() < 1e-6);
        if !power_only {
            assert!((result.unit_flow[0][0] - flow).abs() < 1e-6);
        }
    }
}

#[test]
fn commitment_search_can_improve_on_supplied_controls() {
    let mut case = reservoir_case();
    free_units(&mut case);
    case.prices = (-100.).into();
    let controls = Controls {
        commitment: vec![vec![true]],
        unit_flow: vec![vec![10.]],
        ..Default::default()
    };
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let initial = problem.reconstruct(&controls).unwrap();
    assert!(initial.validation.feasible);
    problem.start_from(controls).unwrap();
    let result = problem
        .solve(&SolveOptions::default())
        .unwrap()
        .schedule
        .unwrap();
    assert!(result.validation.feasible);
    assert!(result.objective > initial.objective);
    assert_eq!(result.controls().unwrap().commitment, vec![vec![false]]);
    assert_eq!(result.unit_flow[0], vec![0.]);
}

#[test]
fn starting_controls_are_checked_against_the_current_case() {
    let mut case = reservoir_case();
    free_units(&mut case);
    let controls = Controls {
        commitment: vec![vec![true]],
        unit_flow: vec![vec![10.]],
        ..Default::default()
    };
    let options = SolveOptions::default();
    let solve_from = |case: &ScheduleCase| {
        let mut problem = SchedulingProblem::new(case).unwrap();
        problem.start_from(controls.clone()).unwrap();
        problem.solve(&options)
    };
    let feasible = solve_from(&case).unwrap().schedule.unwrap();
    assert!(feasible.validation.feasible);
    assert!(feasible.time_error.unwrap().converged());
    // With the unit required to run, no schedule can meet this minimum storage.
    prescribe(&mut case, "Unit", vec![true]);
    case.limits.push(
        Limit::new("Final storage", Quantity::storage("Lake"))
            .at(1.)
            .min(3e6),
    );
    assert!(matches!(
        solve_from(&case),
        Err(Error::Infeasible(_)) | Ok(SolveReport { schedule: None, .. })
    ));
}

#[test]
fn fixed_water_budget_can_require_flow_through_an_initially_level_tunnel() {
    let mut case = reservoir_case();
    free_units(&mut case);
    case.system.plants[0].source = "Intake".into();
    let mut upper_lake = case.system.reservoirs[0].clone();
    upper_lake.name = "Upper lake".into();
    for (reservoir, head, discharge) in [
        (&mut case.system.reservoirs[0], 100., 5.),
        (&mut upper_lake, 175., 10.),
    ] {
        reservoir.level = flat(head);
        case.system.tunnels.push(Tunnel::new(
            format!("{} intake", reservoir.name),
            reservoir.name.clone(),
            "Intake",
            20.,
            Element::loss(1.),
        ));
        case.limits.push(
            Limit::new(
                format!("{} target", reservoir.name),
                Quantity::storage(&reservoir.name),
            )
            .at(1.)
            .equal(reservoir.initial_storage - 3600. * discharge),
        );
    }
    case.system.reservoirs.push(upper_lake);
    let schedule = solve(&case);
    assert!((schedule.unit_flow[0][0] - 15.).abs() < 1e-6);
    assert!((schedule.tunnel_flow[0][0] - 5.).abs() < 1e-6);
    assert!((schedule.tunnel_flow[1][0] - 10.).abs() < 1e-6);
    assert!((schedule.head[2][0] - 75.).abs() < 1e-6);
}

#[test]
fn constant_turbine_tables_match_analytic_generation_with_changing_head_and_losses() {
    let mut case = reservoir_case();
    case.grid = vec![0., 0.5, 1.5, 3.];
    case.prices = Series::on_grid(&case.grid, vec![-100., 200., 100.]);
    prescribe(&mut case, "Unit", vec![true; 3]);
    case.system.units[0].loss_factor = 0.005;
    case.system.units[0].efficiency = Efficiency::constant(0.9);
    let analytic = solve(&case);
    let unit = &mut case.system.units[0];
    unit.efficiency = Efficiency::Table(
        TurbineTable::new(
            vec![unit.head.min, unit.head.max],
            vec![
                TableCurve::new(vec![5., 12., 20.], vec![0.9; 3]).unwrap(),
                TableCurve::new(vec![5., 9., 15., 20.], vec![0.9; 4]).unwrap(),
            ],
            vec![unit.flow; 2],
            TurbineOptions {
                interpolation: DischargeInterpolation::Pchip,
                ..Default::default()
            },
        )
        .unwrap(),
    );
    let tabulated = solve(&case);
    assert!(
        analytic.validation.feasible && tabulated.validation.feasible,
        "{:?}",
        tabulated.validation
    );
    assert!(
        (tabulated.objective - analytic.objective).abs() < 1e-8 * analytic.objective.abs().max(1.),
        "analytic {}, table {}, flows {:?} {:?}, iterations {} {}, status {:?} {:?}",
        analytic.objective,
        tabulated.objective,
        analytic.unit_flow,
        tabulated.unit_flow,
        analytic.iterations,
        tabulated.iterations,
        analytic.solver_status,
        tabulated.solver_status
    );
    for (&a, &b) in analytic.unit_flow[0].iter().zip(&tabulated.unit_flow[0]) {
        assert!((a - b).abs() < 1e-5);
    }
}

#[test]
fn measured_turbine_envelope_and_nonlinear_power_ramp_limit_generation() {
    let mut case = reservoir_case();
    case.grid = vec![0., 1., 2.];
    case.prices = Series::on_grid(&case.grid, vec![100.; 2]);
    prescribe(&mut case, "Unit", vec![true; 2]);
    case.system.reservoirs[0].level = flat(120.);
    let unit = &mut case.system.units[0];
    unit.efficiency = Efficiency::Table(
        TurbineTable::new(
            vec![80., 120.],
            vec![
                TableCurve::new(vec![5., 12., 20.], vec![0.9; 3]).unwrap(),
                TableCurve::new(vec![5., 9., 15., 20.], vec![0.9; 4]).unwrap(),
            ],
            vec![Bounds::new(5., 10.), Bounds::new(5., 20.)],
            TurbineOptions::default(),
        )
        .unwrap(),
    );
    unit.head = Bounds::new(80., 120.);
    unit.history = UnitHistory::running(0., 1.);
    unit.history.power = History::steps(vec![-1., 0.], vec![5.]);
    set_limits(
        &mut case,
        vec![rate("Ramp", Quantity::power("Unit")).max(3.)],
    );
    let result = solve(&case);
    assert!(
        (result.unit_power[0][0] - 8.).abs() < 1e-5,
        "{:?}, status {:?}, iterations {}",
        result.unit_power,
        result.solver_status,
        result.iterations
    );
    assert!((result.unit_power[0][1] - 11.).abs() < 1e-5);
    set_limits(&mut case, vec![]);
    let result = solve(&case);
    // At 100 m the linearly interpolated upper discharge is 15 m³/s.
    assert!((result.unit_flow[0][0] - 15.).abs() < 1e-5);
    assert!((result.unit_power[0][0] - 0.00981 * 15. * 100. * 0.9).abs() < 1e-5);
}

#[test]
fn electrical_efficiency_balance_recovers_when_a_trial_shaft_power_has_no_root() {
    let mut case = reservoir_case();
    case.system.reservoirs[0].level = flat(120.);
    case.system.units[0].power = Bounds::new(1., 10.);
    case.system.units[0].electrical_efficiency = TableCurve::new(vec![0., 10.], vec![0.2, 0.9])
        .unwrap()
        .into();
    let result = solve(&case);
    assert!((result.unit_power[0][0] - 10.).abs() < 1e-5);
    assert!((result.unit_flow[0][0] - 10. / (0.00981 * 100. * 0.9 * 0.9)).abs() < 1e-5);
}

#[test]
fn nonlinear_efficiency_can_make_partial_load_optimal() {
    let mut case = reservoir_case();
    case.system.reservoirs[0].level = flat(120.);
    case.system.reservoirs[0].water_value = 0.;
    let unit = &mut case.system.units[0];
    unit.flow = Bounds::new(5., 15.);
    unit.head = Bounds::new(90., 110.);
    unit.efficiency = Efficiency::Quadratic {
        peak: 0.9,
        best_flow: 10.,
        flow_curvature: 0.01,
        best_head: 100.,
        head_curvature: 0.,
    };
    let expected = (0.4 + 0.148_f64.sqrt()) / 0.06;
    let result = solve(&case);
    assert!(
        (result.unit_flow[0][0] - expected).abs() < 1e-5,
        "{:?}",
        result.unit_flow
    );
}

#[test]
fn partial_tunnel_openings_and_gate_resistance_match_hand_calculated_flows() {
    let mut case = reservoir_case();
    prescribe(&mut case, "Unit", vec![false]);
    case.system.reservoirs[0].level = flat(120.);
    case.system.tunnels = vec![Tunnel {
        gate: Some(Gate::fixed(0.25)),
        ..Tunnel::new("Gate", "Lake", "Sea", 50., Element::loss_gate(1.))
    }];
    for tabulated in [false, true] {
        if tabulated {
            // A loss of 1 s²/m⁵ in the tunnel and 15 s²/m⁵ at the gate.
            let gate = Element::gate_with_loss(vec![0.1, 0.25, 1.], vec![30., 15., 0.1]);
            case.system.tunnels[0].passage = Passage::new(vec![Element::loss(1.), gate.unwrap()]);
        }
        for reverse in [false, true] {
            let tunnel = &mut case.system.tunnels[0];
            tunnel.source = if reverse { "Sea" } else { "Lake" }.into();
            tunnel.target = if reverse { "Lake" } else { "Sea" }.into();
            let result = solve(&case);
            // No table: .25 * 100 = Q². Table: 100 = (1 + 15) Q².
            let magnitude = if tabulated { 2.5 } else { 5. };
            let signed = if reverse { -magnitude } else { magnitude };
            assert!((result.tunnel_flow[0][0] - signed).abs() < 1e-6);
            assert!((result.storage[0][1] - (3e6 - 3600. * magnitude)).abs() < 0.01);
        }
    }
}

#[test]
fn impossible_inputs_are_rejected_before_solving() {
    let table = |storage: [f64; 2], level: [f64; 2]| {
        StorageCurve::Table(TableCurve::new(storage.to_vec(), level.to_vec()).unwrap())
    };
    type Change<'a> = (&'a str, &'a dyn Fn(&mut HydroSystem));
    let changes: [Change; 4] = [
        ("storage below its range", &|s| {
            s.reservoirs[0].initial_storage = -1.
        }),
        ("a table that starts above the least storage", &|s| {
            s.reservoirs[0].level = table([2e6, 4e6], [60., 100.])
        }),
        ("a level that falls with storage", &|s| {
            s.reservoirs[0].level = table([1e6, 4e6], [100., 60.])
        }),
        ("power from a stopped unit", &|s| {
            let history = &mut s.units[0].history;
            history.on = History::steps(vec![-1., 0.], vec![0.]);
            history.power = History::steps(vec![-1., 0.], vec![1.]);
        }),
    ];
    for (what, change) in changes {
        let mut case = reservoir_case();
        change(&mut case.system);
        assert!(rejected(&case), "{what}");
    }
}
