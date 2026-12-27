use super::*;
use crate::{Boundary, Bounds, Efficiency, HydroSystem, Plant, Reservoir, StorageCurve, Unit};
use crate::{Limit, LimitValue, Quantity, Series};
use crate::{
    PreparedProblem, deadline::Deadline, optimization::dispatch::build_dispatch, optimization::nlp,
};

fn solve(case: &ScheduleCase, options: &SolveOptions) -> Result<Schedule, Error> {
    SchedulingProblem::new(case)?.solve(options)
}

fn rate(name: &str, quantity: Quantity) -> Limit {
    Limit::new(name, quantity).measure(crate::Measure::Rate)
}

/// Keep a unit running, or stopped, throughout.
fn held(unit: &str, on: bool) -> crate::Limit {
    let limit = crate::Limit::new(format!("{unit} state"), crate::Quantity::running(unit));
    limit.equal(f64::from(on))
}

/// Prescribe the state of a unit in each interval.
fn prescribe(case: &mut crate::ScheduleCase, unit: &str, on: Vec<bool>) {
    let states = on.into_iter().map(f64::from).collect();
    let mut limit = held(unit, true);
    limit = limit.equal(crate::Series::on_grid(&case.grid, states));
    case.limits.retain(|l| l.name != limit.name);
    case.limits.push(limit);
}

/// Leave the states of all units to the search.
fn free_units(case: &mut crate::ScheduleCase) {
    case.limits.retain(|l| !l.name.ends_with(" state"));
}

/// Replace all limits but the prescribed states of units, which come last.
fn set_limits(case: &mut crate::ScheduleCase, limits: Vec<crate::Limit>) {
    let states = std::mem::replace(&mut case.limits, limits);
    let states = states.into_iter().filter(|l| l.name.ends_with(" state"));
    case.limits.extend(states);
}

fn reservoir_case() -> ScheduleCase {
    ScheduleCase {
        limits: vec![held("Unit", true)],
        ..ScheduleCase::new(
            HydroSystem {
                reservoirs: vec![Reservoir {
                    inflow: Default::default(),
                    history: Default::default(),
                    name: "Lake".into(),
                    storage: Bounds::new(1e6, 4e6),
                    initial_storage: 3e6,
                    level: StorageCurve::Polynomial {
                        reference_volume: 0.,
                        elevation: 40.,
                        slope: 20e-6,
                        curvature: 0.,
                    },
                    water_value: 0.001,
                }],
                boundaries: vec![Boundary {
                    name: "Sea".into(),
                    head: 20.0.into(),
                }],
                plants: vec![Plant::new("Station", "Lake", "Sea")],
                units: vec![Unit::new(
                    "Unit",
                    "Station",
                    Bounds::new(5., 20.),
                    Bounds::new(1., 25.),
                    Bounds::new(35., 105.),
                    Efficiency::constant(0.9),
                )],
                ..Default::default()
            },
            vec![0., 1.],
            vec![100.],
        )
    }
}

#[test]
fn infeasible_start_is_reallocated_to_the_more_valuable_hour() {
    let mut case = reservoir_case();
    case.grid = vec![0., 1., 2.];
    prescribe(&mut case, "Unit", vec![true; 2]);
    let lake = &mut case.system.reservoirs[0];
    lake.level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 100.,
        slope: 0.,
        curvature: 0.,
    };
    lake.initial_storage = lake.storage.min + 25. * 3600.;
    lake.water_value = 0.;
    let controls = crate::Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true; 2]],
        unit_flow: vec![vec![20.; 2]],
        river_withdrawal: vec![],
        tunnel_opening: vec![],
    };
    // Both hours must run. The minimum in the cheaper hour leaves just
    // enough water for full output in the more valuable hour.
    for peak in 0..2 {
        let mut prices = vec![10.; 2];
        prices[peak] = 100.;
        case.prices = Series::on_grid(&case.grid, prices);
        let problem = PreparedProblem::new(&case).unwrap();
        assert!(!problem.reconstruct(&controls).unwrap().validation.feasible);
        let options = SolveOptions {
            time_limit: 3.,
            ..Default::default()
        };
        let plan = problem.refine(&controls, &options).unwrap();
        let expected = 0.00981 * 0.9 * 80. * (100. * 20. + 10. * 5.);
        assert!(
            (plan.objective - expected).abs() < 1e-3,
            "{}",
            plan.objective
        );
        assert_eq!(plan.commitment, controls.commitment);
        let (fine, error) = problem
            .validate_replay(&plan, &options.time_accuracy)
            .unwrap();
        assert!(plan.validation.feasible && fine.validation.feasible && error.converged());
    }
}

#[test]
fn nonlinear_dispatch_couples_distinct_pressure_time_partitions() {
    let mut case = reservoir_case();
    let mut lower = case.system.reservoirs[0].clone();
    lower.name = "Lower".into();
    lower.initial_storage = 2e6;
    lower.water_value = 0.;
    lower.level = StorageCurve::Polynomial {
        reference_volume: 2e6,
        elevation: 20.,
        slope: 1e-6,
        curvature: 0.,
    };
    let mut buffer = lower.clone();
    buffer.name = "Buffer".into();
    buffer.initial_storage = 2.1e6;
    case.system.reservoirs.extend([lower, buffer]);
    case.system.plants[0].target = "Lower".into();
    case.system.tunnels.push(crate::Tunnel::new(
        "Connection",
        "Lower",
        "Buffer",
        30.,
        crate::Element::loss(0.01),
    ));
    let base = PreparedProblem::new(&case).unwrap();
    let coarse = vec![0., 1.];
    let fine = vec![0., 0.25, 0.5, 0.75, 1.];
    let layout = crate::model::time_layout::HydraulicLayout::local(
        &case,
        &base.data.topology,
        &[coarse, fine.clone()],
    )
    .unwrap();
    let mesh = crate::numerics::time_grid::TimeDiscretization::new(&case.grid, &fine).unwrap();
    let problem = base
        .on_layout_before(mesh, layout, 1, Deadline::default())
        .unwrap();
    let discrete = crate::optimization::start::DiscreteControls {
        unit_on: vec![vec![true]],
        gate_position: vec![vec![0]],
        river_on: vec![],
    };
    let dispatch = build_dispatch(
        &problem,
        &discrete,
        None,
        &problem.operating_points,
        Deadline::default(),
    )
    .unwrap();
    let result = nlp::solve(
        dispatch.problem,
        &SolveOptions::default(),
        Default::default(),
        0.,
        None,
    )
    .unwrap();
    let variables = dispatch.variables;
    let returned = variables
        .reconstruct(&problem, &discrete, &result.x, 1e-7, Deadline::default())
        .unwrap();
    assert!(returned.validation.feasible, "{:?}", returned.validation);
    let discharge = result.x[variables.flow[0][0].index()] * variables.unit_flow_scale[0];
    assert!(
        (discharge - 20.).abs() < 1e-3,
        "discharge={discharge}, status={:?}",
        result.status
    );
    let controls = crate::Controls {
        head_guess: None,
        reserve_capacity: None,
        commitment: vec![vec![true]],
        unit_flow: vec![vec![discharge]],
        tunnel_opening: vec![vec![1.]],
        river_withdrawal: vec![],
    };
    let physical = problem
        .reconstruct_layout(
            &controls,
            &problem.layout,
            &problem.routing,
            Deadline::default(),
        )
        .unwrap();
    for (r, row) in variables.storage.iter().enumerate() {
        let spec = &case.system.reservoirs[r];
        for (t, variable) in row.iter().enumerate() {
            let volume = spec.storage.min
                + (spec.storage.max - spec.storage.min) * result.x[variable.index()];
            assert!(
                (volume - physical.storage[r][t]).abs() < 0.1,
                "reservoir {r}, time {t}: {volume} vs {}",
                physical.storage[r][t]
            );
        }
    }
    for (t, variable) in variables.tunnel_flow[0].iter().enumerate() {
        let q = result.x[variable.index()] * variables.tunnel_flow_scale[0];
        assert!((q - physical.columns[problem.routing.columns.tunnels[0].start + t]).abs() < 1e-5);
    }
    // Reserve activation uses the plant's head-overlap cells, while the
    // scheduled adjustable discharge stays on the operating interval.
    let mut reserve_case = case.clone();
    reserve_case.system.units[0].reserve.up_energy = Some(2.);
    reserve_case.system.units[0].reserve.down_energy = Some(2.);
    reserve_case.reserve_groups.push(crate::ReserveGroup {
        name: "Regulation".into(),
        units: vec!["Unit".into()],
        up_requirement: 1.0.into(),
        down_requirement: 0.0.into(),
        up_price: 0.0.into(),
        down_price: 0.0.into(),
        up_max: Some(1.0.into()),
        down_max: Some(0.0.into()),
        shortfall_cost: None,
        response_hours: 0.25,
        activation_hours: 1.,
    });
    let reserve_base = PreparedProblem::new(&reserve_case).unwrap();
    let reserve_problem = reserve_base
        .on_components_before(&[vec![0., 1.], fine], 1, Deadline::default())
        .unwrap();
    let local = reserve_problem
        .dispatch_on_grid(
            discrete,
            None,
            &SolveOptions::default(),
            0.,
            Deadline::default(),
        )
        .unwrap();
    assert!(local.validation.feasible, "{:?}", local.validation);
    let reserve = local.reserves.as_ref().unwrap();
    assert!((reserve.capacity.up[0][0][0] - 1.).abs() < 1e-6);
    let q = local.unit_flow[0][0];
    assert!(
        reserve.up_flow[0]
            .iter()
            .all(|&rate| rate >= q - 1e-7 && rate <= 20. + 1e-7)
    );
}

#[test]
fn refined_hydraulics_preserve_original_setpoints_ramps_targets_and_energy() {
    let mut case = reservoir_case();
    case.grid = vec![0., 0.5, 2.];
    case.prices = Series::on_grid(&case.grid, vec![80., 160.]);
    prescribe(&mut case, "Unit", vec![true; 2]);
    case.system.units[0].history = crate::UnitHistory::running(0., 1.);
    case.system.units[0].history.flow = crate::History::steps(vec![-1., 0.], vec![5.]);
    case.system.units[0].switching.startup_cost = 100.0.into();
    let ramp = |most: f64| rate("Ramp", Quantity::flow("Unit")).max(most);
    set_limits(
        &mut case,
        vec![
            ramp(10.),
            Limit::new("Plan", Quantity::flow("Unit"))
                .equal(crate::Series::steps(vec![0., 0.5], vec![5., 15.])),
            Limit::new("Final storage", Quantity::storage("Lake"))
                .at(2.)
                .min(LimitValue::priced(3e6, 0.001).within(1e5)),
            Limit::new("Mean power", Quantity::power("Unit"))
                .between(0., 2.)
                .min(LimitValue::priced(10., 2.).within(10.)),
        ],
    );
    let controls = crate::Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true; 2]],
        unit_flow: vec![vec![5., 15.]],
        river_withdrawal: vec![],
        tunnel_opening: vec![],
    };
    let p = PreparedProblem::new(&case).unwrap();
    let coarse = p.reconstruct(&controls).unwrap();
    let fine = p
        .on_mesh(
            &[0., 0.125, 0.5, 0.75, 1.5, 2.],
            p.routing.transport_substeps,
        )
        .unwrap()
        .reconstruct(&controls)
        .unwrap();
    assert!(coarse.validation.feasible, "{:?}", coarse.validation);
    assert!(fine.validation.feasible, "{:?}", fine.validation);
    assert!((coarse.objective - fine.objective).abs() < 1e-7);
    assert!((fine.storage[0].last().unwrap() - (3e6 - 90000.)).abs() < 1e-7);
    for (a, b) in coarse
        .net_power(&case)
        .unwrap()
        .iter()
        .zip(fine.net_power(&case).unwrap())
    {
        assert!((a - b).abs() < 1e-9);
    }
    for (a, b) in coarse.limits.iter().zip(&fine.limits) {
        assert_eq!(a.windows, b.windows);
        assert!((a.cost - b.cost).abs() < 1e-8);
        for (a, b) in a.values.iter().zip(&b.values) {
            assert!((a - b).abs() < 1e-8);
        }
    }
    assert_eq!(fine.controls().unwrap().unit_flow, controls.unit_flow);
    case.limits[0] = ramp(9.);
    let p = PreparedProblem::new(&case).unwrap();
    let invalid = p
        .on_mesh(&fine.grid, p.routing.transport_substeps)
        .unwrap()
        .reconstruct(&controls)
        .unwrap();
    assert!(!invalid.validation.feasible);
}

#[test]
fn mean_power_setpoint_integrates_nonlinear_conversion_on_unequal_steps() {
    let mut case = reservoir_case();
    let reservoir = &mut case.system.reservoirs[0];
    reservoir.storage = Bounds::new(0., 100_000.);
    reservoir.initial_storage = 72_000.;
    reservoir.water_value = 0.;
    reservoir.level = StorageCurve::Polynomial {
        reference_volume: 72_000.,
        elevation: 120.,
        slope: 0.001,
        curvature: 0.,
    };
    let unit = &mut case.system.units[0];
    unit.head = Bounds::new(1., 150.);
    unit.efficiency = Efficiency::Quadratic {
        peak: 0.95,
        best_flow: 10.,
        flow_curvature: 0.,
        best_head: 80.,
        head_curvature: 0.0001,
    };
    let grid = [0., 0.2, 0.55, 1.];
    let desired: f64 = grid
        .windows(2)
        .map(|w| {
            let head = 100. - 36. * (w[0] + w[1]) / 2.;
            (w[1] - w[0]) * unit.power(10., head).unwrap()
        })
        .sum();
    case.limits
        .push(Limit::new("Plan", Quantity::power("Unit")).equal(desired));
    let problem = PreparedProblem::new(&case).unwrap();
    let fine = problem.on_mesh(&grid, 1).unwrap();
    let start = fine
        .reconstruct(&crate::Controls {
            head_guess: None,
            reserve_capacity: None,
            commitment: vec![vec![true]],
            unit_flow: vec![vec![9.]],
            river_withdrawal: vec![],
            tunnel_opening: vec![],
        })
        .unwrap();
    assert!(!start.validation.feasible);
    let point = crate::optimization::start::StartingPoint::from_schedule(&fine, &start).unwrap();
    let (result, _) = fine
        .dispatch_on_points(
            point.controls.clone(),
            Some(&point),
            &fine.operating_points,
            &SolveOptions {
                time_limit: 3.,
                ..Default::default()
            },
            0.,
            Deadline::default(),
        )
        .unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    assert!((result.controls().unwrap().unit_flow[0][0] - 10.).abs() < 1e-5);
    assert!((result.objective - desired * 100.).abs() < 1e-4);
}

#[test]
fn refined_dispatch_holds_discharge_and_charges_startup_once() {
    let mut case = reservoir_case();
    case.grid = vec![0., 1., 2.];
    case.prices = Series::on_grid(&case.grid, vec![50., 100.]);
    prescribe(&mut case, "Unit", vec![false, true]);
    case.system.units[0].switching.startup_cost = 123.0.into();
    // Running flow is ten m³/s. Head decreases from 80 to 79.28 m,
    // so the original interval's requested power is its integrated mean.
    let expected_power = 0.00981 * 10. * 0.9 * (80. - 0.72 / 2.);
    let source = case.system.plants[0].source.clone();
    let target = case.system.plants[0].target.clone();
    set_limits(
        &mut case,
        vec![
            Limit::new("Starting head", Quantity::head(source, target))
                .min(79.9)
                .when_starting("Unit"),
            Limit::new("Plan", Quantity::power("Unit"))
                .equal(crate::Series::steps(vec![0., 1.], vec![0., expected_power])),
        ],
    );
    let controls = crate::Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![false, true]],
        unit_flow: vec![vec![0., 10.]],
        river_withdrawal: vec![],
        tunnel_opening: vec![],
    };
    let p = PreparedProblem::new(&case).unwrap();
    let fine = p
        .on_mesh(&[0., 0.3, 1., 1.2, 1.5, 2.], p.routing.transport_substeps)
        .unwrap();
    let result = fine
        .refine(
            &controls,
            &SolveOptions {
                time_limit: 3.,
                ..Default::default()
            },
        )
        .unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    for &q in &result.unit_flow[0][2..] {
        assert!((q - 10.).abs() < 1e-5);
    }
    let power = result.net_power(&case).unwrap();
    assert!(power[0].abs() < 1e-8 && (power[1] - expected_power).abs() < 1e-6);
    assert!((result.unit_power[0][2] - result.unit_power[0][4]).abs() > 0.01);
    let expected = expected_power * 100. - 123. - 36.;
    assert!(
        (result.objective - expected).abs() < 1e-4,
        "{} vs {expected}",
        result.objective
    );
    let replay = fine.reconstruct(&result.controls().unwrap()).unwrap();
    assert!(replay.validation.feasible, "{:?}", replay.validation);
    assert!((replay.objective - result.objective).abs() < 1e-7);
}

#[test]
fn fixed_speed_pump_flows_follow_each_hydraulic_step_without_new_controls() {
    let mut case = reservoir_case();
    case.system.plants[0].source = "Sea".into();
    case.system.plants[0].target = "Lake".into();
    let pump = &mut case.system.units[0];
    pump.mode = crate::UnitMode::Pump;
    pump.head = Bounds::new(60., 100.);
    pump.flow = Bounds::new(8., 12.);
    pump.pump_characteristic = Some(
        crate::PumpCharacteristic::new(
            vec![60., 80., 100.],
            vec![11., 10., 9.],
            vec![0.85; 3],
            crate::Extrapolation::Error,
        )
        .unwrap(),
    );
    let controls = crate::Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true]],
        unit_flow: vec![vec![10.]],
        river_withdrawal: vec![],
        tunnel_opening: vec![],
    };
    let p = PreparedProblem::new(&case).unwrap();
    let fine = p
        .on_mesh(&[0., 0.1, 0.4, 1.], p.routing.transport_substeps)
        .unwrap();
    let result = fine
        .refine(
            &controls,
            &SolveOptions {
                time_limit: 3.,
                ..Default::default()
            },
        )
        .unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    let mut storage = 3e6;
    for (t, w) in result.grid.windows(2).enumerate() {
        let h0 = 20. + 20e-6 * storage;
        let q = (14. - 0.05 * h0) / (1. + 0.05 * 20e-6 * 3600. * (w[1] - w[0]) / 2.);
        assert!((result.unit_flow[0][t] - q).abs() < 1e-6);
        storage += q * 3600. * (w[1] - w[0]);
        assert!((result.storage[0][t + 1] - storage).abs() < 1e-5);
    }
    assert!((result.unit_flow[0][0] - result.unit_flow[0][2]).abs() > 0.01);
    assert!(result.objective < 0.);
}

#[test]
fn refined_dispatch_restores_feasibility_in_a_small_reservoir_with_delayed_arrivals() {
    let mut case = delayed_forebay_case();
    case.system.reservoirs[1].level = StorageCurve::Table(
        crate::TableCurve::new(vec![0., 400., 600., 1000.], vec![45., 48., 51., 55.]).unwrap(),
    );
    let controls = crate::Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true; 2]; 2],
        unit_flow: vec![vec![20.; 2], vec![10.; 2]],
        river_withdrawal: vec![vec![0.; 2]],
        tunnel_opening: vec![],
    };
    let p = PreparedProblem::new(&case).unwrap();
    let fine = p
        .on_mesh(
            &[0., 0.1, 0.5, 0.75, 1., 1.25, 1.5],
            p.routing.transport_substeps,
        )
        .unwrap();
    let initial = fine.reconstruct(&controls).unwrap();
    assert!(!initial.validation.feasible);
    let result = fine
        .refine(
            &controls,
            &SolveOptions {
                time_limit: 4.,
                ..Default::default()
            },
        )
        .unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    assert!(
        result.storage[1]
            .iter()
            .all(|v| (-1e-4..=1000.0001).contains(v))
    );
    let held = fine
        .mesh
        .hold(&result.controls().unwrap().unit_flow)
        .unwrap();
    for (row, expected) in result.unit_flow.iter().zip(held) {
        for (q, value) in row.iter().zip(expected) {
            assert!((q - value).abs() < 1e-9);
        }
    }
    let replay = fine.reconstruct(&result.controls().unwrap()).unwrap();
    assert!(replay.validation.feasible, "{:?}", replay.validation);
    assert!((replay.objective - result.objective).abs() < 1e-6);
}

#[test]
fn moving_storage_knot_constraints_limit_actual_peak_generation() {
    let mut case = reservoir_case();
    case.grid = vec![0., 0.05];
    case.prices = Series::on_grid(&case.grid, vec![100.]);
    let upper = &mut case.system.reservoirs[0];
    upper.storage = Bounds::new(0., 1000.);
    upper.initial_storage = 1000.;
    upper.water_value = 0.;
    upper.level = StorageCurve::Table(
        crate::TableCurve::new(vec![0., 600., 1000.], vec![30., 90., 92.]).unwrap(),
    );
    case.system.reservoirs.push(Reservoir {
        inflow: Default::default(),
        name: "Lower lake".into(),
        storage: Bounds::new(0., 1000.),
        initial_storage: 1000.,
        water_value: 0.,
        level: StorageCurve::Polynomial {
            reference_volume: 0.,
            elevation: 20.,
            slope: 0.03,
            curvature: 0.,
        },
        history: Default::default(),
    });
    case.system.plants[0].target = "Lower lake".into();
    case.system
        .plants
        .push(Plant::new("Lower station", "Lower lake", "Sea"));
    let unit = &mut case.system.units[0];
    unit.flow = Bounds::new(2., 5.);
    unit.power = Bounds::new(0., 1.6);
    unit.head = Bounds::new(1., 100.);
    case.system.units.push(Unit::new(
        "Lower unit",
        "Lower station",
        Bounds::new(6., 6.),
        Bounds::new(0., 10.),
        Bounds::new(1., 100.),
        Efficiency::constant(0.9),
    ));
    prescribe(&mut case, "Lower unit", vec![true]);
    let mut controls = crate::Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true]; 2],
        unit_flow: vec![vec![4.2], vec![6.]],
        river_withdrawal: vec![],
        tunnel_opening: vec![],
    };
    let p = PreparedProblem::new(&case).unwrap();
    // Both interval endpoints obey the upper machine's power limit, but
    // its working head peaks when the upper storage crosses 600 m³.
    let physical = p.reconstruct(&controls).unwrap();
    for k in [0, physical.grid.len() - 1] {
        let head = case.system.reservoirs[0]
            .level
            .level(physical.storage[0][k])
            .unwrap()
            - case.system.reservoirs[1]
                .level
                .level(physical.storage[1][k])
                .unwrap();
        assert!(
            case.system.units[0]
                .power(controls.unit_flow[0][0], head)
                .unwrap()
                < case.system.units[0].power.max
        );
    }
    assert!(!physical.validation.feasible);
    controls.unit_flow[0][0] = 3.;
    let result = p
        .refine(
            &controls,
            &SolveOptions {
                time_limit: 3.,
                ..Default::default()
            },
        )
        .unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    let q = result.controls().unwrap().unit_flow[0][0];
    // At the moving crossing, t=400/Q seconds and Q*H=28Q+72.
    let optimum = (1.6 / (0.00981 * 0.9) - 72.) / 28.;
    let peak_power = 0.00981 * 0.9 * (28. * q + 72.);
    assert!(peak_power <= 1.6 + 1e-6, "{peak_power}");
    assert!((q - optimum).abs() < 1e-3, "Q={q}, expected {optimum}");
    let (fine, error) = p
        .validate_replay(&result, &crate::TimeAccuracy::default())
        .unwrap();
    assert!(fine.validation.feasible && error.converged());
}

#[test]
fn small_reservoir_outlet_converges_to_analytic_decay_with_held_gate() {
    let mut case = reservoir_case();
    case.grid = vec![0., 0.5];
    case.prices = Series::on_grid(&case.grid, vec![0.]);
    free_units(&mut case);
    case.system.units.clear();
    case.system.plants.clear();
    let r = &mut case.system.reservoirs[0];
    r.storage = Bounds::new(0., 1000.);
    r.initial_storage = 500.;
    r.water_value = 0.;
    r.level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 10.,
        slope: 0.01,
        curvature: 0.,
    };
    case.system.rivers.push(crate::River {
        name: "Outlet".into(),
        source: "Below the opening".into(),
        target: "Sea".into(),
        capacity: 5.,
        minimum_flow: 0.,
        switching: Default::default(),
        transport: Default::default(),
        allocation: 1.,
        inflow: 0.0.into(),
        water_value: 0.,
        history: Default::default(),
    });
    let rating = crate::TableCurve::new(vec![10., 20.], vec![0., 1.]).unwrap();
    let passage = crate::Element::rating(rating);
    let opening = crate::Tunnel::new("Opening", "Lake", "Outlet", 5., passage);
    case.system.tunnels.push(opening);
    let controls = crate::Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![],
        unit_flow: vec![],
        river_withdrawal: vec![vec![0.]],
        tunnel_opening: vec![vec![1.]],
    };
    let p = PreparedProblem::new(&case).unwrap();
    let exact = 500. * (-1.8f64).exp();
    let mut previous_error = f64::INFINITY;
    for steps in [1, 2, 4, 8, 16] {
        let grid: Vec<_> = (0..=steps).map(|k| 0.5 * k as f64 / steps as f64).collect();
        let result = p
            .on_mesh(&grid, p.routing.transport_substeps)
            .unwrap()
            .reconstruct(&controls)
            .unwrap();
        assert!(result.validation.feasible, "{:?}", result.validation);
        let (replay, estimate) = p
            .validate_replay(&result, &crate::TimeAccuracy::default())
            .unwrap();
        assert!(replay.validation.feasible, "{:?}", replay.validation);
        assert_eq!(
            replay.controls().unwrap().tunnel_opening,
            controls.tunnel_opening
        );
        if steps == 1 {
            assert!(!estimate.converged());
        }
        if steps == 16 {
            assert!(estimate.converged(), "{estimate:?}");
        }
        let end = *result.storage[0].last().unwrap();
        let error = (end - exact).abs();
        assert!(error < previous_error);
        if steps >= 4 {
            assert!(previous_error / error > 3.5);
        }
        previous_error = error;
        let released: f64 = result.river_release[0]
            .iter()
            .zip(grid.windows(2))
            .map(|(q, w)| 3600. * q * (w[1] - w[0]))
            .sum();
        assert!((released + end - 500.).abs() < 1e-6);
        assert_eq!(
            result.controls().unwrap().tunnel_opening,
            controls.tunnel_opening
        );
    }
    assert!(previous_error < 0.2);
    let optimized = p
        .refine(
            &controls,
            &SolveOptions {
                time_limit: 2.,
                ..Default::default()
            },
        )
        .unwrap();
    assert!(optimized.validation.feasible, "{:?}", optimized.validation);
    assert!(optimized.time_error.as_ref().unwrap().converged());
    assert!(
        (optimized.storage[0].last().unwrap() - exact).abs() < 1.,
        "end {:?}, exact {exact}, error {:?}",
        optimized.storage[0].last(),
        optimized.time_error
    );
    let (checked, error) = p
        .validate_replay(&optimized, &crate::TimeAccuracy::default())
        .unwrap();
    assert!(checked.validation.feasible && error.converged());
    // The one-hour midpoint equation has negative final storage although
    // the continuous outlet law preserves positivity. Grid error must be
    // resolved before declaring the physical controls infeasible.
    case.grid[1] = 1.;
    let p = PreparedProblem::new(&case).unwrap();
    assert!(!p.reconstruct(&controls).unwrap().validation.feasible);
    let result = p
        .refine(
            &controls,
            &SolveOptions {
                time_limit: 3.,
                ..Default::default()
            },
        )
        .unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    assert!(result.time_error.as_ref().unwrap().converged());
    let exact = 500. * (-3.6f64).exp();
    assert!((result.storage[0].last().unwrap() - exact).abs() < 1.);
    assert!(result.storage[0].iter().all(|&v| v > 0.));
}

#[test]
fn prepared_problem_can_be_solved_repeatedly_without_changing_inputs() {
    let case = reservoir_case();
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let first = problem.solve(&SolveOptions::default()).unwrap();
    let second = problem.solve(&SolveOptions::default()).unwrap();
    assert!(first.validation.feasible && second.validation.feasible);
    assert!((first.objective - second.objective).abs() < 1e-6);
    assert_eq!(problem.case().system.reservoirs[0].initial_storage, 3e6);
}

#[test]
fn preparation_rejects_invalid_physical_data_before_solving() {
    let mut case = reservoir_case();
    case.system.reservoirs[0].initial_storage = -1.;
    assert!(matches!(
        SchedulingProblem::new(&case),
        Err(Error::Input(_))
    ));
}

#[test]
fn elapsed_time_and_discharge_ramps_are_enforced_on_unequal_intervals() {
    let mut case = reservoir_case();
    case.grid = vec![0., 0.5, 1.5, 3.];
    case.prices = Series::on_grid(&case.grid, vec![-100., 200., 200.]);
    free_units(&mut case);
    case.system.units[0].switching.minimum_up_time = 1.;
    case.system.units[0].history = crate::UnitHistory {
        flow: crate::History::steps(vec![-0.5, 0.], vec![5.]),
        ..Default::default()
    };
    set_limits(
        &mut case,
        vec![rate("Ramp", Quantity::flow("Unit")).min(-3.).max(2.)],
    );
    let result = solve(
        &case,
        &SolveOptions {
            time_limit: 5.,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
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
    case.system.units[0].history = crate::UnitHistory {
        power: crate::History::steps(vec![-0.5, 0.], vec![5.]),
        ..Default::default()
    };
    set_limits(
        &mut case,
        vec![rate("Ramp", Quantity::power("Unit")).min(-3.).max(2.)],
    );
    let result = solve(
        &case,
        &SolveOptions {
            time_limit: 5.,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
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
    case.system.reservoirs[0].level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 120.,
        slope: 0.,
        curvature: 0.,
    };
    let unit = &mut case.system.units[0];
    unit.flow.min = 1.;
    unit.power.min = 0.00981 * 100. * 0.9;
    let minimum_power = unit.power.min;
    set_limits(
        &mut case,
        vec![rate("Ramp", Quantity::power("Unit")).equal(0.)],
    );
    let result = solve(&case, &SolveOptions::default()).unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    assert!((result.unit_power[0][0] - minimum_power).abs() < 1e-6);
    assert!((result.unit_flow[0][0] - 1.).abs() < 1e-6);
    assert_eq!(result.unit_power[0][1], 0.);
}

#[test]
fn historical_output_can_exceed_new_limits_but_transition_must_obey_ramps() {
    let mut case = reservoir_case();
    let unit = &mut case.system.units[0];
    unit.power.max = 8.;
    unit.history = crate::UnitHistory {
        flow: crate::History::steps(vec![-1., 0.], vec![25.]),
        power: crate::History::steps(vec![-1., 0.], vec![15.]),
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
    let result = solve(&case, &SolveOptions::default()).unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    assert!((7.9..8.).contains(&result.unit_power[0][0]));
    let initial_power = case.system.units[0]
        .power(result.unit_flow[0][0], 80.)
        .unwrap();
    assert!((initial_power - 8.).abs() < 1e-5);
    case.limits[0] = power(-6.);
    let result = solve(&case, &SolveOptions::default()).unwrap();
    assert!(!result.validation.feasible);
}

#[test]
fn a_stopped_unit_cannot_supply_nonzero_historical_generation() {
    let mut case = reservoir_case();
    case.system.units[0].history = crate::UnitHistory {
        on: crate::History::steps(vec![-1., 0.], vec![0.]),
        power: crate::History::steps(vec![-1., 0.], vec![1.]),
        ..Default::default()
    };
    assert!(matches!(
        SchedulingProblem::new(&case),
        Err(Error::Input(_))
    ));
}

#[test]
fn a_start_requires_remaining_on_through_the_minimum_up_time() {
    let mut case = reservoir_case();
    case.grid = vec![0., 1., 2., 3., 4.];
    case.prices = Series::on_grid(&case.grid, vec![-100., 200., -100., 200.]);
    free_units(&mut case);
    case.system.units[0].switching.minimum_up_time = 2.;
    let result = solve(
        &case,
        &SolveOptions {
            time_limit: 5.,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(result.validation.feasible);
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
    case.system.units[0].history.on = crate::History::steps(vec![-0.5, 0.], vec![0.]);
    let result = solve(
        &case,
        &SolveOptions {
            time_limit: 5.,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(result.validation.feasible);
    assert_eq!(result.commitment[0], vec![false, false, true]);
}

#[test]
fn shutdown_is_charged_once_and_prescribed_dwell_violations_are_rejected() {
    let mut case = reservoir_case();
    prescribe(&mut case, "Unit", vec![false]);
    case.system.units[0].history = crate::UnitHistory::running(0., 1.);
    case.system.units[0].switching.shutdown_cost = 137.0.into();
    let result = solve(&case, &SolveOptions::default()).unwrap();
    assert!(result.validation.feasible);
    assert!((result.objective - (-137.)).abs() < 1e-6);
    case.system.units[0].switching.minimum_up_time = 2.;
    assert!(matches!(
        SchedulingProblem::new(&case),
        Err(Error::Input(_))
    ));
}

#[test]
fn measured_storage_curve_optimizes_across_a_knot_with_exact_energy() {
    let mut case = reservoir_case();
    case.system.reservoirs[0].level = StorageCurve::Table(
        crate::TableCurve::new(vec![1e6, 2_950_000., 3e6, 4e6], vec![60., 99., 102., 110.])
            .unwrap(),
    );
    let result = solve(&case, &SolveOptions::default()).unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    assert!((result.unit_flow[0][0] - 20.).abs() < 1e-5);
    let mean = (22000. * (98.56 + 99.) / 2. + 50000. * (99. + 102.) / 2.) / 72000.;
    let expected = 100. * 0.00981 * 20. * 0.9 * (mean - 20.) - 72.;
    assert!((result.head[0][0] - mean).abs() < 1e-6);
    assert!(
        (result.objective - expected).abs() < 0.01,
        "{} vs {expected}",
        result.objective
    );
    let after = result.storage[0][1];
    let curve = &case.system.reservoirs[0].level;
    let potential_change = curve.potential(3e6).unwrap() - curve.potential(after).unwrap();
    assert!((potential_change - (3e6 - after) * result.head[0][0]).abs() < 1e-5);
}

#[test]
fn measured_storage_curve_handles_no_volume_change_at_a_knot() {
    let mut case = reservoir_case();
    case.system.reservoirs[0].level = StorageCurve::Table(
        crate::TableCurve::new(vec![1e6, 3e6, 4e6], vec![60., 100., 105.]).unwrap(),
    );
    prescribe(&mut case, "Unit", vec![false]);
    let result = solve(&case, &SolveOptions::default()).unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    assert!((result.storage[0][1] - 3e6).abs() < 0.001);
    assert!((result.head[0][0] - 100.).abs() < 1e-8);
}

#[test]
fn measured_forebay_curve_integrates_the_complete_delayed_storage_path() {
    let mut case = delayed_forebay_case();
    case.system.reservoirs[1].level = StorageCurve::Table(
        crate::TableCurve::new(vec![0., 400., 600., 1000.], vec![45., 48., 51., 55.]).unwrap(),
    );
    let result = solve(&case, &SolveOptions::default()).unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    let middle = result.storage[1][1] + 1800. * (result.unit_flow[0][0] - result.unit_flow[1][1]);
    assert!((-0.01..=1000.01).contains(&middle));
    let curve = &case.system.reservoirs[1].level;
    let mean = |a: f64, b: f64| {
        if a == b {
            return curve.trial_level(a);
        }
        let (lo, hi) = (a.min(b), a.max(b));
        let mut knots = vec![lo];
        knots.extend([400., 600.].into_iter().filter(|&v| lo < v && v < hi));
        knots.push(hi);
        knots
            .windows(2)
            .map(|w| (w[1] - w[0]) * (curve.trial_level(w[0]) + curve.trial_level(w[1])) / 2.)
            .sum::<f64>()
            / (hi - lo)
    };
    let expected = 0.5 * (mean(result.storage[1][1], middle) + mean(middle, result.storage[1][2]));
    assert!((result.head[1][1] - expected).abs() < 1e-7);
}

#[test]
fn storage_tables_must_be_monotone_and_cover_the_operating_domain() {
    let mut case = reservoir_case();
    case.system.reservoirs[0].level =
        StorageCurve::Table(crate::TableCurve::new(vec![2e6, 4e6], vec![60., 100.]).unwrap());
    assert!(matches!(
        SchedulingProblem::new(&case),
        Err(Error::Input(_))
    ));
    case.system.reservoirs[0].level =
        StorageCurve::Table(crate::TableCurve::new(vec![1e6, 4e6], vec![100., 60.]).unwrap());
    assert!(matches!(
        SchedulingProblem::new(&case),
        Err(Error::Input(_))
    ));
}

#[test]
fn measured_watercourse_optimizes_with_pressure_loops_river_splits_and_commitment() {
    let case: ScheduleCase =
        serde_json::from_str(include_str!("../../examples/data/tabulated_cascade.json")).unwrap();
    let result = solve(
        &case,
        &SolveOptions {
            time_limit: 5.,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    // Count every parcel once: in a reservoir or in transit through a reach.
    for t in 0..case.intervals() {
        let seconds = 3600. * (case.grid[t + 1] - case.grid[t]);
        let stored: f64 = result.storage.iter().map(|row| row[t + 1] - row[t]).sum();
        let in_transit: f64 = result
            .river_storage
            .iter()
            .map(|row| row[t + 1] - row[t])
            .sum();
        let natural: f64 = (case.system.reservoirs.iter())
            .map(|r| r.inflow.at(case.grid[t]).unwrap())
            .sum();
        let exported = result.unit_flow[2][t];
        assert!((stored + in_transit - seconds * (natural - exported)).abs() < 0.01);
    }
}

#[test]
fn a_table_flat_over_the_operating_range_has_the_correct_constant_head() {
    let mut case = reservoir_case();
    case.system.reservoirs[0].level = StorageCurve::Table(
        crate::TableCurve::new(vec![0., 1e6, 4e6, 5e6], vec![50., 100., 100., 110.]).unwrap(),
    );
    let result = solve(&case, &SolveOptions::default()).unwrap();
    assert!(result.validation.feasible);
    assert_eq!(result.head[0][0], 100.);
    assert!((result.unit_flow[0][0] - 20.).abs() < 1e-5);
    assert!((result.objective - (100. * 0.00981 * 20. * 80. * 0.9 - 72.)).abs() < 0.01);
}

#[test]
fn complete_reservoir_optimization() {
    let case = reservoir_case();
    let result = solve(&case, &SolveOptions::default()).unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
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
fn off_units_have_exactly_zero_discharge_and_generation() {
    let mut case = reservoir_case();
    prescribe(&mut case, "Unit", vec![false]);
    let result = solve(&case, &SolveOptions::default()).unwrap();
    assert!(result.validation.feasible);
    assert_eq!(result.unit_flow[0][0], 0.);
    assert_eq!(result.unit_power[0][0], 0.);
    assert!((result.storage[0][1] - 3e6).abs() < 1e-6);
}

#[test]
fn storage_head_is_energy_consistent_even_for_equal_volumes() {
    let c = StorageCurve::Polynomial {
        reference_volume: 1e6,
        elevation: 75.,
        slope: 2e-5,
        curvature: 1e-11,
    };
    for (a, b) in [(1e6, 2e6), (2e6, 1e6), (1e6, 1e6), (1e6, 1e6 + 1e-5)] {
        let mean = c.mean_level(a, b).unwrap();
        assert!(mean.is_finite());
        if a == b {
            assert_eq!(mean, c.level(a).unwrap());
        } else {
            assert!(
                ((b - a) * mean - (c.potential(b).unwrap() - c.potential(a).unwrap())).abs()
                    < 1e-7 * (1. + ((b - a) * mean).abs())
            );
        }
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
        let controls = crate::Controls {
            reserve_capacity: None,
            head_guess: None,
            commitment: vec![vec![true], vec![false]],
            unit_flow: vec![vec![flow], vec![0.]],
            river_withdrawal: vec![],
            tunnel_opening: vec![],
        };
        let witness = SchedulingProblem::new(&case)
            .unwrap()
            .reconstruct(&controls)
            .unwrap();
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
        let result = problem.solve(&SolveOptions::default()).unwrap();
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
    let controls = crate::Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true]],
        unit_flow: vec![vec![10.]],
        river_withdrawal: vec![],
        tunnel_opening: vec![],
    };
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let initial = problem.reconstruct(&controls).unwrap();
    assert!(initial.validation.feasible);
    let result = problem
        .solve_from(&controls, &SolveOptions::default())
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
    let controls = crate::Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true]],
        unit_flow: vec![vec![10.]],
        river_withdrawal: vec![],
        tunnel_opening: vec![],
    };
    let options = SolveOptions {
        time_limit: 5.,
        ..Default::default()
    };
    let feasible = SchedulingProblem::new(&case)
        .unwrap()
        .solve_from(&controls, &options)
        .unwrap();
    assert!(feasible.validation.feasible);
    assert!(feasible.time_error.unwrap().converged());
    // With the unit required to run, no schedule can meet this minimum storage.
    prescribe(&mut case, "Unit", vec![true]);
    case.limits.push(
        Limit::new("Final storage", Quantity::storage("Lake"))
            .at(1.)
            .min(3e6),
    );
    let shortfall = SchedulingProblem::new(&case)
        .unwrap()
        .solve_from(&controls, &options)
        .unwrap();
    assert!(!shortfall.validation.feasible);
}

#[test]
fn commitment_can_turn_off_during_negative_prices() {
    let mut case = reservoir_case();
    case.grid = vec![0., 0.5, 1.5];
    case.prices = Series::on_grid(&case.grid, vec![-100., 150.]);
    free_units(&mut case);
    let result = solve(
        &case,
        &SolveOptions {
            time_limit: 5.,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    assert_eq!(result.commitment[0], vec![false, true]);
    assert_eq!(result.unit_flow[0][0], 0.);
    assert!((result.unit_flow[0][1] - 20.).abs() < 1e-5);
}

#[test]
fn pressure_loop_conserves_water_and_handles_reversed_tunnel_orientation() {
    let mut case = reservoir_case();
    case.system.plants[0].source = "Intake".into();
    case.system.units[0].head = Bounds::new(1., 120.);
    case.system.tunnels = vec![
        crate::Tunnel::new("Main", "Lake", "Intake", 20., crate::Element::loss(0.1)),
        crate::Tunnel::new("Parallel", "Intake", "Lake", 20., crate::Element::loss(0.4)),
    ];
    let result = solve(&case, &SolveOptions::default()).unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    assert!((result.unit_flow[0][0] - 20.).abs() < 1e-4);
    let (a, b) = (result.tunnel_flow[0][0], result.tunnel_flow[1][0]);
    assert!(a > 0. && b < 0.);
    assert!((a / (-b) - 2.).abs() < 1e-6);
    assert!((a - b - result.unit_flow[0][0]).abs() < 1e-6);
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
        reservoir.level = StorageCurve::Polynomial {
            reference_volume: 0.,
            elevation: head,
            slope: 0.,
            curvature: 0.,
        };
        case.system.tunnels.push(crate::Tunnel::new(
            format!("{} intake", reservoir.name),
            reservoir.name.clone(),
            "Intake",
            20.,
            crate::Element::loss(1.),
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
    let schedule = SchedulingProblem::new(&case)
        .unwrap()
        .solve(&SolveOptions::default())
        .unwrap();
    assert!(schedule.validation.feasible, "{:?}", schedule.validation);
    assert!((schedule.unit_flow[0][0] - 15.).abs() < 1e-6);
    assert!((schedule.tunnel_flow[0][0] - 5.).abs() < 1e-6);
    assert!((schedule.tunnel_flow[1][0] - 10.).abs() < 1e-6);
    assert!((schedule.head[2][0] - 75.).abs() < 1e-6);
}

#[test]
fn small_reservoir_couples_two_plants_without_small_time_steps() {
    let mut case = reservoir_case();
    case.system.reservoirs.push(Reservoir {
        inflow: Default::default(),
        history: Default::default(),
        name: "Forebay".into(),
        storage: Bounds::new(0., 1000.),
        initial_storage: 500.,
        level: StorageCurve::Polynomial {
            reference_volume: 0.,
            elevation: 45.,
            slope: 0.01,
            curvature: 0.,
        },
        water_value: 0.,
    });
    case.system.plants[0].target = "Forebay".into();
    case.system.units[0].head = Bounds::new(1., 120.);
    let mut downstream = case.system.units[0].clone();
    downstream.name = "Downstream".into();
    downstream.plant = "Downstream".into();
    case.system
        .plants
        .push(Plant::new("Downstream", "Forebay", "Sea"));
    case.system.units.push(downstream);
    case.grid = vec![0., 1., 3.];
    case.prices = Series::on_grid(&case.grid, vec![30., 150.]);
    free_units(&mut case);
    prescribe(&mut case, "Unit", vec![true, true]);
    prescribe(&mut case, "Downstream", vec![true, true]);
    let result = solve(&case, &SolveOptions::default()).unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    for (t, dt) in [1., 2.].iter().enumerate() {
        let change = 3600. * dt * (result.unit_flow[0][t] - result.unit_flow[1][t]);
        assert!((change - (result.storage[1][t + 1] - result.storage[1][t])).abs() < 0.005);
    }
}

fn delayed_forebay_case() -> ScheduleCase {
    let mut case = reservoir_case();
    case.system.reservoirs.push(Reservoir {
        inflow: Default::default(),
        history: Default::default(),
        name: "Forebay".into(),
        storage: Bounds::new(0., 1000.),
        initial_storage: 500.,
        level: StorageCurve::Polynomial {
            reference_volume: 0.,
            elevation: 45.,
            slope: 0.01,
            curvature: 0.,
        },
        water_value: 0.,
    });
    case.system.boundaries.push(Boundary {
        name: "Tailwater".into(),
        head: 60.0.into(),
    });
    case.system.plants[0].target = "Tailwater".into();
    case.system.units[0].head = Bounds::new(1., 120.);
    case.system.plants[0].discharge_river = Some("River".into());
    let mut lower = case.system.units[0].clone();
    lower.name = "Lower".into();
    lower.plant = "Downstream".into();
    case.system
        .plants
        .push(Plant::new("Downstream", "Forebay", "Sea"));
    case.system.units.push(lower);
    let mut river = crate::River {
        minimum_flow: 0.,
        switching: Default::default(),
        name: "River".into(),
        source: "Outfall".into(),
        target: "Forebay".into(),
        transport: crate::RiverTransport::Fixed { delay: 0.5 },
        capacity: 30.,
        allocation: 1.,
        inflow: 0.0.into(),
        water_value: 0.,
        history: Default::default(),
    };
    river.history = crate::History::steps(vec![-1., 0.], vec![5.]);
    case.system.rivers.push(river);
    case.grid = vec![0., 0.5, 1.5];
    case.prices = Series::on_grid(&case.grid, vec![-100., 150.]);
    free_units(&mut case);
    prescribe(&mut case, "Unit", vec![true, true]);
    prescribe(&mut case, "Lower", vec![true, true]);
    case
}

/// The income that dispatch reaches does not depend on its start, even if the
/// simulated volume of a small pond is far beyond its limits there.
#[test]
fn dispatch_reaches_the_same_income_from_flows_that_a_pond_cannot_hold() {
    let hours = 24;
    let mut case = delayed_forebay_case();
    case.grid = (0..=hours).map(f64::from).collect();
    case.prices = Series::on_grid(
        &case.grid,
        (0..hours).map(|t| 40. + f64::from(t % 24)).collect(),
    );
    prescribe(&mut case, "Unit", vec![true; hours as usize]);
    prescribe(&mut case, "Lower", vec![true; hours as usize]);
    for reservoir in &mut case.system.reservoirs {
        reservoir.water_value = 0.;
    }
    let problem = PreparedProblem::new(&case).unwrap();
    let flows = case.system.units[0].flow;
    let income = [
        [flows.max, flows.min],
        [flows.min, flows.max],
        [flows.max; 2],
    ]
    .map(|start| {
        let controls = crate::Controls {
            reserve_capacity: None,
            head_guess: None,
            commitment: vec![vec![true; hours as usize]; 2],
            unit_flow: start.map(|q| vec![q; hours as usize]).to_vec(),
            river_withdrawal: vec![vec![0.; hours as usize]],
            tunnel_opening: vec![],
        };
        let options = SolveOptions {
            time_limit: 20.,
            ..Default::default()
        };
        let result = problem.refine(&controls, &options).unwrap();
        assert!(result.validation.feasible, "{:?}", result.validation);
        result.objective
    });
    for other in &income[1..] {
        assert!((other - income[0]).abs() < 1e-3 * income[0], "{income:?}");
    }
}

#[test]
fn dispersed_forebay_integrates_polynomial_head_without_hydraulic_subdivision() {
    let mut case = delayed_forebay_case();
    case.grid = vec![0., 1.];
    case.prices = Series::on_grid(&case.grid, vec![100.]);
    prescribe(&mut case, "Unit", vec![true]);
    prescribe(&mut case, "Lower", vec![true]);
    case.system.rivers[0].history.values = vec![vec![6.]];
    case.system.rivers[0].transport = crate::RiverTransport::Distributed {
        curves: vec![crate::DelayCurve::new(0., vec![0., 1.], vec![1.]).unwrap()],
    };
    let controls = crate::Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true]; 2],
        unit_flow: vec![vec![5.], vec![5.5]],
        river_withdrawal: vec![vec![0.]],
        tunnel_opening: vec![],
    };
    // Arrival 6-t gives V(t)=500+1800t(1-t), peaking at 950 m³.
    // The two endpoint volumes coincide. The mean of V-500 is 300,
    // while the mean of (V-500)² is 1800²/30.
    for curvature in [0., 1e-6] {
        case.system.reservoirs[1].level = StorageCurve::Polynomial {
            reference_volume: 500.,
            elevation: 50.,
            slope: 0.01,
            curvature,
        };
        let problem = SchedulingProblem::new(&case).unwrap();
        let schedule = problem.reconstruct(&controls).unwrap();
        let expected = 53. + 108000. * curvature;
        assert!(schedule.validation.feasible, "{:?}", schedule.validation);
        assert_eq!(schedule.head[1].len(), 1);
        assert!((schedule.head[1][0] - expected).abs() < 1e-9);
        let (fine, error) = problem
            .validate_replay(&schedule, &crate::TimeAccuracy::default())
            .unwrap();
        assert!(fine.validation.feasible && error.converged(), "{error:?}");
        assert!((fine.objective - schedule.objective).abs() < 1e-6);
    }
}

#[test]
fn delayed_arrival_forces_generation_only_when_the_forebay_is_too_small() {
    let mut case = delayed_forebay_case();
    case.grid = vec![0., 1.];
    case.prices = Series::on_grid(&case.grid, vec![-100.]);
    free_units(&mut case);
    case.system.units[1].flow.min = 2.5;
    case.system.units[1].power.min = 0.;
    for (lake, elevation) in case.system.reservoirs.iter_mut().zip([100., 50.]) {
        lake.water_value = 0.;
        lake.level = StorageCurve::Polynomial {
            reference_volume: 0.,
            elevation,
            slope: 0.,
            curvature: 0.,
        };
    }
    // History supplies 5 m³/s in the first half-hour. With the upper unit
    // off, the second half is dry. An empty forebay needs at least 4500 m³
    // to pass this wave at constant discharge. Equality permits shutdown.
    // Uniform travel times on [0,1] instead give a linear arrival ramp.
    // With shutdown the volume is 9000 t (1-t), peaking at 2250 m³.
    for (transport, threshold) in [
        (crate::RiverTransport::Fixed { delay: 0.5 }, 4500.),
        (
            crate::RiverTransport::Distributed {
                curves: vec![crate::DelayCurve::new(0., vec![0., 1.], vec![1.]).unwrap()],
            },
            2250.,
        ),
    ] {
        case.system.rivers[0].transport = transport;
        for (capacity, upstream, downstream) in [(1000., 5., 17000. / 3600.), (threshold, 0., 2.5)]
        {
            let forebay = &mut case.system.reservoirs[1];
            forebay.initial_storage = 0.;
            forebay.storage.max = capacity;
            let mut problem = SchedulingProblem::new(&case).unwrap();
            let options = SolveOptions {
                time_limit: 3.,
                ..Default::default()
            };
            let gap = 1e-5;
            let result = problem.solve_with_gap(&options, gap).unwrap();
            let exact: f64 = -100. * 0.00981 * 0.9 * (40. * upstream + 30. * downstream);
            assert_eq!(result.schedule.commitment[0][0], upstream > 0.);
            assert!((result.schedule.objective - exact).abs() < gap * exact.abs());
            assert!(result.bound.upper_bound >= exact - 1e-5);
            let (fine, error) = problem
                .validate_replay(&result.schedule, &options.time_accuracy)
                .unwrap();
            assert!(fine.validation.feasible && error.converged());
        }
    }
}

#[test]
fn delayed_outfall_optimization_respects_small_reservoir_between_control_times() {
    let case = delayed_forebay_case();
    let result = solve(&case, &SolveOptions::default()).unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    assert!((result.river_arrival_volume[0][0] - 9000.).abs() < 0.01);
    // Within the second interval the arrival changes at hour 1.0.
    let middle = result.storage[1][1] + 1800. * (result.unit_flow[0][0] - result.unit_flow[1][1]);
    assert!(
        (-0.01..=1000.01).contains(&middle),
        "middle storage {middle}"
    );
    let mean_volume = (result.storage[1][1] + 2. * middle + result.storage[1][2]) / 4.;
    assert!((result.head[1][1] - (45. + 0.01 * mean_volume)).abs() < 1e-8);
    for t in 0..case.intervals() {
        let seconds = 3600. * (case.grid[t + 1] - case.grid[t]);
        let change = result.river_arrival_volume[0][t] - seconds * result.unit_flow[1][t];
        assert!((result.storage[1][t + 1] - result.storage[1][t] - change).abs() < 0.01);
    }
}

#[test]
fn endpoint_balance_cannot_hide_overflow_between_control_times() {
    let mut case = delayed_forebay_case();
    case.grid = vec![0., 1.];
    case.prices = Series::on_grid(&case.grid, vec![100.]);
    case.system.rivers[0].history.values = vec![vec![20.]];
    free_units(&mut case);
    prescribe(&mut case, "Unit", vec![false]);
    prescribe(&mut case, "Lower", vec![true]);
    let result = solve(
        &case,
        &SolveOptions {
            max_iterations: 100,
            ..Default::default()
        },
    )
    .unwrap();
    // Half an hour of 20 m³/s followed by zero cannot be buffered in 1000 m³
    // with a single constant downstream flow, although endpoint balance can.
    assert!(!result.validation.feasible);
}

#[test]
fn commitment_search_includes_delayed_water_and_river_inventory() {
    let mut case = delayed_forebay_case();
    free_units(&mut case);
    let result = solve(
        &case,
        &SolveOptions {
            time_limit: 5.,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    // In-flight water forces the downstream unit on in the first interval.
    assert!(result.commitment[1][0]);
    let releases: f64 = result.unit_flow[0]
        .iter()
        .enumerate()
        .map(|(t, q)| q * 3600. * (case.grid[t + 1] - case.grid[t]))
        .sum();
    let arrivals: f64 = result.river_arrival_volume[0].iter().sum();
    assert!(
        (result.river_storage[0][0] + releases - arrivals - result.river_storage[0][2]).abs()
            < 0.01
    );
}

#[test]
fn constant_turbine_tables_match_analytic_generation_with_changing_head_and_losses() {
    let mut case = reservoir_case();
    case.grid = vec![0., 0.5, 1.5, 3.];
    case.prices = Series::on_grid(&case.grid, vec![-100., 200., 100.]);
    prescribe(&mut case, "Unit", vec![true; 3]);
    case.system.units[0].loss_factor = 0.005;
    case.system.units[0].efficiency = Efficiency::constant(0.9);
    let analytic = solve(&case, &SolveOptions::default()).unwrap();
    let unit = &mut case.system.units[0];
    unit.efficiency = Efficiency::Table(
        crate::TurbineTable::new(
            vec![unit.head.min, unit.head.max],
            vec![
                crate::TableCurve::new(vec![5., 12., 20.], vec![0.9; 3]).unwrap(),
                crate::TableCurve::new(vec![5., 9., 15., 20.], vec![0.9; 4]).unwrap(),
            ],
            vec![unit.flow; 2],
            crate::TurbineOptions {
                interpolation: crate::DischargeInterpolation::Pchip,
                ..Default::default()
            },
        )
        .unwrap(),
    );
    let tabulated = solve(&case, &SolveOptions::default()).unwrap();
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
    case.system.reservoirs[0].level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 120.,
        slope: 0.,
        curvature: 0.,
    };
    let unit = &mut case.system.units[0];
    unit.efficiency = Efficiency::Table(
        crate::TurbineTable::new(
            vec![80., 120.],
            vec![
                crate::TableCurve::new(vec![5., 12., 20.], vec![0.9; 3]).unwrap(),
                crate::TableCurve::new(vec![5., 9., 15., 20.], vec![0.9; 4]).unwrap(),
            ],
            vec![Bounds::new(5., 10.), Bounds::new(5., 20.)],
            crate::TurbineOptions::default(),
        )
        .unwrap(),
    );
    unit.head = Bounds::new(80., 120.);
    unit.history = crate::UnitHistory::running(0., 1.);
    unit.history.power = crate::History::steps(vec![-1., 0.], vec![5.]);
    set_limits(
        &mut case,
        vec![rate("Ramp", Quantity::power("Unit")).max(3.)],
    );
    let result = solve(&case, &SolveOptions::default()).unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    assert!(
        (result.unit_power[0][0] - 8.).abs() < 1e-5,
        "{:?}, status {:?}, iterations {}",
        result.unit_power,
        result.solver_status,
        result.iterations
    );
    assert!((result.unit_power[0][1] - 11.).abs() < 1e-5);
    set_limits(&mut case, vec![]);
    let result = solve(&case, &SolveOptions::default()).unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    // At 100 m the linearly interpolated upper discharge is 15 m³/s.
    assert!((result.unit_flow[0][0] - 15.).abs() < 1e-5);
    assert!((result.unit_power[0][0] - 0.00981 * 15. * 100. * 0.9).abs() < 1e-5);
}

#[test]
fn electrical_efficiency_balance_recovers_when_a_trial_shaft_power_has_no_root() {
    let mut case = reservoir_case();
    case.system.reservoirs[0].level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 120.,
        slope: 0.,
        curvature: 0.,
    };
    case.system.units[0].power = Bounds::new(1., 10.);
    case.system.units[0].electrical_efficiency =
        crate::TableCurve::new(vec![0., 10.], vec![0.2, 0.9])
            .unwrap()
            .into();
    let result = solve(&case, &SolveOptions::default()).unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    assert!((result.unit_power[0][0] - 10.).abs() < 1e-5);
    assert!((result.unit_flow[0][0] - 10. / (0.00981 * 100. * 0.9 * 0.9)).abs() < 1e-5);
}

#[test]
fn nonlinear_efficiency_can_make_partial_load_optimal() {
    let mut case = reservoir_case();
    case.system.reservoirs[0].level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 120.,
        slope: 0.,
        curvature: 0.,
    };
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
    let result = solve(&case, &SolveOptions::default()).unwrap();
    assert!(result.validation.feasible);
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
    case.system.reservoirs[0].level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 120.,
        slope: 0.,
        curvature: 0.,
    };
    case.system.tunnels = vec![crate::Tunnel {
        gate: Some(crate::Gate::fixed(0.25)),
        ..crate::Tunnel::new("Gate", "Lake", "Sea", 50., crate::Element::loss_gate(1.))
    }];
    for tabulated in [false, true] {
        if tabulated {
            // A loss of 1 s²/m⁵ in the tunnel and 15 s²/m⁵ at the gate.
            let gate = crate::Element::gate_with_loss(vec![0.1, 0.25, 1.], vec![30., 15., 0.1]);
            case.system.tunnels[0].passage =
                crate::Passage::new(vec![crate::Element::loss(1.), gate.unwrap()]);
        }
        for reverse in [false, true] {
            let tunnel = &mut case.system.tunnels[0];
            tunnel.source = if reverse { "Sea" } else { "Lake" }.into();
            tunnel.target = if reverse { "Lake" } else { "Sea" }.into();
            let result = solve(&case, &SolveOptions::default()).unwrap();
            assert!(result.validation.feasible, "{:?}", result.validation);
            // No table: .25 * 100 = Q². Table: 100 = (1 + 15) Q².
            let magnitude = if tabulated { 2.5 } else { 5. };
            let signed = if reverse { -magnitude } else { magnitude };
            assert!((result.tunnel_flow[0][0] - signed).abs() < 1e-6);
            assert!((result.storage[0][1] - (3e6 - 3600. * magnitude)).abs() < 0.01);
        }
    }
}

#[test]
fn a_small_opening_does_not_hide_pressure_errors_in_validation() {
    let mut case = reservoir_case();
    prescribe(&mut case, "Unit", vec![false]);
    case.system.reservoirs[0].level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 120.,
        slope: 0.,
        curvature: 0.,
    };
    case.system.tunnels = vec![crate::Tunnel {
        gate: Some(crate::Gate::fixed(1e-4)),
        ..crate::Tunnel::new("Gate", "Lake", "Sea", 50., crate::Element::loss_gate(1.))
    }];
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let mut result = problem.solve(&SolveOptions::default()).unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    result.tunnel_flow[0][0] += 1e-5;
    result.storage[0][1] -= 3600. * 1e-5;
    let checked =
        crate::schedule::trajectory::evaluate(&problem.problem, result, vec![], None, 1e-7)
            .unwrap();
    assert!(!checked.validation.feasible);
    assert!(checked.validation.water_balance < 1e-8);
    assert!(checked.validation.pressure_balance > 0.01);
}

#[test]
fn a_closed_tunnel_disconnects_pressure_without_equating_heads() {
    let mut case = reservoir_case();
    case.system.tunnels.push(crate::Tunnel {
        gate: Some(crate::Gate::fixed(0.)),
        ..crate::Tunnel::new("Closed", "Lake", "Sea", 50., crate::Element::loss(0.01))
    });
    let result = solve(&case, &SolveOptions::default()).unwrap();
    assert!(result.validation.feasible);
    assert_eq!(result.tunnel_flow[0][0], 0.);
    assert!(result.head[0][0] - result.head[1][0] > 70.);
}

#[test]
fn an_interrupted_solve_reports_recomputed_water_balance() {
    let case = reservoir_case();
    let result = solve(
        &case,
        &SolveOptions {
            max_iterations: 0,
            ..Default::default()
        },
    )
    .unwrap();
    let balance = (result.storage[0][1] - case.system.reservoirs[0].initial_storage) / 3600.
        + result.unit_flow[0][0];
    assert!((result.validation.water_balance - balance.abs()).abs() < 1e-9);
    if balance.abs() > 1e-7 {
        assert!(!result.validation.feasible);
    }
}

#[test]
fn weekly_cold_start_preserves_a_short_price_peak_on_replay() {
    let mut case = reservoir_case();
    free_units(&mut case);
    case.grid = (0..=168).map(f64::from).collect();
    case.prices = Series::steps(vec![0., 81., 82.], vec![-100., 150., -100.]);
    let options = SolveOptions {
        time_limit: 5.,
        ..Default::default()
    };
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let schedule = problem.solve(&options).unwrap();
    let (fine, error) = problem
        .validate_replay(&schedule, &options.time_accuracy)
        .unwrap();
    assert!(schedule.validation.feasible && fine.validation.feasible && error.converged());
    assert!(fine.objective > 0.);
    assert!(schedule.unit_flow[0][81] >= 5.);
    assert!(schedule.unit_flow[0][80].abs() < 1e-7);
}

#[test]
fn full_grid_recovers_one_profitable_hour_with_limited_water() {
    let mut case = reservoir_case();
    free_units(&mut case);
    case.grid = (0..=120).map(f64::from).collect();
    case.prices = Series::steps(vec![0., 2.], vec![100., -100.]);
    // Either profitable hour works, but even minimum discharge for both
    // would require 36,000 m³.
    let lake = &mut case.system.reservoirs[0];
    lake.initial_storage = lake.storage.min + 19_000.;
    lake.water_value = 0.;
    lake.level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 120.,
        slope: 0.,
        curvature: 0.,
    };
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let options = SolveOptions {
        time_limit: 5.,
        ..Default::default()
    };
    let result = problem.solve_with_gap(&options, 1e-5).unwrap();
    assert_eq!(result.bound.scope, BoundScope::Case);
    assert!(result.bound.relative_gap <= 1e-5);
    let optimum = 100. * 0.00981 * 100. * 0.9 * 19_000. / 3600.;
    assert!((result.schedule.objective - optimum).abs() < 1e-4);
    assert_eq!(
        result.schedule.commitment[0][..2]
            .iter()
            .filter(|&&on| on)
            .count(),
        1
    );
    let (fine, error) = problem
        .validate_replay(&result.schedule, &options.time_accuracy)
        .unwrap();
    assert!(fine.validation.feasible && error.converged());
    assert_eq!(
        problem.schedule().unwrap().objective,
        result.schedule.objective
    );
}

#[test]
fn unmet_case_gap_does_not_install_an_uncertified_plan() {
    // Drawdown lowers the income of later hours. The energy bound approaches
    // this nonlinear loss but does not reach it.
    let mut case = reservoir_case();
    case.grid = vec![0., 1., 2., 3.];
    case.prices = Series::on_grid(&case.grid, vec![90., 120., 100.]);
    free_units(&mut case);
    case.system.reservoirs[0].initial_storage = 1.1e6;
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let options = SolveOptions {
        time_limit: 2.,
        ..Default::default()
    };
    for gap in [f64::NAN, -1., f64::INFINITY] {
        assert!(matches!(
            problem.solve_with_gap(&options, gap),
            Err(Error::Input(_))
        ));
    }
    let report = problem.bounded_report(&options, 0.).unwrap();
    let BoundedOutcome::Verified(candidate) = report.outcome else {
        panic!("expected a replayed candidate outside the target");
    };
    assert!(candidate.bound.relative_gap > 0.);
    assert!(candidate.schedule.validation.feasible);
    assert!(candidate.schedule.time_error.unwrap().converged());
    assert!(problem.schedule().is_none());
    let err = problem.solve_with_gap(&options, 0.).unwrap_err();
    assert!(matches!(err, Error::GapNotReached { requested: 0., .. }));
    assert!(problem.schedule().is_none());

    let accepted = problem.solve_with_gap(&options, 1e-5).unwrap();
    let before = serde_json::to_value(&accepted.schedule).unwrap();
    assert!(matches!(
        problem.solve_with_gap(&options, 0.),
        Err(Error::GapNotReached { .. })
    ));
    assert_eq!(
        serde_json::to_value(problem.schedule().unwrap()).unwrap(),
        before
    );
    let invalid = SolveOptions {
        time_limit: 0.,
        ..options
    };
    assert!(matches!(
        problem.solve_with_gap(&invalid, 0.05),
        Err(Error::Input(_))
    ));
    assert_eq!(
        serde_json::to_value(problem.schedule().unwrap()).unwrap(),
        before
    );
}

#[test]
fn flat_prices_do_not_hide_a_one_hour_inflow_that_would_otherwise_spill() {
    let mut case = reservoir_case();
    free_units(&mut case);
    case.grid = (0..=120).map(f64::from).collect();
    case.prices = Series::on_grid(&case.grid, vec![100.; 120]);
    let lake = &mut case.system.reservoirs[0];
    lake.storage.max = lake.storage.min + 10_000.;
    lake.initial_storage = lake.storage.min;
    lake.level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 120.,
        slope: 0.,
        curvature: 0.,
    };
    lake.water_value = 0.;
    // Storage cannot hold even one hour of minimum turbine discharge.
    // Only the inflow hour can generate, regardless of the switching grid.
    lake.inflow = Series::steps(vec![0., 1., 2.], vec![0., 6., 0.]);
    case.system.rivers.push(crate::River {
        name: "Spill".into(),
        source: "Lake".into(),
        target: "Sea".into(),
        capacity: 10.,
        minimum_flow: 0.,
        switching: Default::default(),
        transport: crate::RiverTransport::Fixed { delay: 1. },
        allocation: 1.,
        inflow: 0.0.into(),
        water_value: 0.,
        history: crate::History::steps(vec![-1., 0.], vec![0.]),
    });
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let options = SolveOptions {
        time_limit: 5.,
        ..Default::default()
    };
    let schedule = problem.solve(&options).unwrap();
    let (fine, error) = problem
        .validate_replay(&schedule, &options.time_accuracy)
        .unwrap();
    assert!(fine.validation.feasible && error.converged());
    assert!((fine.objective - 529.74).abs() < 1e-4);
    assert!(schedule.commitment[0][1]);
    assert!(fine.river_release[0].iter().all(|q| q.abs() < 1e-6));
}

#[test]
fn bounded_reports_enclose_the_optimum_of_a_water_limited_unit() {
    // Constant head, no terminal reward. At 19,800 m³ we can run a single
    // hour at 5.5 m³/s, but not two hours at the minimum (5 m³/s).
    // Include a compulsory run to exercise negative and zero optimal values.
    for (prices, compulsory) in [
        ([90., 120., 100.], false),
        ([50., -30., 50.], false),
        ([-10., -20., -30.], false),
        ([0., 0., 0.], true),
        ([-25., -10., -20.], true),
    ] {
        let mut case = reservoir_case();
        case.grid = vec![0., 1., 2., 3.];
        case.prices = Series::on_grid(&case.grid, prices.to_vec());
        free_units(&mut case);
        if compulsory {
            prescribe(&mut case, "Unit", vec![true, false, false]);
        }
        let lake = &mut case.system.reservoirs[0];
        lake.initial_storage = lake.storage.min + 19_800.;
        lake.water_value = 0.;
        lake.level = StorageCurve::Polynomial {
            reference_volume: 0.,
            elevation: 120.,
            slope: 0.,
            curvature: 0.,
        };
        let optimum = 0.00981
            * 100.
            * 0.9
            * if compulsory {
                5. * prices[0]
            } else {
                5.5 * prices.into_iter().fold(0., f64::max)
            };
        let problem = SchedulingProblem::new(&case).unwrap();
        let report = problem
            .bounded_report(
                &SolveOptions {
                    time_limit: 2.,
                    ..Default::default()
                },
                1e-5,
            )
            .unwrap();
        let BoundedOutcome::Verified(result) = report.outcome else {
            panic!("missing schedule for {prices:?}");
        };
        let bound = &result.bound;
        assert!(
            bound.feasible_value <= optimum + 1e-6 && optimum <= bound.upper_bound + 1e-6,
            "{optimum} {bound:?}"
        );
        assert!(bound.relative_gap <= 1e-5);
        assert!(report.first_verified.unwrap() <= report.elapsed);
        assert!(problem.schedule().is_none());
    }
}

#[test]
fn a_bounded_search_without_time_keeps_the_saved_plan() {
    let case = reservoir_case();
    let mut session = SchedulingProblem::new(&case).unwrap();
    let mut options = SolveOptions {
        time_limit: 2.,
        ..Default::default()
    };
    let result = session.solve_with_gap(&options, 1e-5).unwrap();
    options.time_limit = 1e-9;
    assert!(matches!(
        session.solve_with_gap(&options, 1e-5),
        Err(Error::TimeLimit)
    ));
    assert_eq!(
        session.schedule().unwrap().objective,
        result.schedule.objective
    );
}

/// A polynomial lake for a JSON case.
fn lake_json(
    name: &str,
    [elevation, slope]: [f64; 2],
    max: f64,
    initial: f64,
    water_value: f64,
    inflow: &[f64],
) -> serde_json::Value {
    let times: Vec<_> = (0..inflow.len()).collect();
    serde_json::json!({
        "name": name, "initial_storage": initial, "water_value": water_value,
        "inflow": {"times": times, "values": inflow},
        "storage": {"min": 0., "max": max},
        "level": {"kind": "polynomial", "reference_volume": 0.,
            "elevation": elevation, "slope": slope, "curvature": 0.},
    })
}

/// Friction along a tunnel, in series with a crest of width `w` at its mouths.
fn passage_json(
    [source, target]: [Option<[f64; 2]>; 2],
    loss_factor: f64,
    movable: bool,
) -> serde_json::Value {
    let mouth = |end: Option<[f64; 2]>| {
        end.map(|[floor, w]| {
            serde_json::json!({"kind": "opening", "floor": floor,
                "section": {"width": {"x": [0., 1.], "y": [w, w]}, "open_top": true}})
        })
    };
    let friction = serde_json::json!({"kind": "loss", "factor": loss_factor, "movable": movable});
    [mouth(source), Some(friction), mouth(target)]
        .into_iter()
        .flatten()
        .collect()
}

/// A pond joins a lake through a gated tunnel, and the lake and another one
/// supply two units. The gate must stay closed in the first interval.
fn assert_the_gate_stays_closed(
    lakes: [serde_json::Value; 3],
    friction: [f64; 2],
    mut link: serde_json::Value,
    units: [serde_json::Value; 2],
    prices: [f64; 3],
) {
    link["name"] = "Link".into();
    link["source"] = "Pond".into();
    link["target"] = "Lake".into();
    link["gate"] = serde_json::json!({"openings": [0., 1.]});
    let supply = |source: &str, loss_factor: f64| {
        serde_json::json!({"name": source, "source": source, "target": "Intake",
            "capacity": 60., "passage": passage_json([None; 2], loss_factor, false)})
    };
    let case: ScheduleCase = serde_json::from_value(serde_json::json!({
        "grid": [0., 1., 2., 3.],
        "prices": {"times": [0., 1., 2.], "values": prices},
        "system": {
            "reservoirs": lakes,
            "boundaries": [{"name": "Sea", "head": 0.}],
            "tunnels": [supply("Lake", friction[0]), supply("Side", friction[1]), link],
            "plants": [{"name": "Plant", "source": "Intake", "target": "Sea"}],
            "units": units,
        },
    }))
    .unwrap();
    let options = SolveOptions {
        time_limit: 2.,
        ..Default::default()
    };
    let result = SchedulingProblem::new(&case)
        .unwrap()
        .solve_with_gap(&options, 1.5)
        .unwrap();
    assert!(result.schedule.validation.feasible);
    assert!(result.schedule.tunnel_flow[2][0].abs() < 1e-6);
}

#[test]
fn a_gate_stays_closed_while_its_tunnel_would_exceed_its_capacity() {
    // Opening the gate would let the pond at 87 m drive 38 m³/s to the mouth at
    // 62.9 m, through a tunnel that may carry 22.4 m³/s.
    let unit = |name, flow, best_flow, flow_curvature, power, startup_cost, on| {
        serde_json::json!({
            "name": name, "plant": "Plant", "loss_factor": 0.,
            "flow": {"min": flow, "max": flow},
            "power": {"min": 0., "max": power},
            "head": {"min": 5., "max": 300.},
            "efficiency": {"kind": "quadratic", "peak": 0.92, "best_flow": best_flow,
                "flow_curvature": flow_curvature, "best_head": 0., "head_curvature": 0.},
            "switching": {"startup_cost": startup_cost},
            "history": {"on": {"times": [-1., 0.], "values": [i32::from(on)]}},
        })
    };
    assert_the_gate_stays_closed(
        [
            lake_json(
                "Lake",
                [60., 1.86e-4],
                2.16e5,
                3.86e4,
                0.00947,
                &[11.2, 13.6, 9.15],
            ),
            lake_json("Side", [68.5, 5.74e-5], 1.54e5, 1.09e5, 0.00511, &[0.; 3]),
            lake_json("Pond", [59., 1.4e-4], 2.79e5, 2e5, 0.00981, &[0.; 3]),
        ],
        [0.00847, 0.0146],
        serde_json::json!({"capacity": 22.4,
            "passage": passage_json([None, Some([62.9, 10.7])], 0.0134, true)}),
        [
            unit("U0", 13.7, 13.1, 2.18e-4, 27., 183., false),
            unit("U1", 9.14, 7.03, 3.26e-3, 28.6, 153., true),
        ],
        [50.; 3],
    );
}

#[test]
fn a_gate_stays_closed_if_only_the_mean_flow_keeps_within_the_capacity() {
    // The pond starts 18 m above the lake, which drives 32 m³/s through a tunnel
    // that may carry 28.9 m³/s. It would fall fast enough for an hourly mean
    // within that limit.
    let unit = |name: &str| {
        serde_json::json!({
            "name": name, "plant": "Plant", "loss_factor": 0.00149,
            "flow": {"min": 3.37, "max": 8.87},
            "power": {"min": 0., "max": 21.5},
            "head": {"min": 5., "max": 300.},
            "efficiency": {"kind": "quadratic", "peak": 0.92, "best_flow": 8.85,
                "flow_curvature": 1.33e-3, "best_head": 0., "head_curvature": 0.},
            "switching": {"startup_cost": 41.5},
            "history": {"on": {"times": [-1., 0.], "values": [1]}},
        })
    };
    assert_the_gate_stays_closed(
        [
            lake_json(
                "Lake",
                [60., 7.16e-5],
                2.71e5,
                1.04e5,
                0.00778,
                &[8.64, 6.67, 1.25],
            ),
            lake_json("Side", [60.4, 7.01e-5], 1.34e5, 6.98e4, 0.00853, &[0.; 3]),
            lake_json("Pond", [65.7, 1.79e-4], 1.98e5, 1.12e5, 0.00136, &[0.; 3]),
        ],
        [0.0157, 0.00328],
        serde_json::json!({"capacity": 28.9,
            "passage": passage_json([Some([69.1, 10.9]), Some([59.1, 2.6])], 0.0174, true)}),
        [unit("U0"), unit("U1")],
        [6.15, 33.8, 20.7],
    );
}

#[test]
fn an_income_can_pass_its_bound_only_by_the_accuracy_of_replay() {
    use crate::optimization::bound::Relaxation;
    let case = reservoir_case();
    let mut session = SchedulingProblem::new(&case).unwrap();
    let schedule = session.solve(&SolveOptions::default()).unwrap();
    let problem = &session.problem;
    let compare = |share: f64| {
        let relaxation = Relaxation {
            upper_bound: schedule.objective * (1. - share),
            coupled_upper_bound: None,
        };
        ObjectiveBound::new(problem, &schedule, BoundScope::Case, &relaxation)
    };
    assert_eq!(compare(7e-6).unwrap().upper_bound, schedule.objective);
    assert!(compare(1e-4).is_err());
}

#[test]
fn interrupted_tightening_keeps_the_existing_case_bound() {
    use crate::optimization::bound::Search;
    use std::time::Instant;
    let case = reservoir_case();
    let mut session = SchedulingProblem::new(&case).unwrap();
    let result = session
        .solve_with_gap(&SolveOptions::default(), 1e-5)
        .unwrap();
    let bound = result.bound;
    let problem = &session.problem;
    let schedule = &result.schedule;
    // An expired allowance must not discard a prior same-grid bound.
    let expired = Deadline::after(Instant::now(), 0.);
    let interrupted = problem
        .solve_relaxation(
            Search::Tighten(schedule, bound.upper_bound),
            expired,
            0.,
            &|_| None,
        )
        .unwrap();
    assert_eq!(interrupted.upper_bound, bound.upper_bound);
    assert!(interrupted.coupled_upper_bound.is_none());
    // A first pass has no prior dual, even with a verified primal schedule.
    assert!(matches!(
        problem.solve_relaxation(
            Search::Bound(schedule, BoundScope::Case),
            expired,
            0.,
            &|_| None,
        ),
        Err(Error::TimeLimit)
    ));
}

#[test]
fn no_water_passes_a_dry_mouth() {
    // The mouth in the pond lies above the pond and the lake. Water in the pond is
    // worth more, so a leak from the lake would raise the income.
    let case: ScheduleCase = serde_json::from_value(serde_json::json!({
        "grid": [0., 1., 2.],
        "prices": {"times": [0., 1.], "values": [1.77, 48.8]},
        "system": {
            "reservoirs": [
                lake_json("Lake", [60., 0.], 2.05e5, 1.77e5, 0.0046, &[1.88, 3.93]),
                lake_json("Pond", [62.7, 0.], 2.59e5, 1.09e5, 0.00897, &[0.; 2]),
            ],
            "tunnels": [{"name": "Link", "source": "Pond", "target": "Lake",
                "capacity": 10.9,
                "passage": passage_json([Some([63.9, 5.7]), Some([58.5, 11.5])], 0.028, false)}],
            "plants": [],
            "units": [],
        },
    }))
    .unwrap();
    let schedule = SchedulingProblem::new(&case)
        .unwrap()
        .solve(&SolveOptions::default())
        .unwrap();
    assert!(schedule.validation.feasible);
    let inflow = 3600. * (1.88 + 3.93) * 0.0046;
    assert!((schedule.objective - inflow).abs() < 1e-6 * inflow);
}

#[test]
fn an_open_tunnel_that_must_exceed_its_capacity_leaves_no_schedule() {
    // The lake stays tens of metres above the pond, which drives far more water
    // through the crest than the tunnel may carry.
    let case: ScheduleCase = serde_json::from_value(serde_json::json!({
        "grid": [0., 1.],
        "prices": 50.,
        "system": {
            "reservoirs": [
                lake_json("Lake", [60., 1.9e-4], 2.5e5, 2.4e5, 0.003, &[10.]),
                lake_json("Pond", [62.4, 1.3e-4], 1.4e5, 7.9e3, 0.007, &[0.]),
            ],
            "boundaries": [{"name": "Sea", "head": 0.}],
            "tunnels": [
                {"name": "Supply", "source": "Lake", "target": "Intake", "capacity": 60.,
                    "passage": passage_json([None; 2], 0.005, false)},
                {"name": "Link", "source": "Pond", "target": "Lake", "capacity": 7.7,
                    "passage": passage_json([None, Some([60.3, 8.3])], 0.0049, false)},
            ],
            "plants": [{"name": "Plant", "source": "Intake", "target": "Sea"}],
            "units": [{"name": "Unit", "plant": "Plant", "flow": {"min": 5., "max": 15.},
                "power": {"min": 0., "max": 30.}, "head": {"min": 5., "max": 300.},
                "efficiency": {"kind": "quadratic", "peak": 0.9, "best_flow": 12.,
                    "flow_curvature": 0.}}],
        },
    }))
    .unwrap();
    let report = SchedulingProblem::new(&case)
        .unwrap()
        .bounded_report(&SolveOptions::default(), 0.);
    assert!(matches!(report, Err(Error::Infeasible(_))), "{report:?}");
}
