use super::*;
use crate::{
    Boundary, Bounds, Efficiency, HydroSystem, Limit, LimitValue, Plant, PreparedProblem, Quantity,
    Reservoir, Series, StorageCurve, Unit,
    deadline::Deadline,
    optimization::{dispatch::build_dispatch, nlp},
};

fn rate(name: &str, quantity: Quantity) -> Limit {
    Limit::new(name, quantity).measure(crate::Measure::Rate)
}

/// Keep a unit running, or stopped, throughout.
fn held(unit: &str, on: bool) -> Limit {
    let limit = Limit::new(format!("{unit} state"), Quantity::running(unit));
    limit.equal(f64::from(on))
}

/// Prescribe the state of a unit in each interval.
fn prescribe(case: &mut ScheduleCase, unit: &str, on: Vec<bool>) {
    let states = on.into_iter().map(f64::from).collect();
    let mut limit = held(unit, true);
    limit = limit.equal(Series::on_grid(&case.grid, states));
    case.limits.retain(|l| l.name != limit.name);
    case.limits.push(limit);
}

/// Leave the states of all units to the search.
fn free_units(case: &mut ScheduleCase) {
    case.limits.retain(|l| !l.name.ends_with(" state"));
}

/// Replace all limits but the prescribed states of units, which come last.
fn set_limits(case: &mut ScheduleCase, limits: Vec<Limit>) {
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
        commitment: vec![vec![true]],
        unit_flow: vec![vec![discharge]],
        tunnel_opening: vec![vec![1.]],
        ..Default::default()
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
                .equal(Series::steps(vec![0., 0.5], vec![5., 15.])),
            Limit::new("Final storage", Quantity::storage("Lake"))
                .at(2.)
                .min(LimitValue::priced(3e6, 0.001).within(1e5)),
            Limit::new("Mean power", Quantity::power("Unit"))
                .between(0., 2.)
                .min(LimitValue::priced(10., 2.).within(10.)),
        ],
    );
    let controls = crate::Controls {
        commitment: vec![vec![true; 2]],
        unit_flow: vec![vec![5., 15.]],
        ..Default::default()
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
            commitment: vec![vec![true]],
            unit_flow: vec![vec![9.]],
            ..Default::default()
        })
        .unwrap();
    assert!(!start.validation.feasible);
    let point = crate::optimization::start::StartingPoint::from_schedule(&fine, &start).unwrap();
    let (result, _) = fine
        .dispatch_on_points(
            point.controls.clone(),
            Some(&point),
            &fine.operating_points,
            &SolveOptions::default(),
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
                .equal(Series::steps(vec![0., 1.], vec![0., expected_power])),
        ],
    );
    let controls = crate::Controls {
        commitment: vec![vec![false, true]],
        unit_flow: vec![vec![0., 10.]],
        ..Default::default()
    };
    let p = PreparedProblem::new(&case).unwrap();
    let fine = p
        .on_mesh(&[0., 0.3, 1., 1.2, 1.5, 2.], p.routing.transport_substeps)
        .unwrap();
    let result = fine.refine(&controls, &SolveOptions::default()).unwrap();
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
        commitment: vec![vec![true]],
        unit_flow: vec![vec![10.]],
        ..Default::default()
    };
    let p = PreparedProblem::new(&case).unwrap();
    let fine = p
        .on_mesh(&[0., 0.1, 0.4, 1.], p.routing.transport_substeps)
        .unwrap();
    let result = fine.refine(&controls, &SolveOptions::default()).unwrap();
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
        commitment: vec![vec![true; 2]; 2],
        unit_flow: vec![vec![20.; 2], vec![10.; 2]],
        river_withdrawal: vec![vec![0.; 2]],
        ..Default::default()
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
    let result = fine.refine(&controls, &SolveOptions::default()).unwrap();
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
        river_withdrawal: vec![vec![0.]],
        tunnel_opening: vec![vec![1.]],
        ..Default::default()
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
    let optimized = p.refine(&controls, &SolveOptions::default()).unwrap();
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
    let result = p.refine(&controls, &SolveOptions::default()).unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    assert!(result.time_error.as_ref().unwrap().converged());
    let exact = 500. * (-3.6f64).exp();
    assert!((result.storage[0].last().unwrap() - exact).abs() < 1.);
    assert!(result.storage[0].iter().all(|&v| v > 0.));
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

#[test]
fn validation_finds_lost_water_and_flow_through_a_closed_gate() {
    let mut case = reservoir_case();
    prescribe(&mut case, "Unit", vec![false]);
    case.system.tunnels = vec![crate::Tunnel {
        gate: Some(crate::Gate::fixed(0.)),
        ..crate::Tunnel::new("Gate", "Lake", "Sea", 50., crate::Element::loss_gate(1.))
    }];
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let result = problem
        .solve(&SolveOptions::default())
        .unwrap()
        .schedule
        .expect("verified schedule");
    assert!(result.validation.feasible, "{:?}", result.validation);
    let check = |change: &dyn Fn(&mut Schedule)| {
        let mut changed = result.clone();
        change(&mut changed);
        crate::schedule::trajectory::evaluate(&problem.problem, changed, vec![], None, 1e-7)
            .unwrap()
            .validation
    };
    // 36 m³ vanish within the hour.
    let lost = check(&|s| s.storage[0][1] -= 36.);
    assert!(!lost.feasible && (lost.water_balance - 0.01).abs() < 1e-8);
    // The same water leaves through the closed gate.
    let leak = check(&|s| {
        s.storage[0][1] -= 36.;
        s.tunnel_flow[0][0] += 0.01;
    });
    assert!(!leak.feasible && leak.water_balance < 1e-8);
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
    let mut result = problem
        .solve(&SolveOptions::default())
        .unwrap()
        .schedule
        .expect("verified schedule");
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

/// The square of so large a flow overflows, and the loss `0 · ∞` of a lossless
/// tunnel is then undefined.
#[test]
fn an_undefined_pressure_error_counts_as_infinite() {
    let mut case = reservoir_case();
    prescribe(&mut case, "Unit", vec![false]);
    case.system.tunnels = vec![
        crate::Tunnel::new("Link", "Lake", "Joint", 50., crate::Passage::default()),
        crate::Tunnel::new("Pipe", "Joint", "Sea", 50., crate::Element::loss(1.)),
    ];
    let problem = SchedulingProblem::new(&case).unwrap();
    let controls = Controls {
        commitment: vec![vec![false]],
        unit_flow: vec![vec![0.]],
        tunnel_opening: vec![vec![1.]; 2],
        ..Default::default()
    };
    let mut schedule = problem.reconstruct(&controls).unwrap();
    assert!(schedule.validation.pressure_balance < 1e-6);
    let joint = vec![schedule.head[1].clone()];
    schedule.tunnel_flow[0][0] = 1e200;
    let checked =
        crate::schedule::trajectory::evaluate(&problem.problem, schedule, joint, None, 1e-7)
            .unwrap();
    assert!(!checked.validation.feasible);
    assert_eq!(checked.validation.pressure_balance, f64::INFINITY);
}

#[test]
fn an_income_can_pass_its_bound_only_by_the_accuracy_of_replay() {
    use crate::optimization::bound::Relaxation;
    let case = reservoir_case();
    let mut session = SchedulingProblem::new(&case).unwrap();
    let schedule = session
        .solve(&SolveOptions::default())
        .unwrap()
        .schedule
        .expect("verified schedule");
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
    let report = session
        .solve(&SolveOptions {
            max_relative_gap: Some(1e-5),
            ..Default::default()
        })
        .unwrap();
    let bound = report.bound.expect("a finite bound");
    let problem = &session.problem;
    let schedule = &report.schedule.expect("a verified schedule");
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
fn time_limit_before_a_finite_bound_keeps_a_verified_schedule() {
    use super::solve::Found;
    let case = reservoir_case();
    let mut session = SchedulingProblem::new(&case).unwrap();
    let schedule = session
        .solve(&SolveOptions::default())
        .unwrap()
        .schedule
        .expect("verified schedule");
    assert!(schedule.validation.feasible);

    // Verified schedule with no time left for the first bound is kept without a bound.
    let compared = session
        .problem
        .compare(
            Found {
                schedule: Some(schedule.clone()),
                relaxation: Err(Error::TimeLimit),
            },
            BoundScope::Case,
            true,
        )
        .unwrap();
    let result = compared.schedule.expect("a verified schedule");
    assert_eq!(result.objective, schedule.objective);
    assert!(compared.bound.is_none());
    assert!(compared.upper_bound.is_none());

    // Without a verified schedule, a time limit stays an error.
    assert!(matches!(
        session.problem.compare(
            Found {
                schedule: None,
                relaxation: Err(Error::TimeLimit),
            },
            BoundScope::Case,
            true,
        ),
        Err(Error::TimeLimit)
    ));

    // Solver failures and infeasibility stay errors when a bound was requested.
    assert!(matches!(
        session.problem.compare(
            Found {
                schedule: Some(schedule),
                relaxation: Err(Error::Solver("failed".into())),
            },
            BoundScope::Case,
            true,
        ),
        Err(Error::Solver(_))
    ));
    assert!(matches!(
        session.problem.compare(
            Found {
                schedule: None,
                relaxation: Err(Error::Infeasible("none".into())),
            },
            BoundScope::Case,
            true,
        ),
        Err(Error::Infeasible(_))
    ));
}

/// Lower falls through a knot after three quarters of an hour, at a storage vertex of
/// Lake. The net head peaks there and power reaches its limit. The loss and the
/// gain of inflow must match replays at the largest discharge the limit allows,
/// also when the two events are not exactly at the same time.
#[test]
fn inflow_values_hold_where_two_reservoirs_change_at_once() {
    use crate::{Controls, Element, History, River, RiverTransport, TableCurve};
    let line = |elevation, slope| StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation,
        slope,
        curvature: 0.,
    };
    let table = |points: [(f64, f64); 3]| {
        let (volume, level) = points.into_iter().unzip();
        StorageCurve::Table(TableCurve::new(volume, level).unwrap())
    };
    let slope = 40. / 25_200.;
    let straight = table([0., 30_000., 100_000.].map(|v| (v, 460. + slope * v)));
    let even = table([(0., 40.), (64_800., 130.), (100_800., 180.)]);
    let bent = table([(0., 40.), (64_800., 130.), (100_800., 250.)]);
    let steep = line(130. - 64_800. / 300., 1. / 300.);
    let sill = Some(Element::Sill { level: 130. }.into());
    // Levels of Lake and Lower, arrivals into Lake until then, and
    // the outlet of the plant between them.
    let cases = [
        ("rate, line", line(460., slope), even.clone(), 20., None),
        ("rate, table", straight.clone(), even, 20., None),
        ("knot, line", line(460., slope), bent.clone(), 0., None),
        ("knot, table", straight.clone(), bent, 0., None),
        ("sill", straight, steep, 0., sill),
    ];
    let grids = [vec![0., 0.75, 1.], vec![0., 1.], vec![0., 1.]];
    // A knot reached this many hours late.
    let delays = [0., 1e-9, -1e-7, 1e-5];
    let deadline = Deadline::default();
    let replay = |problem: &SchedulingProblem<'_>, q: f64| {
        let refined = problem.problem.on_components_before(&grids, 1, deadline);
        let controls = Controls {
            commitment: vec![vec![true]; 2],
            unit_flow: vec![vec![q], vec![20.]],
            river_withdrawal: vec![vec![0.]],
            ..Default::default()
        };
        refined
            .unwrap()
            .reconstruct_before(&controls, deadline)
            .unwrap()
    };
    for ((name, lake, lower, arrivals, outlet), delay) in cases
        .iter()
        .flat_map(|case| delays.map(|delay| (case, delay)))
    {
        let level = 460. + slope * (40_000. + 2700. * (2.75 + arrivals - 8.));
        let peak = 0.00981 * 0.9 * 8. * (level - 130.);
        let case = |added: [f64; 2]| {
            let reservoir =
                |name: &str, level: &StorageCurve, initial_storage, inflow: f64| Reservoir {
                    inflow: inflow.into(),
                    history: Default::default(),
                    name: name.into(),
                    storage: Bounds::new(0., 100_000.),
                    initial_storage,
                    level: level.clone(),
                    water_value: 0.,
                };
            let unit = |name: &str, plant: &str, flow, power| {
                let (power, head) = (Bounds::new(0., power), Bounds::new(1., 500.));
                Unit::new(name, plant, flow, power, head, Efficiency::constant(0.9))
            };
            let mut station = Plant::new("Station", "Lake", "Lower");
            station.outlet.clone_from(outlet);
            let mut case = ScheduleCase::new(
                HydroSystem {
                    reservoirs: vec![
                        reservoir("Lake", lake, 40_000., 2.75 + added[0]),
                        reservoir("Lower", lower, 75_600. + 14_400. * delay, 8. + added[1]),
                        reservoir("Top", &line(900., 0.), 50_000., 0.),
                    ],
                    boundaries: vec![Boundary {
                        name: "Sea".into(),
                        head: (-200.0).into(),
                    }],
                    plants: vec![station, Plant::new("Down", "Lower", "Sea")],
                    units: vec![
                        unit("Unit", "Station", Bounds::new(1., 40.), peak),
                        unit("DownUnit", "Down", Bounds::new(20., 20.), 200.),
                    ],
                    rivers: vec![River {
                        name: "Feed".into(),
                        source: "Top".into(),
                        target: "Lake".into(),
                        capacity: 30.,
                        minimum_flow: 0.,
                        switching: Default::default(),
                        transport: RiverTransport::Fixed { delay: 0.75 },
                        allocation: 1.,
                        inflow: 0.0.into(),
                        water_value: 0.,
                        history: History::steps(vec![-1., 0.], vec![*arrivals]),
                    }],
                    ..Default::default()
                },
                vec![0., 1.],
                vec![100.],
            );
            prescribe(&mut case, "Unit", vec![true]);
            prescribe(&mut case, "DownUnit", vec![true]);
            let none = Limit::new("No release", Quantity::flow("Feed")).equal(0.);
            case.limits.push(none);
            case
        };
        // The schedule with the largest discharge within the power limit.
        let best = |problem: &SchedulingProblem<'_>| {
            let (mut lo, mut hi) = (7., 9.);
            for _ in 0..50 {
                let q = (lo + hi) / 2.;
                if replay(problem, q).validation.operating_limits <= 1e-9 {
                    lo = q
                } else {
                    hi = q
                }
            }
            replay(problem, lo)
        };
        let base = case([0.; 2]);
        let problem = SchedulingProblem::new(&base).unwrap();
        let schedule = best(&problem);
        assert!(
            schedule.validation.feasible,
            "{name}: {:?}",
            schedule.validation
        );
        let values = problem.inflow_values(&schedule, &SolveOptions::default());
        let values = values.unwrap();
        for r in 0..2 {
            const STEP: f64 = 1e-3;
            let secant = |rate: f64| {
                let case = case(std::array::from_fn(|i| if i == r { rate } else { 0. }));
                let income = best(&SchedulingProblem::new(&case).unwrap()).objective;
                (income - schedule.objective) / (3600. * rate)
            };
            let expected = [-STEP, STEP].map(secant);
            let (loss, gain) = values.directions(r, 0).unwrap();
            let price = values.prices().unwrap()[r][0];
            for (found, expected) in [loss, gain, price, price]
                .into_iter()
                .zip(expected.repeat(2))
            {
                let error = (found - expected).abs();
                assert!(error < 2e-5, "{name} {delay} {r}: {found} {expected}");
            }
        }
    }
}
