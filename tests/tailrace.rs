use openshop::*;
use std::collections::BTreeMap;

fn reservoir(name: &str, level: f64) -> Reservoir {
    Reservoir {
        operation: Default::default(),
        name: name.into(),
        storage: Bounds::new(0., 1e8),
        initial_storage: 5e7,
        level: StorageCurve::Polynomial {
            reference_volume: 0.,
            elevation: level,
            slope: 0.,
            curvature: 0.,
        },
        water_value: 0.,
    }
}

/// Loss in m at receiving levels 100 m and 110 m, with different discharge knots.
fn loss() -> TailraceLoss {
    TailraceLoss::new(
        vec![100., 110.],
        vec![
            TableCurve::new(vec![0., 30., 60.], vec![0., 1., 4.]).unwrap(),
            TableCurve::new(vec![0., 20., 60.], vec![0., 2., 3.]).unwrap(),
        ],
    )
    .unwrap()
}

/// Two units with different penstock losses share one tailrace into a
/// receiving reservoir at `receiving` metres.
fn case(receiving: f64, plant: Plant) -> ScheduleCase {
    let unit = |name: &str, loss_factor: f64| {
        let mut u = Unit::new(
            name,
            "Plant",
            Bounds::new(0., 30.),
            Bounds::new(0., 100.),
            Bounds::new(50., 250.),
            Efficiency::constant(0.9),
        );
        u.loss_factor = loss_factor;
        u
    };
    ScheduleCase {
        terminal_values: vec![],
        soft_constraints: vec![],
        reserve_groups: vec![],
        flow_requirements: vec![],
        transport_substeps: 1,
        operations: vec![],
        system: HydroSystem {
            reservoirs: vec![reservoir("Upper", 300.), reservoir("Lower", receiving)],
            plants: vec![plant],
            units: vec![unit("A", 0.01), unit("B", 0.02)],
            ..Default::default()
        },
        grid: vec![0., 1.],
        prices: vec![50.],
        inflows: BTreeMap::new(),
        commitment: BTreeMap::new(),
    }
}

fn plant_with(loss: Option<TailraceLoss>, curve: Option<TableCurve>) -> Plant {
    let mut p = Plant::new("Plant", "Upper", "Lower");
    p.tailrace_loss = loss;
    p.tailwater_curve = curve;
    p
}

fn reconstruct(c: &ScheduleCase, flows: [f64; 2]) -> Schedule {
    let controls = Controls {
        head_guess: None,
        reserve_capacity: None,
        commitment: vec![vec![true]; 2],
        unit_flow: flows.iter().map(|&q| vec![q]).collect(),
        river_opening: vec![],
        tunnel_opening: vec![],
    };
    let s = SchedulingProblem::new(c)
        .unwrap()
        .reconstruct(&controls)
        .unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    s
}

#[test]
fn loss_interpolates_between_receiving_levels_on_independent_discharge_knots() {
    let l = loss();
    // At 30 m³/s: 1 m at 100 m; 2 + 10/40 = 2.25 m at 110 m.
    assert!((l.value(30., 100.).unwrap() - 1.).abs() < 1e-12);
    assert!((l.value(30., 110.).unwrap() - 2.25).abs() < 1e-12);
    assert!((l.value(30., 105.).unwrap() - 1.625).abs() < 1e-12);
    // At 45 m³/s: 2.5 m and 2.625 m; a quarter of the way is 2.53125 m.
    assert!((l.value(45., 102.5).unwrap() - 2.53125).abs() < 1e-12);
    // Outside the receiving levels the nearest curve holds.
    assert!((l.value(30., 90.).unwrap() - 1.).abs() < 1e-12);
    assert!(l.value(70., 105.).is_err());
    assert!(
        TailraceLoss::new(
            vec![110., 100.],
            vec![
                TableCurve::new(vec![0., 1.], vec![0., 1.]).unwrap(),
                TableCurve::new(vec![0., 1.], vec![0., 1.]).unwrap()
            ]
        )
        .is_err()
    );
    // A family and a flow-only curve cannot both describe the same tailrace.
    let c = case(
        105.,
        plant_with(
            Some(loss()),
            Some(TableCurve::new(vec![0., 60.], vec![0., 1.]).unwrap()),
        ),
    );
    assert!(SchedulingProblem::new(&c).is_err());
}

#[test]
fn the_common_loss_depends_on_total_discharge_and_receiving_level_once() {
    for (receiving, expected) in [(100., 1.), (105., 1.625), (110., 2.25)] {
        let c = case(receiving, plant_with(Some(loss()), None));
        for flows in [[10., 20.], [20., 10.]] {
            let s = reconstruct(&c, flows);
            let mut plant_power = 0.;
            for g in 0..2 {
                let k = [0.01, 0.02][g];
                let head = 300. - receiving - expected - k * flows[g] * flows[g];
                assert!((s.unit_head[g][0] - head).abs() < 1e-9, "{:?}", s.unit_head);
                let power = 0.00981 * flows[g] * head * 0.9;
                assert!((s.unit_power[g][0] - power).abs() < 1e-9);
                plant_power += power;
            }
            assert!((s.plant_power[0][0] - plant_power).abs() < 1e-9);
            assert!((s.plant_flow[0][0] - 30.).abs() < 1e-12);
        }
    }
}

#[test]
fn a_single_level_family_is_the_flow_only_tailwater_curve() {
    let curve = TableCurve::new(vec![0., 30., 60.], vec![0., 1., 4.]).unwrap();
    let family = TailraceLoss::new(vec![100.], vec![curve.clone()]).unwrap();
    let a = case(105., plant_with(Some(family), None));
    let b = case(105., plant_with(None, Some(curve)));
    let (ra, rb) = (reconstruct(&a, [10., 25.]), reconstruct(&b, [10., 25.]));
    assert_eq!(ra.unit_head, rb.unit_head);
    let [sa, sb] = [a, b].map(|c| {
        SchedulingProblem::new(&c)
            .unwrap()
            .solve(&SolveOptions::default())
            .unwrap()
    });
    assert!(sa.validation.feasible && sb.validation.feasible);
    assert!((sa.objective - sb.objective).abs() < 1e-6 * sa.objective.abs());
}

#[test]
fn optimized_dispatch_uses_the_receiving_level_slice() {
    // The receiving reservoir rises 1e-5 m per m³ during the interval, so the
    // loss is evaluated at its mean level; heads match the law at the
    // dispatched flows and the mean receiving level.
    for receiving in [100., 108.] {
        let mut c = case(receiving, plant_with(Some(loss()), None));
        c.system.reservoirs[1].level = StorageCurve::Polynomial {
            reference_volume: 5e7,
            elevation: receiving,
            slope: 1e-5,
            curvature: 0.,
        };
        let mut problem = SchedulingProblem::new(&c).unwrap();
        let s = problem.solve(&SolveOptions::default()).unwrap();
        assert!(s.validation.feasible, "{:?}", s.validation);
        let flows = [s.unit_flow[0][0], s.unit_flow[1][0]];
        let initial = receiving;
        let receiving = s.head[1][0];
        assert!(receiving > initial + 0.1, "{receiving}");
        let tail = loss().value(flows[0] + flows[1], receiving).unwrap();
        for g in 0..2 {
            let k = [0.01, 0.02][g];
            let head = 300. - receiving - tail - k * flows[g] * flows[g];
            assert!((s.unit_head[g][0] - head).abs() < 1e-6);
        }
        let (fine, error) = problem
            .validate_replay(&s, &TimeAccuracy::default())
            .unwrap();
        assert!(fine.validation.feasible && error.converged());
        let bounded = SchedulingProblem::new(&c)
            .unwrap()
            .solve_with_gap(&SolveOptions::default(), 1e-4)
            .unwrap();
        assert!(bounded.bound.upper_bound >= s.objective - 1e-6);
        assert!(bounded.bound.upper_bound - s.objective < 1e-3 * s.objective.abs());
    }
}
