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
fn loss() -> Element {
    Element::MeasuredLoss {
        reference: ReferenceLevel::Downstream,
        levels: vec![100., 110.],
        loss: vec![
            TableCurve::new(vec![0., 30., 60.], vec![0., 1., 4.]).unwrap(),
            TableCurve::new(vec![0., 20., 60.], vec![0., 2., 3.]).unwrap(),
        ],
    }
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

fn plant_with(outlet: Vec<Element>) -> Plant {
    let mut p = Plant::new("Plant", "Upper", "Lower");
    p.outlet = Some(Passage::new(outlet));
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
    for (total, receiving, expected) in [
        (30., 100., 1.),
        // 2 + 10/40 = 2.25 m at 110 m.
        (30., 110., 2.25),
        (30., 105., 1.625),
        // 2.5 m and 2.625 m; a quarter of the way is 2.53125 m.
        (45., 102.5, 2.53125),
        // Outside the receiving levels the nearest curve holds.
        (30., 90., 1.),
    ] {
        let flow = [total / 3., total / 1.5];
        let s = reconstruct(&case(receiving, plant_with(vec![loss()])), flow);
        let head = 300. - receiving - expected - 0.01 * flow[0] * flow[0];
        assert!((s.unit_head[0][0] - head).abs() < 1e-9);
    }
}

#[test]
fn the_outlet_of_a_plant_is_a_passage_that_can_carry_all_units() {
    let accepts = |outlet| SchedulingProblem::new(&case(105., plant_with(outlet))).is_ok();
    let curve = |flow, loss| TableCurve::new(vec![0., flow], vec![0., loss]).unwrap();
    assert!(accepts(vec![Element::measured_loss(curve(60., 1.))]));
    assert!(accepts(vec![Element::Sill { level: 90. }]));
    // The units pass 60 m³/s together.
    assert!(!accepts(vec![Element::measured_loss(curve(50., 1.))]));
    // Turbines set the flow; a gate behind them has nothing to decide.
    let section = Section::rectangle(4., 4.).unwrap();
    assert!(!accepts(vec![Element::gate(90., section)]));
    assert!(!accepts(vec![]));
    let descending = Element::MeasuredLoss {
        reference: ReferenceLevel::Downstream,
        levels: vec![110., 100.],
        loss: vec![curve(60., 1.), curve(60., 1.)],
    };
    assert!(!accepts(vec![descending]));
}

#[test]
fn the_common_loss_depends_on_total_discharge_and_receiving_level_once() {
    for (receiving, expected) in [(100., 1.), (105., 1.625), (110., 2.25)] {
        let c = case(receiving, plant_with(vec![loss()]));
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

/// The level above a crest of width 4 m at `floor` for flow `q` into the level
/// `below`: `q² = g (2/3)³ b² (d³ − d_below³)`, critical flow when free.
fn above_crest(floor: f64, q: f64, below: f64) -> f64 {
    let free = q * q / (9.81 * (2_f64 / 3.).powi(3) * 16.);
    floor + ((below - floor).max(0.).powi(3) + free).cbrt()
}

type LevelBehindMachines = fn(f64, f64) -> f64;

/// Outlets and the level behind the machines for a discharge and a receiving
/// level.
fn outlets() -> Vec<(Vec<Element>, LevelBehindMachines)> {
    const SILL: f64 = 104.;
    let section = Section::rectangle(4., 10.).unwrap();
    vec![
        (vec![Element::Sill { level: SILL }], |_, h| h.max(SILL)),
        (
            vec![
                Element::Loss { factor: 0.001 },
                Element::Sill { level: SILL },
            ],
            |q, h| h.max(SILL) + 0.001 * q * q,
        ),
        (
            vec![
                Element::Sill { level: SILL },
                Element::Loss { factor: 0.01 },
            ],
            |q, h| (h + 0.01 * q * q).max(SILL),
        ),
        // Water falls freely over the crest into a lower lake.
        (vec![Element::opening(SILL, section.clone())], |q, h| {
            above_crest(SILL, q, h)
        }),
        // The lake drowns the crest.
        (vec![Element::opening(98., section)], |q, h| {
            above_crest(98., q, h)
        }),
        // Upstream levels at which the loss is measured.
        (
            vec![Element::MeasuredLoss {
                reference: ReferenceLevel::Upstream,
                levels: vec![100., 110.],
                loss: [1., 2.]
                    .map(|v| TableCurve::new(vec![0., 60.], vec![0., v]).unwrap())
                    .into(),
            }],
            // E − H = Q/60 (1 + (E − 100)/10) above 100 m.
            |q, h| (h + q / 60. * (1. - 10.)) / (1. - q / 600.),
        ),
    ]
}

fn case_with_rising_lake(outlet: &[Element]) -> ScheduleCase {
    let mut c = case(101., plant_with(outlet.to_vec()));
    c.system.reservoirs[1].level = StorageCurve::Polynomial {
        reference_volume: 5e7,
        elevation: 101.,
        slope: 1e-5,
        curvature: 0.,
    };
    c.system.reservoirs[0].water_value = 0.021;
    c
}

#[test]
fn plans_with_other_outlets_meet_their_equations_and_bounds() {
    // The bound encloses the law of a crest between two tables.
    const GAP: f64 = 3e-3;
    for (outlet, expected) in outlets() {
        let c = case_with_rising_lake(&outlet);
        let s = SchedulingProblem::new(&c)
            .unwrap()
            .solve_with_gap(&SolveOptions::default(), GAP)
            .unwrap();
        let plan = &s.schedule;
        assert!(plan.validation.feasible, "{outlet:?}");
        let q = [plan.unit_flow[0][0], plan.unit_flow[1][0]];
        assert!(q[0] + q[1] > 5., "{outlet:?}: {q:?}");
        let level = expected(q[0] + q[1], plan.head[1][0]);
        for g in 0..2 {
            let head = 300. - level - [0.01, 0.02][g] * q[g] * q[g];
            assert!((plan.unit_head[g][0] - head).abs() < 1e-6, "{outlet:?}");
        }
        let excess = s.bound.upper_bound - plan.objective;
        assert!(excess >= -1e-6, "{outlet:?}: {excess}");
        assert!(excess <= GAP * plan.objective.abs(), "{outlet:?}: {excess}");
    }
}

#[test]
fn optimized_dispatch_uses_the_receiving_level_slice() {
    // The receiving reservoir rises 1e-5 m per m³ during the interval, so the
    // loss is evaluated at its mean level; heads match the law at the
    // dispatched flows and the mean receiving level.
    for receiving in [100., 108.] {
        let mut c = case(receiving, plant_with(vec![loss()]));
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
        let total = flows[0] + flows[1];
        let share = ((receiving - 100.) / 10.).clamp(0., 1.);
        let [low, high] = [[1., 4., 30.], [2., 3., 20.]]
            .map(|[a, b, q]| (a / q * total).min(a) + ((total - q).max(0.) * (b - a) / (60. - q)));
        let tail = low + share * (high - low);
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
