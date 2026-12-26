//! FCR-N, FCR-D, aFRR and mFRR obligations as generic reserve groups on two
//! units that share one tailrace. See docs/reserves.md for the product rules.
use openshop::*;

const GROUPS: [&str; 4] = ["FCR-N", "FCR-D up", "aFRR", "mFRR up"];

fn unit(name: &str) -> Unit {
    // Without rate limits the response windows do not restrict the bands.
    Unit::new(
        name,
        "Station",
        Bounds::new(2., 20.),
        Bounds::new(1., 15.),
        Bounds::new(50., 110.),
        Efficiency::constant(0.9),
    )
}

fn group(name: &str, units: &[&str], up: f64, down: f64, response_hours: f64) -> ReserveGroup {
    let mut g = ReserveGroup::new(
        name,
        units.iter().map(|&u| u.into()).collect(),
        response_hours,
    );
    g.up_requirement = up.into();
    g.down_requirement = down.into();
    g.up_price = 5.0.into();
    g.down_price = 5.0.into();
    g
}

/// Two units on one plant with a common tailrace loss; only A is qualified
/// for frequency containment (FCR). FCR-N is symmetric: 2 MW up and 2 MW down.
fn case() -> ScheduleCase {
    let mut plant = Plant::new("Station", "Lake", "Sea");
    plant.outlet = Some(Passage::new(vec![Element::measured_loss(
        TableCurve::new(vec![0., 40.], vec![0., 4.]).unwrap(),
    )]));
    let mut case = ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![Reservoir {
                inflow: Default::default(),
                name: "Lake".into(),
                storage: Bounds::new(0., 1e6),
                initial_storage: 5e5,
                water_value: 0.0021,
                history: Default::default(),
                level: StorageCurve::Polynomial {
                    reference_volume: 0.,
                    elevation: 100.,
                    slope: 0.,
                    curvature: 0.,
                },
            }],
            boundaries: vec![Boundary {
                name: "Sea".into(),
                head: 0.0.into(),
            }],
            plants: vec![plant],
            units: vec![unit("A"), unit("B")],
            ..Default::default()
        },
        vec![0., 1.],
        vec![10.],
    );
    case.reserve_groups = vec![
        group(GROUPS[0], &["A"], 2., 2., 0.05),
        group(GROUPS[1], &["A"], 3., 0., 0.05),
        group(GROUPS[2], &["A", "B"], 2., 2., 5. / 60.),
        group(GROUPS[3], &["A", "B"], 4., 0., 0.25),
    ];
    case
}

/// Up and down MW reserved by each unit, summed over groups.
fn per_unit(case: &ScheduleCase, capacity: &ReserveCapacity) -> [[f64; 2]; 2] {
    let mut total = [[0.; 2]; 2];
    for (k, g) in case.reserve_groups.iter().enumerate() {
        for (i, name) in g.units.iter().enumerate() {
            let u = usize::from(name == "B");
            total[u][0] += capacity.up[k][i][0];
            total[u][1] += capacity.down[k][i][0];
        }
    }
    total
}

#[test]
fn simultaneous_products_share_headroom_once_and_activate_within_unit_limits() {
    let case = case();
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let s = problem
        .solve(&SolveOptions {
            time_limit: 10.,
            ..Default::default()
        })
        .unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    let reserve = s.reserves.as_ref().unwrap();
    // Every obligation is met in total; FCR-N symmetrically.
    for (k, g) in case.reserve_groups.iter().enumerate() {
        let up: f64 = reserve.capacity.up[k].iter().map(|m| m[0]).sum();
        let down: f64 = reserve.capacity.down[k].iter().map(|m| m[0]).sum();
        let required = |series: &Series| match series {
            Series::Constant(value) => *value,
            Series::Steps { values, .. } => values[0],
        };
        assert!(up >= required(&g.up_requirement) - 1e-6);
        assert!(down >= required(&g.down_requirement) - 1e-6);
    }
    // Headroom is assigned once across all simultaneous products.
    for (u, [up, down]) in per_unit(&case, &reserve.capacity).into_iter().enumerate() {
        let p = s.unit_power[u][0];
        if s.commitment[u][0] {
            assert!(
                up <= 15. - p + 1e-6 && down <= p - 1. + 1e-6,
                "{u}: {up} {down} {p}"
            );
        } else {
            assert!(up < 1e-9 && down < 1e-9);
        }
    }
    // FCR is carried only by the qualified unit A: 2 + 3 MW up, 2 MW down.
    let [a, _] = per_unit(&case, &reserve.capacity);
    assert!(a[0] >= 5. - 1e-6 && a[1] >= 2. - 1e-6);
    // Activated discharges stay within unit flow limits at the scheduled heads.
    for u in 0..2 {
        if s.commitment[u][0] {
            for q in [reserve.up_flow[u][0], reserve.down_flow[u][0]] {
                assert!((2. - 1e-9..=20. + 1e-9).contains(&q), "{q}");
            }
        }
    }
    let parts = problem.objective_components(&s).unwrap();
    assert!((parts.total() - s.objective).abs() < 1e-6);
    assert!(
        problem
            .reconstruct(&s.controls().unwrap())
            .unwrap()
            .validation
            .feasible
    );
}

/// Both units at 8 m³/s: about 6.95 MW each at the shared 98.4 m head.
fn prescribed(up: [[f64; 2]; 4], down: [[f64; 2]; 4]) -> Controls {
    let members = |v: [[f64; 2]; 4]| {
        v.iter()
            .enumerate()
            .map(|(k, m)| {
                let n = if k < 2 { 1 } else { 2 };
                m[..n].iter().map(|&x| vec![x]).collect()
            })
            .collect()
    };
    Controls {
        reserve_capacity: Some(ReserveCapacity {
            up: members(up),
            down: members(down),
        }),
        head_guess: None,
        commitment: vec![vec![true], vec![true]],
        unit_flow: vec![vec![8.], vec![8.]],
        river_withdrawal: vec![],
        river_opening: vec![],
        tunnel_opening: vec![],
    }
}

#[test]
fn allocations_valid_only_without_shared_headroom_symmetry_or_qualification_are_rejected() {
    let case = case();
    let problem = SchedulingProblem::new(&case).unwrap();
    let up = [[2., 0.], [3., 0.], [1., 1.], [1., 3.]];
    let down = [[2., 0.], [0., 0.], [1., 1.], [0., 0.]];
    let s = problem.reconstruct(&prescribed(up, down)).unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    let p = s.unit_power[0][0];
    assert!(15. - p > 7. && p - 1. > 3.);

    // Unit A has about 8 MW of headroom. Each product alone fits in it, but
    // FCR-D and mFRR cannot both use the same headroom.
    let mut double = up;
    double[3] = [4., 0.];
    assert!(15. - p < 2. + 3. + 1. + 4. && 15. - p > 4.);
    assert!(
        !problem
            .reconstruct(&prescribed(double, down))
            .unwrap()
            .validation
            .feasible
    );

    // FCR-N must be symmetric: 2 MW up with no down band misses the hard
    // down requirement, and a priced requirement reports the shortfall.
    let mut asymmetric = down;
    asymmetric[0] = [0., 0.];
    assert!(
        !problem
            .reconstruct(&prescribed(up, asymmetric))
            .unwrap()
            .validation
            .feasible
    );
    let mut priced = case.clone();
    priced.reserve_groups[0].shortfall_cost = Some(50.);
    let s = SchedulingProblem::new(&priced)
        .unwrap()
        .reconstruct(&prescribed(up, asymmetric))
        .unwrap();
    assert!(s.validation.feasible);
    let reserve = s.reserves.unwrap();
    assert!((reserve.down_shortfall[0][0] - 2.).abs() < 1e-9);
    assert!((reserve.shortfall_cost - 100.).abs() < 1e-9);

    // A unit that loses qualification cannot keep its FCR award.
    let mut unqualified = case;
    let unit = unqualified.system.units.iter_mut().find(|u| u.name == "A");
    unit.unwrap().reserve.available = 0.0.into();
    let s = SchedulingProblem::new(&unqualified)
        .unwrap()
        .reconstruct(&prescribed(up, down));
    assert!(s.is_err() || !s.unwrap().validation.feasible);
}
