use openshop::{DelayCurve, RiverTransport, RiverWave, TimeSide};

fn uniform(width: f64) -> RiverTransport {
    RiverTransport::Distributed {
        curves: vec![DelayCurve::new(0., vec![0., width], vec![1.]).unwrap()],
    }
}

// Inclusion-exclusion for the volume of the part of a box below x+y+z=t.
fn uniform_sum(t: f64, widths: [f64; 3]) -> f64 {
    if t >= widths.iter().sum() {
        return 1.;
    }
    (0_u32..8)
        .map(|bits| {
            let offset = widths
                .iter()
                .enumerate()
                .filter(|(i, _)| bits & (1 << i) != 0)
                .map(|(_, width)| width)
                .sum::<f64>();
            let p = (t - offset).max(0.).powi(3);
            if bits.count_ones() % 2 == 0 { p } else { -p }
        })
        .sum::<f64>()
        / (6. * widths.iter().product::<f64>())
}

#[test]
fn release_steps_keep_their_shape_through_a_merge_and_a_split() {
    let a = RiverWave::from_releases(&[-8., 0., 8.], &[10., 12.]).unwrap();
    let b = RiverWave::from_releases(&[-8., 0., 8.], &[5., 7.]).unwrap();
    let a = a.routed(&uniform(0.5)).unwrap();
    let b = b.routed(&uniform(1.5)).unwrap();
    let merged = RiverWave::sum(&[(1., &a), (1., &b)]).unwrap();
    let combined = merged.routed(&uniform(0.5)).unwrap();
    let left = combined.routed(&uniform(1.)).unwrap();
    let right = combined.routed(&uniform(2.5)).unwrap();
    let pond = RiverWave::sum(&[(0.6, &left), (0.4, &right)]).unwrap();
    for k in 0..=100 {
        let t = f64::from(k) / 20.;
        let response = |width| {
            0.6 * uniform_sum(t, [width, 0.5, 1.]) + 0.4 * uniform_sum(t, [width, 0.5, 2.5])
        };
        let expected = 15. + 2. * (response(0.5) + response(1.5));
        let actual = pond.rate(t, TimeSide::Right).unwrap();
        assert!(
            (actual - expected).abs() < 2e-12,
            "{t}: {actual} vs {expected}"
        );
    }
    // Each kernel integrates to one. The input consists of two 8-hour blocks.
    let input = 3600. * 8. * (15. + 19.);
    assert!((pond.volume(-9., 13.).unwrap() - input).abs() < 1e-8);
}

#[test]
fn supplied_history_and_shifted_waves_keep_one_sided_limits() {
    let history = RiverWave::from_releases(&[-1., 0.], &[4.]).unwrap();
    let computed = RiverWave::from_releases(&[-1., 1.], &[10.]).unwrap();
    let future = computed.window(0., 1.).unwrap();
    let release = RiverWave::sum(&[(1., &history), (1., &future)]).unwrap();
    let fixed = release
        .routed(&RiverTransport::Fixed { delay: 0.25 })
        .unwrap();
    assert_eq!(fixed.rate(0.25, TimeSide::Left).unwrap(), 4.);
    assert_eq!(fixed.rate(0.25, TimeSide::Right).unwrap(), 10.);
    let delayed = release.routed(&uniform(1.)).unwrap();
    assert!((delayed.rate(0.5, TimeSide::Right).unwrap() - 7.).abs() < 1e-12);
    assert!((delayed.volume(0., 1.).unwrap() - 7. * 3600.).abs() < 1e-8);
}

#[test]
fn a_narrow_late_tail_is_integrated_locally() {
    let width = 2e-6;
    let wave = RiverWave::from_releases(&[0., width], &[2.])
        .unwrap()
        .routed(&uniform(1.))
        .unwrap();
    let end = 1. + width;
    let start = end - 1e-10;
    // On the falling edge the rate is 2(end-t), and the integral is a triangle.
    let expected = 3600. * (end - start).powi(2);
    let volume = wave.volume(start, end).unwrap();
    assert!(
        (volume / expected - 1.).abs() < 1e-6,
        "{volume} vs {expected}"
    );
}

#[test]
fn unequal_delay_bins_match_independent_single_reach_integrals() {
    let transport = RiverTransport::Distributed {
        curves: vec![DelayCurve::new(0., vec![0.1, 0.22, 1.7], vec![0.25, 0.75]).unwrap()],
    };
    let grid = [-1.25, -0.14, 0.31, 1.85];
    let releases = [0.7, 4.2, 0.15];
    let wave = RiverWave::from_releases(&grid, &releases)
        .unwrap()
        .routed(&transport)
        .unwrap();
    for (start, end) in [(-2., -0.87), (-0.5, 0.12), (0.3, 1.85), (1.9, 3.55)] {
        let expected = grid
            .windows(2)
            .zip(releases)
            .map(|(w, q)| {
                transport
                    .arrival_volume((w[0], w[1]), q, (start, end))
                    .unwrap()
            })
            .sum::<f64>();
        let volume = wave.volume(start, end).unwrap();
        assert!((volume - expected).abs() < 1e-9, "{volume} vs {expected}");
    }
}

#[test]
fn unaveraged_routing_rejects_invalid_input_and_flow_dependent_kernels() {
    assert!(RiverWave::from_releases(&[0., 0.], &[1.]).is_err());
    assert!(RiverWave::from_releases(&[0., 1.], &[f64::NAN]).is_err());
    let wave = RiverWave::from_releases(&[0., 1.], &[1.]).unwrap();
    assert!(wave.routed(&RiverTransport::Fixed { delay: -1. }).is_err());
    let law = RiverTransport::Distributed {
        curves: vec![
            DelayCurve::new(0., vec![0., 1.], vec![1.]).unwrap(),
            DelayCurve::new(2., vec![0., 2.], vec![1.]).unwrap(),
        ],
    };
    assert!(wave.routed(&law).is_err());
    let large_time = RiverWave::from_releases(&[1e12, 1e12 + 1.], &[1.]).unwrap();
    assert!(large_time.routed(&uniform(1e-6)).is_err());
}
