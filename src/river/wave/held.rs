//! Dispersed arrivals from held releases. Share the rate and its slope
//! across nearby arrival knots instead of copying the whole release history.

use super::{RiverWave, shifted};
use crate::{DelayCurve, Error, deadline::Deadline, numerics::LinearForm, river::order_times};

struct Bin<'a> {
    release: &'a RiverWave,
    edges: [f64; 2],
    shifts: [Vec<f64>; 2],
    density: f64,
}

impl Bin<'_> {
    fn rate(&self, time: f64) -> LinearForm {
        let source = |side: usize| {
            self.release
                .unshift(&self.shifts[side], time, self.edges[side])
        };
        self.release.integral(source(1), source(0))
    }

    fn add_release(&self, form: &mut LinearForm, index: Option<usize>, scale: f64) {
        if let Some(row) = index.and_then(|i| self.release.coefficients.get(i)) {
            form.add_scaled(&row[0], scale);
        }
    }
}

struct Event {
    time: f64,
    bin: usize,
    edge: usize,
    vertex: usize,
}

impl RiverWave {
    /// Sum several tagged fluxes, each routed by its own travel-time density.
    /// For a bin `[lo, hi]`, A(t) is density times the integral of the release
    /// over `[t-hi, t-lo]`, and A' is density times the difference of the two
    /// shifted releases. The only slope changes are at shifted release knots.
    /// Supply `share` to factor two repeated affine forms per block of knots.
    pub(crate) fn routed_held(
        fluxes: &[(Self, &DelayCurve)],
        [start, end]: [f64; 2],
        deadline: Deadline,
        mut share: impl FnMut(LinearForm) -> LinearForm,
    ) -> Result<Self, Error> {
        let mut bins = Vec::new();
        let mut events = Vec::new();
        for (release, curve) in fluxes {
            debug_assert!(release.coefficients.iter().all(|row| row.len() == 1));
            for (edges, &weight) in curve.edges().windows(2).zip(curve.weights()) {
                deadline.check()?;
                if weight == 0. {
                    continue;
                }
                let edges = [edges[0], edges[1]];
                let shifts = [
                    shifted(&release.grid, edges[0], true)?,
                    shifted(&release.grid, edges[1], true)?,
                ];
                let density = weight / (edges[1] - edges[0]);
                if !density.is_finite() || shifts[0].iter().zip(&shifts[1]).any(|(a, b)| a >= b) {
                    return Err(Error::Input(
                        "delay bin cannot be represented on the wave's time grid".into(),
                    ));
                }
                for (edge, grid) in shifts.iter().enumerate() {
                    let first = grid.partition_point(|&t| t <= start);
                    let last = grid.partition_point(|&t| t < end);
                    events.extend((first..last).map(|vertex| Event {
                        time: grid[vertex],
                        bin: bins.len(),
                        edge,
                        vertex,
                    }));
                }
                bins.push(Bin {
                    release,
                    edges,
                    shifts,
                    density,
                });
            }
        }
        events.sort_unstable_by(|a, b| a.time.total_cmp(&b.time));
        let mut grid = Vec::with_capacity(events.len() + 2);
        grid.push(start);
        grid.extend(events.iter().map(|event| event.time));
        grid.push(end);
        order_times(&mut grid);

        // A short block limits the number of changed releases that can enter
        // any one row. Re-anchor with the local integral, not the previous
        // block's terminal rate, to avoid carrying integration error forward.
        const PIECES_PER_BLOCK: usize = 32;
        let mut rows = Vec::with_capacity(grid.len() - 1);
        let mut next_event = 0;
        for first in (0..grid.len() - 1).step_by(PIECES_PER_BLOCK) {
            deadline.check()?;
            let last = (first + PIECES_PER_BLOCK).min(grid.len() - 1);
            let time = grid[first];
            let width = grid[last] - time;
            let mut rate = LinearForm::default();
            let mut change = LinearForm::default();
            for bin in &bins {
                rate.add_scaled(&bin.rate(time), bin.density);
                for (grid, sign) in bin.shifts.iter().zip([1., -1.]) {
                    let index = grid.partition_point(|&t| t <= time).checked_sub(1);
                    bin.add_release(&mut change, index, sign * width * bin.density);
                }
            }
            let mut rate = share(rate);
            let mut change = share(change);
            next_event += events[next_event..].partition_point(|event| event.time <= time);
            for step in grid[first..=last].windows(2) {
                let mut right = rate.clone();
                right.add_scaled(&change, (step[1] - step[0]) / width);
                rows.push(vec![rate, right.clone()]);
                rate = right;
                while let Some(event) = events.get(next_event).filter(|e| e.time == step[1]) {
                    let bin = &bins[event.bin];
                    let scale = if event.edge == 0 { 1. } else { -1. } * width * bin.density;
                    bin.add_release(&mut change, Some(event.vertex), scale);
                    bin.add_release(&mut change, event.vertex.checked_sub(1), -scale);
                    next_event += 1;
                }
            }
        }
        Self::from_segments(grid, rows)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{RiverTransport, TimeSide};

    #[test]
    fn shared_arrivals_preserve_rates_and_water_for_each_tagged_release() {
        let grid: Vec<_> = (0..=40).map(|i| (i as f64 - 8.) * 0.25).collect();
        let first = DelayCurve::new(0., vec![0.03, 0.31, 1.0], vec![0.8, 0.2]).unwrap();
        let second = DelayCurve::new(4., vec![0., 0.17, 0.65], vec![0.3, 0.7]).unwrap();
        let curves = [first, second];
        let tagged: Vec<_> = curves
            .iter()
            .enumerate()
            .map(|(j, curve)| {
                let release = (0..40).map(|i| LinearForm::variable(j * 40 + i, 1.));
                (
                    RiverWave::from_affine_releases(&grid, release).unwrap(),
                    curve,
                )
            })
            .collect();
        let independent: Vec<_> = tagged
            .iter()
            .map(|(wave, curve)| {
                wave.routed(&RiverTransport::Distributed {
                    curves: vec![(*curve).clone()],
                })
                .unwrap()
            })
            .collect();
        let reference =
            RiverWave::sum(&independent.iter().map(|w| (1., w)).collect::<Vec<_>>()).unwrap();
        let [start, end] = [0.02, 7.61];
        let mut shared = Vec::new();
        let wave = RiverWave::routed_held(&tagged, [start, end], Deadline::default(), |form| {
            let column = LinearForm::variable(80 + shared.len(), 1.);
            shared.push(form);
            column
        })
        .unwrap();
        // Per-tag impulses, and a varying release on both tags. Compare both
        // ends of each piece, including seams between shared blocks.
        for scenario in [
            (0..80).map(|i| if i == 15 { 3. } else { 0. }).collect(),
            (0..80).map(|i| if i == 55 { 3. } else { 0. }).collect(),
            (0..80)
                .map(|i| (i * 17 % 23) as f64 / 10.)
                .collect::<Vec<_>>(),
        ] {
            let mut columns = scenario;
            for form in &shared {
                columns.push(form.value(&columns));
            }
            for piece in wave.knots().windows(2) {
                for (t, side) in [(piece[0], TimeSide::Right), (piece[1], TimeSide::Left)] {
                    let rate = |wave: &RiverWave| wave.form_at(t, side).value(&columns);
                    assert!((rate(&wave) - rate(&reference)).abs() < 2e-12);
                }
            }
            let volume = |wave: &RiverWave| wave.integral(start, end).value(&columns);
            assert!((volume(&wave) - volume(&reference)).abs() < 2e-11);
        }
    }
}
