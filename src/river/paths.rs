//! Affine river chains. The operating grid holds the commands; river knots
//! do not insert hydraulic states or create new control decisions.

use super::{
    DischargeColumns, HeadRule, ReleaseSeries, Routing, StorageCell, StoragePath, TransferEquation,
    order_times,
};
use crate::{
    Error, RiverTransport, RiverWave, Schedule, ScheduleCase,
    deadline::Deadline,
    model::{Topology, time_layout::HydraulicLayout},
    numerics::LinearForm,
    operation::{
        breaches::{Breaches, Subject},
        data::OperatingData,
        limits::Part,
    },
};

pub(crate) struct RiverPaths {
    /// Emissions including recorded history.
    pub(super) release: Vec<RiverWave>,
    pub(super) arrival: Vec<RiverWave>,
    shared: Vec<bool>,
    /// Inlet wave before a flow-dependent response projects it to held rates.
    inlet: Vec<Option<RiverWave>>,
    reservoir: Vec<Option<RiverWave>>,
    storage_means: Vec<Option<Vec<LinearForm>>>,
}

#[allow(clippy::too_many_arguments)]
pub(super) fn build(
    case: &ScheduleCase,
    topology: &Topology,
    operating: &OperatingData,
    layout: &HydraulicLayout,
    columns: DischargeColumns,
    transport_substeps: usize,
    deadline: Deadline,
) -> Result<Routing, Error> {
    let system = &case.system;
    let start = case.grid[0];
    let end = *case.grid.last().unwrap();
    let n = system.rivers.len();
    let mut terminal = vec![true; n];
    for &upstream in topology.rivers.iter().flat_map(|river| &river.upstream) {
        terminal[upstream] = false;
    }
    let mut routed: Vec<Option<RiverWave>> = vec![None; n];
    let mut waves: Vec<Option<RiverWave>> = vec![None; n];
    let mut shared = vec![false; n];
    let mut inlet = vec![None; n];
    let mut releases = vec![
        ReleaseSeries {
            grid: vec![],
            rates: vec![]
        };
        n
    ];
    let mut arrivals = vec![vec![]; n];
    let mut inventory = vec![vec![]; n];
    let mut transfers = vec![];
    let mut has_projection = false;
    let mut delay = vec![0_f64; n];
    for &i in &topology.river_order {
        deadline.check()?;
        let reach = &system.rivers[i];
        let river = &topology.rivers[i];
        delay[i] = reach.transport.longest_delay()
            + river.upstream.iter().map(|&j| delay[j]).fold(0., f64::max);
        let base = &layout.river_emission(i).grid;
        let local = RiverWave::from_affine_releases(
            base,
            base.windows(2).map(|w| {
                let t = layout.operating.cell_at(w[0]);
                let mut q = LinearForm::constant(operating.river_inflow[i][t]);
                if let Some(mesh) = layout.withdrawal(i) {
                    let k = columns.withdrawal(i, mesh.cell_at(w[0]));
                    q.coefficients.insert(k, 1.);
                }
                for &g in &river.units {
                    let mesh = layout.unit_flow(g);
                    let cell = if system.units[g].pump_characteristic.is_some() {
                        mesh.cell_at(w[0])
                    } else {
                        mesh.cells[t].start
                    };
                    q.coefficients.insert(columns.unit(g, cell), 1.);
                }
                for &e in &river.tunnels {
                    let k = columns.tunnel(e, layout.tunnel(e).cell_at(w[0]));
                    q.coefficients.insert(k, 1.);
                }
                q
            }),
        )?;
        let inputs: Vec<_> = std::iter::once((1., &local))
            .chain(
                river
                    .upstream
                    .iter()
                    .map(|&j| (reach.allocation, routed[j].as_ref().unwrap())),
            )
            .collect();
        let mut current = RiverWave::sum(&inputs)?.window(start, end)?;
        let dependent =
            matches!(&reach.transport, RiverTransport::Distributed { curves } if curves.len() > 1);
        if dependent && current.varies_within_intervals() {
            // The reference blend is nonlinear in instantaneous discharge.
            // Hold it only here; other reaches carry the resulting wave.
            let mut grid = super::quadrature_times(&case.grid, transport_substeps, deadline)?;
            grid.extend(current.jumps());
            order_times(&mut grid);
            let held = RiverWave::from_affine_releases(
                &grid,
                grid.windows(2)
                    .map(|w| current.integral(w[0], w[1]).scaled(1. / (w[1] - w[0]))),
            )?;
            inlet[i] = Some(current);
            current = held;
            has_projection = true;
        }
        // Each reach's recorded emissions take precedence before the horizon.
        let emitted = if reach.history.is_empty() {
            current
        } else {
            RiverWave::sum(&[(1., &reach.history.wave()?), (1., &current)])?
        };
        let RoutedReach {
            release: emitted,
            arrival,
            transit,
            shared: share,
        } = route(
            emitted,
            &reach.transport,
            &layout.river_arrival(i).grid,
            terminal[i],
            columns.len,
            &mut transfers,
            deadline,
        )?;
        shared[i] = share;
        let mesh = layout.river_arrival(i);
        arrivals[i] = mesh
            .grid
            .windows(2)
            .map(|w| arrival.integral(w[0], w[1]).scaled(1. / (w[1] - w[0])))
            .collect();
        inventory[i] = transit;
        // Include the whole operating and reporting grids so release means
        // can be used in interval accounting. They never drive another reach.
        let mut grid = base.clone();
        grid.extend_from_slice(&mesh.grid);
        grid.extend_from_slice(interior_knots(&emitted, start, end));
        order_times(&mut grid);
        releases[i] = ReleaseSeries {
            rates: grid
                .windows(2)
                .map(|w| emitted.integral(w[0], w[1]).scaled(1. / (w[1] - w[0])))
                .collect(),
            grid,
        };
        waves[i] = Some(emitted);
        routed[i] = Some(arrival);
    }
    let mut reservoir = Vec::new();
    let mut reservoir_net = Vec::new();
    let mut storage_shape = Vec::new();
    let mut head_rules = Vec::new();
    let mut storage_means = Vec::new();
    for (r, lake) in system.reservoirs.iter().enumerate() {
        deadline.check()?;
        let inputs: Vec<_> = topology
            .rivers
            .iter()
            .enumerate()
            .filter(|(_, river)| river.target == Some(r))
            .map(|(i, _)| routed[i].as_ref().map(|wave| (1., wave)).unwrap())
            .collect();
        let wave = (!inputs.is_empty())
            .then(|| RiverWave::sum(&inputs))
            .transpose()?;
        let share_storage = topology
            .rivers
            .iter()
            .zip(&shared)
            .any(|(river, &shared)| shared && river.target == Some(r));
        let mut net = Vec::new();
        let mut path = Vec::new();
        let mut rules = Vec::new();
        let mut means = share_storage.then(Vec::new);
        let nodes = wave
            .as_ref()
            .filter(|w| w.varies_within_intervals())
            .map(|w| {
                // The antiderivative of the arrival gives the storage degree.
                // Composition with a quadratic level curve doubles it.
                match lake.level {
                    crate::StorageCurve::Polynomial { curvature, .. } => super::head::lobatto(
                        w.storage_degree() * if curvature == 0. { 1 } else { 2 },
                    ),
                    crate::StorageCurve::Table(_) => vec![(0.5, 0.), (1., 0.)],
                }
            });
        for (t, w) in layout.node(r).grid.windows(2).enumerate() {
            deadline.check()?;
            let [a, b] = [w[0], w[1]];
            let mut mean = wave.as_ref().map_or_else(LinearForm::default, |wave| {
                wave.integral(a, b).scaled(1. / (b - a))
            });
            let (observations, rule) = if let Some(means) = &mut means {
                mean = lift_rate(mean, columns.len, &mut transfers);
                means.push(mean.clone());
                shared_storage_samples(
                    wave.as_ref().unwrap(),
                    &mean,
                    [a, b],
                    nodes.as_deref(),
                    columns.len,
                    &mut transfers,
                )
            } else {
                storage_samples(wave.as_ref(), [a, b], nodes.as_deref(), |wave, time| {
                    correction(wave, &mean, a, time)
                })
            };
            path.push(observations);
            rules.push(rule);
            let mut rate = mean;
            for (i, river) in topology.rivers.iter().enumerate() {
                if river.source == Some(r) {
                    let withdrawal = LinearForm::variable(columns.withdrawal(i, t), 1.);
                    rate.add_scaled(&withdrawal, -1.);
                }
            }
            net.push(rate);
        }
        reservoir.push(wave);
        reservoir_net.push(net);
        storage_shape.push(path);
        head_rules.push(rules);
        storage_means.push(means);
    }
    let paths = RiverPaths {
        release: waves.into_iter().map(Option::unwrap).collect(),
        arrival: routed.into_iter().map(Option::unwrap).collect(),
        shared,
        inlet,
        reservoir,
        storage_means,
    };
    let has_dispersion = system
        .rivers
        .iter()
        .any(|r| r.transport.fixed_delay().is_none())
        || paths.arrival.iter().any(RiverWave::varies_within_intervals);
    Ok(Routing {
        transport_substeps: if has_projection {
            transport_substeps
        } else {
            1
        },
        has_projection,
        has_dispersion,
        discharges: columns,
        transfers,
        releases,
        arrivals,
        inventory,
        reservoir_net,
        storage_shape,
        head_rules,
        paths,
    })
}

struct RoutedReach {
    release: RiverWave,
    arrival: RiverWave,
    transit: Vec<LinearForm>,
    shared: bool,
}

// A nonlinear reference blend is lifted once per held interval. Each
// tagged flux then follows an ordinary flow-independent wave.
fn route(
    emitted: RiverWave,
    law: &RiverTransport,
    observations: &[f64],
    terminal: bool,
    primary: usize,
    transfers: &mut Vec<super::TransferEquation>,
    deadline: Deadline,
) -> Result<RoutedReach, Error> {
    if let RiverTransport::Distributed { curves } = law
        && curves.len() > 1
    {
        let grid = emitted.knots().to_vec();
        let mut series = ReleaseSeries {
            rates: grid
                .windows(2)
                .map(|w| emitted.integral(w[0], w[1]).scaled(1. / (w[1] - w[0])))
                .collect(),
            grid,
        };
        let flux = super::reference_fluxes(law, &mut series, primary, transfers);
        let mut transit = vec![LinearForm::default(); observations.len()];
        // Only use lifted blocks where the wave will not be projected into a
        // later reach: a change of affine coordinates at a block seam is not
        // a jump in the physical arrival rate.
        let share = terminal
            && flux.len() >= 96
            && curves
                .iter()
                .map(|curve| curve.weights().len())
                .sum::<usize>()
                >= 32;
        let mut tagged = Vec::new();
        let mut arrivals = Vec::new();
        for (k, curve) in curves.iter().enumerate() {
            deadline.check()?;
            let kernel = RiverTransport::Distributed {
                curves: vec![curve.clone()],
            };
            let wave = RiverWave::from_affine_releases(
                &series.grid,
                flux.iter().map(|row| row[k].clone()),
            )?;
            for (v, &t) in transit.iter_mut().zip(observations) {
                v.add_scaled(&wave.inventory(t, &kernel), 1.);
            }
            if share {
                tagged.push((wave, curve));
            } else {
                arrivals.push(wave.routed(&kernel)?);
            }
        }
        let release = RiverWave::from_affine_releases(&series.grid, series.rates)?;
        let arrival = if share {
            let span = [observations[0], *observations.last().unwrap()];
            RiverWave::routed_held(&tagged, span, deadline, |flow| {
                lift_rate(flow, primary, transfers)
            })?
        } else {
            RiverWave::sum(&arrivals.iter().map(|w| (1., w)).collect::<Vec<_>>())?
        };
        Ok(RoutedReach {
            release,
            arrival,
            transit,
            shared: share,
        })
    } else {
        let arrival = emitted.routed(law)?;
        let transit = observations
            .iter()
            .map(|&t| emitted.inventory(t, law))
            .collect();
        Ok(RoutedReach {
            release: emitted,
            arrival,
            transit,
            shared: false,
        })
    }
}

/// Share a signed affine flow coordinate across observations and solver rows.
fn lift_rate(
    flow: LinearForm,
    primary: usize,
    transfers: &mut Vec<TransferEquation>,
) -> LinearForm {
    if flow.coefficients.len() < 3 {
        return flow;
    }
    let index = primary + transfers.len();
    transfers.push(TransferEquation::Linear {
        flow,
        nonnegative: false,
    });
    LinearForm::variable(index, 1.)
}

pub(super) fn interior_knots(wave: &RiverWave, a: f64, b: f64) -> &[f64] {
    let grid = wave.knots();
    &grid[grid.partition_point(|&x| x <= a)..grid.partition_point(|&x| x < b)]
}

/// The polynomials that make up a flow between two times, each with its first and last time.
/// Planner, dispatch and verification all limit the flow on these pieces. Its Bernstein
/// coefficients start and end with the values at the ends, and it never exceeds the largest.
fn pieces(
    wave: &RiverWave,
    start: f64,
    end: f64,
) -> impl Iterator<Item = ([f64; 2], Vec<LinearForm>)> + '_ {
    let mut left = start;
    (interior_knots(wave, start, end).iter().copied())
        .chain([end])
        .map(move |right| {
            let ends = [std::mem::replace(&mut left, right), right];
            (ends, wave.coefficients_on(ends[0], ends[1]))
        })
}

fn correction(wave: &RiverWave, mean: &LinearForm, start: f64, time: f64) -> LinearForm {
    let mut volume = wave.integral(start, time);
    volume.add_scaled(mean, start - time);
    volume.scaled(3600.)
}

/// Integrate the arrival just once. Store successive integrals as short affine
/// recurrences, in units of mean flow over this cell. Each observation shares
/// both the accumulated arrival and the full-cell mean with its neighbours.
fn shared_storage_samples(
    wave: &RiverWave,
    mean: &LinearForm,
    [a, b]: [f64; 2],
    nodes: Option<&[(f64, f64)]>,
    primary: usize,
    transfers: &mut Vec<TransferEquation>,
) -> (Vec<(f64, LinearForm)>, HeadRule) {
    // Short blocks avoid a column for each observation without duplicating long
    // arrival histories. A new anchor depends only on earlier coordinates.
    const PREFIX_WIDTH: usize = 8;
    let mut previous = a;
    let mut prefix = LinearForm::default();
    let hours = b - a;
    storage_samples(Some(wave), [a, b], nodes, |wave, time| {
        prefix.add_scaled(&wave.integral(previous, time), 1. / hours);
        previous = time;
        if prefix.coefficients.len() > PREFIX_WIDTH {
            prefix = lift_rate(std::mem::take(&mut prefix), primary, transfers);
        }
        let mut correction = prefix.clone();
        correction.add_scaled(mean, -(time - a) / hours);
        correction.scaled(3600. * hours)
    })
}

/// Physical observations are shared by the head law and storage limits.
/// Adjacent arrival pieces contribute to one observation at their common knot.
fn storage_samples(
    wave: Option<&RiverWave>,
    [a, b]: [f64; 2],
    nodes: Option<&[(f64, f64)]>,
    mut correction: impl FnMut(&RiverWave, f64) -> LinearForm,
) -> (Vec<(f64, LinearForm)>, HeadRule) {
    let mut samples = vec![(0., LinearForm::default())];
    let Some(wave) = wave else {
        samples.push((1., LinearForm::default()));
        return (samples, HeadRule::Chords);
    };
    let nodes = nodes.unwrap_or(&[(1., 0.)]);
    let mut weights = Vec::new();
    let mut left = a;
    for right in interior_knots(wave, a, b).iter().copied().chain([b]) {
        for &(x, weight) in nodes {
            let time = if x == 1. {
                right
            } else {
                left + x * (right - left)
            };
            let f = (time - a) / (b - a);
            if samples.last().unwrap().0 < f {
                let c = if time == b {
                    LinearForm::default()
                } else {
                    correction(wave, time)
                };
                samples.push((f, c));
            }
            if weight > 0. {
                weights.resize(samples.len(), 0.);
                weights[samples.len() - 1] += weight * ((right - left) / (b - a));
            }
        }
        left = right;
    }
    let rule = if weights.is_empty() {
        HeadRule::Chords
    } else {
        HeadRule::Points(weights)
    };
    (samples, rule)
}

impl RiverPaths {
    /// The compact model only needs arrivals during the planning horizon.
    /// A release-history query can also inspect the delayed tail. Route the
    /// known releases without introducing any symbolic history columns.
    pub(super) fn recorded_arrival(
        &self,
        river: usize,
        law: &RiverTransport,
        columns: &[f64],
    ) -> Result<RiverWave, Error> {
        if !self.shared[river] {
            return self.arrival[river].values(columns);
        }
        let release = self.release[river].values(columns)?;
        let routed = route(
            release,
            law,
            &[],
            false,
            0,
            &mut vec![],
            Deadline::default(),
        )?;
        Ok(routed.arrival)
    }

    /// Storage relative to the chord between hydraulic endpoint volumes.
    pub(crate) fn storage_correction(
        &self,
        r: usize,
        cell: usize,
        [a, b]: [f64; 2],
        time: f64,
        samples: &[(f64, LinearForm)],
    ) -> LinearForm {
        self.reservoir[r]
            .as_ref()
            .map_or_else(LinearForm::default, |wave| {
                if time == a || time == b {
                    return LinearForm::default();
                }
                if let Some(means) = &self.storage_means[r] {
                    return shared_correction(wave, &means[cell], [a, b], time, samples);
                }
                let mean = wave.integral(a, b).scaled(1. / (b - a));
                correction(wave, &mean, a, time)
            })
    }

    /// Storage within each step, as changes from the straight line between the
    /// volumes at its ends. `add` receives the reservoir, the step, the place
    /// in it from 0 to 1 and the change of every inner Bernstein coefficient.
    /// The storage curve lies between the least and greatest of them.
    pub(crate) fn storage_control_points(
        &self,
        layout: &HydraulicLayout,
        routing: &Routing,
        deadline: Deadline,
        mut add: impl FnMut(usize, usize, f64, &LinearForm),
    ) -> Result<(), Error> {
        for (r, wave) in self.reservoir.iter().enumerate() {
            let Some(wave) = wave else {
                continue;
            };
            for (t, w) in layout.node(r).grid.windows(2).enumerate() {
                deadline.check()?;
                let [a, b] = [w[0], w[1]];
                let samples = &routing.storage_shape[r][t];
                if self.storage_means[r].is_some() {
                    shared_control_points(wave, [a, b], samples, |f, volume| add(r, t, f, volume));
                    continue;
                }
                let mean = wave.integral(a, b).scaled(1. / (b - a));
                let mut left = a;
                for right in interior_knots(wave, a, b).iter().copied().chain([b]) {
                    let rates = wave.coefficients_on(left, right);
                    let n = rates.len();
                    let dt = (right - left) * 3600. / n as f64;
                    let mut volume = correction(wave, &mean, a, left);
                    for (i, rate) in rates.iter().enumerate() {
                        volume.add_scaled(rate, dt);
                        volume.add_scaled(&mean, -dt);
                        let f = (left - a + (right - left) * (i + 1) as f64 / n as f64) / (b - a);
                        if f < 1. {
                            add(r, t, f, &volume);
                        }
                    }
                    left = right;
                }
            }
        }
        Ok(())
    }

    pub(super) fn storage_paths(
        &self,
        layout: &HydraulicLayout,
        routing: &Routing,
        schedule: &Schedule,
        columns: &[f64],
        deadline: Deadline,
    ) -> Result<Vec<StoragePath>, Error> {
        let mut paths = Vec::new();
        for (r, wave) in self.reservoir.iter().enumerate() {
            let grid = &layout.node(r).grid;
            let storage = &schedule.storage[r];
            let mut path = StoragePath {
                cells: vec![],
                vertices: vec![(grid[0], storage[0])],
            };
            for (t, w) in grid.windows(2).enumerate() {
                deadline.check()?;
                let [a, b] = [w[0], w[1]];
                let mean = wave
                    .as_ref()
                    .map_or(0., |w| w.integral(a, b).value(columns) / (b - a));
                let mut cell = StorageCell {
                    minimum: (a, storage[t]),
                    maximum: (a, storage[t]),
                    interpolation_error: (a, 0.),
                };
                let mut left = a;
                let volume = |f: f64, c: &LinearForm| {
                    (1. - f) * storage[t] + f * storage[t + 1] + c.value(columns)
                };
                for pair in routing.storage_shape[r][t].windows(2) {
                    let right = if pair[1].0 == 1. {
                        b
                    } else {
                        a + pair[1].0 * (b - a)
                    };
                    if right <= left {
                        continue;
                    }
                    let va = volume(pair[0].0, &pair[0].1);
                    let vb = volume(pair[1].0, &pair[1].1);
                    // The sample times are reconstructed from cell fractions.
                    // Split again at true knots so rounding cannot move a
                    // polynomial evaluation to the wrong side of a jump.
                    let knots = wave
                        .as_ref()
                        .map_or(&[][..], |w| interior_knots(w, left, right));
                    let mut l = left;
                    let mut initial = va;
                    for h in knots.iter().copied().chain([right]) {
                        let rate = wave.as_ref().map_or_else(
                            || vec![LinearForm::default()],
                            |w| w.coefficients_on(l, h),
                        );
                        let n = rate.len();
                        let mut values = vec![initial];
                        for q in rate {
                            let delta = (h - l) / n as f64
                                * ((storage[t + 1] - storage[t]) / (b - a)
                                    + 3600. * (q.value(columns) - mean));
                            values.push(values.last().unwrap() + delta);
                        }
                        if h == right {
                            *values.last_mut().unwrap() = vb;
                        }
                        if values.iter().any(|v| !v.is_finite()) {
                            return Err(Error::Numerical("nonfinite exact storage path".into()));
                        }
                        for (x, v) in extrema(&values) {
                            let time = l + x * (h - l);
                            if v < cell.minimum.1 {
                                cell.minimum = (time, v);
                            }
                            if v > cell.maximum.1 {
                                cell.maximum = (time, v);
                            }
                            if time > path.vertices.last().unwrap().0 {
                                path.vertices.push((time, v));
                            }
                        }
                        initial = *values.last().unwrap();
                        // Extrema apply to every path. Only an integrated chord
                        // incurs an error from replacing the volume polynomial.
                        if matches!(routing.head_rules[r][t], HeadRule::Chords) {
                            for (j, v) in values.iter_mut().enumerate() {
                                let f = (l - left + (h - l) * j as f64 / n as f64) / (right - left);
                                *v -= (1. - f) * va + f * vb;
                            }
                            for (x, error) in extrema(&values) {
                                if error.abs() > cell.interpolation_error.1 {
                                    cell.interpolation_error = (l + x * (h - l), error.abs());
                                }
                            }
                        }
                        l = h;
                    }
                    left = right;
                }
                path.cells.push(cell);
            }
            paths.push(path);
        }
        Ok(paths)
    }

    /// River flow where the water arrives at the lower end.
    pub(crate) fn arrival(&self, river: usize) -> &RiverWave {
        &self.arrival[river]
    }
    /// River flow where the water enters the reach.
    pub(crate) fn entering(&self, river: usize) -> &RiverWave {
        self.inlet[river].as_ref().unwrap_or(&self.release[river])
    }

    /// The pieces of the flow entering a river, each with its operating interval. A curved
    /// piece is cut into quarters: its coefficients then lie closer to the flow, and its
    /// ends closer to the peak.
    pub(crate) fn entering_pieces(
        &self,
        river: usize,
        grid: &[f64],
    ) -> Vec<(usize, Vec<LinearForm>)> {
        let wave = self.entering(river);
        let mut limited = Vec::new();
        for (t, w) in grid.windows(2).enumerate() {
            for ([left, right], piece) in pieces(wave, w[0], w[1]) {
                if piece.len() <= 2 {
                    limited.push((t, piece));
                    continue;
                }
                let time = |k: f64| left + (right - left) * k / 4.;
                let cuts = [left, time(1.), time(2.), time(3.), right];
                limited.extend(
                    cuts.windows(2)
                        .map(|c| (t, wave.coefficients_on(c[0], c[1]))),
                );
            }
        }
        limited
    }

    /// Greatest violation of the bounds between two times, at the knots and
    /// extrema of the flow at one end of a river, relative to `scale`. `seen`
    /// learns of it as `subject`.
    pub(crate) fn flow_residual(
        &self,
        (river, arriving): (usize, bool),
        [start, end]: [f64; 2],
        (bounds, scale): (crate::Bounds, f64),
        columns: &[f64],
        subject: Subject,
        seen: &mut Breaches,
    ) -> f64 {
        let wave = if arriving {
            self.arrival(river)
        } else {
            self.entering(river)
        };
        let mut residual = 0_f64;
        for ([left, right], piece) in pieces(wave, start, end) {
            let coeff: Vec<_> = piece.iter().map(|q| q.value(columns)).collect();
            if coeff.iter().any(|x| !x.is_finite()) {
                return seen.note(subject, left, f64::INFINITY, f64::INFINITY);
            }
            if !coeff.iter().all(|&q| bounds.contains(q)) {
                for (x, q) in extrema(&coeff) {
                    let time = left + x * (right - left);
                    residual = residual.max(seen.outside(subject, time, q, bounds, scale));
                }
            }
        }
        residual
    }

    pub(crate) fn operating_residual(
        &self,
        case: &ScheduleCase,
        operating: &OperatingData,
        columns: &[f64],
        seen: &mut Breaches,
    ) -> f64 {
        let mut residual = 0_f64;
        for (r, river) in case.system.rivers.iter().enumerate() {
            for (t, w) in case.grid.windows(2).enumerate() {
                let capacity = crate::Bounds::new(0., operating.river_capacity[r][t]);
                residual = residual.max(self.flow_residual(
                    (r, false),
                    [w[0], w[1]],
                    (capacity, river.capacity.max(1.)),
                    columns,
                    Subject::Flow(Part::River(r)),
                    seen,
                ));
            }
        }
        residual
    }
}

/// An operating point from another hydraulic group can fall between the
/// stored samples. Extend the closest preceding integral instead of expanding
/// the arrival history from the beginning of this cell again.
fn shared_correction(
    wave: &RiverWave,
    mean: &LinearForm,
    [a, b]: [f64; 2],
    time: f64,
    samples: &[(f64, LinearForm)],
) -> LinearForm {
    let f = (time - a) / (b - a);
    let i = samples.partition_point(|(x, _)| *x <= f);
    let (x, prefix) = &samples[i.saturating_sub(1)];
    let left = a + *x * (b - a);
    let mut volume = prefix.clone();
    volume.add_scaled(&correction(wave, mean, left, time), 1.);
    volume
}

/// A Bernstein coefficient of integrated inflow differs from the chord
/// between the piece endpoints only by the local shape of the arrival rate.
/// Reuse the stored endpoint corrections instead of expanding the prefix.
fn shared_control_points(
    wave: &RiverWave,
    [a, b]: [f64; 2],
    samples: &[(f64, LinearForm)],
    mut add: impl FnMut(f64, &LinearForm),
) {
    let fraction = |time| (time - a) / (b - a);
    let mut begin = &samples[0].1;
    let mut end = begin;
    let mut samples = samples.iter().skip(1).peekable();
    let mut left = a;
    for right in interior_knots(wave, a, b).iter().copied().chain([b]) {
        let f = fraction(right);
        while let Some((_, volume)) = samples.next_if(|(time, _)| *time <= f) {
            end = volume;
        }
        let rates = wave.coefficients_on(left, right);
        let count = rates.len();
        let scale = (right - left) * 3600. / count as f64;
        let mut full = LinearForm::default();
        for rate in &rates {
            full.add_scaled(rate, scale);
        }
        let mut partial = LinearForm::default();
        for (i, rate) in rates.iter().take(count - 1).enumerate() {
            partial.add_scaled(rate, scale);
            let part = (i + 1) as f64 / count as f64;
            let mut volume = partial.clone();
            volume.add_scaled(&full, -part);
            volume.add_scaled(begin, 1. - part);
            volume.add_scaled(end, part);
            add(fraction(left + (right - left) * part), &volume);
        }
        if f < 1. {
            add(f, end);
        }
        begin = end;
        left = right;
    }
}

fn derivative(coefficients: &[f64]) -> Vec<f64> {
    // Positive degree factor is unnecessary for the roots.
    coefficients.windows(2).map(|w| w[1] - w[0]).collect()
}

fn value(coefficients: &[f64], x: f64) -> f64 {
    let mut row = coefficients.to_vec();
    for n in (1..row.len()).rev() {
        for j in 0..n {
            row[j] = (1. - x) * row[j] + x * row[j + 1];
        }
    }
    row[0]
}

// Isolate roots on the monotone intervals between derivative roots. A
// polynomial with no sign change in its Bernstein coefficients needs no search.
fn roots(coefficients: &[f64]) -> Vec<f64> {
    if coefficients.len() < 2
        || coefficients.iter().all(|&x| x >= 0.)
        || coefficients.iter().all(|&x| x <= 0.)
    {
        return vec![];
    }
    let mut limits = vec![0.];
    limits.extend(roots(&derivative(coefficients)));
    limits.push(1.);
    let mut result = Vec::new();
    for w in limits.windows(2) {
        let [mut a, mut b] = [w[0], w[1]];
        let (lower, upper) = (value(coefficients, a), value(coefficients, b));
        if a > 0. && lower == 0. {
            result.push(a);
        }
        if lower != 0. && upper != 0. && lower.is_sign_negative() != upper.is_sign_negative() {
            while b - a > 4. * f64::EPSILON {
                let mid = a + 0.5 * (b - a);
                let d = value(coefficients, mid);
                if d == 0. {
                    a = mid;
                    b = mid;
                    break;
                }
                if d.is_sign_negative() == lower.is_sign_negative() {
                    a = mid;
                } else {
                    b = mid;
                }
            }
            result.push(a + 0.5 * (b - a));
        }
    }
    result
}

pub(crate) fn extrema(coefficients: &[f64]) -> impl Iterator<Item = (f64, f64)> + '_ {
    std::iter::once(0.)
        .chain(roots(&derivative(coefficients)))
        .chain([1.])
        .map(|x| (x, value(coefficients, x)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shared_storage_coefficients_preserve_the_integrated_arrival() {
        let grid: Vec<_> = (0..=32).map(|i| i as f64 / 32.).collect();
        let wave =
            RiverWave::from_affine_releases(&grid, (0..32).map(|i| LinearForm::variable(i, 1.)))
                .unwrap()
                .routed(&RiverTransport::Distributed {
                    curves: vec![crate::DelayCurve::new(0., vec![0., 0.07], vec![1.]).unwrap()],
                })
                .unwrap();
        let [a, b] = [0., 1.];
        let mut columns: Vec<_> = (0..32).map(|i| (i % 7 + 1) as f64).collect();
        let mut transfers = Vec::new();
        let mean = wave.integral(a, b);
        let lifted = lift_rate(mean.clone(), columns.len(), &mut transfers);
        let (samples, _) = shared_storage_samples(
            &wave,
            &lifted,
            [a, b],
            Some(&[(0.5, 0.), (1., 0.)]),
            columns.len(),
            &mut transfers,
        );
        assert!(transfers.len() > 1, "exercise a prefix anchor too");
        for transfer in transfers {
            let TransferEquation::Linear { flow, .. } = transfer else {
                unreachable!();
            };
            columns.push(flow.value(&columns));
        }
        for (time, volume) in &samples {
            let exact = correction(&wave, &mean, a, *time).value(&columns);
            assert!((volume.value(&columns) - exact).abs() < 1e-8);
        }
        for pair in samples.windows(2) {
            let time = (pair[0].0 + 2. * pair[1].0) / 3.;
            let anchored = shared_correction(&wave, &lifted, [a, b], time, &samples);
            let exact = correction(&wave, &mean, a, time);
            assert!((anchored.value(&columns) - exact.value(&columns)).abs() < 1e-8);
        }

        let mut coefficients = vec![0.];
        shared_control_points(&wave, [a, b], &samples, |_, row| {
            coefficients.push(row.value(&columns));
        });
        coefficients.push(0.);
        for (piece, values) in wave
            .knots()
            .iter()
            .copied()
            .take_while(|t| *t < b)
            .chain([b])
            .collect::<Vec<_>>()
            .windows(2)
            .zip(coefficients.windows(3).step_by(2))
        {
            let middle = (piece[0] + piece[1]) / 2.;
            let integrated = correction(&wave, &mean, a, middle).value(&columns);
            let quadratic = 0.25 * (values[0] + 2. * values[1] + values[2]);
            assert!((quadratic - integrated).abs() < 1e-8);
        }
    }
}
