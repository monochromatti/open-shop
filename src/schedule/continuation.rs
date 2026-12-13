//! Initial water balances for dispersed transport and fixed incoming unit states.
use crate::{PreparedProblem, Schedule, SolveOptions, deadline::Deadline};
#[cfg(test)]
use std::time::Instant;

impl PreparedProblem<'_> {
    fn single_reservoir(&self, source: usize) -> Option<usize> {
        let component = self.layout.component(source);
        let mut lakes = (0..self.case().system.reservoirs.len())
            .filter(|&r| self.layout.component(r) == component);
        let lake = lakes.next()?;
        lakes.next().is_none().then_some(lake)
    }

    fn isolated_forebay(&self, g: usize) -> bool {
        let topology = &self.data.topology;
        let source = topology.unit_nodes[g].0;
        let system = &self.case().system;
        source < system.reservoirs.len()
            && topology.incidence[source].len() == 1
            && topology.tunnel_incidence[source].is_empty()
            && system.units[g].mode == crate::UnitMode::Generate
    }

    /// Estimate a withdrawal trajectory for one reservoir, ignoring other
    /// unmeasured fluxes. If continuing the measured rate would cross a storage
    /// bound, move linearly toward mean inflow. Midpoint sampling preserves
    /// the ramp integral on unequal operating intervals.
    fn withdrawal_guess(&self, source: usize, q: f64, flow: &mut [f64]) {
        flow.fill(q);
        let case = self.case();
        let Some(r) = self.single_reservoir(source) else {
            return;
        };
        let lake = &case.system.reservoirs[r];
        let duration = case.grid[flow.len()] - case.grid[0];
        let mean = case
            .grid
            .windows(2)
            .enumerate()
            .map(|(t, w)| case.inflow(r, t) * (w[1] - w[0]))
            .sum::<f64>()
            / duration;
        if !lake
            .storage
            .contains(lake.initial_storage + 3600. * duration * (mean - q))
        {
            for (v, w) in flow.iter_mut().zip(case.grid.windows(2)) {
                let fraction = ((w[0] - case.grid[0]) + 0.5 * (w[1] - w[0])) / duration;
                *v += fraction * (mean - q);
            }
        }
    }

    /// Extrapolate measured discharges across a dispersed river network.
    /// Reconstruction and independent refinement must verify the entire plan.
    pub(super) fn continue_releases(
        &self,
        options: &SolveOptions,
        deadline: Deadline,
    ) -> Option<Schedule> {
        let case = self.case();
        let system = &case.system;
        let topology = &self.data.topology;
        if !self.routing.has_dispersion || !system.units.iter().any(|u| u.operation.initial_on) {
            return None;
        }
        let nt = case.prices.len();
        let mut unit_flow = vec![vec![0.; nt]; system.units.len()];
        let mut forebays = Vec::new();
        let mut columns = vec![0.; self.routing.primary_columns];
        for (g, unit) in system.units.iter().enumerate() {
            if !unit.operation.initial_on {
                continue;
            }
            let source = topology.unit_nodes[g].0;
            let q = if let Some(q) = unit.operation.initial_flow {
                q
            } else if let Some(e) = topology.unit_outfalls[g] {
                // Only a single direct outfall identifies the machine rate.
                let rate = self.routing.releases[e].rates.first()?;
                let (&col, &weight) = rate.coefficients.first_key_value()?;
                if rate.coefficients.len() != 1 || col != self.routing.columns.units[g].start {
                    return None;
                }
                let river = &system.rivers[e];
                if river.history_grid.last() != case.grid.first() {
                    return None;
                }
                (river.history_release.last()? - rate.constant) / weight
            } else if self.isolated_forebay(g) {
                forebays.push((g, source));
                continue;
            } else {
                return None;
            };
            self.withdrawal_guess(source, q, &mut unit_flow[g]);
            for (v, &t) in columns[self.routing.columns.units[g].clone()]
                .iter_mut()
                .zip(&self.layout.unit_flow(g).interval)
            {
                *v = unit_flow[g][t];
            }
        }
        // Match each isolated forebay's held discharge to the actual routed
        // volume, including water emitted before the horizon.
        self.routing.complete_columns(&mut columns);
        for (g, r) in forebays {
            let mesh = self.layout.node(r);
            let rates: Vec<_> = self.routing.reservoir_net[r]
                .iter()
                .map(|rate| rate.value(&columns))
                .collect();
            unit_flow[g] = mesh.mean_row(&rates, 0.).ok()?;
            for (t, q) in unit_flow[g].iter_mut().enumerate() {
                *q += case.inflow(r, t);
            }
        }
        let controls = crate::Controls {
            head_guess: None,
            reserve_capacity: None,
            commitment: system
                .units
                .iter()
                .map(|u| vec![u.operation.initial_on; nt])
                .collect(),
            unit_flow,
            river_opening: self
                .data
                .operating
                .river_gate
                .iter()
                .map(|row| row.iter().map(|b| b.min).collect())
                .collect(),
            tunnel_opening: self
                .data
                .operating
                .tunnels
                .iter()
                .map(|row| row.iter().map(|v| v.positions[0].opening).collect())
                .collect(),
        };
        let schedule = self.reconstruct_before(&controls, deadline).ok()?;
        if !schedule.validation.feasible {
            return None;
        }
        self.resolve_controls(schedule, &controls, &options.time_accuracy, deadline)
            .ok()
            .filter(|s| {
                s.validation.feasible && s.time_error.as_ref().is_some_and(|e| e.converged())
            })
    }

    /// Search a smooth drawdown direction. A unit mean increment has
    /// cumulative volume 3600 * elapsed² / duration at operating boundaries.
    pub(super) fn drawdown(
        &self,
        base: &Schedule,
        options: &SolveOptions,
        deadline: Deadline,
    ) -> Option<Schedule> {
        let p = self
            .on_time_before(&base.time, base.transport_substeps, deadline)
            .ok()?;
        let case = self.case();
        let topo = &self.data.topology;
        let nt = case.prices.len();
        let duration = case.grid[nt] - case.grid[0];
        let shape: Vec<_> = case
            .grid
            .windows(2)
            .map(|w| ((w[0] - case.grid[0]) + (w[1] - case.grid[0])) / duration)
            .collect();
        let from = base.controls().ok()?;
        let mut changes = Vec::new();
        let mut forebays = Vec::new();
        for (g, unit) in case.system.units.iter().enumerate() {
            if unit.mode != crate::UnitMode::Generate || !from.commitment[g].iter().all(|&on| on) {
                continue;
            }
            let source = topo.unit_nodes[g].0;
            if topo.unit_outfalls[g].is_none() {
                if self.isolated_forebay(g) {
                    forebays.push((g, source));
                }
                continue;
            }
            let Some(r) = self.single_reservoir(source) else {
                continue;
            };
            let mut mean = (base.storage[r].last()?
                - p.data.operating.reservoirs[r].storage[nt].min)
                / (3600. * duration);
            for (t, &s) in shape.iter().enumerate() {
                mean = mean.min((p.data.operating.units[g][t].flow.max - from.unit_flow[g][t]) / s);
            }
            if mean > 0. {
                changes.push((g, mean));
            }
        }
        if changes.is_empty() {
            return None;
        }

        let mut controls = from.clone();
        let mut step = 1.;
        let original = p.routing.physical_columns(base);
        'trial: while step >= 1e-3 {
            deadline.check().ok()?;
            let mut columns = original[..p.routing.primary_columns].to_vec();
            for &(g, mean) in &changes {
                for (t, &s) in shape.iter().enumerate() {
                    controls.unit_flow[g][t] = from.unit_flow[g][t] + s * mean * step;
                }
                for (q, &t) in columns[p.routing.columns.units[g].clone()]
                    .iter_mut()
                    .zip(&p.layout.unit_flow(g).interval)
                {
                    *q = controls.unit_flow[g][t];
                }
            }
            // Eliminate the forebay balance in operating coordinates. Match
            // integrated arrival changes, leaving the original net storage
            // change intact for fixed lateral flows.
            p.routing.complete_columns(&mut columns);
            for &(g, r) in &forebays {
                let rates: Vec<_> = p.routing.reservoir_net[r]
                    .iter()
                    .map(|rate| rate.value(&columns) - rate.value(&original))
                    .collect();
                let delta = p.layout.node(r).mean_row(&rates, 0.).ok()?;
                // Limit the change in the added discharge to one forebay
                // volume per interval before investing in finer integration.
                let mut prior = 0.;
                for (t, d) in delta.into_iter().enumerate() {
                    let bounds = p.data.operating.reservoirs[r].interval_storage[t];
                    let seconds = 3600. * (case.grid[t + 1] - case.grid[t]);
                    if (d - prior).abs() * seconds > bounds.max - bounds.min {
                        step *= 0.5;
                        continue 'trial;
                    }
                    prior = d;
                    controls.unit_flow[g][t] = from.unit_flow[g][t] + d;
                }
            }
            // Reject a physical excursion before spending the trial budget
            // refining a fixed, inadmissible control trajectory.
            if let Ok(s) = p.reconstruct_before(&controls, deadline)
                && s.validation.feasible
                && s.objective > base.objective
                && let Ok(s) = p.integrate_controls(
                    s,
                    &controls,
                    &options.time_accuracy,
                    deadline,
                    super::refinement::ReplayMode::UntilViolation,
                )
                && s.validation.feasible
                && s.objective > base.objective
                && s.time_error.as_ref().is_some_and(|e| e.converged())
            {
                return Some(s);
            }
            step *= 0.5;
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{DelayCurve, RiverTransport, ScheduleCase};

    fn dispersed_cascade() -> ScheduleCase {
        let mut case: ScheduleCase =
            serde_json::from_str(include_str!("../../examples/data/cascade.json")).unwrap();
        for river in &mut case.system.rivers {
            let RiverTransport::Fixed { delay } = river.transport else {
                unreachable!()
            };
            river.transport = RiverTransport::Distributed {
                curves: vec![DelayCurve::new(0., vec![0., 2. * delay], vec![1.]).unwrap()],
            };
        }
        case
    }

    #[test]
    fn dispersed_fortnight_respects_storage_and_finer_transport_replay() {
        let mut case = dispersed_cascade();
        case.grid = (0..=336).map(f64::from).collect();
        case.prices = vec![60.; 336];
        case.inflows.insert("Upper A".into(), vec![9.; 336]);
        case.inflows.insert("Upper B".into(), vec![6.; 336]);
        // Holding the old 5 m³/s outflow would add 1,209,600 m³ to B,
        // exceeding its remaining capacity of 1,000,000 m³.
        let problem = PreparedProblem::new(&case).unwrap();
        let options = SolveOptions::default();
        let schedule = problem
            .continue_releases(&options, Deadline::default())
            .unwrap();
        let (fine, error) = problem
            .validate_replay(&schedule, &options.time_accuracy)
            .unwrap();
        assert!(fine.validation.feasible && error.converged());
        let terminal = *fine.storage[1].last().unwrap();
        assert!((terminal - 3_604_800.).abs() < 1e-3);

        let improved = problem
            .drawdown(&schedule, &options, Deadline::default())
            .unwrap();
        let (fine, error) = problem
            .validate_replay(&improved, &options.time_accuracy)
            .unwrap();
        assert!(fine.validation.feasible && error.converged());
        assert!(fine.objective > schedule.objective);
        assert_eq!(
            schedule.controls().unwrap().commitment,
            improved.controls().unwrap().commitment
        );
        assert!(
            problem
                .drawdown(&schedule, &options, Deadline::after(Instant::now(), 0.))
                .is_none()
        );
    }

    #[test]
    fn steady_outfall_history_balances_the_forebay_and_respects_commitment() {
        let mut case = dispersed_cascade();
        let options = SolveOptions::default();
        let problem = PreparedProblem::new(&case).unwrap();
        let schedule = problem
            .continue_releases(&options, Deadline::default())
            .unwrap();
        assert!(schedule.validation.feasible);
        assert!(schedule.time_error.unwrap().converged());
        for (flow, expected) in schedule.unit_flow.iter().zip([10., 5., 15.]) {
            assert!(flow.iter().all(|q| (q - expected).abs() < 1e-8));
        }
        case.commitment
            .insert("A".into(), vec![false; case.prices.len()]);
        let problem = PreparedProblem::new(&case).unwrap();
        assert!(
            problem
                .continue_releases(&options, Deadline::default())
                .is_none()
        );
    }
}
