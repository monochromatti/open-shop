//! Marginal income from physical inflow with fixed discrete decisions.
use super::*;
use crate::{
    deadline::Deadline,
    numerics::accuracy::{HEAD, PHYSICAL},
    optimization::{dispatch::assemble, nlp::sqp::tangent::Tangent, start::StartingPoint},
};
use std::sync::OnceLock;

/// Local shadow prices on a fixed hydraulic grid. At a kink the adjoint is
/// one admissible price. Use `directions` to distinguish losses from gains.
pub struct InflowValues {
    stationarity_residual: f64,
    complementarity_residual: f64,
    tolerance: f64,
    tangent: Tangent,
    /// Whether no direction improves income, once it is known.
    stationary: OnceLock<bool>,
    columns: Vec<Vec<usize>>,
    seconds: Vec<f64>,
    linear: Vec<f64>,
    prices: Vec<Vec<f64>>,
}

impl InflowValues {
    /// L1 distance to first-order stationarity in scaled dispatch coordinates.
    pub fn stationarity_residual(&self) -> f64 {
        self.stationarity_residual
    }

    /// Sum of multiplier–slack products at the supplied dispatch, relative to the
    /// value of the largest machine's energy in one interval. A limit that is
    /// slightly exceeded has no slack.
    pub fn complementarity_residual(&self) -> f64 {
        self.complementarity_residual
    }

    /// Currency/m³ by reservoir and operating interval. Returns None when
    /// the dispatch fails either first-order test. These are local estimates.
    pub fn prices(&self) -> Option<&[Vec<f64>]> {
        (self.stationarity_residual <= self.tangent.allowed_residual()
            && self.complementarity_residual <= self.tolerance)
            .then_some(&self.prices)
    }
    /// Marginal loss for water removed and gain for water added, in currency/m³.
    /// Solves a linear program on the active constraints for each direction, and a
    /// few more where a loss and a gain have different slopes. The two can exist
    /// where no single price does.
    pub fn directions(&self, reservoir: usize, interval: usize) -> Result<(f64, f64), Error> {
        // Without a single price, the dispatch can still be a local optimum.
        let stationary = || self.tangent.is_stationary().unwrap_or(false);
        if self.prices().is_none() && !*self.stationary.get_or_init(stationary) {
            return Err(Error::Model("dispatch fails first-order checks".into()));
        }
        let &col = self
            .columns
            .get(reservoir)
            .and_then(|row| row.get(interval))
            .ok_or_else(|| Error::Input("unknown inflow index".into()))?;
        let price = |sign| {
            self.tangent
                .directional(col, sign)
                .map(|v| self.linear[reservoir] + v / self.seconds[interval])
        };
        Ok((price(-1.)?, price(1.)?))
    }
}

impl SchedulingProblem<'_> {
    /// Differentiate the supplied dispatch on its hydraulic mesh to compute
    /// local water prices. Terminal cut data and initial storage stay fixed.
    /// Returns an error if replay of the controls exceeds a limit or gives other
    /// states. A feasible schedule may still fail the first-order checks, see
    /// [InflowValues::prices].
    /// The time limit applies to preparation, not the native LP call.
    pub fn inflow_values(
        &self,
        schedule: &Schedule,
        options: &SolveOptions,
    ) -> Result<InflowValues, Error> {
        options.validate()?;
        self.objective_components(schedule)?;
        if schedule.transport_substeps == 0 {
            return Err(Error::Input("missing transport subdivisions".into()));
        }
        schedule.controls()?.validate(&self.problem)?;
        let deadline = Deadline::after(std::time::Instant::now(), options.time_limit);
        let p = self.problem.on_components_before(
            &schedule.time.component_grids(),
            schedule.transport_substeps,
            deadline,
        )?;
        if p.layout.schedule_time(&p.data.topology) != schedule.time {
            return Err(Error::Input("schedule mesh does not match case".into()));
        }
        let start = StartingPoint::from_schedule(&p, schedule)?;
        let points =
            p.operating_points
                .for_sensitivity(&p, schedule, options.tolerance, deadline)?;
        let mut columns = Vec::new();
        let mut dispatch = assemble(
            &p,
            &start.controls,
            Some(&start),
            &points,
            deadline,
            Some(&mut columns),
        )?;
        let (mut tangent, x) = Tangent::new(&mut dispatch.problem, options.tolerance)?;
        let physical =
            dispatch
                .variables
                .reconstruct(&p, &start.controls, &x, options.tolerance, deadline)?;
        if !physical.validation.feasible {
            return Err(Error::Model(
                "infeasible dispatch for inflow pricing".into(),
            ));
        }
        if !same_states(&p, schedule, &physical, options.tolerance) {
            return Err(Error::Input(
                "schedule storage or heads do not follow from its controls".into(),
            ));
        }

        let (dual, stationarity_residual, complementarity_residual) = tangent.adjoint()?;
        // The dispatch minimizes negative income.
        // Linear storage income is expressed via net flux, so its direct
        // inflow derivative must be added back to the balance multipliers.
        let linear = p.data.terminal.linear.clone();
        let seconds: Vec<_> = p
            .case()
            .grid
            .windows(2)
            .map(|t| 3600. * (t[1] - t[0]))
            .collect();
        let prices = columns
            .iter()
            .enumerate()
            .map(|(r, row)| {
                row.iter()
                    .enumerate()
                    .map(|(j, &col)| linear[r] + dual[col] / seconds[j])
                    .collect()
            })
            .collect();
        Ok(InflowValues {
            stationarity_residual,
            complementarity_residual,
            tolerance: options.tolerance,
            tangent,
            stationary: OnceLock::new(),
            columns,
            seconds,
            linear,
            prices,
        })
    }
}

/// Whether two schedules on the same steps have the same volumes and heads. Volumes
/// sum the flows, while heads solve equations.
fn same_states(p: &PreparedProblem<'_>, a: &Schedule, b: &Schedule, tolerance: f64) -> bool {
    let close = |a: &[f64], b: &[f64], error: f64| {
        a.len() == b.len() && a.iter().zip(b).all(|(a, b)| (a - b).abs() <= error)
    };
    let rows = |a: &[Vec<f64>], b: &[Vec<f64>], error: &dyn Fn(usize) -> f64| {
        let mut rows = a.iter().zip(b).enumerate();
        a.len() == b.len() && rows.all(|(i, (a, b))| close(a, b, error(i)))
    };
    let volume = |r: usize| {
        let range = p.case().system.reservoirs[r].storage;
        tolerance * (range.max - range.min).max(1.)
    };
    rows(&a.storage, &b.storage, &volume) && rows(&a.head, &b.head, &|_| HEAD * PHYSICAL)
}
