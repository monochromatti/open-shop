//! Marginal income from physical inflow with fixed discrete decisions.
use super::*;
use crate::{
    deadline::Deadline,
    optimization::{dispatch::assemble, nlp::sqp::tangent::Tangent, start::StartingPoint},
};

/// Local shadow prices on a fixed hydraulic grid. At a kink the adjoint is
/// one admissible price. Use `directions` to distinguish losses from gains.
pub struct InflowValues {
    stationarity_residual: f64,
    complementarity_residual: f64,
    tolerance: f64,
    tangent: Tangent,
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

    /// Sum of absolute multiplier–slack products at the supplied dispatch,
    /// relative to the value of the largest machine's energy in one interval.
    pub fn complementarity_residual(&self) -> f64 {
        self.complementarity_residual
    }

    /// Currency/m³ by reservoir and operating interval. Returns None when
    /// the dispatch fails either first-order test. These are local estimates.
    pub fn prices(&self) -> Option<&[Vec<f64>]> {
        (self.stationarity_residual <= self.tolerance
            && self.complementarity_residual <= self.tolerance)
            .then_some(&self.prices)
    }
    /// Marginal loss for water removed and gain for water added, in currency/m³.
    /// Solves two directional linear programs on the same active constraints.
    pub fn directions(&self, reservoir: usize, interval: usize) -> Result<(f64, f64), Error> {
        if self.prices().is_none() {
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
    /// Returns an error for an infeasible linearization. A feasible schedule
    /// may still fail the first-order checks, see [InflowValues::prices].
    /// The time limit applies to preparation, not the native LP call.
    pub fn inflow_values(
        &self,
        schedule: &Schedule,
        options: &SolveOptions,
    ) -> Result<InflowValues, Error> {
        self.problem.require_optimizable_tunnels()?;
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
        let mut columns = Vec::new();
        let mut dispatch = assemble(
            &p,
            &start.controls,
            Some(&start),
            &p.operating_points.for_sensitivity(&p, schedule),
            deadline,
            Some(&mut columns),
        )?;
        let (tangent, x) = Tangent::new(&mut dispatch.problem, options.tolerance)?;
        let physical =
            dispatch
                .variables
                .reconstruct(&p, &start.controls, &x, options.tolerance, deadline)?;
        if !physical.validation.feasible {
            return Err(Error::Model(
                "infeasible dispatch for inflow pricing".into(),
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
            columns,
            seconds,
            linear,
            prices,
        })
    }
}
