//! Lower limits that running units help to meet.
//!
//! A river below a power plant often needs a least flow. While the plant runs,
//! its discharge covers it. While the plant stands still, the water must pass
//! the turbines unused. A linear program avoids that loss by running the unit
//! for a fraction of every hour. Write the limit, with nonnegative parts, as
//!
//! ```text
//!   Σ_g a_g x_g + Σ_j b_j z_j ≥ r,     0 ≤ x_g ≤ U_g on_g,   r > 0
//! ```
//!
//! where `x_g` is the discharge or power of a unit and `z_j` everything else.
//! A running unit with `a_g U_g ≥ r` leaves nothing to ask of the others. If no
//! such unit runs, `a_g x_g ≤ a_g U_g on_g` holds for the rest. In both cases
//!
//! ```text
//!   Σ_g min(a_g U_g, r) on_g + Σ_j b_j z_j ≥ r.
//! ```
//!
//! For one unit and a bypass `z` this is `z ≥ r (1 − on)`.

use crate::{PreparedProblem, numerics::accuracy::PHYSICAL, optimization::master::Master};
use oximo::{expr::extract_linear, prelude::*};
use std::{collections::HashMap, ops::Range};

impl Master<'_> {
    /// Add the row above for each of the model's `rows` that is such a limit.
    /// `upper` holds the greatest scaled discharge and power of every unit.
    pub(super) fn cover_minimums(
        &self,
        problem: &PreparedProblem<'_>,
        model: &Model,
        rows: Range<usize>,
        upper: &[(usize, f64)],
    ) {
        let upper: HashMap<usize, f64> = upper.iter().copied().collect();
        let mut units = HashMap::new();
        for output in [&self.flow, &self.power] {
            for ((g, t), v) in output.keys() {
                let column = v.var_id().unwrap().index();
                let on = self.on[[g, problem.mesh.interval[t]]];
                units.insert(column, (on, upper[&column]));
            }
        }
        let least: Vec<f64> = model.resolved_variables().iter().map(|v| v.lb).collect();
        let mut limits = Vec::new();
        {
            let arena = model.arena();
            for row in &model.constraints().algebraic()[rows] {
                let Some(sum) = extract_linear(&arena, row.lhs) else {
                    continue;
                };
                let sides = [(1., row.lower), (-1., -row.upper)];
                for (sign, side) in sides.into_iter().filter(|s| s.1.is_finite()) {
                    let terms = sum.coeffs.iter().map(|&(v, a)| (v, sign * a));
                    limits.push((terms.collect::<Vec<_>>(), side - sign * sum.constant));
                }
            }
        }
        for (terms, side) in limits {
            // Parts that lower the sum are left out at their least effect, and
            // the others count from their least value.
            let shift: f64 = terms.iter().map(|&(v, a)| a * least[v.index()]).sum();
            let need = side - shift;
            if !need.is_finite() || need <= PHYSICAL {
                continue;
            }
            let mut stronger = false;
            let mut sum = self.zero;
            for (v, a) in terms.into_iter().filter(|t| t.1 > 0.) {
                let x = model.variable_handle(v);
                sum = match units.get(&v.index()) {
                    Some(&(on, most)) if a * most > need => {
                        stronger = true;
                        sum + on
                    }
                    Some(&(on, most)) => sum + on * (a * most / need),
                    None => sum + (x - least[v.index()]) * (a / need),
                };
            }
            if stronger {
                constraint!(model, sum >= 1.);
            }
        }
    }
}
