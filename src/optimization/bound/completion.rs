//! A complete plan near a fractional solution of the master.
//!
//! Rounding every decision independently breaks the water balance, minimum
//! run times or the energy account. Instead, repeat
//!
//! ```text
//!   fix     the decisions in turn, those closest to a whole value first;
//!           after each, shrink the ranges of all columns to what it leaves
//!   solve   the continuous master again for flows and storage
//! ```
//!
//! The master allows a range of tunnel flows at given levels and overstates
//! power at partial load. The plan must not count on either, so first add the
//! laws of the tunnels and units near a simulation of the plan next to the
//! starting point (linearized.rs).
//!
//! A decision without room for its nearest value takes the other one. The
//! ranges follow from one row at a time, so the rows together can still be
//! inconsistent. Then fix half as many and let the master adapt the others.

use super::{
    dual::Program,
    linearized::Linearization,
    master::{Candidate, CommandColumns},
};
use oximo::prelude::VarId;

/// The columns of one decision with their nearest whole values.
struct Decision {
    values: Vec<(VarId, f64)>,
    distance: f64,
}

/// Complete a point of `program`. `laws` simulates the plan nearest to the
/// point and returns the laws near its trajectory. `abandon` is asked before
/// each solve.
pub(super) fn complete<'p>(
    mut program: Program,
    mut point: Vec<f64>,
    columns: &CommandColumns,
    laws: impl FnOnce(&Candidate) -> Option<Linearization<'p>>,
    mut abandon: impl FnMut() -> bool,
) -> Option<Candidate> {
    let nearest = columns.candidate(|v| point[v.index()]);
    let laws = laws(&nearest);
    if let Some(laws) = &laws {
        program.impose(&laws.columns, &laws.rows);
        // The added columns are changes from the trajectory.
        point.resize(point.len() + laws.columns.len(), 0.);
    }
    loop {
        let x = |v: VarId| point[v.index()];
        let mut open: Vec<Decision> = columns
            .alternatives()
            .filter(|group| group.columns.iter().any(|&v| !program.fixed(v)))
            .map(|group| {
                let (values, distance) = group.nearest(x);
                Decision { values, distance }
            })
            .collect();
        if open.is_empty() {
            let mut candidate = columns.candidate(x);
            if let Some(laws) = &laws {
                laws.set_openings(&point, &mut candidate.controls.tunnel_opening);
            }
            return Some(candidate);
        }
        open.sort_by(|a, b| a.distance.total_cmp(&b.distance));
        let mut count = open.len();
        point = loop {
            if abandon() {
                return None;
            }
            let before = program.ranges();
            let consistent = open[..count].iter().all(|d| fix(&mut program, &d.values));
            if let Some(next) = consistent.then(|| program.point()).flatten() {
                break next;
            }
            if count == 1 {
                return None;
            }
            program.restore(before);
            count /= 2;
        };
    }
}

/// Fix one decision at its nearest values, or a single state at the other.
fn fix(program: &mut Program, values: &[(VarId, f64)]) -> bool {
    program.fix(values)
        || matches!(*values, [(state, value)] if program.fix(&[(state, 1. - value)]))
}
