//! A complete plan near a fractional solution of the master.
//!
//! Rounding every decision independently breaks the water balance, minimum
//! run times or the energy account. Instead, repeat
//!
//! ```text
//!   decide  every state in turn, shrinking the ranges of all columns to
//!           what each decision leaves
//!   solve   the continuous master for flows and storage
//! ```
//!
//! until the master agrees with the decisions. Contradictions teach new rows
//! (decisions.rs). The next starting point obeys these rows and is the nearest
//! to the rejected plan, which so changes only where it has to. This is the
//! feasibility pump of Fischetti, Glover and Lodi, "The feasibility pump"
//! (2005). It can return to a rejected plan, but learned rows exclude that, so
//! this ends with a plan if there is one.
//!
//! States closest to a whole value are decided first, since the master is
//! surest of them. States that took part in a contradiction come before all
//! others, the latest first, while there is still room to choose around them.
//!
//! The master allows a range of tunnel flows at given levels and overstates
//! power at partial load. The plan must not count on either, so first add the
//! laws of the tunnels and units near a simulation of the starting point
//! (linearized.rs).

use super::{
    decisions::Decisions,
    dual::Program,
    linearized::Linearization,
    master::{Candidate, CommandColumns},
};
use crate::Controls;
use oximo::prelude::VarId;
use std::cmp::Reverse;

/// Complete a point of `program`. `laws` simulates its flows and returns the
/// laws near that trajectory. `abandon` is asked before each solve.
pub(super) fn complete<'p>(
    mut program: Program,
    mut point: Vec<f64>,
    columns: &CommandColumns,
    laws: impl FnOnce(&Controls) -> Option<Linearization<'p>>,
    mut abandon: impl FnMut() -> bool,
) -> Option<Candidate> {
    let laws = laws(&columns.unrounded(|v| point[v.index()]));
    if let Some(laws) = &laws {
        program.impose(&laws.columns, &laws.rows);
        // The added columns are changes from the trajectory.
        point.resize(point.len() + laws.columns.len(), 0.);
    }
    let mut decisions = Decisions::new(program);
    loop {
        let x = |v: VarId| point[v.index()];
        let mut nearest: Vec<_> = columns.alternatives().map(|g| g.nearest(x)).collect();
        nearest.sort_by(|(_, a), (_, b)| a.total_cmp(b));
        let states: Vec<_> = nearest.into_iter().flat_map(|(values, _)| values).collect();
        // `states` breaks ties. Learning withdraws decisions and moves others
        // to the front, so look at all of them each time.
        let open = |decisions: &Decisions| {
            let open = states
                .iter()
                .filter(|(state, _)| !decisions.program.fixed(*state));
            open.min_by_key(|(state, _)| Reverse(decisions.blamed[state.index()]))
                .copied()
        };
        while let Some((state, value)) = open(&decisions) {
            if abandon() || !decisions.decide(state, value) {
                return None;
            }
        }
        if abandon() {
            return None;
        }
        match decisions.program.point() {
            Ok(point) => {
                let mut candidate = columns.candidate(|v| point[v.index()]);
                if let Some(laws) = &laws {
                    laws.set_openings(&point, &mut candidate.controls.tunnel_opening);
                }
                return Some(candidate);
            }
            Err(contradiction) => {
                let decided =
                    |&(state, _): &(VarId, f64)| (state, decisions.program.lb[state.index()]);
                let rejected: Vec<_> = states.iter().map(decided).collect();
                if abandon() || !decisions.reject(contradiction) {
                    return None;
                }
                point = decisions.program.nearest(&rejected)?;
            }
        }
    }
}
