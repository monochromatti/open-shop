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
//! this ends with a plan if there is one, unless time runs out or a linear
//! program cannot be solved.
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
    decisions::{Decisions, Outcome},
    dispatcher::Laws,
    master::{Alternatives, Candidate, CommandColumns},
    program::Program,
};
use crate::deadline::Deadline;
use oximo::prelude::VarId;

/// Complete a point of `program`. `laws` simulates the flows of the point
/// and returns the laws near that trajectory. `abandon` is asked before
/// each solve.
///
/// The point obeys `program`, which only bounds the flow of a tunnel. If it
/// counts on more water than the tunnel can carry, the simulation empties
/// the lake below, and no plan may obey laws written there. The solution
/// that obeys these laws has possible flows. If the plan nearest to the
/// point breaks the laws, write them again near that solution.
pub(super) fn nearest(
    program: &Program,
    mut point: Vec<f64>,
    columns: &CommandColumns,
    laws: &Laws<'_>,
    deadline: Deadline,
    abandon: impl Fn() -> bool,
) -> Option<Candidate> {
    let states: Vec<_> = columns.alternatives().collect();
    let size = point.len();
    let mut again = false;
    loop {
        let laws = laws(&columns.unrounded(|v| point[v.index()]));
        let mut program = program.clone();
        if let Some(laws) = &laws {
            program.impose(&laws.columns, &laws.rows);
            // The added columns are changes from the trajectory.
            point.resize(size, 0.);
            point.resize(size + laws.columns.len(), 0.);
        }
        let last = again || laws.is_none();
        if let Some(plan) = nearest_plan(&program, point, &states, last, deadline, &abandon) {
            let mut candidate = columns.candidate(|v| plan[v.index()]);
            if let (Some(laws), Some(controls)) = (&laws, &mut candidate.controls) {
                laws.set_openings(&plan, &mut controls.tunnel_opening);
            }
            return Some(candidate);
        }
        if last || abandon() {
            return None;
        }
        point = program.optimum(deadline)?.point;
        again = true;
    }
}

/// Round `point` by propagation alone, or return `None` at the first
/// contradiction. The flows stay those of the point, which dispatch adjusts.
pub(super) fn rounded(
    program: &Program,
    point: &[f64],
    columns: &CommandColumns,
) -> Option<Candidate> {
    let states: Vec<_> = columns.alternatives().collect();
    let rounded = quick_round(program, point, &states)?;
    Some(columns.candidate(|v| rounded[v.index()]))
}

/// Desired whole values of `states` near `point`, ordered from nearest to
/// farthest.
fn wanted_order(point: &[f64], states: &[Alternatives]) -> Vec<(VarId, f64)> {
    let x = |v: VarId| point[v.index()];
    let mut nearest: Vec<_> = states.iter().map(|g| g.nearest(x)).collect();
    nearest.sort_by(|(_, a), (_, b)| a.total_cmp(b));
    nearest.into_iter().flat_map(|(values, _)| values).collect()
}

/// Round `states` near `point` via propagation only, returning `None` on the
/// first conflict.
fn quick_round(program: &Program, point: &[f64], states: &[Alternatives]) -> Option<Vec<f64>> {
    let wanted = wanted_order(point, states);
    Decisions::round_without_conflict(program.clone(), point, &wanted)
}

/// The solution of `program` for a plan near `point`. Unless `restart`, give up at
/// the first complete plan without a solution.
fn nearest_plan(
    program: &Program,
    mut point: Vec<f64>,
    states: &[Alternatives],
    restart: bool,
    deadline: Deadline,
    abandon: impl Fn() -> bool,
) -> Option<Vec<f64>> {
    let mut decisions = Decisions::new(program.clone());
    loop {
        let wanted = wanted_order(&point, states);
        while let Some((state, value)) = decisions.next(&wanted) {
            if abandon() || !decisions.decide(state, value) {
                return None;
            }
        }
        if abandon() {
            return None;
        }
        match decisions.solve(&wanted, deadline)? {
            Outcome::Plan(point) => return Some(point),
            Outcome::Restart(nearest) if restart => point = nearest,
            Outcome::Restart(_) => return None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{
        super::cuts::{Exclusion, Inequality},
        *,
    };
    use oximo::prelude::*;

    /// Water for two of three intervals allows seven of the eight plans.
    #[test]
    fn excluding_each_plan_found_gives_every_plan_once() {
        let model = Model::new("others");
        variable!(model, on[t in 0..3usize], Bin);
        constraint!(model, sum!(on[t] for t in 0..3usize) <= 2.);
        objective!(model, Max, sum!(on[t] for t in 0..3usize));
        let mut program = Program::new(&model, &[], 1e-6).unwrap();
        let state = |t| Alternatives {
            columns: vec![VarId(t)],
        };
        let states: Vec<_> = (0..3).map(state).collect();
        let point = vec![0.9, 0.6, 0.2];
        let mut plans = std::collections::BTreeSet::new();
        while let Some(plan) = nearest_plan(
            &program,
            point.clone(),
            &states,
            true,
            Deadline::default(),
            || false,
        ) {
            let on: Vec<_> = plan.iter().map(|x| *x > 0.5).collect();
            let others = (0..3).map(|t| (VarId(t), if on[t as usize] { 1. } else { -1. }));
            program.exclude(Exclusion(Inequality {
                terms: others.collect(),
                upper: on.iter().filter(|on| **on).count() as f64 - 1.,
            }));
            assert!(plans.insert(on), "the same plan again");
        }
        assert_eq!(plans.len(), 7);
    }

    #[test]
    fn quick_round_uses_propagated_values_and_bails_on_conflicts_or_exclusions() {
        let model = Model::new("quick");
        variable!(model, a, Bin);
        variable!(model, b, Bin);
        // Choosing a = 1 forces b = 0.
        constraint!(model, a + b <= 1.);
        objective!(model, Max, a + b);
        let program = Program::new(&model, &[], 1e-6).unwrap();
        let states = [
            Alternatives {
                columns: vec![VarId(0)],
            },
            Alternatives {
                columns: vec![VarId(1)],
            },
        ];

        // Nearest values are a = 1 (distance 0.1) then b = 1 (distance 0.4).
        // Deciding a = 1 propagates b = 0 without conflict, overriding b's
        // nearest value.
        let rounded = quick_round(&program, &[0.9, 0.6], &states).unwrap();
        assert_eq!(rounded, [1.0, 0.0]);

        // Excluding (a = 1, b = 0) via `a - b <= 0` makes deciding a = 1 force
        // both b >= 1 and b <= 0, causing a conflict so quick_round returns None.
        let mut excluded = program.clone();
        excluded.exclude(Exclusion(Inequality {
            terms: vec![(VarId(0), 1.0), (VarId(1), -1.0)],
            upper: 0.0,
        }));
        assert!(quick_round(&excluded, &[0.9, 0.6], &states).is_none());
    }
}
