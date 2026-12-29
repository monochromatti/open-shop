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
//!
//! Rounding ignores what a decision earns. So improve the plan `x°` next. Let
//! `V(x)` be the income of the continuous master with states `x`. It is
//! concave. Allow every state a small move,
//!
//! ```text
//!   max V(x),    |x − x°| ≤ Δ,    Σ |x − x°| ≤ Δ n
//! ```
//!
//! and switch the states that use most of their room. All rows are linear, so
//! costs of starting scale with the move and are counted correctly. `n` limits
//! the number of switches. A whole switch moves `1/Δ` times the water of a
//! small move, so without a limit too many states switch. First let `n` whole
//! switches amount to the free move, `n = Σ |x − x°|`. After `m` switches
//! that changed income by `c`, with the slope `s = (V(x) − V(x°)) / Δ`, the
//! parabola through both gives the next limit
//!
//! ```text
//!   n ← min(m, n) s / (2 (s − c))
//! ```
//!
//! A repaired plan can switch more states than asked, `m > n`. A plan that
//! earns no more is dropped, and the limit then falls to `n / 2` or less. A
//! gain below the accuracy of the linear programs counts as none, so the
//! search ends: there are finitely many plans, and less than one switch is
//! soon left.

use super::{
    decisions::{Decisions, Outcome},
    linearized::Linearization,
    master::{Alternatives, Candidate, CommandColumns},
    program::Program,
};
use crate::{Controls, deadline::Deadline};
use oximo::prelude::VarId;

/// `Δ`, less than the half at which a state counts as switched.
const MOVE: f64 = 0.3;

/// A plan with its continuous solution, in the program that completed it.
pub(super) struct Completion {
    program: Program,
    laws: Option<Linearization>,
    states: Vec<Alternatives>,
    plan: Vec<f64>,
}

impl Completion {
    /// Complete a point of `program`. `laws` simulates the flows of the point
    /// and returns the laws near that trajectory. `abandon` is asked before
    /// each solve.
    ///
    /// The point obeys `program`, which only bounds the flow of a tunnel. If it
    /// counts on more water than the tunnel can carry, the simulation empties
    /// the lake below, and no plan may obey laws written there. The solution
    /// that obeys these laws has possible flows. If the plan nearest to the
    /// point breaks the laws, write them again near that solution.
    pub fn near(
        program: Program,
        mut point: Vec<f64>,
        columns: &CommandColumns,
        laws: impl Fn(&Controls) -> Option<Linearization>,
        deadline: Deadline,
        mut abandon: impl FnMut() -> bool,
    ) -> Option<Self> {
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
            if let Some(plan) = nearest_plan(&program, point, &states, last, deadline, &mut abandon)
            {
                return Some(Self {
                    program,
                    laws,
                    states,
                    plan,
                });
            }
            if last || abandon() {
                return None;
            }
            point = program.optimum(deadline)?.point;
            again = true;
        }
    }

    /// Fast first-plan candidate when rounding `point` succeeds with no
    /// propagation conflicts, avoiding the completion linear program before
    /// the first dispatch. Continuous columns stay at `point` without
    /// linearized tunnel or unit laws, so dispatch still verifies and adjusts
    /// flows while `Completion::near` runs afterward. Returns `None` on the
    /// first conflict.
    pub fn quick_candidate(
        program: &Program,
        point: &[f64],
        columns: &CommandColumns,
    ) -> Option<Candidate> {
        let states: Vec<_> = columns.alternatives().collect();
        let rounded = quick_round(program, point, &states)?;
        Some(columns.candidate(|v| rounded[v.index()]))
    }

    pub fn candidate(&self, columns: &CommandColumns) -> Candidate {
        let mut candidate = columns.candidate(|v| self.plan[v.index()]);
        if let (Some(laws), Some(controls)) = (&self.laws, &mut candidate.controls) {
            laws.set_openings(&self.plan, &mut controls.tunnel_opening);
        }
        candidate
    }

    /// Switch states that raise income until none does.
    pub fn improve(&mut self, deadline: Deadline, mut abandon: impl FnMut() -> bool) {
        let plan = std::mem::take(&mut self.plan);
        self.plan = better_plan(&self.program, plan, &self.states, deadline, &mut abandon);
    }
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
    abandon: &mut impl FnMut() -> bool,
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

/// Switch the states of a plan that raise income until none does.
fn better_plan(
    program: &Program,
    mut plan: Vec<f64>,
    states: &[Alternatives],
    deadline: Deadline,
    abandon: &mut impl FnMut() -> bool,
) -> Vec<f64> {
    let columns: Vec<_> = states.iter().flat_map(|g| &g.columns).copied().collect();
    let mut income = program.income(&plan);
    let mut limit = None;
    while !abandon() {
        let near = |limit| program.near(&columns, &plan, MOVE, limit, deadline);
        let moved = |x: &[f64]| -> f64 {
            let moves = columns
                .iter()
                .map(|v| (x[v.index()] - plan[v.index()]).abs());
            moves.sum()
        };
        let Some(asked) = limit.or_else(|| near(None).map(|free| moved(&free))) else {
            break;
        };
        let Some(small) = near(Some(asked)) else {
            break;
        };
        let gain = program.income(&small) - income;
        if gain <= program.accuracy() * income.abs() {
            break;
        }
        let slope = gain / MOVE;
        let mut target = plan.clone();
        for v in &columns {
            let j = v.index();
            target[j] += (small[j] - plan[j]) / MOVE;
        }
        let Some(next) = nearest_plan(program, target, states, true, deadline, abandon) else {
            break;
        };
        let change = program.income(&next) - income;
        let switches = moved(&next).round().min(asked) * slope / (2. * (slope - change).max(0.));
        if change > program.accuracy() * income.abs() {
            income += change;
            plan = next;
        }
        if switches < 1. || switches.is_nan() {
            break;
        }
        limit = Some(switches);
    }
    plan
}

#[cfg(test)]
mod tests {
    use super::{super::cuts::Cut, *};
    use oximo::prelude::*;

    /// Water for three of six intervals, and a cost of running in each. The
    /// plan starts in the three worst intervals.
    #[test]
    fn a_plan_moves_to_the_intervals_that_pay() {
        let price = [2., 9., 3., 8., 1., 7.];
        let model = Model::new("intervals");
        variable!(model, on[t in 0..6usize], Bin);
        variable!(model, 0. <= flow[t in 0..6usize] <= 1.);
        constraint!(model, limit[t in 0..6usize], flow[t] - on[t] <= 0.);
        constraint!(model, sum!(flow[t] for t in 0..6usize) <= 3.);
        objective!(
            model,
            Max,
            sum!(price[t] * flow[t] - 1.5 * on[t] for t in 0..6usize)
        );
        let program = Program::new(&model, &[], 1e-6).unwrap();
        let state = |t| Alternatives {
            columns: vec![VarId(t)],
        };
        let states: Vec<_> = (0..6).map(state).collect();
        let mut start = vec![0.; 12];
        for t in [0, 2, 4] {
            start[t] = 1.;
        }
        let first = nearest_plan(
            &program,
            start,
            &states,
            true,
            Deadline::default(),
            &mut || false,
        )
        .unwrap();
        assert!((program.income(&first) - (6. - 4.5)).abs() < 1e-3);
        let better = better_plan(&program, first, &states, Deadline::default(), &mut || false);
        let on: Vec<_> = better[..6].iter().map(|x| x.round()).collect();
        assert_eq!(on, [0., 1., 0., 1., 0., 1.]);
    }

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
            &mut || false,
        ) {
            let on: Vec<_> = plan.iter().map(|x| *x > 0.5).collect();
            let others = (0..3).map(|t| (VarId(t), if on[t as usize] { 1. } else { -1. }));
            program.exclude(Cut {
                terms: others.collect(),
                upper: on.iter().filter(|on| **on).count() as f64 - 1.,
            });
            assert!(plans.insert(on), "the same plan again");
        }
        assert_eq!(plans.len(), 7);
    }

    /// In each of four groups a fractional start of the first unit earns income
    /// and a whole one loses it. The three others must then run too, though a
    /// fraction of each satisfies the program.
    #[test]
    fn the_search_ends_when_repairs_switch_more_states_than_asked() {
        let model = Model::new("repairs");
        variable!(model, on[g in 0..4usize, i in 0..4usize], Bin);
        variable!(model, 0. <= flow[g in 0..4usize] <= 0.3);
        constraint!(model, work[g in 0..4usize], flow[g] - on[(g, 0)] <= 0.);
        constraint!(
            model,
            help[g in 0..4usize, i in 1..4usize],
            on[(g, i)] - 0.2 * on[(g, 0)] >= 0.
        );
        let price = [10., 9.5, 9., 8.5];
        objective!(
            model,
            Max,
            sum!(price[g] * flow[g] - 4. * on[(g, 0)] for g in 0..4usize)
        );
        let program = Program::new(&model, &[], 1e-6).unwrap();
        let state = |i| Alternatives {
            columns: vec![VarId(i)],
        };
        let states: Vec<_> = (0..16).map(state).collect();
        let mut asked = 0;
        let mut abandon = || {
            asked += 1;
            asked > 10_000
        };
        let plan = better_plan(
            &program,
            vec![0.; 20],
            &states,
            Deadline::default(),
            &mut abandon,
        );
        assert_eq!(plan, [0.; 20]);
        assert!(asked < 1000, "{asked}");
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
        excluded.exclude(Cut {
            terms: vec![(VarId(0), 1.0), (VarId(1), -1.0)],
            upper: 0.0,
        });
        assert!(quick_round(&excluded, &[0.9, 0.6], &states).is_none());
    }
}
