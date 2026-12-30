//! Upper bound from days that are searched on their own.
//!
//! One search tree over a week divides too few ranges to come close to the
//! physics. A tree over a day can. Row prices `y` of the linear program split
//! the week into days without dropping a row. Every row `i` belongs to the
//! window `k` in which it ends. A column that rows of several windows contain
//! has a copy in each, and its income `c_j` is shared between the copies:
//!
//! ```text
//!   d_j  = c_j − Σ_i y_i a_ij                         (reduced income)
//!   c_jk = Σ_{i in k} y_i a_ij + (d_j if j ends in k)      Σ_k c_jk = c_j
//!
//!   income(x) = Σ_k c_k x ≤ Σ_k U_k,   U_k = max { c_k x : rows and laws of k }
//! ```
//!
//! The water left at the end of one day is thus sold to the next at the price
//! of its balance row. This holds for any prices. The rows and ranges alone give
//!
//! ```text
//!   U_k ≤ B_k = Σ_{i in k} sup y_i b_i + Σ_{j in k} sup d_j x_j,
//! ```
//!
//! and `Σ_k B_k` is the bound of the linear program at the same prices
//! (dual.rs). Each search therefore maximizes `c_k x − B_k ≤ 0`, and whatever it
//! proves by the time limit lowers the bound of the whole horizon.
//!
//! What remains is the error of the laws inside the days, which more time
//! reduces, and that of the prices, which it does not: copies of a volume
//! may differ between days.

use super::{
    cuts::EnergyRows, dispatcher::Dispatcher, master::CommandColumns, program::Program,
    ranges::Row, search::search,
};
use crate::{deadline::Deadline, optimization::master::Master};
use oximo::{core::Domain, prelude::*};
use std::{
    ops::Range,
    sync::atomic::{AtomicUsize, Ordering},
    time::Instant,
};

/// First and last hydraulic vertex that a row or column concerns.
pub(super) type Span = (usize, usize);

const HOURS: f64 = 24.;

/// Ends of windows of about a day, as hydraulic vertices. They fall between
/// operating intervals (`vertices`), whose decisions stay whole.
pub(super) fn window_ends(vertices: &[usize], hours: &[f64]) -> Vec<usize> {
    let mut ends = vec![];
    let mut length = 0.;
    for interval in vertices.windows(2) {
        length += hours[interval[0]..interval[1]].iter().sum::<f64>();
        if length >= HOURS - 1e-6 {
            ends.push(interval[1]);
            length = 0.;
        }
    }
    // A short rest joins the last window.
    if length > 0. {
        if length < HOURS / 2. {
            ends.pop();
        }
        ends.push(vertices[vertices.len() - 1]);
    }
    ends
}

fn hull(spans: impl Iterator<Item = Span>) -> Option<Span> {
    spans.reduce(|a, b| (a.0.min(b.0), a.1.max(b.1)))
}

/// Times of all columns, from those that are known. Any other column gets the
/// shortest time among the rows that contain it. The times only affect how
/// close the bound is.
fn column_spans(rows: &[Row], mut known: Vec<Option<Span>>) -> Vec<Span> {
    loop {
        let mut found: Vec<Option<Span>> = vec![None; known.len()];
        for row in rows {
            let Some(span) = hull(row.terms.iter().filter_map(|t| known[t.0])) else {
                continue;
            };
            for &(j, _) in row.terms.iter().filter(|t| known[t.0].is_none()) {
                if found[j].is_none_or(|f| span.1 - span.0 < f.1 - f.0) {
                    found[j] = Some(span);
                }
            }
        }
        if found.iter().all(Option::is_none) {
            return known.into_iter().map(Option::unwrap_or_default).collect();
        }
        for (known, found) in known.iter_mut().zip(found) {
            *known = known.or(found);
        }
    }
}

impl Master<'_> {
    /// Times of the volumes, flows and states.
    pub(super) fn times(&self, vertices: &[usize], columns: usize) -> Vec<Option<Span>> {
        let mut times = vec![None; columns];
        let mut set = |v: Expr<'_>, span| times[v.var_id().unwrap().index()] = Some(span);
        for ((_, t), v) in self.storage.keys() {
            set(v.into(), (t, t));
        }
        for flows in [&self.flow, &self.power, &self.tunnel] {
            for ((_, t), v) in flows.keys() {
                set(v.into(), (t, t + 1));
            }
        }
        for states in [&self.on, &self.start, &self.plant_on] {
            for ((_, j), v) in states.keys() {
                set(v.into(), (vertices[j], vertices[j + 1]));
            }
        }
        times
    }
}

struct Window {
    steps: Range<usize>,
    /// Rows whose columns all occur in the window. Rows of other windows may
    /// be among them, since every row holds for every schedule.
    rows: Vec<usize>,
    /// Columns of the window.
    present: Vec<bool>,
    income: Vec<(usize, f64)>,
    /// `B_k`
    bound: f64,
}

/// Share rows and income between the windows that end at `ends`.
fn split(program: &Program, prices: &[f64], spans: &[Span], ends: &[usize]) -> Vec<Window> {
    let rows = &program.rows.list;
    let home = |end: usize| ends.partition_point(|&e| e < end).min(ends.len() - 1);
    let columns = spans.len();
    let mut income = vec![vec![0.; columns]; ends.len()];
    let mut present = vec![vec![false; columns]; ends.len()];
    let mut bounds = vec![0.; ends.len()];
    let mut reduced: Vec<f64> = program.cost().iter().map(|c| -c).collect();
    for (row, &y) in rows.iter().zip(prices) {
        let k = hull(row.terms.iter().map(|t| spans[t.0])).map_or(0, |s| home(s.1));
        for &(j, a) in &row.terms {
            present[k][j] = true;
            income[k][j] += y * a;
            reduced[j] -= y * a;
        }
        if y != 0. {
            bounds[k] += y * if y > 0. { row.upper } else { row.lower };
        }
    }
    for (j, d) in reduced.into_iter().enumerate() {
        let k = home(spans[j].1);
        present[k][j] = true;
        income[k][j] += d;
        bounds[k] += (d * program.lb[j]).max(d * program.ub[j]);
    }
    let starts = std::iter::once(0).chain(ends.iter().copied());
    let mut windows = Vec::with_capacity(ends.len());
    for (k, (start, &end)) in starts.zip(ends).enumerate() {
        let present = std::mem::take(&mut present[k]);
        let inside = |i: &usize| rows[*i].terms.iter().all(|t| present[t.0]);
        let income = income[k].iter().copied().enumerate();
        windows.push(Window {
            steps: start..end,
            rows: (0..rows.len()).filter(inside).collect(),
            income: income.filter(|&(_, c)| c != 0.).collect(),
            present,
            bound: bounds[k],
        });
    }
    windows
}

/// The linear program of the horizon and what its columns mean.
pub(super) struct Horizon<'a> {
    pub model: &'a Model,
    pub program: &'a Program,
    pub prices: &'a [f64],
    pub energy: &'a EnergyRows,
    pub columns: &'a CommandColumns,
    /// Times of the columns, as far as `Master::times` knows them.
    pub times: Vec<Option<Span>>,
    pub ends: &'a [usize],
}

impl Horizon<'_> {
    /// `Σ_k (U_k − B_k)`, to be added to the bound of the linear program at
    /// these prices. That bound exceeds what is worth proving by `excess`.
    pub fn gain(&self, excess: f64, deadline: Deadline) -> f64 {
        let names: Vec<String> = {
            let rows = self.model.constraints();
            let active = rows.algebraic().iter().filter(|r| r.active);
            active.map(|r| r.name.to_string()).collect()
        };
        let spans = column_spans(&self.program.rows.list, self.times.clone());
        let windows = split(self.program, self.prices, &spans, self.ends);
        // How the excess divides between the days is not known.
        let excess = excess / windows.len() as f64;
        let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
        let (program, energy, columns) = (self.program, self.energy, self.columns);
        let next = AtomicUsize::new(0);
        let search = || {
            let mut sum = 0.;
            loop {
                let k = next.fetch_add(1, Ordering::Relaxed);
                let Some(window) = windows.get(k) else {
                    return sum;
                };
                let turns = (windows.len() - k).div_ceil(threads) as f64;
                let limit = deadline.within(Instant::now(), deadline.remaining() / turns);
                sum += window.gain(program, energy, columns, &names, excess, limit);
            }
        };
        std::thread::scope(|scope| {
            let workers: Vec<_> = (0..threads.min(windows.len()))
                .map(|_| scope.spawn(search))
                .collect();
            workers.into_iter().map(|w| w.join().unwrap()).sum()
        })
    }
}

impl Window {
    /// `U_k − B_k ≤ 0`, not sought below `−excess`.
    fn gain(
        &self,
        program: &Program,
        energy: &EnergyRows,
        columns: &CommandColumns,
        names: &[String],
        excess: f64,
        deadline: Deadline,
    ) -> f64 {
        let present = |v: VarId| self.present[v.index()];
        let (energy, numbers) = energy.part(&self.steps, present);
        let model = Model::new("window");
        // A column that no row of the window contains may take any value. It can
        // occur in a law, so it must not be fixed.
        let copies: Vec<_> = (0..program.lb.len())
            .map(|j| {
                let domain = if program.rows.whole[j] {
                    Domain::Binary
                } else {
                    Domain::Real
                };
                let column = model.__var(format!("x{j}")).domain(domain);
                column.lb(program.lb[j]).ub(program.ub[j]).build()
            })
            .collect();
        let sum = |terms: &[(usize, f64)]| {
            let terms = terms.iter().map(|&(j, a)| copies[j] * a);
            terms.reduce(|a, b| a + b)
        };
        for &i in &self.rows {
            let row = &program.rows.list[i];
            let Some(sum) = sum(&row.terms) else { continue };
            let name = numbers.rename(&names[i]).unwrap_or_else(|| "row".into());
            if row.equality {
                constraint!(model, name = format!("{name}_{i}"), sum == row.lower);
                continue;
            }
            if row.upper.is_finite() {
                constraint!(model, name = format!("{name}_{i}"), sum <= row.upper);
            }
            if row.lower.is_finite() {
                constraint!(model, name = format!("{name}_{i}_"), sum >= row.lower);
            }
        }
        let Some(income) = sum(&self.income) else {
            return 0.;
        };
        objective!(model, Max, income - self.bound);
        let nothing = Dispatcher::without_dispatch(-excess);
        // A search that fails leaves the bound of the linear program.
        let columns = columns.clone();
        let gain = search(&model, energy, columns, None, nothing, 0., deadline, 0.);
        gain.unwrap_or(0.)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn windows_end_between_operating_intervals_and_a_short_rest_joins_the_last() {
        let hours = [6.; 10];
        assert_eq!(window_ends(&[0, 2, 4, 6, 8, 10], &hours), [4, 8, 10]);
        assert_eq!(window_ends(&[0, 3, 6, 9, 10], &hours), [6, 10]);
        assert_eq!(window_ends(&[0, 4, 8, 9], &hours[..9]), [4, 9]);
        assert_eq!(window_ends(&[0, 2], &hours[..2]), [2]);
    }

    /// Two days of a lake that empties through a unit and a bypass.
    #[test]
    fn any_prices_share_the_income_and_bound_every_window() {
        let model = Model::new("two days");
        variable!(model, 0. <= volume[t in 0..=2] <= 10.);
        variable!(model, 0. <= flow[t in 0..2] <= 6.);
        variable!(model, 0. <= bypass[t in 0..2] <= 8.);
        variable!(model, on[t in 0..2], Bin);
        constraint!(model, volume[0] == 7.);
        for t in 0..2 {
            let out = flow[t] + bypass[t];
            constraint!(model, volume[t + 1] - volume[t] + out == 1.);
            constraint!(model, flow[t] - 6. * on[t] <= 0.);
        }
        let income = 3. * flow[0] + 5. * flow[1] - on[0] - 2. * on[1] + volume[2];
        objective!(model, Max, income);
        let program = Program::new(&model, &[], 1e-6).unwrap();
        let place = |v: Expr<'_>| v.var_id().unwrap().index();
        let mut known = vec![None; model.num_variables()];
        for t in 0..=2 {
            known[place(volume[t].into())] = Some((t, t));
        }
        let spans = column_spans(&program.rows.list, known);
        assert_eq!(spans[place(bypass[1].into())], (1, 2));

        let mut plans = vec![];
        for (first, second) in [(0., 0.), (6., 0.), (2.5, 5.5), (0., 6.), (6., 2.)] {
            for spill in [0., 0.5] {
                let mut x = vec![0.; model.num_variables()];
                let mut stored = 7.;
                x[place(volume[0].into())] = stored;
                for (t, q) in [first, second].into_iter().enumerate() {
                    let spill = if stored + 1. - q >= spill { spill } else { 0. };
                    stored += 1. - q - spill;
                    x[place(volume[t + 1].into())] = stored;
                    x[place(flow[t].into())] = q;
                    x[place(bypass[t].into())] = spill;
                    x[place(on[t].into())] = f64::from(q > 0.);
                }
                if stored >= 0. {
                    plans.push(x);
                }
            }
        }
        assert!(plans.len() >= 8);
        // One multiplier per row: V₀, then balance and capacity of each day.
        for prices in [[0.; 5], [2., -4., 0.5, -4., 1.], [-3., 1., 0., -7., 2.]] {
            let windows = split(&program, &prices, &spans, &[1, 2]);
            for x in &plans {
                let mut sum = 0.;
                for window in &windows {
                    let own: f64 = window.income.iter().map(|&(j, c)| c * x[j]).sum();
                    assert!(own <= window.bound + 1e-9, "{own} above {}", window.bound);
                    sum += own;
                }
                assert!((sum - program.income(x)).abs() < 1e-9);
            }
        }
    }
}
