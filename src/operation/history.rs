//! Quantities before the start of the horizon.
//!
//! The equations look back from the start t₀ in three ways. Each follows
//! from the course x(t) of a quantity on known past intervals:
//!
//! ```text
//!   mean over a window        (1/(b−a)) ∫ x dt      flow and power changes
//!   extremes over a window    min x, max x          level ranges
//!   time since a change       t₀ − max{t : x jumps} states of units and gates
//! ```

use crate::numerics::LinearForm;
use crate::{Bounds, Error, RiverWave};
use serde::{Deserialize, Serialize};

/// The course of a quantity before the start of the horizon. Interval k runs
/// from `times[k]` to `times[k + 1]`, in the absolute hours of the operating
/// grid. The last time is the start. An empty history knows nothing.
///
/// `values[k]` describes the quantity on interval k. One number is a constant
/// value, and two numbers are the ends of a straight line. In general, the
/// numbers are the coefficients of a polynomial in the Bernstein basis. JSON
/// states a constant as a plain number: `"values": [8, [8, 6]]`.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct History {
    pub times: Vec<f64>,
    #[serde(with = "pieces")]
    pub values: Vec<Vec<f64>>,
}

/// Mean of a quantity over the operating interval before the start.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Previous {
    pub mean: f64,
    /// Length of the interval, hours.
    pub hours: f64,
}

impl History {
    /// Constant values between consecutive times.
    pub fn steps(times: Vec<f64>, values: Vec<f64>) -> Self {
        Self {
            times,
            values: values.into_iter().map(|v| vec![v]).collect(),
        }
    }

    /// Values at the times, joined by straight lines.
    pub fn line(times: Vec<f64>, values: &[f64]) -> Self {
        Self {
            times,
            values: values.windows(2).map(<[f64]>::to_vec).collect(),
        }
    }

    pub fn is_empty(&self) -> bool {
        self.times.is_empty() && self.values.is_empty()
    }

    /// Value just before the start.
    pub fn last(&self) -> Option<f64> {
        self.values.last()?.last().copied()
    }

    pub(crate) fn validate(&self, name: &str, start: f64) -> Result<(), Error> {
        if !self.is_empty()
            && (self.times.len() < 2
                || self.times.len() != self.values.len() + 1
                || self.times.last() != Some(&start)
                || !self.times.windows(2).all(|w| w[1] > w[0])
                || !(start - self.times[0]).is_finite()
                || self.values.iter().any(Vec::is_empty)
                || !self.values.iter().flatten().all(|v| v.is_finite()))
        {
            return Err(Error::Input(format!(
                "{name}: a history needs finite values on ordered intervals that end at the start of the horizon"
            )));
        }
        Ok(())
    }

    /// Whether the course is known from `time` on.
    pub(crate) fn reaches(&self, time: f64) -> bool {
        self.times.first().is_some_and(|&t| t <= time)
    }

    /// Add an interval with a constant value, joined to an equal one before it.
    pub(crate) fn hold(&mut self, start: f64, end: f64, value: f64) {
        if self.times.is_empty() {
            self.times.push(start);
        }
        if self.values.last().is_some_and(|last| *last == [value]) {
            *self.times.last_mut().unwrap() = end;
        } else {
            self.times.push(end);
            self.values.push(vec![value]);
        }
    }

    /// The course as a wave, with all intervals of one polynomial degree.
    pub(crate) fn wave(&self) -> Result<RiverWave, Error> {
        RiverWave::from_rows(&self.times, &self.values)
    }

    /// ∫ x dt from `a` to `b`, in the unit of the quantity times hours.
    pub(crate) fn integral(&self, a: f64, b: f64) -> Result<f64, Error> {
        if self.is_empty() || b <= a {
            return Ok(0.);
        }
        Ok(self.wave()?.integral(a, b).constant)
    }

    /// Least and greatest value from `a` to `b`, which the history must cover.
    pub(crate) fn range(&self, a: f64, b: f64) -> Result<Bounds, Error> {
        let wave = self.wave()?;
        let mut edges = vec![a];
        edges.extend(self.times.iter().copied().filter(|&t| a < t && t < b));
        edges.push(b);
        let mut range = Bounds::new(f64::INFINITY, f64::NEG_INFINITY);
        for w in edges.windows(2) {
            let row = wave.coefficients_on(w[0], w[1]);
            let row: Vec<_> = row.iter().map(|c: &LinearForm| c.constant).collect();
            for (_, value) in crate::river::extrema(&row) {
                range = Bounds::new(range.min.min(value), range.max.max(value));
            }
        }
        Ok(range)
    }

    /// Mean over the last `hours`, or over all known time if that is shorter.
    pub(crate) fn previous(&self, hours: f64) -> Result<Option<Previous>, Error> {
        let (Some(&first), Some(&start)) = (self.times.first(), self.times.last()) else {
            return Ok(None);
        };
        let hours = hours.min(start - first);
        let from = start - hours;
        // One constant value needs no integral and has no rounding error.
        let held = self.times[self.times.len() - 2] <= from;
        let mean = match self.values.last().unwrap().as_slice() {
            [value] if held => *value,
            _ => self.integral(from, start)? / hours,
        };
        Ok(Some(Previous { mean, hours }))
    }

    /// Whether the quantity is positive somewhere on interval `k`.
    fn positive(&self, k: usize) -> bool {
        self.values[k].iter().any(|v| *v > 0.)
    }

    /// 1 where the quantity is positive and 0 elsewhere.
    pub(crate) fn steps_of_state(&self) -> Self {
        let mut states = Self::default();
        for (k, w) in self.times.windows(2).enumerate() {
            states.hold(w[0], w[1], f64::from(self.positive(k)));
        }
        states
    }

    /// Times at which the quantity falls from a positive value to zero.
    pub(crate) fn stops(&self) -> impl Iterator<Item = f64> + '_ {
        (1..self.values.len())
            .filter(|&k| self.positive(k - 1) && !self.positive(k))
            .map(|k| self.times[k])
    }
}

/// What is known about a unit before the start of the horizon.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct UnitHistory {
    /// 1 while running and 0 while stopped. If empty, the unit ran while it
    /// passed water or carried power. A unit without any history has just
    /// been stopped.
    pub on: History,
    /// Discharge, m³/s. If empty, the change to the first interval is not limited.
    pub flow: History,
    /// Generation or motor input, MW. If empty, the change to the first
    /// interval is not limited.
    pub power: History,
}

/// State of a unit or plant at the start.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct InitialState {
    pub on: bool,
    /// Known time in this state, hours.
    pub hours: f64,
}

impl UnitHistory {
    /// A unit that has run for some hours before `start`.
    pub fn running(start: f64, hours: f64) -> Self {
        Self {
            on: History::steps(vec![start - hours, start], vec![1.]),
            ..Default::default()
        }
    }

    pub(crate) fn states(&self) -> &History {
        [&self.on, &self.flow, &self.power]
            .into_iter()
            .find(|h| !h.is_empty())
            .unwrap_or(&self.on)
    }

    pub(crate) fn was_on(&self) -> bool {
        let states = self.states();
        states
            .values
            .len()
            .checked_sub(1)
            .is_some_and(|k| states.positive(k))
    }

    /// State of a group, which runs while any member runs.
    pub(crate) fn state(members: &[&Self]) -> InitialState {
        let on = members.iter().any(|h| h.was_on());
        let histories: Vec<_> = members.iter().map(|h| h.states()).collect();
        let known = |h: &History, time: f64| {
            h.times
                .windows(2)
                .position(|w| w[0] < time && time <= w[1])
                .map(|k| h.positive(k))
        };
        let mut edges: Vec<_> = histories
            .iter()
            .flat_map(|h| h.times.iter().copied())
            .collect();
        edges.sort_by(f64::total_cmp);
        edges.dedup();
        let Some(&start) = edges.last() else {
            return InitialState { on, hours: 0. };
        };
        let mut since = start;
        for w in edges.windows(2).rev() {
            let state = |h: &&History| known(h, w[1]);
            let same = if on {
                histories.iter().any(|h| state(h) == Some(true))
            } else {
                histories.iter().all(|h| state(h) == Some(false))
            };
            if !same {
                break;
            }
            since = w[0];
        }
        InitialState {
            on,
            hours: start - since,
        }
    }

    pub(crate) fn validate(&self, name: &str, start: f64) -> Result<(), Error> {
        for history in [&self.on, &self.flow, &self.power] {
            history.validate(name, start)?;
            if history.values.iter().flatten().any(|v| *v < 0.) {
                return Err(Error::Input(format!(
                    "{name}: past flow and power must be nonnegative"
                )));
            }
        }
        let states = &self.on.values;
        if states.iter().any(|v| *v != [0.] && *v != [1.]) {
            return Err(Error::Input(format!("{name}: past states must be 0 or 1")));
        }
        if !self.was_on()
            && [&self.flow, &self.power]
                .iter()
                .any(|h| h.last().is_some_and(|v| v != 0.))
        {
            return Err(Error::Input(format!(
                "{name}: a stopped unit has neither flow nor power"
            )));
        }
        Ok(())
    }
}

/// Sum over the members of their means over a common past interval. `None`
/// if the past of a member is unknown.
pub(crate) fn previous_sum<'a>(
    members: impl Iterator<Item = &'a History> + Clone,
    hours: f64,
) -> Result<Option<Previous>, Error> {
    let known = members
        .clone()
        .map(|h| h.times.last().zip(h.times.first()).map(|(b, a)| b - a))
        .try_fold(hours, |least, known| known.map(|k| least.min(k)));
    let Some(hours) = known else { return Ok(None) };
    let mut mean = 0.;
    for history in members {
        mean += history.previous(hours)?.map_or(0., |p| p.mean);
    }
    Ok(Some(Previous { mean, hours }))
}

mod pieces {
    use serde::{Deserialize, Deserializer, Serialize, Serializer};

    #[derive(Serialize, Deserialize)]
    #[serde(untagged)]
    enum Piece {
        Constant(f64),
        Polynomial(Vec<f64>),
    }

    pub fn serialize<S: Serializer>(values: &[Vec<f64>], s: S) -> Result<S::Ok, S::Error> {
        s.collect_seq(values.iter().map(|row| match row.as_slice() {
            [value] => Piece::Constant(*value),
            _ => Piece::Polynomial(row.clone()),
        }))
    }

    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Vec<Vec<f64>>, D::Error> {
        Ok(Vec::<Piece>::deserialize(d)?
            .into_iter()
            .map(|piece| match piece {
                Piece::Constant(value) => vec![value],
                Piece::Polynomial(row) => row,
            })
            .collect())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_history_gives_means_extremes_and_times_since_a_change() {
        let history = History {
            times: vec![-3., -2., 0.],
            values: vec![vec![4.], vec![4., 0.]],
        };
        assert!((history.integral(-2.5, 0.).unwrap() - 6.).abs() < 1e-12);
        let mean = history.previous(1.).unwrap().unwrap();
        assert!((mean.mean - 1.).abs() < 1e-12 && mean.hours == 1.);
        // Only three hours are known.
        let mean = history.previous(8.).unwrap().unwrap();
        assert!((mean.mean - 8. / 3.).abs() < 1e-12 && mean.hours == 3.);
        let range = history.range(-2.5, -1.).unwrap();
        assert!((range.min - 2.).abs() < 1e-12 && (range.max - 4.).abs() < 1e-12);

        let text = r#"{"times":[-3.0,-2.0,0.0],"values":[4.0,[4.0,0.0]]}"#;
        assert_eq!(serde_json::to_string(&history).unwrap(), text);
        assert_eq!(serde_json::from_str::<History>(text).unwrap(), history);
    }

    #[test]
    fn a_plant_runs_while_any_unit_runs() {
        let on = |times: &[f64], values: &[f64]| UnitHistory {
            on: History::steps(times.to_vec(), values.to_vec()),
            ..Default::default()
        };
        let a = on(&[-6., -2., 0.], &[1., 0.]);
        let b = on(&[-5., -3., 0.], &[0., 1.]);
        let state = UnitHistory::state(&[&a, &b]);
        assert_eq!((state.on, state.hours), (true, 6.));
        let c = on(&[-4., -1., 0.], &[1., 0.]);
        let state = UnitHistory::state(&[&a, &c]);
        assert_eq!((state.on, state.hours), (false, 1.));
        let state = UnitHistory::state(&[&a, &UnitHistory::default()]);
        assert_eq!((state.on, state.hours), (false, 0.));
    }
}
