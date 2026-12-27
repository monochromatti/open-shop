//! Input values that may change in steps over time.
use crate::{Bounds, Error};
use serde::{Deserialize, Serialize};

/// A constant, or values that each hold from their time in hours until the
/// next one. JSON states a constant as a plain number. A course has no value
/// before its first time.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged, deny_unknown_fields)]
pub enum Series {
    Constant(f64),
    Steps {
        times: Vec<f64>,
        #[serde(deserialize_with = "numbers")]
        values: Vec<f64>,
    },
}

/// JSON has no infinity and writes it as `null`. That is read as not-a-number,
/// which only the sides of a [`Limit`](crate::Limit) can interpret.
fn numbers<'de, D: serde::Deserializer<'de>>(d: D) -> Result<Vec<f64>, D::Error> {
    let values = Vec::<Option<f64>>::deserialize(d)?;
    Ok(values.into_iter().map(|v| v.unwrap_or(f64::NAN)).collect())
}

impl From<f64> for Series {
    fn from(value: f64) -> Self {
        Self::Constant(value)
    }
}
impl Default for Series {
    fn default() -> Self {
        Self::Constant(0.)
    }
}

impl Series {
    pub fn steps(times: Vec<f64>, values: Vec<f64>) -> Self {
        Self::Steps { times, values }
    }

    /// One value for each interval of `grid`, which has one time more.
    pub fn on_grid(grid: &[f64], values: Vec<f64>) -> Self {
        Self::Steps {
            times: grid[..grid.len().saturating_sub(1)].to_vec(),
            values,
        }
    }

    pub(crate) fn values(&self) -> &[f64] {
        match self {
            Self::Constant(value) => std::slice::from_ref(value),
            Self::Steps { values, .. } => values,
        }
    }

    /// Value from `time` on, unless the series begins later.
    pub fn at(&self, time: f64) -> Option<f64> {
        match self {
            Self::Constant(value) => Some(*value),
            Self::Steps { times, values } => {
                let k = times.partition_point(|&t| t <= time);
                (k > 0).then(|| values[k - 1])
            }
        }
    }

    /// Least and greatest value at any time from `a` until `b`.
    pub(crate) fn range(&self, a: f64, b: f64) -> Bounds {
        let inside = |t: f64| a < t && t < b;
        let later = match self {
            Self::Constant(_) => &[][..],
            Self::Steps { times, .. } => times,
        };
        let later = later.iter().zip(self.values()).filter(|(t, _)| inside(**t));
        self.at(a)
            .into_iter()
            .chain(later.map(|(_, v)| *v))
            .fold(Bounds::new(f64::INFINITY, f64::NEG_INFINITY), |r, v| {
                Bounds::new(r.min.min(v), r.max.max(v))
            })
    }

    /// Value just before `time`.
    pub(crate) fn before(&self, time: f64) -> Option<f64> {
        self.at(time.next_down())
    }

    /// ∫ x dt from `a` to `b` in hours, if `x` has a value from `a` on.
    pub(crate) fn integral(&self, a: f64, b: f64) -> Option<f64> {
        let mut value = self.at(a)?;
        let Self::Steps { times, values } = self else {
            return Some(value * (b - a));
        };
        let (mut from, mut sum) = (a, 0.);
        for (&time, &next) in times.iter().zip(values) {
            if a < time && time < b {
                sum += value * (time - from);
                (from, value) = (time, next);
            }
        }
        Some(sum + value * (b - from))
    }

    /// Finite values at ordered times. Steps inside the horizon must lie on
    /// its operating grid.
    pub(crate) fn validate(&self, name: &str, grid: &[f64]) -> Result<(), Error> {
        if !self.values().iter().all(|v| v.is_finite()) {
            return Err(Error::Input(format!(
                "{name}: values over time must be finite"
            )));
        }
        self.validate_times(name, grid)
    }

    /// As [`Self::validate`], for values that may be infinite.
    pub(crate) fn validate_times(&self, name: &str, grid: &[f64]) -> Result<(), Error> {
        let invalid = |message: &str| Err(Error::Input(format!("{name}: {message}")));
        let Self::Steps { times, values } = self else {
            return Ok(());
        };
        if times.is_empty()
            || times.len() != values.len()
            || !times.iter().all(|t| t.is_finite())
            || !times.windows(2).all(|w| w[0] < w[1])
        {
            return invalid("values over time need one value for each of their ordered times");
        }
        let (start, end) = (grid[0], *grid.last().unwrap());
        let mut changes = times.windows(2).zip(values.windows(2));
        if changes.any(|(t, v)| v[0] != v[1] && start < t[1] && t[1] < end && !grid.contains(&t[1]))
            || times[0] > start && times[0] < end && !grid.contains(&times[0])
        {
            return invalid("the control grid must include every change inside the horizon");
        }
        Ok(())
    }

    /// Validate a quantity that is needed at all times, and return its value
    /// in each operating interval.
    pub(crate) fn intervals(
        &self,
        name: &str,
        grid: &[f64],
        admitted: impl Fn(f64) -> bool,
    ) -> Result<Vec<f64>, Error> {
        self.validate(name, grid)?;
        if !self.values().iter().all(|&v| admitted(v)) {
            return Err(Error::Input(format!("{name}: value outside its range")));
        }
        grid[..grid.len() - 1]
            .iter()
            .map(|&t| {
                self.at(t).ok_or_else(|| {
                    Error::Input(format!("{name}: needs a value from the start of the case"))
                })
            })
            .collect()
    }
}
