//! Input values that may change in steps over time.
use crate::Error;
use serde::{Deserialize, Serialize};

/// A constant, or values that each hold from their time in hours until the
/// next one. JSON states a constant as a plain number. A course has no value
/// before its first time.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged, deny_unknown_fields)]
pub enum Series {
    Constant(f64),
    Steps { times: Vec<f64>, values: Vec<f64> },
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

    pub(crate) fn values(&self) -> &[f64] {
        match self {
            Self::Constant(value) => std::slice::from_ref(value),
            Self::Steps { values, .. } => values,
        }
    }

    pub(crate) fn is_constant(&self) -> bool {
        self.values().windows(2).all(|v| v[0] == v[1])
    }

    /// Value from `time` on.
    pub(crate) fn at(&self, time: f64) -> Option<f64> {
        match self {
            Self::Constant(value) => Some(*value),
            Self::Steps { times, values } => {
                let k = times.partition_point(|&t| t <= time);
                (k > 0).then(|| values[k - 1])
            }
        }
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
        let invalid = |message: &str| Err(Error::Input(format!("{name}: {message}")));
        if !self.values().iter().all(|v| v.is_finite()) {
            return invalid("values over time must be finite");
        }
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
        if times
            .iter()
            .any(|t| start < *t && *t < end && !grid.contains(t))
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
