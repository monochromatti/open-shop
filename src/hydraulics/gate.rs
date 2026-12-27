//! Movable gates.
//!
//! The opening b ∈ [0, 1] is normalized: 0 is shut and 1 fully open. It is not
//! the travel of an actuator, an area or a height. A loss factor or a passage
//! states what an opening means for the flow.

use crate::{Bounds, Error, History};
use serde::{Deserialize, Serialize};

/// One opening, or a range of openings, in which a gate can stand. JSON writes
/// a number or `{"min": 0.2, "max": 1}`.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum Opening {
    At(f64),
    Between(Bounds),
}

impl Opening {
    pub(crate) fn range(self) -> Bounds {
        match self {
            Self::At(opening) => Bounds::new(opening, opening),
            Self::Between(range) => range,
        }
    }
}

/// Where a gate can stand, where it stood before the start, and what it costs
/// to move it. It is held in each operating interval.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Gate {
    /// Openings to choose from, in increasing order.
    pub openings: Vec<Opening>,
    /// Opening before the start. If empty, the first movement is free.
    #[serde(default, skip_serializing_if = "History::is_empty")]
    pub history: History,
    /// Cost of moving from shut to fully open, or back. Part of the way costs
    /// that part.
    #[serde(default)]
    pub adjustment_cost: f64,
}

impl Gate {
    fn new(openings: Vec<Opening>) -> Self {
        Self {
            openings,
            history: History::default(),
            adjustment_cost: 0.,
        }
    }

    /// A gate that stands still.
    pub fn fixed(opening: f64) -> Self {
        Self::new(vec![Opening::At(opening)])
    }

    /// A gate that takes one of several openings, in increasing order.
    pub fn positions(openings: impl IntoIterator<Item = f64>) -> Self {
        Self::new(openings.into_iter().map(Opening::At).collect())
    }

    /// A gate that takes any opening in a range.
    pub fn between(min: f64, max: f64) -> Self {
        Self::new(vec![Opening::Between(Bounds::new(min, max))])
    }

    /// The gate can also be shut.
    #[must_use]
    pub fn or_shut(mut self) -> Self {
        self.openings.insert(0, Opening::At(0.));
        self
    }

    pub(crate) fn validate(&self, name: &str, start: f64) -> Result<(), Error> {
        let invalid = |message: &str| Err(Error::Input(format!("{name}: {message}")));
        let ranges: Vec<_> = self.openings.iter().map(|o| o.range()).collect();
        let valid = |r: &Bounds| 0. <= r.min && r.min <= r.max && r.max <= 1.;
        if ranges.is_empty()
            || !ranges.iter().all(valid)
            || !ranges.windows(2).all(|w| w[0].max < w[1].min)
        {
            return invalid("a gate needs increasing openings between 0 and 1");
        }
        if !self.adjustment_cost.is_finite() || self.adjustment_cost < 0. {
            return invalid("the cost of moving a gate must be finite and nonnegative");
        }
        self.history.validate(name, start)?;
        let mut past = self.history.values.iter().flatten();
        if !past.all(|b| (0. ..=1.).contains(b)) {
            return invalid("past openings must lie between 0 and 1");
        }
        Ok(())
    }
}
