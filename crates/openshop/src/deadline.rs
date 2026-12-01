//! Cooperative time limit shared by a solve and its hydraulic replay.

use crate::Error;
use std::time::{Duration, Instant};

#[derive(Clone, Copy, Default)]
pub(crate) struct Deadline(Option<Instant>);

impl Deadline {
    pub fn after(start: Instant, seconds: f64) -> Self {
        Self(start.checked_add(Duration::from_secs_f64(seconds)))
    }

    pub fn remaining(self) -> f64 {
        self.0.map_or(f64::INFINITY, |end| {
            end.saturating_duration_since(Instant::now()).as_secs_f64()
        })
    }

    #[inline]
    pub fn check(self) -> Result<(), Error> {
        if self.0.is_some_and(|end| Instant::now() >= end) {
            Err(Error::Solver("solve time allowance expired".into()))
        } else {
            Ok(())
        }
    }
}
