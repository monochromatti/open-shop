//! Cooperative time limit shared by a solve and its hydraulic replay.

use crate::Error;
use std::time::{Duration, Instant};

#[derive(Clone, Copy, Default)]
pub(crate) struct Deadline {
    end: Option<Instant>,
}

impl Deadline {
    pub fn at(end: Instant) -> Self {
        Self { end: Some(end) }
    }

    pub fn after(start: Instant, seconds: f64) -> Self {
        let end = start.checked_add(Duration::from_secs_f64(seconds));
        Self { end }
    }

    /// This limit or `seconds` after `start`, whichever comes first.
    pub fn within(self, start: Instant, seconds: f64) -> Self {
        let own = Self::after(start, seconds).end;
        let end = self.end.into_iter().chain(own).min();
        Self { end }
    }

    pub fn instant(self) -> Option<Instant> {
        self.end
    }

    pub fn remaining(self) -> f64 {
        self.end.map_or(f64::INFINITY, |end| {
            end.saturating_duration_since(Instant::now()).as_secs_f64()
        })
    }

    #[inline]
    pub fn check(self) -> Result<(), Error> {
        if self.remaining() <= 0. {
            Err(Error::TimeLimit)
        } else {
            Ok(())
        }
    }
}
