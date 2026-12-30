//! Cooperative time limit shared by a solve and its hydraulic replay.

use crate::Error;
use std::{
    sync::atomic::{AtomicBool, Ordering},
    time::{Duration, Instant},
};

#[derive(Clone, Copy, Default)]
pub(crate) struct Deadline<'a> {
    end: Option<Instant>,
    /// Ends the time early once it is true.
    stop: Option<&'a AtomicBool>,
}

impl<'a> Deadline<'a> {
    pub fn after(start: Instant, seconds: f64) -> Self {
        let end = start.checked_add(Duration::from_secs_f64(seconds));
        Self { end, stop: None }
    }

    /// This limit, or the moment when `stop` becomes true.
    pub fn until(self, stop: &'a AtomicBool) -> Self {
        let stop = Some(stop);
        Self { stop, ..self }
    }

    pub fn stopped(self) -> bool {
        self.stop.is_some_and(|stop| stop.load(Ordering::Relaxed))
    }

    /// This limit or `seconds` after `start`, whichever comes first.
    pub fn within(self, start: Instant, seconds: f64) -> Self {
        let own = Self::after(start, seconds).end;
        let end = self.end.into_iter().chain(own).min();
        Self { end, ..self }
    }

    /// The limit on the clock, which does not tell of an early stop.
    pub fn instant(self) -> Option<Instant> {
        self.end
    }

    pub fn remaining(self) -> f64 {
        if self.stopped() {
            return 0.;
        }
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
