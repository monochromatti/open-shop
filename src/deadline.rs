//! Cooperative time limit shared by a solve and its hydraulic replay.

use crate::Error;
use std::{
    sync::atomic::{AtomicBool, Ordering},
    time::{Duration, Instant},
};

#[derive(Clone, Copy, Default)]
pub(crate) struct Deadline<'a> {
    end: Option<Instant>,
    /// Set once the result is no longer needed.
    stop: Option<&'a AtomicBool>,
}

impl<'a> Deadline<'a> {
    pub fn after(start: Instant, seconds: f64) -> Self {
        let end = start.checked_add(Duration::from_secs_f64(seconds));
        Self { end, stop: None }
    }

    /// The same limit, which also ends when `stop` is set.
    pub fn or(self, stop: &'a AtomicBool) -> Self {
        Self {
            stop: Some(stop),
            ..self
        }
    }

    /// This limit or `seconds` after `start`, whichever comes first.
    pub fn within(self, start: Instant, seconds: f64) -> Self {
        let own = Self::after(start, seconds).end;
        let end = self.end.into_iter().chain(own).min();
        Self { end, ..self }
    }

    /// Whether the result is no longer needed, however much time is left.
    pub fn stopped(self) -> bool {
        self.stop.is_some_and(|stop| stop.load(Ordering::Relaxed))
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
