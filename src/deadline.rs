//! Cooperative time limit shared by a solve and its hydraulic replay.

use crate::Error;
use std::time::{Duration, Instant};

#[derive(Clone, Copy, Default)]
pub(crate) struct Deadline {
    end: Option<Instant>,
}

impl Deadline {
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

/// Work of similar pieces that cannot be interrupted, such as linear programs.
/// A piece that would end after the time limit is not worth starting.
pub(crate) struct Pace {
    deadline: Deadline,
    started: Instant,
    /// Duration of the longest piece so far, in seconds.
    longest: f64,
}

impl Pace {
    pub fn new(deadline: Deadline) -> Self {
        Self {
            deadline,
            started: Instant::now(),
            longest: 0.,
        }
    }

    /// End the present piece. Whether another one as long as the longest so far
    /// fits in the time left.
    pub fn allows_another(&mut self) -> bool {
        self.longest = self.longest.max(self.started.elapsed().as_secs_f64());
        self.resume();
        self.deadline.remaining() > self.longest
    }

    /// Leave out the time since the last piece, spent on other work.
    pub fn resume(&mut self) {
        self.started = Instant::now();
    }
}
