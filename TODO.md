# Research and development backlog

- Improve cold-start and short-budget reliability on large mixed pressure/river
  networks, including small forebays and fixed-speed pumps. Measure time to the
  first verified schedule and the objective at equal wall time.
- With the on/off plan kept, the bound still sends water uphill between two lakes
  in the March 2024 week (most of 3.8% of its 6.4% gap). The lines above the
  tunnel law are loose while the levels can range over metres. See
  `docs/solver-experiments.md`.
- Within a few seconds, small watercourses can miss their best plan, depending on
  which thread finishes first. Compare versions over repeated runs.
- The tree search does not get past its first linear program on week-long
  watercourses.
- The first schedule takes 30 to 60 seconds on fourteen days, most of it in linear
  programs of 4 to 10 seconds each. Shorten this.
- The dispatch threads are idle for 16 to 37% of a week-long or longer solve, since
  the search has no new plans for them.
- On real watercourses, a schedule on finer steps often misses a limit on the steps
  of the case, so its gap contains the error of the time steps. Separate the two.
- Investigate conservative piecewise-linear transport of dispersed arrivals
  across successive reaches, avoiding unnecessary averaging.
- Improve same-grid nonlinear objective bounds, measuring time to a useful
  bound and gap for a fixed verified schedule.
- Expand the randomized campaign corpus to more watercourse topologies,
  pumping, distributed travel and rolling forecast changes.

Keep experimental outputs outside the repository. Use realistic seven- and
fourteen-day cases, including the Tokke–Vinje example, for performance studies.
