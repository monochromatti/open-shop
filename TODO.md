# Research and development backlog

- Improve cold-start and short-budget reliability on large mixed pressure/river
  networks, including small forebays and fixed-speed pumps. Measure time to the
  first verified schedule and the objective at equal wall time.
- With the on/off plan kept, the bound still sends water uphill between two lakes
  in the March 2024 week (most of 3.8% of its 6.4% gap). The lines above the
  tunnel law are loose while the levels can range over metres. See
  `docs/solver-experiments.md`.
- Two kinds of small random case still get no result. In one, an open gate exceeds
  the capacity of its tunnel at the start of a step but not on average over it,
  and the approximate laws near a trajectory contradict every plan, so completion
  fails until time runs out. Rows for the flow at the ends of a step, and
  completion without these laws, did not solve it and lowered the income of
  Tokke–Vinje weeks. In the other, all units stay off and rounding puts the
  income 4e-5 above its bound, which is reported as an error.
- The tree search does not get past its first linear program on week-long
  watercourses, and cannot be interrupted when a plan with finer time steps makes
  the rest of the search unnecessary.
- Investigate conservative piecewise-linear transport of dispersed arrivals
  across successive reaches, avoiding unnecessary averaging.
- Improve same-grid nonlinear objective bounds, measuring time to a useful
  bound and gap for a fixed verified schedule.
- Expand the randomized campaign corpus to more watercourse topologies,
  pumping, distributed travel and rolling forecast changes.

Keep experimental outputs outside the repository. Use realistic seven- and
fourteen-day cases, including the Tokke–Vinje example, for performance studies.
