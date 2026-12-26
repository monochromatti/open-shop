# Research and development backlog

- Improve cold-start and short-budget reliability on large mixed pressure/river
  networks, including small forebays and fixed-speed pumps. Measure time to the
  first verified schedule and the objective at equal wall time.
- Make the tree search count on week-long watercourses. Its first linear program
  takes longer than the time limit, and cannot be interrupted when a plan with
  finer time steps makes the rest of the search unnecessary.
- Investigate conservative piecewise-linear transport of dispersed arrivals
  across successive reaches, avoiding unnecessary averaging.
- Improve same-grid nonlinear objective bounds, measuring time to a useful
  bound and gap for a fixed verified schedule.
- Expand the randomized campaign corpus to more watercourse topologies,
  pumping, distributed travel and rolling forecast changes.

Keep experimental outputs outside the repository. Use realistic seven- and
fourteen-day cases, including the Tokke–Vinje example, for performance studies.
