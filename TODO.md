# Research and development backlog

- Improve cold-start and short-budget reliability on large mixed pressure/river
  networks, including small forebays and fixed-speed pumps. Measure time to the
  first verified schedule and the objective at equal wall time.
- Improve on/off plans by their effect on income. On week-long watercourses the
  first linear program of the tree search takes longer than the time limit, so
  every plan is a rounded solution of the relaxation. See the April 2020 week in
  `docs/solver-experiments.md`.
- Investigate conservative piecewise-linear transport of dispersed arrivals
  across successive reaches, avoiding unnecessary averaging.
- Improve same-grid nonlinear objective bounds, measuring time to a useful
  bound and gap for a fixed verified schedule.
- Expand the randomized campaign corpus to more watercourse topologies,
  pumping, distributed travel and rolling forecast changes.

Keep experimental outputs outside the repository. Use realistic seven- and
fourteen-day cases, including the Tokke–Vinje example, for performance studies.
