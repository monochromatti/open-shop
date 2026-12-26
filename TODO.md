# Research and development backlog

- Improve cold-start and short-budget reliability on large mixed pressure/river
  networks, including small forebays and fixed-speed pumps. Measure time to the
  first verified schedule and the objective at equal wall time.
- With the on/off plan kept, the bound still sends water uphill between two lakes
  in the March 2024 week (most of 3.8% of its 6.4% gap). The lines above the
  tunnel law are loose while the levels can range over metres. See
  `docs/solver-experiments.md`.
- When all units stay off, rounding can put the income of a small case 4e-5 above
  its bound, which is reported as an error.
- A plan that dispatch rejects is excluded alone, without the reason. The next
  plans can fail in the same way. Learn from a rejected plan which decisions
  caused the excess (as in Benders decomposition).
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
