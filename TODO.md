# Research and development backlog

- Improve cold-start and short-budget reliability on large mixed pressure/river
  networks, including small forebays and fixed-speed pumps. Measure time to the
  first verified schedule and the objective at equal wall time.
- With the on/off plan kept, the bound still sends water uphill between two lakes
  in the March 2024 week (most of 3.8% of its 6.4% gap). The lines above the
  tunnel law are loose while the levels can range over metres. See
  `docs/solver-experiments.md`.
- The first linear program bounds the flow of a passage by three planes over all
  reachable levels. In the January 2024 week it counts on 140 m³/s through a tunnel
  that carries 87. Tighten these planes, and find out why the plans of March 2024
  and April 2020 earn 3% and 10% less than the best known.
- Within a few seconds, small watercourses can miss their best plan, depending on
  which thread finishes first. A better plan on finer time steps starts the search
  again on larger linear programs. Compare versions over repeated runs.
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
