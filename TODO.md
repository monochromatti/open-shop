# Research and development backlog

GitHub issues hold the details of larger work. This file gives the order and
keeps the smaller points that have no issue.

## Solver

- Find a first schedule sooner and return on time, above all on fourteen days and
  with spread-out river arrivals into a small forebay
  ([#111](https://github.com/monochromatti/straum/issues/111)).
- Return the verified schedule when time runs out before the first upper bound
  ([#136](https://github.com/monochromatti/straum/issues/136)).
- Tighten the upper bound: water sent uphill between lakes, and a tree search that
  stops at its first linear program on week-long watercourses
  ([#112](https://github.com/monochromatti/straum/issues/112)).
- Refine river arrivals only where the error is, on reaches whose travel time
  depends on flow ([#107](https://github.com/monochromatti/straum/issues/107)).
- Within a few seconds, small watercourses can miss their best plan, depending on
  which thread finishes first. Compare versions over repeated runs.
- A schedule that misses a limit on the time steps of the case is compared with
  the bound by its income on finer steps, so its gap contains the error of the
  time steps. `value_on_case_steps` is then `None`. Separate the two.

## Model and data

- Reserve products: symmetry for each unit
  ([#148](https://github.com/monochromatti/straum/issues/148)), response to grid
  frequency ([#149](https://github.com/monochromatti/straum/issues/149)) and
  pressure during activation
  ([#150](https://github.com/monochromatti/straum/issues/150)).
- Import ProdRisk water values
  ([#155](https://github.com/monochromatti/straum/issues/155)).
- Report the value of extra water on real watercourses, where the first-order
  check still withholds it
  ([#157](https://github.com/monochromatti/straum/issues/157)).

## Testing

- Add watercourses with pumps, travel times that depend on flow and other
  topologies to the randomized campaign in `scripts/fuzz.py`. Its default inputs
  are the two bundled cascades. It already replans after changed forecasts.
- Compare solver inputs before and after a refactor
  ([#145](https://github.com/monochromatti/straum/issues/145)).

Keep experimental outputs outside the repository. Use realistic seven- and
fourteen-day cases, including the Tokke–Vinje example, for performance studies.
