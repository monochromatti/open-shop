# Dispatch experiments, 11 December 2026

The main improvement is earlier access to a feasible water plan. The
weekly Tokke–Vinje searches still used essentially the entire allowance.
In the 60 second run the first verified plan appeared 12.9 seconds earlier
and the final objective rose by 0.83%. The day case returned sooner with
a higher objective. The small fixed-delay day case got slower.

## Method

We compared the release `schedule` example on main at `1cf5feb` with the
upgrade using the [comparison inputs](testing.md#comparing-solvers).
All starts were cold. Tokke–Vinje uses the pinned public operating profile
from 2024-09-01 00:00 UTC. The synthetic cases use the bundled cascade.
The historical synthetic benchmark archive from issue 101 was unavailable.
The synthetic results below cannot be compared numerically with that review.

The Linux host reported AMD EPYC 9V74 with a two CPU quota. We used Rust
1.98.1, SCIP 10.0.2 from the scip-sys binary distribution and PIQP 0.8.1
at the repository's pinned revision, compiled with Eigen 3.4.1. Some runs
shared CPU with compilation or another single-threaded run. These are
individual measurements, sensitive to load, scheduling and time limits.
They establish neither a general speedup nor an optimality bound.

Temporary timing probes recorded elapsed time from the start of
`solve_schedule` to the first incumbent accepted after finer replay.
For the history continuation this is when the initial incumbent becomes
available before commitment search. Inside dispatch it is when a converged
replay first updates the best schedule. Return time covers the process,
including preparation and JSON output. The deadline is checked between
numerical operations, so final return can exceed the nominal allowance.
The comparison script measures return time without requiring these probes.

## Results

Each cell shows first verification in seconds, return in seconds and verified
objective rounded to whole units. Failed runs show return time alone. We used
30 seconds except in the last row. Baseline runs without a solution never
produced an accepted incumbent. The final adjustment to the river initializer
applies only to dispersed cases, which we measured again after that change.

| Case | Main | Upgrade |
| --- | ---: | ---: |
| Fixed 24 h | 0.095 / 0.189 / 100,493 | 0.378 / 0.483 / 100,493 |
| Fixed 168 h | failed in 7.68 | 2.06 / 12.70 / 435,532 |
| Fixed 336 h | failed in 7.65 | 2.00 / 12.74 / 751,910 |
| Distributed 24 h | failed in 30.03 | 0.002 / 0.273 / 40,286 |
| Distributed 168 h | failed in 30.16 | 0.013 / 30.03 / 280,595 |
| Distributed 336 h | failed in 30.22 | 0.487 / 30.11 / 569,547 |
| Tokke–Vinje 24 h | 4.59 / 28.82 / 691,661 | 4.87 / 11.56 / 744,696 |
| Tokke–Vinje 168 h | 14.63 / 30.21 / 5,726,763 | 14.20 / 30.41 / 5,730,465 |
| Tokke–Vinje 168 h, 60 s | 30.26 / 60.18 / 5,692,216 | 17.34 / 60.72 / 5,739,481 |

In a separate uninstrumented 30 second run the 24 hour Tokke–Vinje result
was 716,922 in 30.09 seconds on main and 744,698 in 13.40 seconds on the
upgrade. The fixed 24 hour example took 0.197 and 0.206 seconds respectively.
Longer allowances can change the proposal and the sequence of commitments.
They need not increase revenue on independent cold starts.

## What changed and what failed

1. The approximate commitment model accepts a 1% relative gap. A partial
   continuation of running units gives SCIP a candidate to complete. A soft
   deadline for every proposal cut the weekly Tokke–Vinje objective to
   4,872,474 at 30 seconds. We rejected that policy. The soft deadline
   now applies only to the search seeded with incoming unit states.
   The separate objective bound retains its original settings.
2. The tangent solve and a local Newton correction share sparse elimination
   factors, following the [lifted Newton approach](https://doi.org/10.1137/080724885).
   The correction fixes retained interfaces and reevaluates the nonlinear
   model. It replaces a second elastic QP on rejected trials. We also
   append slack columns directly to the compressed matrices. These changes
   do not implement full nonlinear elimination, guarantee a fixed PIQP
   sparsity pattern or remove the symbolic model builder.
3. On the distributed cascade, solver changes alone left no accepted
   schedule. Continuing the measured outfalls and balancing the forebay
   supplied a verified plan for one and seven days. At 14 days a constant
   5 m³/s discharge against 6 m³/s inflow would add 1,209,600 m³ to an
   upstream reservoir with only 1,000,000 m³ of space. Moving discharge
   linearly toward mean inflow halves that increase. A regression test checks
   the terminal volume and independent finer replay. This initialization
   can still fail on other networks. It does not address the cost of global
   transport subdivision or establish that the seed is economically competitive.

On the distributed fortnight, the accepted schedule used two transport
substeps, had zero measured operating-limit violation and a normalized
time error of 0.670 (acceptance threshold 1). The weekly and fortnight
runs kept the first verified plan through return. The dispersion results
measure recovery of feasibility. A rejected trial's
nominal objective is excluded even when higher than a verified plan's.
Future comparisons should separate model preparation, commitment, numerical
factorization and replay, and report distributions across repeated runs.
