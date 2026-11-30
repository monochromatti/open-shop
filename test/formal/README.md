# Real-arithmetic model proofs

These Lean 4 proofs establish selected identities and counterexamples for the
mathematical model. They do not verify the Rust program, floating-point arithmetic,
SCIP or Ipopt. Assumptions are explicit arguments to each
theorem. In particular, efficiency bounds, nonnegative volumes, causal response
functions and exact probability normalization are hypotheses, not inferred
properties of arbitrary input files.

Install [Lean through Elan](https://lean-lang.org/install/manual/), then run:

```sh
cd test/formal
lake exe cache get
lake build --wfail
lake env lean CheckAxioms.lean
```

`lean-toolchain` pins Lean 4.24.0. The Lake manifest pins mathlib and its
transitive dependencies. Neither is needed to install or use the package.
CI builds these proofs and checks every declaration in the `OpenSHOP` namespace,
including generated auxiliaries.
Only Lean's standard logical axioms (`propext`, `Classical.choice`, `Quot.sound`)
are allowed. Proof placeholders and additional axioms fail that check.

| Proof file | Statements checked |
| --- | --- |
| `OpenSHOP/Windows.lean` | Exact level-band projection; affine rolling deviation bounded by its knot values; window additivity at restart; cumulative-datum invariance |
| `OpenSHOP/Hydraulics.lean` | Controlled-outlet gate-bound substitution and zero-flow opening; reservoir-outlet lower-bound redundancy; internal incidence cancellation; storage plus transit conservation; river junction allocation; signed tunnel dissipation and direction split; wet/dry positive-part graph; passive channel interpolation; pointwise generation/pumping work bounds |
| `OpenSHOP/Hydraulics.lean` | Monotone endpoint bounds; continuous head-span necessity; endpoint/mean-power counterexample; monotone electrical and positive-efficiency pump bound transformations; concave quadratic stationary-head maximum |
| `OpenSHOP/Hydraulics.lean` | Midpoint potential remainder and artificial cycle work; passive equalization overshoot; multiple roots with passive reference-dependent channels; pressure-shift invariance and bound translation |
| `OpenSHOP/Interpolation.lean` | Hermite coefficients; SOS2 cubic correction and product bounds; affine cell reparameterization; signed tensor-product moment; corner partition; degree-four/two Bernstein conversion and basis partitions; coefficient enclosure implication; implicit electrical-power inversion |
| `OpenSHOP/Commitment.lean` | Exact binary products for signed variables; positive-power head implication and its idle counterexample; binary transition rows; river flow disjunction and rate-change epigraph; conditional gross-head limits; volume-allowance restart; storage interval propagation; signed on-head bounds; conditional objective-gap implication |
| `OpenSHOP/Routing.lean` | Zero arrival-bound redundancy for nonnegative releases and transfer weights; convex transfer fractions; quadratic released transfers; release inventory partition; causal rectangular-release arrivals; window additivity; anchored integral recurrences and affine moments; constant-release refinement; transport-cell conservation aggregated over control windows |
| `OpenSHOP/Routing.lean` | Uniqueness of acyclic routing with prescribed inputs; substitution preserving physical restrictions |
| `OpenSHOP/StoragePaths.lean` | Quadratic storage from affine rates and its stationary minimum; a small reservoir with valid hourly endpoints but negative intermediate volume; impossibility of any constant release; feasibility of following the arriving flow |
| `OpenSHOP/Integration.lean` | Conditional coarse-grid Richardson identity and corrected error budget; flow/volume stopping-allowance conversion; polynomial and linear-cell chain rules; reversal and diagonal limits; exact quadratic potential graph; weighted mean-slope bounds; global head-graph projection; telescoping work; weighted network incidence and passive closed-network dissipation |

This mapping is reviewed by humans; there is no automatic equivalence proof
between Lean definitions and the Rust source. The interpolation proofs concern a
selected cell and its algebra, not the solver's SOS2 selection machinery. The
coefficient enclosure theorem assumes valid coefficient bounds; it does not
certify their floating-point computation. The routing proofs assume the supplied
CDF is causal and monotone; they do not verify the complete routing integrator.
The gap theorem assumes a genuine enclosing real bound and does not certify
SCIP output. The equality-band theorems prove that a bound over the numerical
outer problem also bounds exact solutions; they do not certify a solver or
bound its rounding errors.

The energy proofs concern exact real arithmetic. Mean-slope bounds assume
nonnegative integration weights summing to one half; the segment-weight identity
is checked separately. The floating-point segment loop is checked numerically. The network theorem covers direct internal
transfers, not the omitted mechanical-energy dynamics of delayed rivers.

The [model validity guide](../../docs/model-validity.md) explains the physical
assumptions and numerical limits.

The head-span theorem assumes a continuous head path and a held unit conversion
law. It proves a necessary condition, not that endpoint heads contain all
interior heads. Polynomial root calculations, automatic derivatives and the
complete observation builder are checked numerically, not verified by Lean.

The Rust measured-curve implementation also uses the integral-mean and local
Hessian pullback identities in `Integration.lean`. The curvature formulas assume
a nonzero interval width and the stated first-partial identities; they do not
assert differentiability at curve knots. The pullback assumes a supplied symmetric
local Hessian and checks its affine-composition coefficients in real arithmetic.
These statements do not verify Rust code, floating-point arithmetic or a solver.

The bounded-slack theorems in `Commitment.lean` establish the exact lower and
upper target domains and the minimal nonnegative-price slack cost. Rust uses these
equations for explicit penalty limits. The proofs
treat the assessed quantity as an arbitrary real value; they do not verify
floating-point evaluation, time-window averaging or solver output.

The serial-machine statements in `Hydraulics.lean` show that intermediate
pressure changes combined power at fixed discharge when constant efficiencies
differ. They establish the maximizing pressure endpoint under stated signs.
A pressure shift across active machines is therefore not a passive gauge choice.
These statements do not assume that a nonlinear solver finds that endpoint.
