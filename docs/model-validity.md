# Model assumptions and numerical limits

The [paper](../paper/paper.pdf) states the physical equations and solution
method. This page lists assumptions an operator must check when constructing
a case; they do not follow from passing the numerical validation.

## Hydraulics

- Reservoir level curves must be nondecreasing. Their integral mean preserves
  storage work in real arithmetic, but does not guarantee time accuracy or
  uniqueness of the implicit step.
- Tunnel connections are assumed submerged unless they are described by a
  passage; their signed resistance laws dissipate energy. The model has no water
  hammer or momentum state.
- A passage assumes slowly varying flow in uniform reaches with horizontal
  floors. It has no waves, hydraulic jumps, trapped air, travel time or stored
  water, and equates water level with energy level between elements. With the
  default contraction 2/3 an opening matches free weir theory. It passes 6–9%
  more than a sluice gate with contraction 0.61, and 3–14% more than
  Villemonte's formula for a drowned weir. Below 1 cm of depth an element keeps
  its conductance at 1 cm. An outlet into a river assumes that water falls
  freely; the river below does not hinder it.
- A channel whose measured loss depends on a water level can have multiple implicit
  roots. Even affine passive equalization can overshoot with a long step.
  Adaptive replay reduces these risks; it is not a general convergence proof.
- An unanchored pressure component may admit a common head shift.
  `Controls.head_guess` selects a pressure reference in reconstruction;
  absolute junction limits and machine head restrictions still apply.
- Work conservation for direct transfers does not extend to the mechanical
  energy of water in a delayed river. Supply physically applicable directions,
  travel responses and hydraulic outfall heads. Validation does not detect
  every uphill connection or account for independently varying backwater.

## Operating limits and time resolution

The nonlinear equations use interval-mean heads to calculate energy. Separate
stationary pressure observations check instantaneous machine, tunnel and
junction restrictions. Machine efficiency and flow limits are checked over
observed head spans. Numerical observations cannot exclude every interior
excursion beyond those spans or every interior peak of aggregate plant power.

Distributed arrivals are integrated conservatively, but their timing is
approximated when projected into another reach. Storage extrema within
represented arrival segments are checked separately. Historical flow and level
windows require complete supplied history; no pre-horizon value is
extrapolated. Terminal dwell obligations do not prove that a future feasible
continuation exists.

Reserve operating points hold scheduled node heads fixed. They do not establish
the feasible reservoir and tunnel trajectories during actual reserve activation.

## What solver results mean

- Reconstruction checks the represented equations and bounds; it does not
  clip hydraulic states to hide errors. Solver failure can reflect nonunique
  roots or failed numerical convergence, rather than mathematical infeasibility.
- Finer replay estimates discretization error by comparing two resolutions.
  Neither passing replay nor a solver success code is a proof of a
  continuous-time error bound.
- A complete plan and its nonlinear dispatch stationary point are not global
  bounds.
  The separate objective-bound calculation compares a reconstructed value with
  a numerical SCIP upper bound on a specified common finite time grid.

The [Lean proof project](../formal/README.md) checks selected real-arithmetic
identities and counterexamples. Floating-point evaluation, solver behavior
and physical calibration remain outside those proofs.
