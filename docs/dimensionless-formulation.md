# Proposal: a dimensionless formulation of the scheduling problem

**Status:** for review. Theory only; no code is changed or assumed.

## Proposal

Measure head, flow, time and price in four characteristic scales taken from the
watercourse itself. The unit conversions and ρg then disappear from the
equations, and what remains is a small set of dimensionless parameters that say
which physics matters. The scales follow fixed rules, so two people given the
same case obtain the same numbers. No plant is singled out as "the main one".

## Why four scales, and why the choice is a convention

The model has four independent dimensions: head, volume, time and money. Head
and volume are independent because only the reservoir level curves relate them.
Power is not independent: ρg links it to flow and head.

Take any positive factors *a, b, c, d* and transform

```math
Q \to aQ,\quad H \to bH,\quad \lambda \to c\lambda,\quad t \to dt,\quad
V \to ad\,V,\quad P \to ab\,P,\quad \text{money} \to abcd\,\text{money},
```

with each coefficient transformed according to its dimensions (for example, a
loss coefficient $r \to (b/a^2)\,r$). Every equation keeps its form, so
schedules map to schedules and optima to optima. Two consequences follow:

1. Exactly four scales are free. Everything else is a ratio.
2. Another choice of scales changes the parameter values by known powers, never
   the physics. As with radius or diameter in a Reynolds number, the choice need
   not be unique, but it must be fixed and stated.

## Rules for the scales

A rule is acceptable only if it

- uses case data, not a mesh, starting point or solution;
- does not depend on names, ordering, or splitting a plant into more units;
- varies continuously with the data;
- ignores permissive limits, such as a generous spillway capacity.

"The head of the main plant" fails the third test: when two plants swap rank,
the scale jumps. A maximum or a mean over all objects does not.

| Scale | Definition | Reason |
|---|---|---|
| Head $H_0$ | total static fall: highest minus lowest level attainable in any reservoir or fixed-head boundary | the drop available to the whole watercourse; needs no reference plant |
| Flow $Q_0$ | largest plant discharge: the sum of its units' maximum flows, capped by the plant limit | rated capacity, unlike river and spill limits |
| Time $t_0$ | 24 hours | the daily cycle of demand and price; the horizon becomes a parameter, $T/t_0$ |
| Price $\lambda_0$ | time-weighted mean of $\lvert\lambda\rvert$ over the horizon | defined for negative prices; not set by a single price spike |

The head datum $H_\text{ref}$ is the lowest level used in $H_0$. Generating and pumping
flows at a reversible plant are summed separately, and the larger is used.
The remaining scales are derived, in SI units:

```math
V_0 = Q_0 t_0,\qquad P_0 = \rho g Q_0 H_0,\qquad E_0 = P_0 t_0,\qquad M_0 = \lambda_0 E_0 .
```

Degenerate cases:

- **No plant:** $Q_0$ is the largest tunnel capacity or, without tunnels, the
  largest river capacity.
- **No static fall:** $H_0$ = 1 m.
- **All prices zero:** $\lambda_0$ is the largest $w/(\rho g H_0)$, where $w$ is
  a water value per m³. If that is also zero, $\lambda_0$ is one currency unit
  per MWh. This scale only multiplies the objective.

## Dimensionless equations

Let $\tau = t/t_0$, $q = Q/Q_0$, $h = (H-H_\text{ref})/H_0$, $p = P/P_0$ and
$\hat\lambda = \lambda/\lambda_0$. Reservoir fill $s \in [0,1]$ is defined by
$V = V_\text{min} + \Delta V\,s$. Net head is a difference, so it has no datum.

```math
\begin{aligned}
\text{maximize}\quad & \int \hat\lambda \sum_g \pm p_g\,d\tau
   - \sum \chi_g\,(\text{starts}) + \sum_r \omega_r \sigma_r\, s_r(\tau_\text{end}) \\
\text{reservoir}\quad & \sigma_r \frac{ds_r}{d\tau} = \sum \pm q \quad\text{(including inflow)} \\
\text{level}\quad & h_r = h_{r,\text{min}} + \Lambda_r\, z_r(s_r), \qquad z_r(0)=0,\; z_r(1)=1 \\
\text{junction}\quad & 0 = \sum \pm q \\
\text{river (pure delay)}\quad & q_\text{out}(\tau) = q_\text{in}(\tau-\theta) \\
\text{tunnel}\quad & h_a - h_b = \varphi\, q\lvert q\rvert \\
\text{net head, generating}\quad & h_\text{net} = h_\text{up} - h_\text{tail} - \kappa q^2 \\
\text{power, generating}\quad & p = \eta\, q\, h_\text{net} \\
\text{weir}\quad & q = \gamma\,(h-h_\text{crest})^{3/2} \\
\text{orifice}\quad & q = \gamma'\alpha\,(h-h_\text{crest})^{1/2}
\end{aligned}
```

Here $\alpha \in [0,1]$ is the gate opening. For pumping, $h_\text{net}$ is the
lift including losses and $p = q\,h_\text{net}/\eta$. Efficiency curves, tailwater
curves, operating limits, reserves and other travel laws follow the same rule:
divide each argument and value by the scale of its dimension.

## Dimensionless parameters

| Parameter | Definition | Meaning |
|---|---|---|
| $\sigma$ | $\Delta V/(Q_0 t_0)$ | usable storage / one day of flow $Q_0$ |
| $\Lambda$ | $\Delta Z/H_0$ | reservoir level range / total fall |
| $\varphi,\ \kappa$ | $rQ_0^2/H_0,\ kQ_0^2/H_0$ | tunnel and penstock loss at $Q_0$ / total fall |
| $\theta$ | delay$/t_0$ | river travel time / one day |
| $\gamma,\ \gamma'$ | $cH_0^{3/2}/Q_0,\ cH_0^{1/2}/Q_0$ | outlet capacity under head $H_0$ / $Q_0$ |
| $\omega$ | $w/(\rho g H_0\lambda_0)$ | water value / value of its energy over the total fall |
| $\chi$ | $C/M_0$ | startup cost $C$ / one day's income at $P_0$ and $\lambda_0$ |

Object sizes also become ratios: $q_g^\text{max} = Q_g^\text{max}/Q_0$, and the
horizon is $\tau_\text{end} = T/t_0$.

## What is of order 1

By construction:

- $s$ and $z$ lie in $[0,1]$, as do reservoir and boundary heads.
- Turbine discharge, net generating head and generated power lie in $[0,1]$.
- The mean of $\lvert\hat\lambda\rvert$ is 1.

Spill, bypass flow and pumping power can exceed 1. These are upper bounds, not
typical values: in a cascade of ten equal plants, each has $h_\text{net} \approx 0.1$.

The **parameters** need not be of order 1. Their size is the information:

- $\sigma \ll 1$: the reservoir fills in much less than a day. Away from its
  storage limits it obeys $\sum \pm q \approx 0$, like a junction.
- $\sigma \gg \tau_\text{end}$: fill and level barely change over the horizon.
- $\varphi q^2, \kappa q^2 \ll 1$: friction is a small correction. For one tunnel
  with fixed end levels and constant efficiency, power peaks where friction
  consumes one third of the static head.
- $\Lambda \ll 1$: storage has little effect on head at the scale of the total fall.

No choice of constants removes a wide spread in $\sigma$. It is a real separation
of time scales, which a numerical method must handle.

## Judging a single object

The global parameters compare an object with the whole watercourse. To classify a
small side branch, combine them so that $Q_0$ and $H_0$ cancel:

| Question | Ratio | Equal to |
|---|---|---|
| Does this reservoir fill quickly? | $\sigma_r/q_r$ | $\Delta V_r/(Q_r t_0)$ |
| Does friction matter to this unit? | $\kappa_g q_g^2/h_g$ | $k_g Q_g^2/H_g$ |

$Q_r$ is the summed capacity of the units and tunnels connected to the reservoir;
$Q_g$ and $H_g$ are the unit's own maximum flow and head. Lowercase symbols are
the same quantities divided by $Q_0$ or $H_0$. Statements about regimes should
use these ratios, because they do not depend on the choice of $Q_0$ and $H_0$.

## Worked example

For `examples/data/cascade.json`, the highest level is 521 m (Upper A, full) and
the lowest is 20 m (Sea). The largest plant discharge is 45 m³/s (Lower). Hence
$H_0$ = 501 m, $Q_0$ = 45 m³/s, $t_0$ = 24 h and $\lambda_0$ = 89.2 per MWh, which
give $P_0$ = 221 MW and $V_0$ = 3.89 million m³.

| Parameter | Upper A | Upper B | Forebay |
|---|---|---|---|
| $\sigma$ | 0.77 | 0.77 | 0.00026 |
| $\Lambda$ | 0.11 | 0.15 | 0.020 |
| $\omega$ | 0.041 | 0.033 | – |
| $\sigma_r/q_r$ | 0.63 | 2.3 | 0.00026 |

Tunnel friction is $\varphi$ = 0.061 (Main) and 0.24 (Parallel). River delays are
$\theta$ = 0.010 to 0.052. For unit A, $\kappa$ = 0.0081 and the unit's own loss
ratio is 0.009. Startup costs give $\chi \approx$ 0.0001 to 0.0002.

The upper reservoirs evolve over about a day. The forebay fills in 22 seconds and
is effectively a junction. Friction and startup costs are small corrections.

## Decisions requested

1. **Head scale.** Total static fall is recommended because it needs no plant data
   and bounds every reservoir and boundary head. The alternative, the largest
   plant head, gives values nearer 1 in long cascades but loses that bound.
2. **Time scale.** A fixed 24 hours is recommended. Using the horizon instead would
   change every $\sigma$ and $\theta$ whenever the horizon changes.
3. **Next step.** If the scales and symbols are accepted, add this formulation to
   the paper. Any implementation should be a separate proposal.
