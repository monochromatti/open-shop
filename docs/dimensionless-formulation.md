# Proposal: a dimensionless formulation from the physical laws

**Status:** for review. Theory only; no code is changed or assumed.

## Proposal

Make each physical law dimensionless by comparing the terms *within that law*.
There is then no reference plant, no system-wide flow or head, and no chosen time
scale. Each remaining number is a ratio of two like quantities: head lost to head
available, volume moved to volume stored, or water value to energy value.

## What physics can and cannot supply

The model rests on four statements: water is conserved; head is energy per unit
weight and is lost only to friction; a machine converts the remaining head to
work; and energy has a price.

The universal constants here are ρ and g. They link power to flow and head,
$P = \rho g Q H$, and head to velocity, $U=\sqrt{2gH}$. They contain no length or
time, so they cannot set the size of anything. That must come from the problem.
The least we need is what already appears in the equations: the levels of the
water surfaces, the coefficients of the laws, and the operating limits.

## One law for every resistance

A head loss $\Delta H = r\,Q\lvert Q\rvert$ is Torricelli's law for an opening of
equivalent area $a$:

```math
Q = a\sqrt{2g\,\Delta H}, \qquad a = \frac{1}{\sqrt{2gr}} .
```

Tunnels, penstocks and orifices therefore differ only in area. The loss
coefficient is a geometric property, and gravity supplies the velocity.

## A single reservoir

Take a reservoir of surface area $A$ and a lossy conduit of equivalent area $a$
feeding a turbine, with a drop $D$ to the tailwater. The laws define their own
scales:

```math
Q_* = a\sqrt{2gD}, \qquad T_* = \frac{AD}{Q_*} = \frac{A}{a}\sqrt{\frac{D}{2g}} .
```

$Q_*$ is the flow at which friction consumes the whole drop. $T_*$ is the time in
which that flow would lower the surface by $D$. With $q=Q/Q_*$, $x$ = drop$/D$ and
inflow $i$ in the same units as $q$, all hydraulic coefficients disappear:

```math
T_*\frac{dx}{dt} = i - q, \qquad \frac{P}{\rho g Q_* D} = \eta\, q\,(x - q^2).
```

Let $\mu$ be the value of one more m³ in the reservoir and $\lambda>0$ the energy
price. For constant efficiency, the best flow between its limits satisfies

```math
q = \sqrt{\frac{x - m}{3}}, \qquad m = \frac{\mu}{\eta\,\lambda\rho g D},
```

and the unit stops when $m \ge x$. One number, water value over energy value,
decides the dispatch. For free water ($m=0$), one third of the drop goes to
friction. This follows from the laws alone, whatever the size of the plant.

## A watercourse

**Hydraulic circuits.** Reservoirs and fixed-head boundaries have a free surface,
which fixes the head there. Cut the network at every free surface. Each remaining
connected piece of tunnels, junctions and plants is one *hydraulic circuit* $c$.
Its drop $D_c$ is the highest minus the lowest level attainable at its end
surfaces: the most energy per unit weight that gravity can supply to it. Every
tunnel, junction and plant belongs to exactly one circuit.

**Variables.** Each object uses quantities from its own law:

| Variable | Definition | Reference value |
|---|---|---|
| Fill | $s_r = (V-V_\text{min})/\Delta V_r$ | usable storage |
| Head | $x = (H-H_{c,\text{min}})/D_c$ | drop of the circuit; $H_{c,\text{min}}$ is its lowest end level |
| Tunnel flow | $q_e = Q/Q_e$ | $Q_e = a_e\sqrt{2gD_c}$ |
| Machine flow | $q_g = Q/Q_g$ | $Q_g$ = its own maximum flow |
| Orifice, weir flow | $q_e = Q/Q_e$ | $Q_e$ = fully open flow at the greatest depth $d_\text{max}$ over the crest |
| Power | $p_g = P/(\rho g Q_g D_c)$ | power of $Q_g$ falling through $D_c$ |

**Equations.**

```math
\begin{aligned}
\text{reservoir}\quad & \frac{ds_r}{dt} = \sum_e \pm\frac{q_e(t-\theta_{er})}{T_{re}} + \frac{I_r}{\Delta V_r},
   \qquad T_{re} = \frac{\Delta V_r}{Q_e} \\
\text{level}\quad & x_r = x_{r,\text{min}} + \Lambda_{rc}\, z_r(s_r), \qquad \Lambda_{rc} = \Delta Z_r/D_c \\
\text{junction}\quad & 0 = \sum_e \pm Q_e\, q_e \quad\text{(only the ratios of the } Q_e \text{ matter)} \\
\text{tunnel}\quad & x_a - x_b = q_e\lvert q_e\rvert \\
\text{generating unit}\quad & p_g = \eta\, q_g\,(x_\text{up} - x_\text{tail} - \kappa_g q_g^2), \qquad \kappa_g = k_g Q_g^2/D_c \\
\text{orifice}\quad & q_e = \alpha\,(d/d_\text{max})^{1/2} \\
\text{weir}\quad & q_e = (d/d_\text{max})^{3/2}
\end{aligned}
```

The level shape $z_r$ rises from 0 to 1. The delay $\theta_{er}$ is zero without a
river in between; a river that splits multiplies the term by its share. A
partly closed tunnel gate multiplies the tunnel loss by its resistance relative to
fully open. A tunnel without friction needs no scale: its end heads are equal,
and the junction balance gives its flow.

## Time needs no scale

Time enters the water balance only as $dt/T_{re}$. $T_{re}$ is the time object
$e$ needs, at its reference flow, to move the usable volume of reservoir $r$.
Each pair has its own clock, given by its own data. Over an operating interval,

```math
\Delta s_r = \sum_e \pm\, \bar q_e\, \frac{\Delta t}{T_{re}} + \frac{\bar I_r\,\Delta t}{\Delta V_r},
```

where a bar is the interval mean, taken after any delay. Changing the horizon or
the price pattern changes none of the parameters of the watercourse. Water
hammer times are absent because the model has no inertia.

## Money needs no scale

Multiplying the objective by a constant does not change the best schedule, so
only ratios to the energy price matter:

- **Water value:** $m = (\mu_\text{up}-\mu_\text{down})/(\eta\lambda\rho gD_c)$, as above.
  Equivalently, $\mu/(\eta\rho gD_c)$ is the price at which using the water breaks even.
- **Startup:** $C/(\lambda\rho g Q_gD_c)$ is a time: how long the unit must run at
  reference power to repay the start.

## The numbers that matter

| Ratio | Compares | When small |
|---|---|---|
| $q_e^2,\ \kappa_g q_g^2$ | head lost / head available | friction is a correction |
| $\Delta t/T_{re}$ | volume moved / volume stored | fill hardly changes in one interval |
| $\Lambda_{rc}$ | level range / drop | storage hardly affects head |
| $\theta_{er}/T_{re}$ | water in transit / volume stored | the delay hardly affects fill |
| $m$ | water value / energy value | run near maximum power |

When $\Delta t/T_{re} \gg 1$, the reservoir cannot absorb an imbalance for a whole
interval. Its inflows and outflows must nearly cancel, as at a junction.

**Order 1.** Fill and end-surface heads lie in $[0,1]$. So do machine flow,
orifice and weir flow, and generated power. In a circuit without pumping,
tunnel flow satisfies $\lvert q_e\rvert \le 1$. These bounds hold in each circuit
separately, so a long cascade does not make its plants look small. The ratios
above may have any size; that is what they are for.

## Worked example

`examples/data/cascade.json` has three circuits:

| Circuit | $D_c$ | Friction at full flow / $D_c$ | $\Lambda$ |
|---|---|---|---|
| Upper A – tunnels – unit A – Tailwater | 171 m | Main 0.11, Parallel 0.14, penstock 0.011 | 0.33 |
| Upper B – unit B – Tailwater | 125 m | 0 | 0.60 |
| Forebay – unit Lower – Sea | 90 m | 0 | 0.11 |

The clocks are 7.8 h (Upper A, Main tunnel), 56 h (Upper B, unit B) and 22 s
(Forebay, unit Lower). In a one-hour interval $\Delta t/T$ is 0.13, 0.018 and
162. The forebay is in effect a junction, while the upper reservoirs store water
between intervals.

## What remains a convention

The laws fix the form of every ratio, but some reference values are still
choices. $D_c$ uses the extreme attainable levels and $Q_g$ the maximum machine
flow. Using the best-efficiency flow instead would rescale $\kappa_g$ and $T_{rg}$
by known factors. The maximum is proposed because every unit has exactly one,
whereas an efficiency curve may be flat or have two peaks.

## Decisions requested

1. Accept circuits, cut at free surfaces, as the basis for head.
2. Accept the maximum machine flow as the machine's reference flow.
3. If both are accepted, add this formulation to the paper. Any implementation
   should be a separate proposal.
