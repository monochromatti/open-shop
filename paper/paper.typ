#import "cover.typ": cover
#import "style.typ": article, accent, muted, rule
#show: article

#cover[
  Short-term hydropower planning \
  with nonlinear hydraulics
][
  Short-term hydropower planning determines when to generate electricity,
  pump water and hold capacity in reserve. The operator must weigh current
  revenue against the future value of stored water across a network of
  plants and reservoirs. We present a mixed-integer nonlinear formulation
  that accounts for the pressure losses incurred as water flows through
  shared tunnels and the time it takes to reach downstream plants by river.
  We distinguish the times at which operators can change a schedule
  from the time steps needed to resolve its hydraulic effects.
  In Straum, this separation lets us refine the calculation locally
  while preserving water balance across the network. We show how a
  schedule can violate storage limits between operating decisions, and
  derive the value of remaining water from uncertain later days.
]

#outline()
#pagebreak(weak: true)

= Introduction

A hydropower operator can generate electricity when prices are high
or store water in anticipation of better conditions. In a cascade, a
release that reduces the upstream plant's ability to generate later
can supply several downstream plants. Deciding when to use the water
therefore requires a plan for the entire watercourse.

A short-term plan translates this trade-off into operating decisions.
The operator chooses which units to start, how much water to pass through
each plant and how much generating capacity to reserve. Where pumping
is available, the operator can buy electricity to return water to a
higher reservoir. These decisions must respect equipment limits, keep
reservoir levels within bounds and maintain required river flows.

Tunnels and rivers carry water between parts of the system. Their
hydraulics couple operating decisions in different ways. When two
plants draw through a common tunnel, a higher discharge at one plant
increases friction losses along the shared path. The resulting drop in pressure
can reduce output at the other plant even if its discharge is unchanged.
Along a river, the travel time of a release determines when a downstream
plant can use the water and how much storage it needs in the meantime.

The scheduling literature has examined how generation depends on
hydraulic head~@catalao and how river travel times affect production
schedules~@ge and reserve provision~@kang. We consider the two effects
together when operating decisions are made at prescribed times.
A small reservoir can fill between successive decisions, and its changing
level can alter flows throughout a connected tunnel system. A schedule
that satisfies every limit at the decision times may consequently fail
between them.

Our approach separates the timing of decisions from the resolution of
the hydraulic calculation. We solve for pressures and flows together
where plants share waterways. Each pressure system can use its own time
steps, with the volume conveyed by rivers linking systems on different
grids. This combines the conservation principle of local time stepping~@faille2008 with the separate treatment of states and controls in direct
optimal control~@sassmitsos. Refining the calculation leaves the operator's
available switching times unchanged.

A short-term plan rests on forecasts of inflow and price, and the operator
revises it as the forecasts change. We formulate the problem for known inflows
and electricity prices, with a terminal value for water remaining in storage or
in transit.
Starting from the water balance in @sec:water, we derive the hydraulic
equations, operating constraints and economic objective. @sec:solution
describes how Straum searches over unit commitments and optimizes
dispatch. @sec:uncertain derives the value of the water that a day leaves
behind when later prices and inflows are uncertain. @sec:examples checks feasibility on a case with a known answer.
The appendix derives bounds on the objective of the discretized model.

#pagebreak(weak: true)
= Water balance and hydraulic head
<sec:water>

Water released at one plant is available to the next only where the waterways
carry it, and only after they have carried it. A schedule must therefore track
where every volume of water is at every time. We represent the watercourse as a
network. Reservoirs store water, junctions connect waterways, and boundaries
prescribe external water levels. The balance at each node accounts for
transfers through tunnels, channels and generating or pumping units, as well as
water entering and leaving rivers. A release into a river can remain in transit
across several operating intervals, so the river holds water of its own.

Let $0=tau_0<dots.h.c<tau_T$ be time edges in hours,
$Delta_t=tau_(t+1)-tau_t$ the interval duration, and
$m_t=(tau_t+tau_(t+1)) \/ 2$ its midpoint, for $t=0,dots,T-1$.
Interval inputs are piecewise constant, with changes at these edges, because
the operator changes commands at these times and holds them in between. A volume
is a state at an instant, so we record it at the edges. A flow is held over an
interval, so its hydraulics use one head per interval: the reservoir head
averaged over the volumes it passes through, for the reason given below
@eq:heads.

Hydraulic head is mechanical energy per unit weight, expressed in metres.
At a reservoir it is the water-surface elevation. At a flooded junction it
includes elevation and pressure divided by $rho g$, where $rho$ is water
density and $g$ is gravitational acceleration. Water flows down a head
gradient. Friction dissipates energy along the waterway, and a turbine can
extract power from the flow. The equipment relationships account for
velocity corrections and local losses.

#block(breakable: false)[
Volume is measured in $"Mm"^3$ (one million cubic metres, $10^6 thin "m"^3$),
discharge in $"m"^3/"s"$ and time in hours. The conversion factors are

$ kappa = frac(3600, 10^6) = 0.0036, quad
  gamma = frac(rho g, 10^6) = 0.00981 \
  (rho = 1000 "kg"/"m"^3, quad g = 9.81 "m"/"s"^2). $ <eq:units>
]

Thus $kappa Delta q$ converts a discharge over an interval into a volume,
and $gamma q h$ is hydraulic power at discharge $q$ and net head $h$.
For example, a release of $10 thin "m"^3/"s"$ for one hour removes
$0.036 "Mm"^3$ of water. We use the same conversion for net inflow in the reservoir balance.

Let $cal(R)$, $cal(J)$ and
$cal(B)$ index reservoirs, pressure junctions and prescribed-head boundaries.
A node $n$ is any of these three. Tunnels, instantaneous channels, generating and pumping
units and delayed river reaches have index sets $cal(E)$, $cal(C)$, $cal(G)$
and $cal(D)$, respectively. The units at plant $p$ form $cal(G)_p$.
@tab:variables lists the variables. Underlines and overlines denote supplied
lower and upper bounds.

#figure(
  table(
    columns: (auto, 1fr, auto),
    align: left,
    inset: (x: 4pt, y: 3pt),
    stroke: none,
    table.hline(stroke: 0.7pt),
    table.header([Variable], [Meaning], [Unit]),
    table.hline(stroke: 0.4pt),
    [$V_(i t), W_(r t)$], [Reservoir volume, river water in transit], [$"Mm"^3$],
    [$H_(n t), h_(p t)$], [Node head, effective generating head or pumping lift], [m],
    [$Q_(e t), X_(c t), q_(g t)$], [Tunnel, channel, unit discharge], [$"m"^3/"s"$],
    [$R_(r t), d_(r t)$], [Reach entry flow, reservoir withdrawal], [$"m"^3/"s"$],
    [$A_(r t)$], [Volume arriving from a delayed reach], [$"Mm"^3$],
    [$P_(g t)$], [Positive production or consumption magnitude], [MW],
    [$r_(g k t)^(plus.minus), sigma_(k t)^(plus.minus)$], [Spinning allocation, group shortfall], [MW],
    [$u_(g t), U_(p t)$], [Unit and plant operating states], [${0, 1}$],
    [$b_(e t)$], [Tunnel gate position], [$[0, 1]$],
    table.hline(stroke: 0.7pt),
  ),
  kind: table,
  caption: [Variables and units. Storage and river inventory are recorded at time
    vertices. The other indexed quantities refer to control intervals.],
) <tab:variables>

Let $F_(n t)$ be net flow into node $n$ from the modeled connections,
excluding natural reservoir inflow $I_(i t)$. The matrices $B^E$, $B^C$ and
$B^G$ record the tunnel, channel and unit connections. For a connection
between nodes, its column is $-1$ at the source, $+1$ at the destination,
and zero elsewhere. Negative tunnel/channel discharge reverses these contributions.
Unit endpoints always follow their actual water direction, so a pump withdrawing
from the lower reservoir and delivering to the upper one uses nonnegative $q$.
Arrival volumes from rivers and withdrawals into them give the remaining terms:

$ F_(n t) = sum_e B_(n e)^E Q_(e t)
  + sum_c B_(n c)^C X_(c t) + sum_g B_(n g)^G q_(g t)
  + sum_r D_(n r) frac(A_(r t), kappa Delta_t)
  - sum_r S_(n r) d_(r t). $ <eq:incidence>

$D_(n r)=1$ if reach $r$ delivers into node $n$, and $S_(n r)=1$ if reach $r$
draws a commanded flow from $n$. The other entries are zero.
Dividing $A_(r t)$ by $kappa Delta_t$ converts arrival volume to flow rate.
For a tunnel or plant outfall, $F$ includes the withdrawal from the source
node. The outfall enters the river balance below. Its outlet head can depend
on a downstream reservoir even though the water reaches that reservoir
later (@fig:network).

Water stored at the next time edge equals the present volume plus net inflow
over the interval. A pressure junction stores no water, so its net inflow
must be zero:

$ V_(i,t+1) - V_(i t) = kappa Delta_t (I_(i t) + F_(i t)), quad
  V_(i 0) = V_i^"init". $ <eq:storage>

$ F_(j t) = 0 quad (j in cal(J)), quad
  underline(V)_(i t) <= V_(i t) <= overline(V)_(i t)
  quad (t = 0, dots, T). $ <eq:junction>

Initial volumes and volume limits are given data. Junction balances determine
how flows meet and divide. A junction has no level of its own, yet the solver
needs a range for its head: dispatch measures each variable as a share of its
range, and the relaxations of @sec:bound need finite ranges. The network
supplies one. Water loses energy through a tunnel or turbine, and a pump adds at
most its greatest head $h^+$. Every path upstream along
the flow ends at a reservoir or boundary, and so does every path downstream. For
flow from $a$ to $b$,

$ H_b <= H_a quad "or" quad H_b <= H_a + h^+ $ <eq:junctionrange>

without and with a pump. We start from the levels of reservoirs and
boundaries, and take at each junction the greatest upper and the least lower
bound over its connections, since the direction of flow is not known. Water that
falls into a river leaves above the last floor of its passage. Without flow, open
tunnels equate the heads. A closed or dry connection leaves the head undetermined,
and we choose it within the range. A tunnel of capacity $C$ without a gate also
gives $abs(H_a-H_b) <= R C^2$. Boundary nodes have prescribed heads and may
exchange water with the exterior.

A reservoir's level changes during an interval, so its head in that interval
needs a definition. The level at either end would misstate the energy of water
that leaves while the level moves. Let $Z_(i)(V)$ be reservoir surface elevation
and $Psi_(i)$ an antiderivative of $Z_(i)$. The interval head is the time average
of elevation along the storage path. For volume varying linearly in time
this equals the volume average

$ overline(Z)_(i) (a,b)=cases(
  (Psi_(i) (b)-Psi_(i) (a))/(b-a) & "if" a != b,
  Z_(i) (a) & "if" a=b), quad
  H_(i t)=overline(Z)_(i) (V_(i t),V_(i,t+1)). $ <eq:heads>

$ underline(H)_j <= H_(j t) <= overline(H)_j, quad
  H_(b t) = H_(b t)^"given". $ <eq:boundaryheads>

$Z_(i)$ converts volume to surface elevation. It is an increasing supplied
table, or $Z_(i) (V)=z_i+s_i V+c_i V^2$ with given coefficients.
The ending volume is unknown in @eq:storage and also enters @eq:heads.
We solve these coupled equations implicitly. A head taken from the start of
the interval would be simpler, but a small reservoir could then drain or
overfill within one step on flows driven by a level it no longer has. The
average also conserves energy. For a linear storage path the head is a
discrete gradient of stored potential~@celledoni: multiplying it by the
interval volume change gives exactly $Psi_(i) (b)-Psi_(i) (a)$. In MWh, the gravitational energy change is
$(0.00981/kappa)(Psi_(i) (b)-Psi_(i) (a))$. A common elevation datum cancels from
the balance of a closed water network.

For a quadratic level curve, the formula requires no division:

$ overline(Z)_(i) (a,b)=z_i+s_i (a+b)/2
  +c_i ((a+b)^2/4+(b-a)^2/12). $ <eq:polynomialhead>

For a tabulated curve, we integrate its original linear segments, splitting
only at crossed knots. An endpoint trapezoid would be wrong if an intervening
knot changes the slope. The implementation also avoids subtracting nearby
potentials when $a$ and $b$ almost coincide. Affine curves retain the usual
midpoint head. With curvature, this head differs from $Z_(i) ((a+b)/2)$ by
$c_(i) (b-a)^2/12$.

#figure(
  block(width: 144mm, height: 40mm)[
    #let node(x, body) = place(top + left, dx: x, dy: 23mm,
      box(width: 24mm, height: 14mm, stroke: 0.5pt + rule,
        fill: rgb("#f3f6f7"), radius: 1pt,
        align(center + horizon, text(size: 9pt, body))))
    #let arrow(x) = {
      place(top + left, dx: x, dy: 30mm, line(length: 6mm, stroke: 0.6pt + accent))
      place(top + left, dx: x + 4.5mm, dy: 29.2mm,
        line(end: (1.5mm, 0.8mm), stroke: 0.6pt + accent))
      place(top + left, dx: x + 4.5mm, dy: 30.8mm,
        line(end: (1.5mm, -0.8mm), stroke: 0.6pt + accent))
    }
    #node(0mm, [Reservoir A \ $V_A, H_A$])
    #node(30mm, [Pressure \ junction $H_J$])
    #node(60mm, [Plant \ $q_1 + q_2$])
    #node(90mm, [Reach \ inventory $W$])
    #node(120mm, [Reservoir B \ $V_B, H_B$])
    #for x in (24mm, 54mm, 84mm, 114mm) { arrow(x) }
    #place(top + left, dx: 17mm, dy: 17mm, text(size: 8pt, fill: muted)[tunnel $Q$])
    #place(top + left, dx: 81mm, dy: 17mm, text(size: 8pt, fill: muted)[release])
    #place(top + left, dx: 112mm, dy: 17mm, text(size: 8pt, fill: muted)[arrival])
    #place(top + left, line(start: (132mm, 23mm), end: (132mm, 8mm),
      stroke: (thickness: 0.5pt, paint: muted, dash: "dashed")))
    #place(top + left, line(start: (132mm, 8mm), end: (72mm, 8mm),
      stroke: (thickness: 0.5pt, paint: muted, dash: "dashed")))
    #place(top + left, line(start: (72mm, 8mm), end: (72mm, 23mm),
      stroke: (thickness: 0.5pt, paint: muted, dash: "dashed")))
    #place(top + left, line(start: (71.2mm, 21.5mm), end: (72mm, 23mm), stroke: 0.5pt + muted))
    #place(top + left, line(start: (72.8mm, 21.5mm), end: (72mm, 23mm), stroke: 0.5pt + muted))
    #place(top + left, dx: 78mm, dy: 2mm, text(size: 8pt, fill: muted)[outlet head reference])
  ],
  caption: [Solid arrows show where the water goes. The dashed connection specifies
    the plant's outlet head. Water reaches reservoir B after traveling through
    the river, but B's present level already affects generation.],
) <fig:network>

= Tunnel hydraulics and energy conversion

The power available to a turbine depends on the difference in head
across it. Part of the head available between reservoirs is lost as
water passes through tunnels and gates. To compute the head at each
machine we first relate the flow in each tunnel to the heads at its
ends. Pressure waves after a change of flow pass within seconds to minutes,
which is short against an operating interval. We therefore assume quasi-steady
flow and neglect water hammer.

== Tunnels and gates

For an oriented tunnel $e=(v,w)$, positive $Q_e$ flows from $v$ to $w$.
If the tunnel always runs full, the head difference at opening $b>0$ equals friction loss:

$ H_(v t) - H_(w t) = K_e (b_(e t)) Q_(e t) abs(Q_(e t)), quad K_e (b) = R_e / b. $ <eq:tunnel>

The tunnel resistance $R_e>=0$ has units $"s"^2/"m"^5$. Without a gate $b=1$. With $K_e=0$ an open link is ideal: @eq:tunnel equates
the end heads and junction conservation determines $Q_e$. Ideal links are
admitted only as trees through pressure junctions with at most one fixed-head
node, where that flow is unique. Loops of ideal links are rejected, since no
head difference would decide how much water circulates around them. For $K_e>0$, positive $Q$ requires $H_v>H_w$, and negative $Q$
requires $H_v<H_w$. In either direction, friction dissipates energy with a
loss proportional to $Q^2$. Flows through branches and loops follow from
these head equations and the junction balances.

A gate takes one of several openings, or any opening in one of several ranges
$[underline(b)_e, overline(b)_e]$ with $underline(b)_e>0$. A shut gate, $b_(e t)=0$,
is a position of its own. The open position enters @eq:tunnel directly, so dispatch solves
$H_v-H_w=K_e (b) Q abs(Q)$ with $b$ as a variable. The commitment search
chooses the discharge with a loss of at least $min_b K_e (b) abs(Q)^3$.
The opening follows from the head difference and discharge, as in
@sec:recovery. The coupled bounding model keeps $b$ and
$r=K_e (b)$ with the exact link $r b=R_e$.

A tunnel that always runs full is the common case, but not the only one. A
tunnel mouth can fall dry when its lake is drawn down, a crest passes water only
above its sill, and the edge of a gate can rise out of the water. One
resistance cannot describe these. In general the law therefore follows from the
_passage_ through the tunnel. It consists of passive elements in series:
reaches of tunnel or channel, gates, crests and orifices. Element $k$ has a conductance $G_k (h) >= 0$ in $"m"^5\/"s"^2$ at water
level $h$, zero below its floor $z_k$. Between levels $H_a$ and $H_b$ on its two
sides it passes

$ Q abs(Q) = integral_(H_b)^(H_a) G_k (h) dif h = Phi_k^"cd" (H_a) - Phi_k^"cd" (H_b). $ <eq:conductance>

Slowly varying flow along a uniform reach of length $L$ loses head at the rate
$Q abs(Q) \/ K^2$, where $K = M A (A \/ P)^(2\/3)$ for wetted area $A(h)$, wetted
perimeter $P(h)$ and Strickler coefficient $M$. Integration gives
$G = K^2 \/ L$. We limit $K$ by its value in the full section. An opening
contracts the water to a share $mu$ of its wetted area, and the velocity head is
lost downstream, so $G = 2 g (mu A)^2$. For a crest of width $W$ this gives
$Q = mu W sqrt(2 g \/ 3) thin d^(3\/2)$ at depth $d$. Critical flow has
$Q = (2\/3)^(3\/2) sqrt(g) thin W d^(3\/2)$, hence $mu = 2\/3$. The wetted area
stops growing when the water reaches the upper edge of a gate, and the weir
becomes an orifice. An element that is always
submerged has constant $G = 1\/K_e$. A passage of such
elements obeys @eq:tunnel with the sum of their resistances if it has no gate,
and so does a single gate with $K_e (b)$. We then use that law directly.

The elements carry one flow. For $Q >= 0$ and elements $1, dots, n$ from source
to target, the level needed on the supplying side of each follows from the
level $H_n = H_w$ at the target:

$ H_(k-1) = (Phi_k^"cd")^(-1) (Phi_k^"cd" (H_k) + Q^2), quad k = n, dots, 1. $ <eq:passage>

The passage carries $Q$ when $H_0 = H_v$. Each step increases with $Q^2$, so the
end levels determine at most one $Q > 0$. At rest, $H_0$ is the larger of $H_w$ and
the highest floor $z = max_k z_k$. Water therefore starts to flow when the supply
rises above both. Reversed flow exchanges the ends. Since
$Phi_k^"cd" (H_a) - Phi_k^"cd" (H_b) <= (H_a - H_b) max_h G_k$, each element loses at
least the head that it would lose at its greatest conductance.

Reconstruction and dispatch solve

$ T(H_v) = T(H_0 (H_w, Q, b)) quad "for" Q >= 0, quad
  T(H_v^' (H_v, Q, b)) = T(H_w) quad "otherwise", $ <eq:passage-residual>

where $H_v^'$ is the level needed at the target and $b$ the position of the gate.
The function
$T(H) = G^(-1) integral_z^(max(H,z)) (sum_k 1\/G_k (h))^(-1) dif h$, with the gate wide
open and $G$ the conductance of the full passage, is in metres. An open section or a
table counts as full at its highest listed level. It is flat below
the sill, so the residual is continuous at $Q = 0$. If neither end is above the
sill, reconstruction solves the equivalent $Q = 0$, for which Newton's method
needs one step. Each $sqrt(G_k)$, which is
proportional to a conveyance or a wetted area, is tabulated and interpolated
linearly. $Phi_k^"cd"$ is then piecewise cubic with an explicit inverse, so
@eq:passage needs no iteration. Below
1 cm of depth we hold $G_k$ constant to bound the slope of that inverse.

Some elements are only known by measurement. A rating $D(h)$ states the free
discharge at level $h$. With no water on the other side @eq:conductance reads
$D^2 = Phi^"cd"$, which gives the element's law also when it is submerged. A
measured loss $ell(Q, h)$ replaces its step in @eq:passage by $H_(k-1) = H_k + ell$,
with $h$ the level on the side to which the data refer. If that is the supplying
side, the step solves $x = H_k + ell(Q, x)$. We require
$abs(ell(Q, h_(i+1)) - ell(Q, h_i)) < h_(i+1) - h_i$ between measured levels, so
there is one solution and the level needed rises with $H_k$.
Passages enter reconstruction, replay, dispatch (@sec:passage-steps), the
commitment search and the global bounds (@sec:passage-bounds).

Water on both sides requires more of a rating than a free fall. Its inverse exists
only if $D$ rises strictly once water passes, and $G = dif D^2 \/ dif h$ states the
whole law only if $D = 0$ at the first level. A wider opening passes more
between any two levels if $G$ does not fall with the opening. We require
this of the data.

A closed gate permits a head difference while stopping flow:

$ b_(e t) = 0 ==> Q_(e t) = 0, quad
  abs(Q_(e t)) <= C_(e t). $ <eq:closed>

Equation @eq:tunnel applies when the gate is open. Capacity $C_(e t)$ bounds
flow in either direction. River outfalls that allow only discharge have
$Q_(e t)>=0$. A tunnel position may be prescribed or chosen from a finite
set $cal(S)_e subset [0,1]$. Prescribed positions may take any value in
$[0,1]$, but the optimizer searches only the listed positions.

A short channel between reservoirs is a passage with a measured loss. Water
passes through it within the interval, without a separate transit inventory.

== Energy conversion

Write $q_(p t)=sum_(g in cal(G)_p) q_(g t)$ and
$P_(p t)=sum_(g in cal(G)_p) P_(g t)$ for plant totals. All units at a plant
draw from the same intake and discharge to the same outlet, so they share the
same effective head. Each plant has one operating mode, with
$sigma_p=1$ for generation and $sigma_p=-1$ for pumping:

$ h_(p t) = sigma_p (H_("source"(p),t)
  - N_p (H_("target"(p),t), q_(p t))). $ <eq:nethead>

The target head is the outlet reference in @fig:network. $N_p (H, q)$ is the level
behind the machines. Without further data it equals $H$. Otherwise the plant's
water passes elements in series on its way to the target, and $N_p$ is the level
$H_0$ of @eq:passage for the flow $q$ into the level $H$. The machines set this
flow, so the outlet has no gate and may be free of loss: a _sill_ at $z$ only
replaces $H$ by $max{H, z}$. A tailrace may be a reach or an opening, or a
measured loss that depends on discharge and possibly on a water level. $N_p$
increases with both arguments. We model shared penstocks as tunnels, whose friction
loss depends on the combined discharge of the units they supply. For pumping,
@eq:nethead is destination head minus intake head plus the path loss.

Distinct penstocks can feed units that share a pressurized tailrace. Give each
penstock its own intake node and connect the plant outlets to one junction.
Conservation makes the tailrace tunnel carry their combined discharge.
Its quadratic loss raises the common outlet head, reducing every unit's head
once. These hydraulic supply groups remain separate plants for operating
rules; a common outlet does not combine their power caps or commitment rules.

#block(breakable: false)[
The binary state $u_(g t)$ distinguishes a stopped unit from a committed unit:

$ u_(g t) in {0, 1}, quad
  underline(q)_(g t) u_(g t) <= q_(g t) <= overline(q)_(g t) u_(g t), quad
  underline(P)_(g t) u_(g t) <= P_(g t) <= overline(P)_(g t) u_(g t). $ <eq:onoff>
]

Lower flow and power limits may be zero. Commitment still records startup
and dwell obligations when a committed unit produces no power.

The electrical output is the available hydraulic power multiplied by turbine
and electrical efficiencies:

$ P_(g t) = gamma q_(g t) h_(p t)
  eta_g (q_(g t), h_(p t)) e_g (P_(g t)). $ <eq:power>

For a pump, the hydraulic work is supplied by consumed electrical power.
With motor efficiency $e_g^"motor" (P) in (0,1]$, either constant or a
piecewise-linear table over electrical input $P$ (MW), the equation is

$ P_(g t) eta_g (q_(g t),h_(p t)) e_g^"motor" (P_(g t))
  = gamma q_(g t) h_(p t). $ <eq:pump>

A table must cover the on-state input range and make shaft power
$P e_g^"motor" (P)$ strictly increasing there; on a segment
$e^"motor"=a+b P$ this means $a+2 b P>0$ at both segment ends. The input for a
given shaft power is then the unique positive root of $b P^2+a P-S=0$. A
stopped pump has $P=0$ without a table lookup.

Lower efficiency therefore increases consumption. The same on/off and
operating-domain constraints apply, with positive pumping lift required.
Hydraulic efficiency tables retain their declared interpolation. For a fixed-speed pump,
one supplied discharge and hydraulic efficiency at each reference head define
piecewise-linear functions $Q_g (h)$ and $eta_g (h)$. Its equations are

$ q_(g t)=u_(g t) Q_g (h_(p t)), quad
  P_(g t) eta_g (h_(p t)) e_g^"motor" (P_(g t))=gamma q_(g t) h_(p t). $

The data give one discharge for each head, so no variable-discharge
efficiency surface is inferred. Head coverage is required
unless linear end-secant extrapolation is explicitly supplied. A single
reference head requires an explicit constant characteristic. Static and
operative unit bounds intersect this point, and an incompatible bound makes
operation infeasible. Independent integration retains commitment and solves
characteristic flow jointly with storage and pressure. Re-simulating the same
controls on a finer time grid is called _replay_. Schedule validation checks
the original flow against the
characteristic without replacing it. Equal discharge bounds on an ordinary
variable-discharge unit instead prescribe a fixed-flow operating point.

#block(breakable: false)[
When $u_(g t)=1$, the unit must also satisfy head and efficiency limits and,
when supplied by a turbine table, head-dependent discharge limits:

$ underline(h)_g <= h_(p t) <= overline(h)_g, quad
  eta_g^min <= eta_g (q_(g t), h_(p t)) <= 1, \
  q_g^"lo" (h_(p t)) <= q_(g t) <= q_g^"hi" (h_(p t)). $ <eq:unitdomain>
]

When $u_(g t)=0$, @eq:onoff gives $q=P=0$ and the operating inequalities in
@eq:unitdomain are inactive. Plant head remains tied to the hydraulic node
heads when all units are off. Isolated pressure components may retain a common
reference freedom, as discussed below.

Turbine efficiency is a supplied table or the analytic relationship

$ eta_g (q,h) = eta_g^0
  - alpha_g (frac(q - q_g^*, q_g^*))^2
  - beta_g (frac(h - h_g^*, h_g^*))^2. $ <eq:analyticeta>

Here $q_g^*$ and $h_g^*$ are reference operating conditions, $eta_g^0$ is
their turbine efficiency. Nonnegative $alpha_g,beta_g$ describe a decrease
away from them; signed coefficients are also admitted, subject to the same
operating efficiency bounds. At reference head $h_j$, a supplied efficiency curve
$f_j (q)$ has its own discharge knots. These grids may differ between heads.
Interpolate each original curve linearly or with its original shape-preserving
cubic slopes, then interpolate its value at the same discharge between heads.
This needs no common grid, and each curve keeps the knots it was measured at:

$ eta_g (q,h) = (1-b) f_j (q) + b f_(j+1)(q), quad
  b = (h-h_j)/(h_(j+1)-h_j). $ <eq:headwiseefficiency>

A strict lookup between heads requires both contributing curves to cover $q$.
At an exact reference head, only that curve contributes. For complete-case
strict coverage, every column participating over the declared operating head
range must cover the unit's static discharge range. When discharge continuation
is explicitly allowed, each curve uses its own outer secant before head
interpolation. Efficiency coverage does not define or modify the operating
discharge envelope.
A single reference head requires an explicit assumption that efficiency and
the discharge envelope are independent of head. The actual hydraulic head
still enters @eq:power. Operating limits are supplied separately from
efficiency knots, with explicit linear continuation required outside the data.

Turbine efficiency converts hydraulic power to shaft power. Electrical
efficiency $e_g$ accounts for the remaining conversion to electrical output.
It is a separate piecewise-linear function of _electrical output_ $P$, so
@eq:power must be solved for $P$ even when $q,h$ are known. We require
$P \/ e_g (P)$ to be strictly increasing over the on-state output range
$[underline(P)_g, overline(P)_g]$; the off state $P=0$ needs no lookup.
The scalar power equation then has at most one admissible solution.
Without such a curve, $e_g$ is a constant, by default one.

Plant state $U_(p t)$ is one whenever at least one unit runs:

$ U_(p t) >= u_(g t) quad (g in cal(G)_p), quad
  U_(p t) <= sum_(g in cal(G)_p) u_(g t), quad U_(p t) in {0, 1}. $ <eq:plantstate>

Plant limits apply to aggregate output and discharge:
$P_(p t)<=overline(P)_(p t)$ and $q_(p t)<=overline(q)_(p t)$ when supplied,
and $P_(p t)>=underline(P)_(p t) U_(p t)$,
$q_(p t)>=underline(q)_(p t) U_(p t)$.

A single reversible machine has generating and pumping mode records on
oppositely connected plants. An exclusion consists of supplied groups of unit
names. For any two different groups $K_a,K_b$, we require

$ u_(i t)+u_(j t)<=1 quad (i in K_a, j in K_b, a!=b). $ <eq:modeexclusion>

Parallel units within one group may run together. Initially running states
must satisfy the same exclusion. Existing unit dwell histories, power and
discharge histories carry into a restarted horizon without a separate pump
state. Independently connected pumps and turbines may run simultaneously when
no exclusion is supplied; shared ternary-machine characteristics are not modeled.

= Outlets and river transport

A river carries water from an outlet or a plant to a downstream
reservoir, junction or boundary. Unlike a tunnel, it does not pass water on
the moment water enters it. A release takes hours to arrive and spreads out on
the way, and a plant downstream can use it only on arrival. We therefore
distinguish the discharge entering the river from the flow arriving at its
destination. A prescribed
travel-time response relates the two and determines the volume still
in transit.

== Entry laws, river junctions and splits

A river _reach_ is a link with a defined entry and downstream destination.
For a reach that starts at a reservoir, total entry is
$R_(r t)=n_(r t)+d_(r t)$: natural reach inflow $n$ plus a commanded withdrawal
$d$, a decision with $0<=d_(r t)<=C_(r t)-n_(r t)$ that is held over each operating
interval. Water can also reach a river through a tunnel that ends in it, such as a
spillway. The level at the source alone then sets the flow:

$ Q_(e t) = D_e (H_("source"(e),t), b_(e t)). $ <eq:outlets>

Water falls freely from the last element, whose floor is $z_n$. The discharge
$D_e (H, b)$ is therefore the flow $Q$ that solves $H = H_0 (z_n, Q, b)$ with
@eq:passage. It is zero up to the sill and rises with the level and the opening. A
crest of width $W$, and a rectangular orifice of area $A$ and height $e$ once its
upper edge is under water, give

$ D = mu W sqrt(2 g \/ 3) thin (H - z)^(3\/2), quad
  D = mu A sqrt(2 g (H - z - 2 e \/ 3)). $

Measured ratings $D_e (dot, b_i)$ at openings $b_1<dots.c<b_m$ are piecewise linear
in level, each with its own knots, and we interpolate linearly between neighbouring
openings. The rating at $b=0$ need not vanish: water can flow over a closed gate.
A passage without a gate has $b=1$. Ordinary reaches obey $n_(r t)<=R_(r t)<=C_(r t)$.
The reservoir loses $d=R-n$. Natural reach inflow enters the river directly
and must not be subtracted from reservoir storage.

At the sill $D$ can have an unbounded slope. The local dispatch evaluates $D$ and its
derivatives directly, and fixes the flow to zero where even the highest
permitted level is dry. The global model uses planes above and below $D$
(@sec:passage-bounds).

A free fall does not account for backwater. A measured rating is valid only
where the omitted conditions are fixed or accounted for in its calibration;
where the level below varies independently, the tunnel must end at that level. Directed
river connections must be physically applicable over the operating range.
Transport conservation does not enforce downhill flow or a gravitational
energy balance along a routed reach. A plant or tunnel's hydraulic outlet
reference must also represent its actual outfall head. Tunnel connections
assume submerged entrances and exits unless they are described by a passage.

#block(breakable: false)[
Where a river divides, the channel decides how the water splits, not the
operator. At a zero-storage river node, incoming water is therefore distributed
among outgoing reaches with prescribed shares $alpha_r$. Local natural inflow and plant or
tunnel outfalls enter each branch after this allocation. Let $L_(r t)$ collect
these local injections:

$ L_(r t) = n_(r t) + sum_(g -> r) q_(g t) + sum_(e -> r) Q_(e t), quad
  R_(r t) = L_(r t) + alpha_r sum_(s -> r) frac(A_(s t), kappa Delta_t). $ <eq:riverjunction>
]

Here $g->r$ and $e->r$ identify local outfalls, while $s->r$ identifies
reaches arriving at the source node of $r$. At every zero-storage node,
$0<=alpha_r<=1$ and the outgoing shares sum to one. These supplied constants
hold throughout the horizon. A river junction with one outgoing reach has
$alpha_r=1$. A 40% branch receiving 5 m³/s upstream and 1 m³/s locally
carries 3 m³/s. Its capacity must accommodate both sources; spare capacity
on another branch cannot change the prescribed split. Delayed reaches form
a directed acyclic network, so we propagate arrivals in upstream order.
Tunnels and instantaneous channels may form loops.

== Release intervals and travel-time responses

The entering discharge is held constant during each release interval.
A fixed travel time shifts the entire flow pulse downstream. A distribution
of travel times spreads its volume over a longer arrival period. The response functions are deterministic approximations
of river transport~@dooge.

For reference entry flow $rho_(r j)$, let fraction $w_(r j ell)$ have a
travel time uniformly distributed over
$[delta_(r j ell),delta_(r j,ell+1)]$. Delay edges must be nonnegative and
strictly increasing. The fractions obey
$w_(r j ell)>=0$ and $sum_ell w_(r j ell)=1$.
The cumulative fraction that has arrived after elapsed time $s$ is

$ F_(r j) (s) = sum_ell w_(r j ell)
  min{1, max{0, frac(s - delta_(r j ell), delta_(r j,ell+1) - delta_(r j ell))}}. $ <eq:cdf>

Each reach has release intervals $[sigma_(r k),sigma_(r,k+1))$, with duration
$Delta_(r k)^c$ and rate $hat(R)_(r k)$. Reservoir outlets and reaches with only
local injections use hydraulic intervals. Downstream releases may change
within these intervals when an arrival changes.

Water travels faster in a fuller river, so entry flow may change the travel
response. For two or more nonnegative, strictly increasing reference
flows covering zero through reach capacity, interpolate between the neighboring
distributions. A missing zero-flow reference is rejected. Zero flow releases
no water. In the following equations, SOS2 is a _special ordered set of
type 2_: at most two weights may be nonzero, and their indices must be adjacent.

$ theta_(r k j) >= 0, quad sum_j theta_(r k j) = 1, quad
  hat(R)_(r k) = sum_j rho_(r j) theta_(r k j), quad
  theta_(r k) in op("SOS2"). $ <eq:delayweights>

The weights reproduce the total entry flow for the interval, including natural inflow
and upstream arrivals. For example, halfway between two reference flows,
the two distributions receive equal weights. A single distribution needs
only $theta_(r k 1)=1$. We then omit the flow-reproduction equation, so the
reference flow does not fix the release.
Water released during an interval keeps the mixture selected at entry. Reference flows are
calibration data and are unaffected by changes in operating capacity.

Consider water entering at time $s$ in release interval $k$. The fraction of it arriving
during interval $t$ is the cumulative fraction at age $tau_(t+1)-s$ minus
that at age $tau_t-s$. Averaging over the release interval gives

$ B_(r t k j) = frac(1, Delta_(r k)^c) integral_(sigma_(r k))^(sigma_(r,k+1))
  [F_(r j) (tau_(t+1) - s) - F_(r j) (tau_t - s)] dif s. $ <eq:transfer>

Multiplying by released volume and summing over release intervals gives arrival volume
$A_(r t)$:

$ A_(r t) = A_(r t)^"hist"
  + kappa sum_k Delta_(r k)^c hat(R)_(r k) sum_j theta_(r k j) B_(r t k j). $ <eq:arrival>

Water arriving at clock time $s$ from release interval $k$ must have a travel time between
$s-sigma_(r,k+1)$ and $s-sigma_(r k)$. Integrating the delay density over this range
gives the difference of cumulative fractions below. Multiplying by the
interval's discharge gives its contribution to instantaneous arrival rate:

$ f_r (s) = f_r^"hist" (s) + sum_k hat(R)_(r k) sum_j theta_(r k j)
  [F_(r j) (s - sigma_(r k)) - F_(r j) (s - sigma_(r,k+1))]. $ <eq:pointarrival>

The historical terms account for releases before $tau_0$. We evaluate the
integrals analytically for the uniform bins. Adding a uniform release time
to a uniform delay gives a trapezoidal density. Integrating its ramps and
plateau directly avoids subtracting nearly equal cumulative integrals when
a release interval is very short. Since $theta$ depends linearly on
release flow within a reference-flow interval, multiplying the arrival fraction by
released volume gives a quadratic dependence on that flow. Interpolating arrival
volumes directly would give a different travel response.

For each interval, $theta$ is selected using the total entry discharge during
that interval. Historical releases use their recorded discharges. The nonlinear dispatch,
global model and physical reconstruction use this same law.
Physical releases stay within the supplied reference domain;
endpoint holding in Newton trials and outer-polynomial extensions in nonlinear
operators are numerical continuations only.

#block(breakable: false)[
With fixed travel times a release keeps its shape all the way down, and
averaging it at an intermediate node would spread it. When all reaches have
fixed travel times $delta_r>=0$, we therefore propagate the
piecewise-constant entry stream $tilde(R)_r (s)$ through the network. Each
reach shifts its stream by its delay. At a river node, each outgoing stream
receives its share of the shifted upstream streams:

$ f_r (s) = tilde(R)_r (s - delta_r), quad
  tilde(R)_r (s) = L_r (s) + alpha_r sum_(s' -> r) f_(s') (s), \
  A_(r t) = kappa integral_(tau_t)^(tau_(t+1)) f_r (s) dif s. $ <eq:deterministic>
]

The allocation relation applies for $s>=0$. At a reservoir source,
$tilde(R)_r (s)=n_(r t)+d_(r t)$ on $[tau_t,tau_(t+1))$.
For $s<0$, it is the independently supplied entry history of that reach,
already allocated to its branch. Upstream historical water arriving at a node
after zero is allocated once, on entry to the outgoing reaches.
Interval entry variables are the averages of these streams:

$ R_(r t) = frac(1, Delta_t) integral_(tau_t)^(tau_(t+1)) tilde(R)_r (s) dif s. $ <eq:eventmean>

For example,
a one-hour release passing through two reaches with half-hour delays must
arrive as a one-hour release shifted by one hour. On an hourly mixing grid,
averaging after the first reach would spread some arrival before and after
that final interval.
A release can reach downstream within its control interval when the delay
is zero or shorter than that interval. We check entry capacities on the
stream, including both sides of each jump.

A river junction adds upstream arrival waves without averaging. Only when
a flow-dependent downstream reach needs a held rate for its release blend
do we project its inlet. Subdivide the operating intervals at that reach,
retaining jumps in the inlet wave. Let $epsilon_m$ denote the cell durations
in hours, and let $cal(M)_t$ contain the intervals within step $t$. Cell arrivals
$hat(A)_(s m)$ determine the outgoing cell rates:

$ hat(R)_(r m) = L_(r t) + alpha_r sum_(s -> r)
  frac(hat(A)_(s m), kappa epsilon_m), quad m in cal(M)_t, \
  R_(r t) = frac(1,Delta_t) sum_(m in cal(M)_t) epsilon_m hat(R)_(r m), quad
  A_(r t) = sum_(m in cal(M)_t) hat(A)_(r m). $ <eq:transportmesh>

The held rates preserve the cell volumes and add no control decisions.
They enter the reference-flow partition at that one reach; each resulting
tagged flux follows its own flow-independent wave downstream. This is a
local transport projection, independent of the hydraulic step grid.

Cell means alone cannot enforce the capacity of a stream. At a river node,
we also require

$ L_(r t) + alpha_r sum_(s -> r) f_s (v) <= C_(r t), quad
  v in [tau_t,tau_(t+1)). $ <eq:junctioncapacity>

Enforce this limit on the inlet before any projection. Check the extrema
of the rate polynomial on each interval, including both sides of any jump.
A mean of five cubic metres per second can hide a peak of ten; conservation
and cumulative delivery cannot detect that violation.

Release that enters a dispersed reach at a constant rate leaves it as a ramp,
so the river below a junction can be fullest in the middle of a step. Between
two consecutive knots the flow lies below its largest Bernstein coefficient
@bernstein, and the coefficients are affine in the discharges. Dispatch keeps
every coefficient within $C_(r t)$. For ramps, which have two, this is
exactly @eq:junctioncapacity; for higher degrees it is slightly stricter. The
bounding model must not exclude an allowed schedule, so it limits only the
first and last coefficients, the rates at the ends of the interval. We first
cut an interval of higher degree into four equal parts, which brings both
limits closer to the peak.

== Storage between river events

A reservoir that receives delayed water can pass a limit within a hydraulic
step although its volume is allowed at both ends of the step. To find out, we
need the storage path between the ends. Let $A_i (a,u)$ be the total river volume arriving at reservoir $i$
from the start of a hydraulic step $[a,b]$ up to time $u$. All other
flows in the step contribute a constant net rate $N_i$. Integrating
the balance to $u$ gives
$ V_i (u) = V_i (a) + kappa (u-a) N_i + A_i (a,u). $
Evaluating the same equation at $b$ and eliminating $N_i$ yields, for
$theta=(u-a)/(b-a)$,
$ V_i (u) = (1-theta) V_i (a) + theta V_i (b)
    + underbrace(A_i (a,u) - theta A_i (a,b), "departure from uniform delivery"). $ <eq:excursion>

The last term measures how much more water has arrived by time $u$
than would have arrived at a uniform rate. It vanishes at both endpoints.
An early concentration of arrivals can thus raise the peak storage
without changing either endpoint volume.

Integrating the piecewise-polynomial arrival rate gives a continuous
storage path. On each piece between arrival events, suppose the rate
has degree $d-1$. Then storage has degree at most $d$. An affine level
curve gives an integrand of degree at most $d$ and a quadratic one at most
$2d$. For a piece $[l,r]$ its contribution to interval head is

$ frac(r-l,b-a) sum_j w_j Z_i (V_i (l + x_j (r-l))). $

Here $x_j,w_j$ are Gauss–Lobatto nodes and weights on $[0,1]$.
Choose an odd number $m$ of nodes with $2m-3$ at least the integrand
degree. This retains both endpoints and the midpoint. A linear arrival
ramp and affine level curve need only Simpson's rule. The integral is
exact up to rounding for the represented polynomial. The same weights
apply to derivatives because the nodes and arrival events are fixed on
the given partition. Positive weights preserve the affine level bounds.
Each sample uses @eq:polynomialhead at equal arguments. The samples add
no pressure or storage states.

For tabulated levels we retain the divided difference on linear storage
segments and estimate the head error from the discrepancy between the
polynomial volume and its interpolant. Both representations check storage
extrema on the continuous path. Hydraulic step doubling still tests the
effect of holding the other flows fixed and averaging nonlinear laws.

For one uniform bin of mass $w$ on $[l,u]$ and release rate $R$, its contribution
to the arrival rate satisfies

$ f(t) = frac(w,u-l) integral_(t-u)^(t-l) R(s) dif s,
  quad f'(t) = frac(w,u-l) (R(t-l)-R(t-u)). $

Split at the input knots translated by both bin edges. On each resulting
interval the difference on the right is a polynomial; integrate it starting
at the local window integral for the left endpoint. Fixed delays translate
the knots, and junctions add or split the polynomials. Every coefficient is
affine in the held discharges, and only the degree, not the number of
hydraulic states, increases with the length of a dispersed chain. Recorded
emissions before the horizon remain the boundary data for each reach.

Integration gives polynomial storage paths on the arrival-event intervals.
We bound their Bernstein control points when searching for a candidate;
the polynomial is a convex combination of these points. This is sufficient,
not necessary, so the additional rows do not enter the objective bound.
Candidates are checked at endpoints and roots of the storage derivative,
then replayed with finer hydraulic steps; there is no junction projection
error to estimate in this transport mode. Objective bounds and verified
values must refer to the same transport representation and hydraulic grid.
A volume balance cannot detect water that arrives at the wrong time.

== Water in transit, history and environmental flows

#block(breakable: false)[
Water released but not yet delivered belongs to reach inventory $W$.
Its change equals entry volume minus arrival volume:

$ W_(r,t+1) = W_(r t) + kappa Delta_t R_(r t) - A_(r t), quad
  W_(r 0) = W_r^"hist". $ <eq:inventory>
]

Pre-horizon entry records determine both initial inventory and future
historical arrivals. For a historical interval $k$ with entry times $[s_k,e_k)$,
let $F_k$ be its selected delay mixture. Water released at $s<0$ has age
$-s$ at the horizon start, so the fraction still in transit is $1-F_k (-s)$:

$ W_r^"hist" = kappa sum_(k in cal(H)_r) R_(r k)
  integral_(s_k)^(e_k) [1 - F_k (-s)] dif s. $ <eq:historyinventory>

The independent transport check evaluates inventory at later times in the
same way, integrating the survival probability over water already released.
Only releases that can still be in transit contribute. Evaluating this integral
directly avoids subtracting nearly equal released and arrived volumes when
little water remains in a reach.

The historical releases of reach $r$ form $cal(H)_r$. We assume zero entry
before the supplied history. A reach's records already include past upstream
contributions, so propagating them again would count the water twice. To
restart after executing part of a schedule, we save its release intervals and
flows as well as reservoir states and operating histories. Average arrivals
alone cannot determine when the water still in transit will arrive.

Summing reservoir and reach balances cancels every internal transfer:

$ sum_i (V_(i,t+1) - V_(i t)) + sum_r (W_(r,t+1) - W_(r t)) \
  = kappa Delta_t (sum_i I_(i t) + sum_r n_(r t) + E_t). $ <eq:globalwater>

Here $E_t$ is net boundary exchange, positive into the modeled system.
For a plant outfall, the source reservoir loses $q$ and the reach receives
it. Arrival $A$ later leaves the reach and enters the receiving reservoir.
Both transfers cancel in the sum. Total stored and in-transit water changes
only through natural inflows and external exchanges, including when an
instantaneous connection carries reversed flow.

= Operating constraints over time

Operating rules often forbid a unit to stop soon after it starts, or to start
soon after it stops, and each start costs wear. To state these rules the model
must know when each unit changed state, including before the horizon. A unit's
initial operating state and its duration in that state are given.
Binary starts $s^+$ and stops $s^-$ record changes between consecutive intervals:

$ u_(g t) - u_(g,t-1) = s_(g t)^+ - s_(g t)^-, quad
  s_(g t)^+ + s_(g t)^- <= 1, quad s_(g t)^(plus.minus) in {0, 1}. $ <eq:transitions>

#block(breakable: false)[
Minimum running time $L_g^"up"$ means that a start at $tau_t$ requires
$u_(g k)>=s_(g t)^+$ for each later interval with
#box[$0<=tau_k-tau_t<L_g^"up"$]. Minimum stopped time $L_g^"down"$ similarly
requires $u_(g k)<=1-s_(g t)^-$ whenever
#box[$0<=tau_k-tau_t<L_g^"down"$]. These tests use elapsed hours, including on
an irregular grid. Initial state age determines any remaining mandatory
running or stopped time.
]

Apply these minimum-duration constraints to $U$ if they are also specified
for the plant. A handover between running units does not restart the plant.
Any minimum duration unfinished at the horizon end becomes a requirement
on the next schedule.

== Limits on operation <limits>

Environmental flows, production targets, ramps, maintenance, level ranges and
the cost of released water restrict or price different quantities. They all have
one form, so that one set of equations, one pricing rule and one check serve
them all. A quantity $x(s)$ is observed in windows of time $W$, and a
measure $m$ of it lies between two bounds:

$ L - sigma^- <= m(x; W) <= U + sigma^+, quad
  0 <= sigma^(plus.minus) <= overline(sigma)^(plus.minus). $ <eq:limits>

Either bound may be absent. Without a price the deviations $sigma^(plus.minus)$
are zero. The quantity is a flow, a power, the storage or level of a reservoir, a
difference between two levels, a gate opening, a number of open gates or the state
of a unit. The measure is the mean over the window, the rate of change, the change
from the window before, or the range. Limits add no water to the balances and do not
relax the physical laws or the calibrated ranges of the equipment.

*Flow.* A flow may sum discharges, tunnel flows with their sign, entries to reaches,
arrivals from reaches and a known contribution $I$:

$ F(s) = sum_(g in cal(G)_ell) q_g (s) + sum_(e in cal(E)_ell) Q_e (s)
  + sum_(r in cal(R)_ell^"in") R_r (s) + sum_(r in cal(R)_ell^"out") f_r (s) + I(s). $ <eq:observation>

Its mean over $[a,b]$ is an integral divided by the length of the window:

$ m = frac(1, b-a) integral_a^b F(s) dif s. $ <eq:mean>

A bound on the volume $B$ that passes in the window is the same limit with
$U = B \/ (kappa (b-a))$. Held discharges make the integral linear in the decisions.
The arrival rate @eq:pointarrival is integrated exactly, so an edge of the window may
cut an operating interval. The part of a window before $tau_0$ contributes the integral
of the supplied history. A bound that changes within the window enters by its own mean.

If the window is $[s-w,s]$ for every $s$, a rolling mean, then

$ frac(dif m, dif s) = frac(F(s)-F(s-w), w). $

Between changes of a held flow and those changes shifted by $w$ this derivative is
constant, so the mean has its extrema at these times and we observe it there. The
difference between $F$ and its preceding rolling mean is likewise linear between them,
and we observe it on both sides. With dispersed arrivals $F$ varies between these
times, and the mean can be slightly greater there.

An arrival can also be limited at every moment, $f_r (s) >= L(s)$. Between knots of the
response and of the bound, the difference $f_r-L$ is polynomial. We check endpoints
and stationary points, and both one-sided limits at a jump. At the ends of the
horizon we use the inward limits.

*Power.* A limit on mean power applies to the interval means $P_(g t)$ and their
averages over longer windows whose edges are grid times. A limit at every moment also
holds while the head changes within an interval. A prescribed zero output requires the
off state, and a positive one the on state. Maintenance bounds the state itself,
$u_(g t) <= 0$. These limits also apply during mandatory initial running or stopped
periods. A conflict makes the model infeasible.

#block(breakable: false)[
*Rates.* For mean discharge, release or power $x_t$, rates $r_x^- <= 0 <= r_x^+$ limit
changes between interval midpoints:

$ integral_(m_(t-1))^(m_t) r_x^- (s) dif s
  <= x_t - x_(t-1) <= integral_(m_(t-1))^(m_t) r_x^+ (s) dif s. $ <eq:ramps>
]

A running unit cannot enter its positive operating range from zero when
the allowed increase is smaller than its minimum output.
We therefore allow a minimum-output jump at startup and shutdown when power is
limited. Add
$sum_(g in cal(G)_x) underline(P)_(g t) s_(g t)^+$ to the upward allowance
and $sum_(g in cal(G)_x) underline(P)_(g,t-1) s_(g t)^-$ to the downward
allowance. Here $cal(G)_x$ contains that unit or all units of the limited
plant. Discharge and release have no jump allowance.
For the first interval, use the mean and midpoint of the previous interval, if known.
Rates of storage and level instead limit the changes between vertices,
$V_(i,t+1)-V_(i t)$ and $Z_(i) (V_(i,t+1))-Z_(i) (V_(i t))$, with integrals
over $[tau_t,tau_(t+1)]$.

*Changes.* The change from the window before is $m(x;W_k)-m(x;W_(k-1))$, without
division by time. The windows may have unequal lengths.

*Storage and level.* A bound at every moment narrows the range of $V_i$, since the
level increases with the volume. A bound at one time $theta$ uses
$V_i (theta)$ or $Z_(i) (V_i (theta))$. For the range of the level over a period, one
unknown lower level $ell$ suffices:

$ ell <= Z_i (V_(i t)) <= ell+U $

at every vertex in the period, together with its historical extrema. This
has the same feasible projection as bounding every pairwise level difference,
with a linear rather than quadratic number of rows. Dispatch constrains the
represented vertices; replay also checks the interior extrema of the
polynomial storage path. A range may constrain the known part of a period that ends
after the horizon. A mean requires the full period within the known past and the
horizon.

*Level differences.* A limit on the difference between two surfaces, before losses in
the waterways, uses the interval means:

$ L <= overline(Z)_(a t) - overline(Z)_(b t) <= U. $

A fixed boundary contributes its prescribed level.

*Conditions.* A limit may apply only while a unit or plant runs, $u_(g t)=1$. A limit on
a level difference may instead apply when a unit starts, $s_(g t)^+=1$. It then uses
the surfaces at the edge of the interval, and does not stop a running unit when the
level later falls.

#block(breakable: false)[
*Gates.* With $o_(e t)=bold(1)[b_(e t)>0]$, the number of open gates in a group obeys

$ L_t <= sum_(e in cal(E)_ell) o_(e t) <= U_t. $ <eq:interlock>
]

A positive position counts as open even when its flow is zero.

=== Prices of deviations

Some limits are targets rather than necessities. A production target or a
desired level may be missed if missing it costs less than meeting it. With a
price $c^(plus.minus) > 0$ a deviation is therefore permitted, up to an allowance
$overline(sigma)$ if one is given. Its cost in one window is

$ C_(ell W) = alpha_W
  (c_ell^- sigma^- + c_ell^+ sigma^+), quad
  alpha_W = cases(
    kappa (b-a) & "mean flow",
    b-a & "mean power",
    1 & "storage, level or change",
  ), $ <eq:limitcost>

and $C_ell$ is the sum over its windows. Prices are thus per $"Mm"^3$, per MWh, per
$"Mm"^3$ or metre, and per unit of change. Since they are positive, the least
deviations $sigma^- = max(0, L-m)$ and $sigma^+ = max(0, m-U)$ are optimal, and
assessment computes them from the reconstructed flows. A window has one mean, so
an excess at one time in it offsets a shortfall at another. Separate windows do not.

Two costs of water use are special cases. The bound $U=0$ on a release charges every
$"Mm"^3$ that passes. The bounds $L=U=0$ on its change charge
$c abs(R_(r t)-R_(r,t-1))$ once per change, whatever the interval length. The first
comparison is omitted if the previous release is unknown.

A deviation from a storage target widens no physical range: volumes remain
within the domain for which the level is calibrated, as global bounds require.
A finer replay assesses the original windows and adds no terms. A restart keeps the
windows and prices of periods that have begun, and records the executed flow as their
history, so that the total cost over both schedules is that of one.

== Waits after closing a gate

Some handovers require a plant to stop after a gate closes. For a group of tunnels
$cal(E)_ell$, specify protected plants $cal(P)_ell$ and a waiting time $L_ell>=0$ in
hours. Closing one of the gates at $tau_t$ requires every protected unit to be off
during the wait:

$ u_(g k) + o_(e,t-1) - o_(e t) <= 1, quad
  tau_t <= tau_k < tau_t + L_ell, \
  e in cal(E)_ell, quad g in union_(p in cal(P)_ell) cal(G)_p. $ <eq:switchwait>

At closure, the gate-status difference is one, so the inequality forces
$u_(g k)=0$. For every other transition it adds no restriction. It uses the
existing variables, with initial gate status supplied before the first interval.
Another intake may open immediately while the plant remains idle. Movement
between positive positions is not a closure, and reopening does not cancel a
wait. Controls change only at grid edges; a wait expiring inside an interval
permits generation at the next edge.

A gate of the group that closed at $tau_c < tau_0$ still holds the plants when

$ u_(g k)=0 quad "for" quad tau_k < tau_c + L_ell. $ <eq:initialswitchwait>

If $tau_c + L_ell > tau_0$, the protected units must have been off since
$tau_c$. The closure times follow from the past gate openings, which a restart
extends together with the unit histories. Closing a gate at the restart edge starts a new
wait in the continuation.

== River operating states

A routed river may have a smallest flow $R_r^"min">0$ while it runs. Binary state
$z_(r t)$ then imposes

$ R_r^"min" z_(r t) <= R_(r t) <= C_(r t) z_(r t). $

Starts $a_(r t)^+$ and stops $a_(r t)^-$ obey the transition equations and the
minimum times above with $z$ in place of $u$. A river whose past release is unknown
was dry. The plant state $U_(p t)$ of @eq:plantstate obeys the same equations. Together these changes cost

$ C^"switch" = sum_(o,t) (c_(o t)^+ a_(o t)^+ + c_(o t)^- a_(o t)^-) $

over plants and rivers $o$, once per event.

= Spinning reserve capacity

A plant can also earn by holding capacity ready to raise or lower its output
on request. That capacity is not free: a unit must run, with room above or
below its output, and the station must be able to reach the changed output
within the response time. Reserve capacity is optional. With no groups
configured, the optimization uses only the energy and water model.

A reserve group $k in cal(K)$ has eligible generating units $cal(G)_k$,
upward and downward requirements $D_(k t)^(plus.minus)$, capacity ceilings
$overline(R)_(k t)^(plus.minus)$ and response time $theta_k>0$ in hours.
Allocation $r_(g k t)^(plus.minus)$ is MW. It is zero outside $cal(G)_k$ and
obeys reserve availability $a_(g t)^"res" in {0,1}$:

$ 0 <= r_(g k t)^(plus.minus) <= a_(g t)^"res" overline(P)_g u_(g t), quad
  sum_g r_(g k t)^(plus.minus) <= overline(R)_(k t)^(plus.minus). $ <eq:reserveallocation>

Here $overline(P)_g$ is nameplate power. Omitted group ceilings use the sum
of eligible nameplate power limits. A group
requirement is hard unless a positive shortfall cost is explicitly supplied:

$ sum_g r_(g k t)^(plus.minus) + sigma_(k t)^(plus.minus) >= D_(k t)^(plus.minus), quad
  0 <= sigma_(k t)^(plus.minus) <= D_(k t)^(plus.minus). $ <eq:reserveobligation>

For a hard requirement $sigma=0$. Positive shortfall costs make it equal
$[D_(k t)^(plus.minus)-sum_g r_(g k t)^(plus.minus)]_+$ at optimum. Independent
assessment recomputes that deficit from allocations and checks the stored value.

The following reserve operating-point equations apply to generating stations.
Pumps have zero reserve allocation and retain their nominal flow and
consumption, $q_(g t)^(plus.minus)=q_(g t)$ and $P_(g t)^(plus.minus)=P_(g t)$.
All groups share each generating unit's physical headroom:

$ R_(g t)^(plus.minus) = sum_k r_(g k t)^(plus.minus), quad
  P_(g t)^+ = P_(g t) + R_(g t)^+, quad
  P_(g t)^- = P_(g t) - R_(g t)^-, \
  q_(g t)^+ >= q_(g t), quad q_(g t)^- <= q_(g t). $ <eq:reservepoints>

Both operating points retain the nominal commitment $u$. They satisfy
@eq:onoff, @eq:power and @eq:unitdomain with their respective $q^+,P^+,h^+$
or $q^-,P^-,h^-$. The unit and the plant obey the same limits on their power at every moment
and on their discharge as nominal generation. Limits on means over longer windows, on
sums over several plants and on other quantities concern the plan alone. Downward capacity therefore
cannot stop a unit or cross its minimum operating output. No monotonic
relationship between power and discharge is assumed.

The question is whether each station could change its output, not how the
whole watercourse would respond. The two points therefore hold the scheduled
hydraulic node heads fixed, while the shared outlet level, which the station's
own discharge raises at once, is re-evaluated:

$ h_(p t)^(plus.minus) = H_("source"(p),t)
  - N_p (H_("target"(p),t), sum_(g in cal(G)_p) q_(g t)^(plus.minus)). $ <eq:reservehead>

Every operating unit in the station participates in these power equations.
A unit with no allocation may change its operating discharge to hold nominal power
when another unit changes the shared outlet level. Summing allocations in
@eq:reservepoints prevents selling the same headroom in multiple groups.

Let $theta_p$ be the minimum $theta_k$ among groups with at least one eligible
unit in the station. For a unit or plant output
$x in {P,q}$, response rates use the same supplied directional rates as
@eq:ramps, with no startup/shutdown jump:

$ x_t^+ - x_t <= integral_(m_t)^(m_t+theta_p) r_x^+ (s) dif s, quad
  x_t^- - x_t >= integral_(m_t)^(m_t+theta_p) r_x^- (s) dif s. $ <eq:reserveresponse>

The station-wide response is conservative for products with different
response times and also limits units compensating another group's effect
on the outlet level.
Finer replay retains these physical response limits at its operating points.

Optional sustained activation duration $delta_k^"act">=0$ is distinct from
response time. A positive duration requires supplied unit qualifications
$E_g^+,E_g^-$ in MWh:

$ sum_k delta_k^"act" r_(g k t)^+ <= E_g^+, quad
  sum_k delta_k^"act" r_(g k t)^- <= E_g^-. $ <eq:reservequalification>

These qualifications apply independently to each interval. They are not a
consumable reservoir inventory and remain unchanged at restart. Capacity
operating points add no flow or energy activation to nominal water balances.
They do not re-solve tunnel losses, storage evolution, river transport or
environmental flows for an activated trajectory. Cascade activation requires
a separate treatment, such as the two-stage stochastic and robust models
studied by Naversen et al.~@naversen. A certificate here concerns only the
declared capacity model at scheduled node heads. Pumping reserves, nonspinning
starts/stops, frequency-response droop, forbidden-zone transitions and
reserve market purchases are outside its scope.

#block(breakable: false)[
= Economic objective

Generation at price $pi_t$ per MWh earns $pi_t Delta_t P_(g t)$; pumping
consumption incurs that amount. Let $sigma_g$ be the sign of the unit's plant
mode. Net electrical exchange is $sum_g sigma_g P_(g t)$.
Let $c^+,c^-$ be unit transition costs, $C^"switch"$ those of plants and rivers, $c^b$ nonnegative gate-movement costs,
$C_ell$ the cost @eq:limitcost of deviations from limit $ell$, and $v_i,v_r$ the values assigned
to water in reservoirs and reaches, per $"Mm"^3$. We maximize

$ cal(V) = & sum_t pi_t Delta_t sum_g sigma_g P_(g t)
  - sum_(g,t) (c_(g t)^+ s_(g t)^+ + c_(g t)^- s_(g t)^-) \
  & - sum_(e,t) c_(e t)^b abs(b_(e t) - b_(e,t-1))
  - sum_ell C_ell - C^"switch" \
  & + sum_i v_i (V_(i T) - V_(i 0)) + sum_r v_r (W_(r T) - W_(r 0)) \
  & + sum_(k,t) Delta_t (pi_(k t)^+ sum_g r_(g k t)^+
      + pi_(k t)^- sum_g r_(g k t)^-
      - c_k^"res" (sigma_(k t)^+ + sigma_(k t)^-)). $ <eq:objective>
]

Starts, stops and gate movements are charged once per event, without a duration
multiplier, since the wear of a start does not depend on how long the unit then
runs. The first movement of a gate is free if its past opening is unknown.
Without the storage and inventory terms the best schedule would draw every
reservoir down as far as its limits allow by the end of the horizon, because
water left behind would earn nothing. The reservoir-storage and reach-inventory terms therefore value
changes in stored water. A late release can still have value downstream after
the horizon ends. The terminal values $v_i,v_r$ are inputs that account for
this later use.
Reserve prices $pi_(k t)^(plus.minus)$ and positive optional shortfall costs
$c_k^"res"$ are currency per MW-hour. Allocated MW earns capacity price
times interval hours, without implying actual activation energy. Reserve requirements without a
shortfall cost have no shortfall.

An energy value $e_i$ in currency per MWh can be converted at a supplied
reference net head and combined efficiency:

$ f_i=2.725 h_i^"ref" eta_i^"ref", quad
  v_i=e_i f_i+v_i^"downstream". $ <eq:energyvalue>

$f_i$ is MWh per $"Mm"^3$. The downstream term includes only opportunities
not already represented by $f_i$. Water that has passed one station retains
only its remaining opportunities. Heads, efficiencies, paths and exchange
rates are not inferred. All monetary inputs use one currency.
These constants describe future use; they are not marginal values calculated
by optimization. Historical transit is included in $W_(r 0)$, and subtracting
initial inventory values preserves additive accounting across restart.

Subtracting the values of the
initial inventories removes a constant from the reported objective and
leaves the optimal decisions unchanged.

== Coupled terminal income

A constant value per cubic metre ignores that the reservoirs of a watercourse
compete for the same future prices, and that a cubic metre is worth less when
the reservoir is nearly full. Long-term hydro planning commonly represents
future operating costs by a family of affine cuts~@pereira. In a revenue maximization model
the corresponding continuation income is concave. Straum accepts
the cut coefficients as inputs, following the price-dependent convention
in the SHOP documentation~@shop. The short-term solve takes these
coefficients as given throughout the horizon.

For each disjoint group of reservoirs, replace its scalar storage terms
in @eq:objective by $W(V_T)-W(V_0)$. At price level $p$ define

$ W_p (V) = min_k (a_(p k) + sum_i m_(p k i)(V_i - V_(p k i)^"ref")
  + sum_j d_(p k j) I_j). $

Here $I_j$ is natural inflow in the last week, extrapolated at the
observed mean rate if the horizon is shorter. Use million cubic metres
for the volumes in this equation. The duration-weighted electricity
price over the same interval selects the two adjacent levels. Their
linear interpolation weights $w_p$ give $W=sum_p w_p W_p$. A single
level has weight one, as does the nearest level outside the price grid.

For each selected level maximize the weighted contribution of one income
variable subject to an upper bound for every affine cut at that level.
At positive weight the variable attains the minimum. Thus the commitment
and continuous problems represent the same piecewise linear function
even when different cuts bind at neighboring prices. A single affine
cut can enter the objective directly. For numerical scaling subtract
$W_p (V_0)$ first. The absolute change is bounded by the largest sum over
reservoirs of absolute slope times storage range for any one cut, since
the minimum cannot change by more than the largest individual change.
Independent replay evaluates the minima directly.

A reach can use its destination's slope on the initially binding cut
at each price, averaged with the same weights. The first binding cut
breaks ties. Reach inventory remains separate from reservoir volume.

= Solving the model and checking a schedule
<sec:solution>

The model mixes discrete decisions, such as which units run, with nonlinear
laws of pressure and power. With the decisions fixed, the laws are smooth and a
local method finds a good dispatch quickly. The laws are not convex, however, so
a local optimum does not show how much a better plan could earn. The number of
plans also grows exponentially with the number of units and intervals. We
therefore divide the work into three parts.

Straum searches the discrete decisions by branch and bound. SCIP~@scip
manages a tree over unit states, river states and tunnel gate positions.
A linear relaxation that conserves energy bounds the income of each
subtree, so that whole sets of plans can be discarded without dispatching any
of them. Nonlinear dispatch values each complete plan: it holds the
discrete choices fixed and adjusts flows, outlet openings and reserve
allocations. Its equations use the time steps of the solve, between which a
schedule can still cross a limit (@sec:examples). Independent integration
on finer steps therefore checks the
controls against the physical limits and estimates the time discretization
error. Only a schedule that passes both checks counts as verified.

== Initialization and commitment search

A schedule revised during the day usually changes little from the one before.
Its controls therefore provide a starting trajectory after reconstruction
with the current inputs. Without an earlier schedule, the first plans come from
the search itself.

Each node of the tree has fixed some decisions and narrowed some ranges, and
needs a bound. A linear program suits this: after a branch changes a few
ranges, it can be solved again from the previous solution. The search
relaxation is a linear program with the integer decisions of the operating
grid. It contains the water balances, river transport,
operating limits, reserves and costs. In place of the pressure equations it
carries the balance of mechanical energy derived in @sec:energy, whose
inequalities hold for every physical schedule. At each node we solve this
program and proceed in one of four ways, always at the node with the highest bound,
since only that one limits the result.

+ If its value does not exceed the best verified income plus the requested
  gap, no plan below the node can improve on that income by more, and we
  discard the node.
+ If its solution violates the friction or turbine laws, we add the tangent
  planes it violates, and if it breaks a law of @sec:energy for stored energy, a
  product of flow and head, or friction, planes that are closer on the ranges of the
  node. We solve again as long as this lowers the bound by more than the laws may
  overstate it. All these laws together may overstate income by a tenth of the
  requested gap, divided equally among them.
+ Otherwise we branch on a fractional decision. When none is left we
  submit the plan to nonlinear dispatch.
+ If a gap was requested and a law still errs by more than its part, we halve the
  range of a volume, flow or head below the plan. For each such range we draw the
  planes again on the half that holds the solution. The income by which they cut
  off the solution, summed over the laws, tells what the division gains at least there,
  and we take the range with the largest sum. If no division cuts off the solution, we
  take the range whose laws err by the most income. Otherwise, or if another plan left with
  a bound as high, the plan leaves the tree and its bound stays in the reported gap.

An error of a law is counted as income at the highest price. An error in head counts
for the flow that moves at that head in the solution, so it costs nothing where no water
flows.

The income that decides whether a node is discarded is that of the plan's controls on
the time steps of the case, which the bound concerns. A schedule that needs
finer steps to keep a limit may win the search but does not end it.

Before solving the program we tighten the range of each variable from the
rows that contain it, as in @belotti2010, and round the range of a decision
to whole values. This excludes, for example, operating hours for which a
small forebay cannot hold enough water. Rows that no point within the ranges
can violate are left out.

Equal units of one plant can trade places without changing income, so a tree
would examine the same plan several times. We let them start in one fixed
order, as long as every rule and reserve group treats them alike, and proceed
in the same way with equal plants on equal pipes.

Before the tree starts we solve the program and add violated tangent planes
repeatedly. Until the planes are in place, a solution only shows where to cut
and which plan to try. The first program is therefore solved to a relative
accuracy of 1%, and each later one ten times as accurately, down to a tenth
of the requested gap. The bound holds at any accuracy, because it is computed
from the row prices alone.

A verified schedule narrows the volumes that a better one can reach
(@sec:narrowing). A search without a schedule therefore stops at the first
one it verifies and starts again on the volumes that the prices found so far leave.

The first plans come from the program itself, but its rows must hold for
every schedule and so leave the flow $Q$ of a tunnel a range at given heads
$h_a$ and $h_b$. Over many days a plan could then count on water that never
arrives, or fill a reservoir that spills. We therefore simulate the discharges
of the continuous solution and write the law $R Q abs(Q) = D(h_a, h_b)$ near
the simulated heads $h^circle.small$. These discharges balance the water of
every reservoir, although a unit may run below its least flow. Rounded to a
plan they would not: a small forebay below a delayed river would fill far
beyond its capacity, and no plan obeys laws written near such heads. The same
happens if the continuous solution counts on more water than a tunnel can carry
and the simulation empties the lake below. If the first rounded plan contradicts
the laws, we therefore solve the program with these laws, whose flows are
possible, and write them again near that simulation. The
driving head $D$ is $h_a - h_b$ in a submerged tunnel. Let
$D^circle.small$ be its simulated value and $Q^circle.small$ the flow that it
drives through resistance $R$. The residual for the changes is

$ r(R) = D - D^circle.small - S (Q - Q^circle.small),
  quad S = (ell(Q^circle.small + rho) - ell(Q^circle.small - rho)) / (2 rho),
  quad ell(q) = R q abs(q), $

with $D$ linear in the heads. The level of a reservoir changes with its volume
along the tangent of the level curve, and the head of a junction is a free
column. For a passage $R$ is $1\/G$ of the full section and $D = R Q abs(Q)$ with
the discharge $Q(h_a, h_b)$ of the law at the given opening. The mean slope $S$ over flows within $rho$, a tenth of the largest
flow, equals the tangent away from rest. At rest the tangent is zero and would
not limit the flow. A tunnel without a gate decision has $r(R) = 0$. In
general, let $w = 1$ where a gate position is chosen, $sigma$ be the sign of
$D^circle.small$, and $M$ exceed the residual of a position without flow. The
widest and narrowest openings then give

$ sigma r(R_min) >= -M (1 - w), quad sigma r(R_max) <= M (1 - w). $

The mean flow of a step can keep within the capacity $C$ of the tunnel when the
flow at the start or end does not. Between reservoirs, a position of a gate with
a choice must therefore also satisfy

$ abs(D) <= R_max C^2 + M (1 - w) $

at the volumes at both ends of the step.

The plan thus chooses the flow through an adjustable gate, and the opening $b$
follows from $R(b) = D \/ (Q abs(Q))$. In a passage it is the opening whose law
passes $Q$ between the two heads.

The program also overstates the power of a unit, most of all at partial load.
At the simulated heads the power is a curve $P(q)$ in the discharge alone. We
bound it by the lines $s q + c$ of its upper concave envelope over the
operating range, and move them with the net head $n$,

$ P <= s q + c u + (partial P) / (partial n) (Delta h_"source" - Delta h_"outlet")
  + M (1 - u), $

where $Delta h$ are the changes from the simulated heads and $u = 1$ while the
unit runs. Here $M$ exceeds the head term, so the rows do not limit the heads
while the unit rests. A running unit pays for the head that its own flow and
that of its neighbours remove.

A small reservoir below a delayed river can pass a limit within a step although
its storage is allowed at both ends and at the sampled times between them. Each delay moves a constant release into a
piecewise linear inflow, so storage within a step is a piecewise quadratic
curve. Each piece lies between its smallest and largest Bernstein coefficients,
and we limit these.

The rows for tunnels, units and storage within steps are approximate or stricter
than the physics. They guide the completion of a plan only and never enter the
bound.

To complete a plan we fix the decisions in turn, those closest to a whole value
first, and tighten the ranges after each. Decisions can contradict each other. A
unit must run throughout, for example, if the pond below it cannot bridge a
stop. Some row $sum_j a_j x_j <= b$ then has no point within the ranges. Each of
these ranges follows from an earlier row and earlier ranges. Going back along
these reasons gives sets $D_1$ and $D_0$ of decisions fixed at one and zero that
cannot be taken together, so that every plan obeys

$ sum_(j in D_1) z_j - sum_(j in D_0) z_j <= abs(D_1) - 1. $

We add this row and withdraw decisions back to where it settles one of them the
other way. This is the conflict analysis of @achterberg.

Once all decisions are fixed we solve the program for flows and storage. If it
has no solution, its multipliers $lambda$ combine the rows into a single one,
$ sum_j (A^top lambda)_j x_j <= b^top lambda, $
that no point within the ranges obeys. We verify this in the original numbers,
drop the smallest terms while the contradiction remains, and learn from this row
as from any other. All decisions are withdrawn. The next starting point obeys
the learned rows and has the states nearest to those $overline(z)$ of the
rejected plan,

$ min sum_(j: overline(z)_j=1) (1-z_j) + sum_(j: overline(z)_j=0) z_j, $

so that the plan changes only where it has to. This is the feasibility pump of
@feasibility-pump. The decisions of the latest contradiction are then taken
first. There are finitely many sets of decisions, so the completion ends with a
plan or with the proof that these rows allow none, unless time runs out or a
linear program cannot be solved.

These plans supply an early schedule while the tree is being prepared. Rounding by
tightening ranges alone takes the least time and usually gives most of the income.
The processors therefore round every solution, the latest and thus closest first,
and complete the last one rounded once nothing else waits. In the
tree, idle processors do the same with the solutions of its nodes. Many
of these solutions are near the same plan. Every plan dispatched so far is
therefore excluded by the row below, so that each completion gives a new one.
The rows near the simulated trajectory do not hold far from it. If they allow no
new plan, we complete the solution without them.

Where many units run at a fraction, rounding all of them at once gives a poor
plan. A search that starts from a schedule therefore also improves one station at a time. A
station holds the units of one plant, with equal units on equal pipes. We fix the
on/off states of all other stations at those of the best schedule, solve the program,
round the units left free and dispatch the plan. If the program earns no more than the
schedule, this station cannot improve it alone. The stations take turns until each
has tried the best schedule. New solutions are still rounded meanwhile, but
completions near the relaxation wait. This is a
large neighbourhood search as in @blom2026, where mine plans are improved by leaving some
decisions free and fixing the others as in the best plan, on several threads.

Several plans are dispatched at once, one on each processor besides the one
that searches the tree. The starting point of a dispatch is the relaxation's own trajectory, which already respects
friction and the loss of head as reservoirs empty. Each verified income
on the time steps of the case raises the value that a node must exceed.

Once division stops, a dispatched plan leaves its subtree. Let $z$ collect the binary decisions
and $overline(z)$ their values in the plan. The inequality

$ sum_(j: overline(z)_j=1) (1-z_j) + sum_(j: overline(z)_j=0) z_j >= 1 $

removes that plan alone. Dispatch finds a local optimum, so we cannot
conclude that no better schedule exists with the same decisions. The
relaxation value of the node therefore stays in the reported upper bound.
An unsuccessful dispatch proves nothing about the plan either, and its
node's value stays in the bound likewise.

The search ends when every node is discarded or the time allowance is
spent. A schedule verified only as a quick first solution is then
dispatched to optimality from its reconstructed controls.

== Nonlinear dispatch

Once the on/off states, river states and gate positions are fixed, the model is
smooth. What remains is to choose the flows, openings and reserve allocations
that earn the most within the limits. This nonlinear program has many variables
but few couplings: each law relates a few quantities at nearby times. We solve
it by trust-region sequential quadratic programming (SQP)~@nocedal[ch. 18]. At
each point we linearize the laws and limits, find the step that a quadratic
model of income recommends within a trust region, simulate that step and judge
the result. Three requirements lead to this method.

_Every point must be a schedule._ A solve that runs out of time must still
return the best schedule it has found. A method that treats the whole program
at once, such as an interior-point method, usually meets the equations only as
it converges, so a solve stopped early has no schedule to return. A sequential
method takes separate steps, and we replace each by the trajectory that its
controls produce (@sec:simulated-steps). Every point that the solve compares is
then a physical schedule, and the last one within the limits can be returned
when time runs out.

_A linearization holds only nearby._ The laws are linearized at the current
point, and their error grows with the square of the step. The trust region
states how far a step may go before that error is checked: each quantity may
move by at most $Delta$ of its range. In the maximum norm this region is a box,
which the quadratic program treats as bounds on its variables at almost no cost
(@sec:quadratic-solver). The income that the simulated step realizes, compared
with the income that the model predicted, decides whether we accept the step
and how $Delta$ changes (@sec:income-limits).

_Returns diminish._ With a linear model of income each step would be a linear
program. Its solution lies at a corner: in every direction that no limit fixes
and income favours, the step runs to the edge of the trust region, and the
radius alone decides how much water moves. The physics gives a better answer. Friction in a tunnel and
losses in a machine grow with the square of the flow, and turbine efficiency
falls on either side of its best point, so each further cubic metre through the
same path earns less. The curvature of these laws, weighted by their
multipliers, ends the step where moving more water stops paying. Without
curvature the radius has to find that distance by trial, and each rejected trial
costs a simulation. How much this matters depends on the number of directions
that the limits leave free. Where few limits bind, curvature decides nearly every
step. Where storage, flow and power limits fix most flows, a linear program
gives nearly the same step.

Curvature also tells a solve when to stop. Dispatch optimizes income only as
far as its use requires (@sec:refinement), so it needs a bound on the gain that
is still available. With curvature, a step that the trust region does not limit
is the best step of any length under the model, and its predicted gain is that
bound. A linear model predicts a gain in proportion to the radius wherever its
slope does not vanish. It can only bound what remains by that slope across the
whole range, and stops only near a point where the slope is zero.

Curvature has a cost while limits are violated. A violated limit then has a
slack, and its multiplier is the price of that slack, which the quadratic term
of the penalty raises with the violation that the step leaves. Far outside the
limits these multipliers exceed any price of income, and so does the curvature
that they carry into the next model. A restoring step then removes less of the
violation than the linearized limits allow, and a start far outside the limits
can take many such steps.

Most equations define one quantity from a few others, such as power from flow
and head, or the flow of a river reach from the release above it. Before each
program we substitute these definitions, $d = c + T s$, so that only the
remaining coordinates $s$ are unknown. Each equation removed takes one unknown
and one multiplier out of the system that PIQP~@piqp factorizes in every
iteration. Substitution can also add entries to that system. We therefore
eliminate an equation only where it adds few entries and does not amplify
coefficients. We never eliminate along the water balances of consecutive times,
which would tie every time to all earlier ones. The limits of an eliminated
quantity become rows in $s$, and fixed variables leave the program.
Back-substitution recovers the full step and the multipliers of the eliminated
equations.

The linearized limits may allow no step within the radius, for example where
the current point exceeds a limit by more than $Delta$. We then add slacks to
the limits and price them with linear and quadratic terms, so that the program
reduces the violation as far as it can. An equation of the physics that holds
at the current point gets no slack, since taking no step satisfies it. With a
slack the program would break the power law, for example, to obey a power
limit, and the simulation that follows would undo the step. Slacks have another
cost: with them the program obeys a limit only where the price of its violation
exceeds what violating it would earn. When every limit can be met within the
radius we therefore solve without slacks, and add them only if no solution is
found.

Few operating limits restrict any one step, yet each would enlarge the system
that PIQP factorizes. The solve therefore starts from the limits near the
current point and those that restricted the previous step. While its solution
crosses another limit, we add the limits near that solution and solve again. A
solution that crosses no omitted limit is optimal for the program with all of
them, because omitting limits can only enlarge the set of allowed steps.
@sec:quadratic-solver explains why PIQP suits these programs.

For a step $d=c+T s$, the reduced quadratic model has constant term
$nabla f^top c + c^top H c / 2$, where $H$ is the convex model of the
Lagrangian Hessian described next.
This term drops out of the minimization. It enters the predicted gain
because the current point corresponds to $d=0$, whereas $s=0$ gives
the particular step $c$.

PIQP solves convex programs only, so the matrix of the model must be positive
semidefinite. The Hessian of the Lagrangian is not. The pressure equation of an
adjustable gate, $Delta H b \/ R_e = Q abs(Q)$ (@sec:simulated-steps), contains
the product of head difference and opening, whose curvature is a saddle. Any
law bends one way or the other depending on the sign of its multiplier. A
common repair adds to the diagonal until the assembled matrix is positive
definite. The shift must outweigh the most negative curvature in the matrix, and
it also bends directions that had no negative curvature. Steps then shorten
where the model was right.

We use instead that the Lagrangian Hessian is a sum of small
terms, one for each physical law. Law $k$ enters a constraint with weight
$w_k$ and multiplier $lambda_k$ as $w_k f_k (A_k x + b_k)$, where $f_k$ has at
most three inputs, so
$ nabla^2 L = sum_k A_k^top B_k A_k, quad B_k = lambda_k w_k nabla^2 f_k. $
Let $B_k^+$ be the positive semidefinite part of $B_k$, obtained by setting
its negative eigenvalues to zero. We compute it with each input scaled by the
norm of its row in $A_k$. In any such scaling both $B_k^+$ and
$B_k^+ - B_k$ are positive semidefinite. The remaining algebraic rows contribute an additional
matrix, which we split into independent diagonal blocks and project in the
same way. The model Hessian is $H = sum_k A_k^top B_k^+ A_k$. It has three
properties:
+ $H$ is positive semidefinite, and so is $T^top H T$ for every elimination
  $T$. The quadratic subproblem is convex without any bound on the
  eigenvalues of the assembled matrix.
+ $H - nabla^2 L = sum_k A_k^top (B_k^+ - B_k) A_k$ is positive semidefinite.
  The model never underestimates the curvature of the Lagrangian, so it
  never promises more gain than the exact second-order model of the
  same step.
+ $H$ has the sparsity of $nabla^2 L$, and equals it where every
  law is convex in the sense of its multiplier.
The projection can discard negative curvature that the active constraints
would have compensated. Convergence near such a solution is linear rather
than quadratic. A small multiple of the identity makes the reduced matrix
positive definite, so that the best step is unique even where income does not
change, as when water moves between two hours of equal price. At the largest
step it costs less than a millionth of what the largest machine earns in one
interval, for each variable. Where a second derivative is infinite, as for some rating
curves at the crest, the law contributes no curvature and the trust region
alone limits the step.

A trust region in the maximum norm treats all quantities alike, so they must be
measured alike. The solver sees no physical units. Variable $x_j$ with limits $[l_j, u_j]$
is counted as a share of its range, row $c_i$ as a share of its largest term
at the starting point, and income in units of the most that the largest
machine earns in one interval:
$
  x_j = (u_j - l_j) y_j, quad
  c_i / (max_j abs(partial c_i slash partial x_j) (u_j - l_j)), quad
  m = max_(g,t) abs(p_t) P_g^max Delta_t.
$ <eq:units-of-dispatch>
Within its limits, any quantity may then move by the trust radius as a share of its
range.
Income is not measured by its own largest derivative, which belongs to the
water stored in the largest lake. That value exceeds the stake in any
decision so much that real gains would look negligible.
The planning model measures income in the same unit $m$, discharge as a
share of the largest capacity, and head as a share of the drop between the
highest and lowest free surface. No scale is chosen by hand.

Dispatch can stop where no small change of the schedule reduces its
violation, although a feasible schedule exists. For example, less discharge can
raise power late in an interval when it keeps the forebay fuller by then.
Additional operating observations only add constraints and cannot free such
a point. Dispatch then reports a local infeasibility, and the search continues
with another plan.

All accuracies follow from the violation $epsilon$ of a scaled limit that
replay accepts. Dispatch satisfies its constraints to $epsilon slash 10$. Each
quadratic program satisfies its rows to $epsilon slash 1000$, because a storage
sums the errors of hundreds of water balances and must still obey its limits.
The error of a calculation then cannot decide the outcome of the one that uses
it. The objective of a quadratic program needs only a tenth of the accuracy that
is asked of the income, because its prediction decides when the solve ends.

Efficiency tables and outlet ratings are piecewise linear. Where the slope falls
at a knot, as past a turbine's best point, a tangent from either side lies above
the curve, so a linearization on one side overstates what a step across the
knot earns. Whenever such a knot of a turbine table lies within the trust radius
and the multipliers show that the lower slope costs income, we append an
auxiliary variable $w <= 0$ with the corresponding one-sided linear inequality,
so that the quadratic subproblem sees both slopes across the knot.
The same holds for the level knots of an outlet rating, where spill costs
more above the crest than below it. A single slope would instead predict
negative spill for a level that falls past the crest, which creates water.
The input of a law can be a combination $sum_j a_j x_j$, such as the mean level
over a step. The inequality then limits that combination.
The first program of a solve has no multipliers yet, so its Hessian lacks the
curvature of the constraints. It only provides them, and a second program at
the same point gives the first step.
A step that misses a bound or such a knot by no more than the error of the
subproblem lands on it exactly.
We reject steps for which PIQP reaches its iteration limit, since such a step
need not obey the linearized equations. The first-order test checks primal feasibility,
projected stationarity and the product of each inequality multiplier
with its slack. A solve that ends without passing it is reported as acceptable,
not optimal. If no step of any length helps at a point within the limits, we
report a stall.

For interval means and operating observations, the dispatch evaluator
uses the same sparse chain rule for tunnel and machine heads. The signed
tunnel loss $r q abs(q)$ has first derivative $2r abs(q)$ and second
derivative $2r "sign"(q)$ away from zero. We use zero curvature at zero
flow. For the larger of the receiving level and a sill we use the
symmetric slope $1/2$ at contact and zero curvature. These are numerical
choices at nonsmooth points. Machine loss $k q^2$ has curvature $2k$.

=== Proximal interior-point method
<sec:quadratic-solver>

Dispatch and the pricing of the relaxation in @sec:pricing both solve programs
of the form

$ min_x 1/2 x^top P x + g^top x quad "with" quad A x = b, quad
  h_l <= G x <= h_u, quad l <= x <= u. $ <eq:quadratic-program>

In dispatch $P$ is the reduced model Hessian with its small multiple of the
identity. In pricing $P = 0$. Every variable other than a slack has two finite
limits, from its physical range and in dispatch also from the trust region.
Three features of these programs decide the choice of solver. Along some
directions they have little or no curvature. Their limits are many, and some
are nearly parallel. They come in long sequences whose nonzeros stay in the
same positions. The rest of this section shows how PIQP meets each.

An interior-point method keeps a distance $v > 0$ to each limit and a multiplier
$z > 0$, and lets the products $v z$ tend to zero. Each iteration solves a linear
system for the changes of $x$ and of the multipliers. Its matrix is

$ K_0 = mat(P + Sigma, A^top, G^top; A, 0, 0; G, 0, -D), $

where the diagonal matrices $Sigma$ and $D$ hold the limits of the variables
and of the rows. Suppose that at the solution each limit has either a
positive distance or a positive multiplier. Then $Sigma_j$ tends to zero for
every variable $j$ away from its limits, and $D_i$ for every binding row $i$. Let
$F$ be the set of these variables, and let $B$ consist of the equations and binding
rows, restricted to $F$. What remains to be solved for them tends to

$ mat(P_(F F), B^top; B, 0). $

As $P$ is positive semidefinite, this matrix is invertible exactly if the rows of
$B$ are independent and $x^top P_(F F) x > 0$ for every $x != 0$ with $B x = 0$.
Our programs can violate both conditions. Limits observed at neighbouring times are
nearly parallel, and several can bind at once. Income is linear in power, and
between two hours with the same price water can often be moved without changing
it. Along such a change the objective has no curvature in pricing. In dispatch
the change also passes through the losses and efficiencies of the units, which
bend it unless they are linear along it. Where they are, only the curvature of
the small multiple of the identity remains, and one such direction is enough.
$K_0$ then approaches a singular matrix, and rounding errors in the step can grow.

PIQP applies the interior-point method to the proximal method of
multipliers~@pougkakiotis2021. It penalizes the distance of $x$ from a reference
$xi$ and that of the multipliers from references such as $eta$ for the
multipliers $y$ of the equations. With $rho, delta > 0$ the optimality conditions
become

$ P x + g + rho (x - xi) + A^top y + G^top z_G + z_x = 0, quad
  A x - b = delta (y - eta), $ <eq:proximal-conditions>

where $z_G$ and $z_x$ are the multipliers of the upper limits minus those of the
lower limits. The limits are relaxed like the equations. The matrix is now

$ K = mat(P + rho I + Sigma, A^top, G^top; A, -delta I, 0; G, 0, -D), quad
  Sigma_j = sum_(k in cal(L)_j) 1 / (delta + v_k \/ z_k), quad
  1 / D_i = sum_(k in cal(L)_i) 1 / (delta + v_k \/ z_k), $ <eq:proximal-matrix>

with $cal(L)_j$ the finite limits of variable $j$ and $cal(L)_i$ those of row $i$.
Four properties suit it to @eq:quadratic-program.

_Every system can be solved._ Let $J$ be the diagonal matrix with $1$ for the
variables and $-1$ for the multipliers. In $w^top J K w$ the terms with $A$ and
$G$ cancel. Since a row has at most two limits, $D_i >= delta \/ 2$, and

$ norm(w) norm(K w) >= w^top J K w >= min(rho, delta \/ 2) norm(w)^2,
  quad "so" quad norm(K^(-1)) <= 1 / min(rho, delta \/ 2). $

This holds for dependent rows and for $P = 0$. PIQP keeps $rho$ and $delta$ above a
fixed lower limit, so the bound stays finite as $v z -> 0$.

_The regularization does not move the solution._ PIQP sets $xi$ and $eta$ to
recent values of $x$ and $y$. When the iteration comes to rest, $x = xi$ and
$y = eta$, and @eq:proximal-conditions are the exact conditions for
@eq:quadratic-program, whatever the values of $rho$ and $delta$. $K$ is therefore
the right matrix for the step. A method that adds a matrix $E$ to $K_0$ only to
factorize it solves $(K_0 + E) w = r$ instead of $K_0 w = r$. It has to remove the
difference by iterative refinement, with at least one more solution of the
system each time. PIQP refines only after a factorization has failed.

_The order of elimination is free._ The blocks of $K$ for the variables and for
the multipliers are positive and negative definite. For such a quasidefinite
matrix a factorization $L Lambda L^top$ with diagonal $Lambda$ exists in every
order of the unknowns~@vanderbei1995. The order can thus be chosen once,
from the positions of the nonzero entries alone and so that $L$ stays sparse. It
serves for all iterations, and for further programs until these positions change,
as when rows are added. A law couples quantities at one time, a water balance those of
consecutive times, and a river those within its travel time. If, sorted by time,
no two coupled unknowns are more than $beta$ places apart, $L$ has at most
$beta$ entries below the diagonal in each column. For $N$ unknowns the
factorization takes at most of the order of $N beta^2$ operations. For a given
watercourse and time step $beta$ does not depend on the horizon, so the cost
grows only linearly with it.

_Limits are almost free._ The limits of a variable only add to the diagonal of
$K$, and both limits of a row share one unknown. The system has one unknown per
variable, equation and row. If every limit of a variable were a row of its own,
there would be up to two more for each variable.

PIQP lowers $rho$ and $delta$ by heuristic rules, for which the convergence proof
of @pougkakiotis2021 does not hold step by step~@piqp. Our results do not rest on
it. Simulation checks every step of dispatch, and any prices give a valid
bound.

=== Simulated steps
<sec:simulated-steps>

A step $d$ of the quadratic program satisfies the linearized equations. The
nonlinear ones then hold only up to an error of order $norm(d)^2$. We remove
this error by physics instead of by optimization. The controls of $x + d$
determine a trajectory, which hydraulic replay computes. The remaining
variables, such as power and the heads and flows at operating observations,
follow from their own equations. We order these equations into blocks
$c_B (x) = l_B$ with as many unknowns $x_B$ as equations and solve each by
$ x_B <- x_B + ((partial c_B) / (partial x_B))^(-1) (l_B - c_B (x)) $
with derivatives at the current $x$, which is Newton's method.
Most blocks are a single equation. Tunnels that meet at a junction form
larger ones. The controls of $x + d$ are first moved into their own limits, so
that the simulation always describes something the operator can do.

The starting point is simulated in the same way. Every point the solver
compares is thus a physical trajectory. Its violation $v(x)$, the sum by which
it exceeds scaled operating limits, has the same meaning at all of them. A plan
from linear equations that was not simulated would hide its error in the
equations, and an honest first step would look like a deterioration.

The pressure equation of an adjustable gate also holds only to first order, and
either its flow or its position must take the error. Another flow moves water,
which other limits and income feel. Another position costs nothing. Before each
replay we therefore set the position of each gate to the one that passes the
planned flows $Q_t$ under the heads of the hydraulic steps for which it is
held,
$ R(b) sum_t Q_t^2 = sum_t "sign"(Q_t) (Delta H)_t. $
In the quadratic program the pressure equation reads $Delta H slash R(b) = Q
abs(Q)$. With $R(b) = R_e \/ b$ its left side is linear in $b$. The
equivalent $Delta H = R(b) Q abs(Q)$, linearized at $b$, would give a
negative resistance for a position beyond $2 b$, and with it flow towards the
higher head.

=== Passages <sec:passage-steps>

The same applies to a gate in a passage, with @eq:passage-residual instead of
@eq:tunnel. Each side of @eq:passage-residual is a law with three inputs: a level,
$Q$ and $b$. Three points differ from a tunnel that always flows full.

_A gate above the water._ While the edge does not touch the water, $b$ has no
influence, and on contact its slope is still zero. A search that starts there
would never lower the gate. In the linearized equation we therefore let the flow
at given levels change at least in proportion to $b$. For $Q > 0$ and the needed
level $D = T(H_0)$ this means

$ (partial D) / (partial b) <- min((partial D) / (partial b),
  -Q / b (partial D) / (partial Q)). $

The equation itself remains exact, because the position follows from the planned
flows before each replay. The optimum is also the same. Let $lambda$ be the
multiplier of the equation and $s != 0$ the slope in $b$. Where a gate is free to
move and its position costs nothing, stationarity requires $lambda s = 0$, and
hence $lambda = 0$ for every such $s$. If one position is held over several
hydraulic steps, or its changes cost money, the condition holds only
approximately.

_A dry passage._ All slopes of @eq:passage-residual vanish at $Q = 0$ between
levels below the sill, and the linearized equation would leave $Q$ free. We
take the loss as linear below a thousandth of the flow that loses 1 m in the full
passage. The solver scales this equation by at least 1 m. In units of the
vanishing slopes it would ask for more than the $10^(-9)$ m to which
reconstruction solves it.

_Curvature._ The needed level bends without bound as the water approaches a floor.
We leave passages out of the model Hessian $H$. It stays positive semidefinite but
can underestimate the curvature there; the comparison of predicted and realized
income then shortens the step.

=== Income and limits
<sec:income-limits>

A step serves two aims that can conflict: it should raise income, and it should
keep or restore the limits. Methods differ in how they weigh the two. A merit
function adds the violation to income at a price, which must be high enough for
the limits to hold and low enough not to block steps that earn. A filter
accepts a step that improves on every earlier point in income or in violation,
and keeps a list of these points. The funnel method of Kiessling
et al.~@funnel needs neither a price nor a list, only one bound on the
violation.

Let $m$ be the income that the quadratic model predicts for a step from $x$ to
the simulated point $y$, and $f$ negative income. One loop raises income and
restores limits. A single comparison decides which of the two a step does:
+ If $m > v(x)$, the step _earns_. We accept it if it realizes a tenth of the
  prediction, $f(x) - f(y) >= m slash 10$, and $v(y) <= omega$.
+ Otherwise it _restores_. We accept it if it realizes a tenth of the
  predicted reduction of $v$. Then $omega <- min(omega, (v(x) + v(y)) slash 2)$.
The bound $omega$ starts at $max(1, v(x_0))$, where 1 is the whole range of one
quantity. An earning step may thus leave the limits for a while, but each
restoring step narrows how far. For a trust-region solver with this rule
Kiessling et al. prove
convergence from any start, either to a point that satisfies the first-order
conditions or to one where the violation is locally smallest. Their proof does
not cover the simulation of each step.

The radius $Delta$ is a share of the distance that a quantity may have to cover.
For a quantity that exceeds its limits by $e$ of its ranges we allow steps up to
$Delta (1 + e)$. Such excesses are large. A pond that holds the flow of one
minute ends a week with unequal inflow and outflow thousands of times its volume
beyond its limits, although the water balance is linear and one step can restore
it. The radius starts at 1, where every quantity can reach any value within its
limits from wherever it starts. It doubles when a
step at the radius realizes at least three quarters of the prediction, and
shrinks to a quarter of the step after a rejection or below one quarter. If
the limits cannot be restored from where an earning step left them, we return
to the last point within them, halve $omega$ and shorten the step. A solve
therefore never ends with less than its best schedule.

The solve is _settled_ when the best step would change income and violation
together by no more than the requested accuracy, or when the step is shorter
than the error of the equations. It then _lands_: we minimize $norm(s)^2 slash 2$
in the remaining step coordinates under the same linearized limits. This makes
the smallest change that obeys them. Since the laws are linearized anew at each
point, every such step leaves a violation of the order of the previous one
squared, and one or two suffice. A time limit also starts the landing, while
there is time for it. When finer time steps move the limits of a dispatched
schedule slightly, or replay finds a violated limit that the program did not
contain, the next solve lands without earning first.

If a point satisfies every constraint but replay finds a violated limit, the
program lacks an operating observation at that crossing. We return the point
so that the observation can be added, and keep the last verified schedule.

=== Redundant constraints

When two affine rows have the same coefficients, they bound the same quantity.
We intersect their allowed intervals before solving. This removes redundant
rows without changing the feasible set~@fourer_gay_presolve.

The release law of a river below a gated opening has the form
$R=I+alpha F(Z)$. Here $I>=0$ is natural river inflow, $alpha>=0$ is
the opening and $F(Z)>=0$ the discharge per opening on the permitted
head range. It already implies $R>=I$. Local dispatch therefore omits
this additional lower bound. To see why duplication matters, consider a dry
spillway with $I=0$: its law requires $R=0$, while an explicit $R>=0$ supplies a second
active restriction in the same direction. Redundant active constraints can
make multipliers nonunique and impair interior-point iterations; related
strict-feasibility difficulties occur even in linear programming~@im_wolkowicz.
Zero arrival minima are omitted too, since nonnegative released water and
transfer weights already imply them. Positive environmental requirements,
and capacity limits remain in the model. These are
algebraic reductions of the same physical problem.

Limits on the same quantity can also come from different parts of the model,
such as a minimum release and the capacity of the river below. If the two are
equal, the pair $R>=ell$ and $R<=ell$ has no interior and its multipliers can
grow without limit while their difference stays the same. We therefore
intersect the limits of rows with proportional coefficients before dispatch.
Equal limits then become one equation with one finite multiplier.

An opening can also be dry throughout an operating interval. Suppose
the maximum permitted level $Z_max$ is the spill crest and the rating
curve is nonnegative and nondecreasing. Then $F(Z_max)=0$ implies
$F(Z)=0$ for every feasible level, including the mean over each hydraulic
step. We fix the discharge $R-I$ to zero before differentiation.
Using the rising segment at the crest would predict negative spill
for a falling level. This would create water in the linearized balance
and distort its marginal value.

A commanded withdrawal has one variable for each operating interval, not one for
each hydraulic step. With natural inflow $I$ and capacity $C$ its range is
$0<=d<=C-I$.

== Storage constraints between decisions

A bound on income must hold for every schedule, including those whose arrivals
fill a reservoir between the edges of a step. The relaxation therefore
evaluates @eq:excursion at transport knots, where the arrival rate changes. Substituting the arrival volumes from @eq:transfer
bounds storage there without introducing an extra balance equation or
state variable at each knot. Between knots the polynomial path can
still turn. Replay therefore checks endpoints and interior extrema.
For affine arrival rates this requires only the stationary point of
a quadratic. The usable storage range caps the absolute tolerances
on volume and water balance, which is particularly important for
small forebays.

== Evaluating river transport

A volume or peak-flow constraint at a river junction can depend on many earlier
transport cells. Written directly, each such constraint would sum over all of
them, and the rows would grow long and dense. We represent this dependence
instead with two integrals on each control interval. Write $psi_(r j)(q)=q theta_(r j)(q)$ for the flow assigned to
reference response $j$, and let $q_r (s)$ be the declared constant entry flow
on each transport cell. For $s in [tau_t,tau_(t+1)]$, define

$ M_(r j t)^0(s) = kappa integral_(tau_t)^s psi_(r j)(q_r (u)) dif u, \
  M_(r j t)^1(s) = frac(kappa,Delta_t) integral_(tau_t)^s
    (u-tau_t) psi_(r j)(q_r (u)) dif u. $ <eq:referencemoments>

Both have units of volume and vanish at $tau_t$. Their increments on a cell
$[sigma_m,sigma_(m+1)]$ of length $epsilon_m$ are

$ Delta M_(r j t)^0 = kappa epsilon_m psi_(r j)(hat(R)_(r m)), quad
  Delta M_(r j t)^1 = frac((sigma_m+sigma_(m+1))/2-tau_t,Delta_t)
    Delta M_(r j t)^0. $ <eq:momentincrements>

These recurrences determine every integral value from the entry flows.
Introducing the integrals as auxiliary variables is an exact lifting~@lifting
of the interval transfer equations. A uniform delay bin gives a rectangular weight over release time for a rate
observation and a trapezoidal weight for a volume observation. Each piece is
affine, so differences of the two integrals evaluate it exactly. When an
observation window covers only part of a release interval, that part is
integrated analytically. Anchoring each control window keeps the
accumulated integrals local to that window. Source releases and fixed linear
mixtures retain direct transfer coefficients.

The global bounding formulation requires finite integral domains. Let $overline(psi)_(r j t)$ be the
maximum of $psi_(r j)(q)$ over $0<=q<=C_(r t)$. For $e=s-tau_t$, integration
of this upper bound gives

$ 0<=M_(r j t)^0(s)<=kappa e overline(psi)_(r j t), quad
  0<=M_(r j t)^1(s)<=frac(kappa e^2,2 Delta_t) overline(psi)_(r j t). $

This formulation is algebraically equivalent to the original interval transfer
equations. The error from approximating entry discharge by cell means is still
assessed at a finer transport resolution.

=== Eliminating affine junction flows

The flow that enters a reach below a river junction is no decision: it follows
linearly from the releases upstream. As a variable it would add an equation and
no freedom. Collect physical release variables in $q$. For a dispersed incoming reach,
write the vector of mean arrivals over the receiving cells as $b+A q$,
where $b$ contains the contribution of known history. If the next reach
applies an affine map $y=c+B r$ to those rates $r$, substitution gives

$ y = (c+B b) + (B A) q. $

The river graph between reservoirs is acyclic. Applying this identity in
upstream order removes the intermediate equalities and their variables.
The sparse coefficient maps sum all contributions from a given source.
For a held turbine discharge the source is its operating interval, even
when a finer hydraulic grid subdivides the interval. A pump whose flow
depends on pressure retains its separate hydraulic rates. Flow-dependent
delay partitions keep shared transfer columns to avoid repeating nonlinear
expressions. Substitution preserves the chosen quadrature. Long chains
can increase the number of coefficients in a single observation.

For a release $r=b+sum_j a_j q_j$ with $l_j <= q_j <= u_j$, the interval
with endpoints

$ b+sum_j min(a_j l_j, a_j u_j), quad b+sum_j max(a_j l_j, a_j u_j) $

contains every attainable value. If this interval lies within the capacity
limits, the corresponding rows are redundant in the bounding model.
For signed flows both limits must hold.

== Reconstructing the water trajectory

Dispatch satisfies its equations to its tolerances and on its own time steps.
The operator, however, can command only discharges and openings; the water
then flows as the laws dictate. To check what these commands would do, an
independent integration holds the selected unit discharges and openings
fixed and recovers the resulting water trajectory. At each interval, Newton's
method solves jointly for ending storage, junction heads, tunnel flows and
active outlet releases. Singular value decomposition handles deficient
rank in the linearized equations, including cycles with zero tunnel flow.
Forward-mode automatic differentiation computes the residual Jacobian, so
the derivatives always match the residual as programmed.
Dual-number work arrays are reused between Newton iterations.
Nonnegative outlet and pump flow domains are imposed on Newton trial iterates;
convergence still requires all the original equations. The jointly converged
flows are retained, since reevaluating separate outlet laws can disturb a
water balance by accumulating their rounding errors. With a delay
shorter than the interval, some current release arrives before the interval
ends and belongs in the same hydraulic
solve. Equation @eq:power then gives electrical output.

A group of junctions containing no prescribed head can admit a common head
shift. We use this freedom only when the shift preserves tunnel head differences
and every machine's working head. The chosen reference must satisfy the
absolute junction bounds, and every water balance is retained.

An intermediate head can also remain undetermined by the flow equations.
Its value affects generation. Two turbines in series carry the same discharge $Q$.
With constant overall efficiencies $eta_1$ and $eta_2$, upstream head $H_u$,
downstream head $H_d$ and intermediate head $h$, their combined power is

$ P_1 + P_2 = gamma Q (eta_1 (H_u-h) + eta_2 (h-H_d)). $

If the efficiencies differ, discharge alone does not determine this power.
The optimization selects the intermediate head as well as the discharge.
Replay uses the optimized junction heads as Newton starting values. It solves
the original hydraulic equations and checks the absolute head restrictions.

The nonlinear step need not have a unique solution. For example, a channel
can be passive at each reference level while its conductance decreases so
strongly with that level that the interval equations have several roots.
Newton convergence alone does not select the continuous physical trajectory.
Finer time steps are needed to assess such cases; a failed replay does not
establish mathematical infeasibility.

Even a constant channel conductance $K$ can cause coarse-grid overshoot.
With equal affine level slopes $s$, the difference $d$ in reservoir levels
obeys $d_"new"=(1-theta)/(1+theta) d_"old"$, where
$theta=kappa Delta K s$. For $theta>1$, the levels cross during a discrete
step; continuous passive equalization approaches equilibrium without crossing.

We accept a reconstructed schedule only if it satisfies the interval equations
and operating restrictions. We repeat the integration on a finer grid using
the same controls. Schedules and ramps are checked over their original
operating windows. We compare storage at the original vertices, total water,
cumulative arrivals and terminal inventory. Both grids can miss the same short
spill, because a lake that falls below a crest early in a step has a mean level
below it. For a free fall $D(V)$ and a volume that runs from $V_0$ to $V_1$ within a
step of length $T$ we therefore also require, by Simpson's rule on the finer grid,

$ T/6 abs(D(V_0) - 2 D((V_0+V_1)/2) + D(V_1)) <= epsilon_i. $

A step that fails is divided in the middle. A single absolute volume tolerance
can hide a large error in a small pond. We therefore use the reservoir's usable
volume to set a component tolerance,

$ epsilon_i = min(epsilon_V, epsilon_0 + epsilon_"rel"
    (V_i^"max" - V_i^"min")). $

Here $epsilon_0$ is a small absolute allowance for a fixed or nearly zero
storage range. We also compare endpoint levels, since the same volume error
can have different hydraulic effects in different reservoirs. With level
tolerance $epsilon_Z$ and relative objective tolerance $epsilon_(cal(V))$,
the reconstruction must satisfy

$ max_t abs(V_i^"fine" (tau_t) - V_(i t)) <= epsilon_i quad forall i, \
  max_(i,t) abs(Z_i (V_i^"fine" (tau_t)) - Z_i (V_(i t))) <= epsilon_Z, \
  max_r abs(W_r^"fine" (tau_T) - W_(r T)) <= epsilon_V, \
  abs(cal(V)^"fine" - cal(V)) <= epsilon_(cal(V)) max(1, abs(cal(V))). $ <eq:replaycriteria>

Where a flow-dependent reach projects its inlet, replay also refines that
projection without changing the operating intervals. First compare hydraulic
partitions with the same projection, then compare projections on the finer
hydraulic partition. The returned finer trajectory uses both refinements
and must satisfy the physical limits itself. If no reach projects an inlet,
there is no transport quadrature to refine.

Storage extrema and interpolation errors can indicate where to refine
hydraulics, but they do not force a new state at every river knot. Very close
events stay as algebraic observations instead: subtracting endpoint volumes
on a vanishingly short step cannot reliably recover a discharge. The final
check still sees the original polynomial wave.

=== Local hydraulic partitions

Short steps are needed where storage changes quickly relative to its range,
typically in a small forebay rather than a large lake. Shortening every step of
the watercourse would multiply its states for the sake of one reservoir.
Hydraulic refinement therefore acts on each pressure system separately, and it
preserves the operator's decision times. Let
$T_0 < dots < T_J$ be those times. Each connected pressure system $c$ has
its own partition $tau_(c,0) < dots < tau_(c,N_c)$ containing every $T_j$.
A tunnel, a level-difference channel or a fixed-speed pump couples the
pressure unknowns at its endpoints, so they use the same partition. An
adjustable turbine with held discharge couples the water balances and power
but not the instantaneous pressure equations. Prescribed boundary heads do
not couple pressure unknowns. River feedback cycles use a common partition.

For a reservoir $i$ on its local cell $[a,b]$, let $N_i (t)$ denote the net
flow excluding routed arrivals and let $A_r (a,b)$ denote the volume arriving
from reach $r$ in this cell. Its balance is

$ V_i (b)-V_i (a)=kappa integral_a^b N_i (t) dif t
    + sum_(r in cal(I)_i) A_r (a,b), $

where $cal(I)_i$ is the set of incoming reaches. The release and arrival
integrals need not use the same partition. Each arrival volume is computed
from the original release intervals and travel-time response in
the river transport equations, so a change in the receiving time grid neither creates nor
removes water. This use of interface flux integrals follows the conservation
principle of local-time finite volumes~@faille2008. Multirate discretization
has also been used in direct optimal control of mechanical systems~@lishkova2020.

Adjustable discharge, commitment and gate settings stay on the original
operating intervals; local cells are numerical states rather than additional
control decisions. At a plant between two pressure systems, intersect their
cells and evaluate machine power on each intersection $I$. Its energy in
operating interval $j$ is $sum_(I subset [T_j,T_(j+1)]) abs(I) P_g (I)$.
All these equations enter the same nonlinear optimization. The finer
partition of a small forebay need not introduce pressure states throughout
the rest of the watercourse.

Generated refinements reuse existing vertices within interpolation roundoff.
Supplied event times remain unchanged. This prevents artificial intervals when
arrival events and subdivisions are combined.

The equations above use one hydraulic cell per operating interval. On a finer
mesh, apply the physical equations to each cell and evaluate operating rules
on their declared windows. For example, with $cal(K)_j$ the cells of interval $j$,

$ overline(P)_(g j) = frac(sum_(k in cal(K)_j) Delta tau_k P_(g k), T_(j+1)-T_j),
  quad A_(r j) = sum_(k in cal(K)_j) A_(r k). $

Here the power cells are intersections of the two endpoint partitions, and
arrival volumes use the receiving partition (the emitting partition for
terminal reach observations).

For a generator without a power-dependent electrical efficiency curve,
electrical power is an explicit function of discharge and net head. If
there are no local reserve-activation equations requiring individual cell
powers, eliminate the latter and impose one work equation per operating
interval:

$ (T_(j+1)-T_j) overline(P)_(g j)
  = sum_(k in cal(K)_j) Delta tau_k gamma q_(g k) h_(g k)
     eta_g (q_(g k),h_(g k)). $

This still integrates nonlinear conversion on every hydraulic cell; it
does not replace the mean of the powers by the power at the mean head.
The cellwise power restrictions remain inequalities on the same work
expression. If bounds on discharge, head and efficiency already imply
these restrictions, no additional inequalities are needed.

Power schedules and scheduling ramps use the interval means. A capacity
limit needs a different check: power calculated from the interval head can be
below the limit even when instantaneous power exceeds it. At each hydraulic
vertex, prescribe reservoir levels $Z_i (V_i)$ and solve the tunnel pressure laws,
junction balances and unit conversion equations. Apply the unit, plant, tunnel
and pressure bounds to these algebraic states. Affine reservoir level laws
can be substituted directly. At an observation with prescribed endpoint
heads, tunnel capacity follows from the monotonic pressure-loss law:

$ -R C^2 <= H_a-H_b <= R C^2. $

For a forward-only tunnel the lower bound is zero; a closed tunnel imposes
no pressure relation. No separate instantaneous discharge variable is needed
when neither endpoint is a pressure junction. The same holds for an adjustable gate
at opening $b$, where $H_a-H_b <= K_e (b) C^2$, and for a passage. Its supply level
rises with the flow, so by @eq:passage-residual it carries at most $C$ if

$ T(H_a) <= T(H_0 (H_b, C, b)). $

We add these limits where the reachable heads can drive more than $C$ through the
widest opening. Each side of a control change
uses its own controls. These observations advance no time and contribute no
energy to the objective.

Endpoint checks alone can miss an efficiency peak. During a cell, a continuous
unit head attains every value between its two endpoint heads. With adjustable
flow held fixed, impose the unit limits throughout this head range. For a
fixed-speed pump, substitute its discharge characteristic instead. Within each
efficiency-table head segment, generating shaft power is cubic at most. For
pumping, multiplying a power bound by the positive efficiency gives a quadratic
inequality. Evaluate these polynomials at segment endpoints and at their
interior stationary points. The electrical generation relation $P/e(P)$ is
strictly increasing on the on-state range, so its limit values give equivalent shaft-power bounds.
No time interpolation or additional integration step is needed for this check.
When conversion is monotone over the full declared operating range, endpoint
inequalities already enforce the range limit. In that case, omit the redundant
maximum operator. Efficiency and flow bounds are simplified in the same way
when their full-range bounds or monotonicity establish the implication.

This head-range condition is necessary, but does not bound a trajectory that
turns beyond both observed heads. Plant totals can also peak between observations.
Replay includes predicted crossings of reservoir level-table knots and levels at
plant sills, where power can peak between ordinary samples. Calculate
crossing times from the storage interpolants and evaluate pressure
at those volumes. These are additional algebraic observations, not short time
steps. In replay, the union of consecutive net-head spans over an operating
interval is the interval from its smallest to its largest observed head.
For held discharge, evaluate each machine's range limits once on this interval;
for fixed-speed pumps use the head-dependent discharge characteristic.
Plant aggregate limits are still evaluated at the individual observations.
In the nonlinear program, retain the instantaneous power variable only when
an aggregate limit requires it. Otherwise the equivalent shaft-power bounds
for generation, or the two work inequalities for pumping, suffice.

Initially enforce pressure observations at operating boundaries and predicted
level-law crossings rather than at every fine hydraulic vertex. Reconstruct
the complete pressure trajectory after each solve. If a pointwise restriction
is violated, add the corresponding observation; if a head-span restriction
is violated, add the two observations attaining its extreme heads. All
previously added observations are retained during this sequence. The
optimization thus solves a succession of finite-dimensional
relaxations, while acceptance tests the full observation set and the
independently refined trajectory. End a revenue solve at the first point that
satisfies its retained observations but violates a limit in replay: further
steps would optimize an incomplete set of restrictions. If the next solve
cannot restore the retained observations from that point, start it from the
last verified schedule, which satisfies them all. Recalculate crossings after
controls change. Finer hydraulic replay
checks additional pressure states; it does not constitute a proof of all
continuous-time limits. Level-range restrictions include interior
vertices. Transition and gate-motion costs are counted on operating decisions.
River routing uses each reach's release time series, including its finer
transport intervals.

Before revenue optimization, reconstruct and resolve the starting controls.
A nonlinear time-step failure calls for shorter cells in that pressure
system, not a change of control. To distinguish an error introduced in one
time cell from errors inherited from earlier cells, restart the coarse hydraulic
step at the storage of the finer trajectory. Project its external discharges
onto the coarse partitions by volume-preserving averaging. Compare the
resulting endpoint storage, level and exchanged volumes with the finer solution.
Independent interval simulations are also used for error estimation in
direct optimal control~@hamanrao. Here the comparison includes the difference
in integrated machine energy between the two trajectories. Normalize the
local cell indicators $d_(c,k)$ by the corresponding physical and objective
tolerances.

For a smooth second-order approximation, dividing a cell into $n$ equal
pieces predicts a squared error indicator $d_(c,k)^2/n^4$. The predicted
gain from adding one more piece is

$ d_(c,k)^2 (n^(-4) - (n+1)^(-4)). $

Allocate each additional piece to the cell with the largest gain. Since these
gains decrease with $n$, the greedy allocation minimizes the number of pieces
required to attain a target for this separable error model. Limit the change in
each adaptation and recompute the indicators on the new partitions.
The local model guides mesh selection, not acceptance. Use the separately
measured hydraulic and transport differences to select their respective
resolutions. A violated storage bound is a physical restriction, not a
quadrature-error estimate. Its interior extrema enter the hydraulic grid
rather than increasing the river quadrature merely because a bound was
violated. Apply all the remedies a replay calls for in one round, since each
new partition can require another dispatch. An independent coupled replay of the whole horizon still tests
numerical convergence and physical feasibility.

For a smooth second-order approximation, uniformly halving a fixed mesh gives
the leading-order relation

$ y_h - y approx frac(4,3)(y_h-y_(h/2)). $

We use this Richardson estimate~@hairerode for the retained trajectory when
comparing storage, level, terminal inventory and objective. We do not extrapolate
the physical states. Every returned trajectory satisfies its own conservation
equations. At curve knots or changes in the active physical regime, the
second-order expansion may fail; the estimate is not a rigorous error bound.

Where a flow-dependent reach projects its inlet, the projected
representation can fail to exhibit clean second-order behaviour. In that
case we use the more conservative factor $2$.

Between arrival knots, a held-discharge storage path is polynomial; an
extremum can lie inside a hydraulic step. If the path violates a limit,
observe the extremum in the next solve. Locate extrema again after
discharges change. Pressure observations at extrema, storage-table
crossings and sills are algebraic evaluations, not new
control decisions. This is adaptive treatment of a path constraint,
related to semi-infinite optimal control~@potschka.

=== Refinement after dispatch
<sec:refinement>

A solve compares points by income and violation, and both change when the
time steps change. Each SQP solve therefore uses a fixed mesh. When starting
from a refined trajectory
we can merge neighboring cells in pairs within each operating interval
and refine again as replay requires. If refinement preserves feasibility,
the controls can be accepted on the finer mesh without reoptimizing them.

Discharge is held over each operating interval, but the flow of an open tunnel
follows the levels at its ends. Storage, tunnel flow, head and machine power
therefore depend on the time steps. A plan at one of their limits on the coarser
steps, such as a lake drawn down to its lowest level, exceeds it slightly on
finer ones, and refining the steps only reduces that excess. Let $x$ be such a
quantity. With $x_"fine" = x_"coarse" + delta$, we measure $delta$ where the
limit is exceeded and solve again with
$ x_"coarse" <= x_max - delta, $
and likewise for least values. This covers storage, tunnel flow, junction head,
unit power and plant power. An efficiency table admits a
range of discharge that depends on head; the new solve uses the range admitted
on the finer steps. Activated reserve depends on head in the same way. Where a
unit's power after activation misses its target by $delta$ on the finer steps,
the new solve must reach the reserve and $delta$ more. The change in $delta$
between the two solves is of second
order, so one repair usually suffices. The moved limits only guide the solve.
The schedule and its replay are both judged by the physical limits. We refine
the steps only when the integration error requires it or
moving the limits no longer halves the excess. If the steps are resolved and no
limit moves, neither can remove the excess, and the dispatch ends.

Income is optimized only as accurately as its use needs. The gain that the
quadratic model predicts is a concave function of the radius $Delta$ and zero at
$Delta = 0$. If the step for the radius $Delta$ gains $m(Delta)$, a step within
the initial radius $Delta_0 >= Delta$ thus gains at most
$ m(Delta_0) <= (Delta_0) / Delta m(Delta), $
and no more than $m(Delta)$ if the radius did not limit the step. A solve stops
when this bound falls to a requested share of income. It bounds the gain of the
local model, not of the nonlinear problem. During the search over commitments,
a plan is first solved to the accuracy required of the time steps. If finer
steps then show a smaller error, a second solve goes to that error. Below it,
two plans cannot be told apart. The best plan found is last solved to the
first-order conditions. A repair can cost income, so we repeat it and the solve
while that raises income.

A solve can use at most half of the remaining time, so that a time limit leaves
room to check and repair its result. This coordination of restoration and mesh refinement is related to the
optimal-control method of Banihashemi and Kaya~@banihashemi. We retain
the best verified schedule if a later solve fails or runs out of time.

=== Energy accounting

A time discretization can create or destroy energy of its own. Water pumped up
and released again over the same levels could then appear to gain or lose work
that no machine did. The discrete-gradient chain rule removes this artificial
storage-cycle work.
For direct internal transfers, multiply each node balance by its own interval
head and sum: the internal edge terms become minus transferred volume times
source-minus-target head. Passive tunnels and channels dissipate this work.
Ideal pumping and generating units exchange it without loss; efficiencies
below one add conversion losses. Summing potential changes around a closed
storage cycle gives zero, even when the interval lengths differ.

This identity concerns storage and direct transfers. A delayed river carries
no mechanical-energy state in this model. Its release and arrival energy
ports do not cancel as an instantaneous transfer, and the storage chain rule
does not establish an energy balance for the omitted river dynamics.
Nor does energy consistency remove coarse-step overshoot or nonunique roots.
The interval-model objective and its bound still concern an approximation to
continuous physical time.

== Bounding the remaining objective improvement
<sec:bound>

How much further could a different commitment improve the schedule?
To answer this question we compare the reconstructed value $L$ with an
upper bound $U$ on the time steps of the case. We relax the hydraulic
equations on these steps to obtain a mixed-integer
linear problem whose feasible set contains every physical solution on
that grid.

All original switching times remain available. We retain water balances,
operating limits and bounds on electrical power per unit discharge.
Conservation bounds the reachable reservoir volumes. We propagate these
bounds through the pressure network before eliminating the head variables
from this first relaxation. This is feasibility-based bounds tightening
@belotti2010. For each admissible generating state, if $h <= H$ and the
combined efficiency is at most $E$, then $P <= 0.00981 H E Q$.
The inequality also holds when the generator is idle. The larger feasible
set permits a different efficiency and head for every discharge. We include
the costs of missed targets and river operation,
enclosing the levels used in priced targets over the reachable storage range.

For a flow-dependent delay we propagate discharge bounds downstream.
On each reachable discharge range, subtracting a line from the transfer law
leaves a piecewise quadratic function. Its extrema give the intercepts of
two lines that enclose the transferred flow. We use the secant slope and the
derivative at each endpoint to obtain these enclosures.
The energy balance in @sec:energy and the search in @sec:solution then
tighten this bound. To bound a supplied schedule without searching for
better ones, we instead introduce shared head
variables, the linear envelopes of storage, pressure loss and turbine power,
and the algebraic hydraulic equations. SCIP can tighten the resulting relaxations and
branch on discrete choices or continuous variable ranges @scip. A region can
be discarded if its bound cannot improve the current feasible value. We
retain the smallest upper bound $U$ available across both solves.

@sec:graphs derives the curve representations and valid inequalities
that tighten these bounds.

For numerical bounding, each nonlinear equality $f(x)=b$ is enclosed by
$b-delta <= f(x) <= b+delta$, with $delta=10^(-9)$ in the equation's model
coordinates. This explicit
band prevents small inconsistencies between floating-point curve graphs from
making the bounding problem empty. It enlarges the feasible set, so its
upper bound also bounds exact equality solutions. The band is used only in
global search; reconstruction and acceptance use the original equations.
It does not enclose every error in coefficient arithmetic or in the solver.

We require finite values $L$ and $U$ with $U >= L$. A computed bound
below the reconstructed income signals a numerical failure. Otherwise
the absolute and relative gaps are

$ g_"abs" = U-L, quad g_"rel" = frac(U-L, max(1, abs(L))). $ <eq:gap>

For $L=100$ and $U=103$, any improvement is at most three monetary
units, or $3\%$. Subtracting the value of the initial inventory in
@eq:objective changes the denominator, so both values must use the
same accounting convention.

A requested relative gap applies to the specified grid, interpolation
rules and finite gate sets. Prescribing commitments further restricts
its scope. The bound uses floating-point arithmetic and solver tolerances.
Neither the bound nor finer replay establishes continuous-time optimality.

= Planning under uncertain prices and inflows
<sec:uncertain>

The next day is often known well. Its prices may already be settled, and the
flood that has begun is visible in the rivers. The days after it are not. A
mean forecast of them hides the event that matters for storage. A
flood of $40 thin "m"^3"/s"$ that comes with a probability of 12% has a mean of
$4.8 thin "m"^3"/s"$, which a station can use without spilling. A plan for the
mean therefore keeps a small reservoir full, although the flood would spill much
of its water.

The terminal income of @eq:objective is where this risk can enter. We keep the
detailed model for one day at a time, and calculate from the probabilities what
the water left at its end is worth. In this section $W$ is always terminal
income, not the inventory of a reach.

== Days, information and income

Let days $d = 1, dots, D$ follow one another. The information
$omega_d$ available at the beginning of day $d$ takes one of finitely many
values and forms a Markov chain: the probabilities $bb(P)_d (omega' | omega)$ of the
next morning depend on nothing else in the past. It fixes the prices and natural inflows of
the day, so it must contain whatever helps to predict the next ones, such as the
price level and the stage of a flood.

Let $V$ be the vector of reservoir volumes in the morning. Water under way in a river is
counted with the reservoir that it will reach. Let $cal(U) (V, omega)$ be the
schedules $u$ of the day that obey the hydraulic equations and operating
limits. Such a schedule earns $r(u, omega)$ from energy and reserves less the
costs in @eq:objective, without any value of water, and leaves $V^+ (u)$. The greatest expected
income from the morning on obeys

$ J_d (V, omega) &= max_(u in cal(U) (V, omega)) (r(u, omega) + W_d (V^+ (u), omega)), \
  W_d (V, omega) &= sum_(omega') bb(P)_d (omega' | omega) thin J_(d+1) (V, omega'), $ <eq:recursion>

where $W_D$ is given, for example by constant water values or by the cuts of a
seasonal model. The terminal income depends on what is known during the
day, but not on the information of the next morning. The recursion therefore
prepares for a flood according to its probability and cannot anticipate it. The
objective @eq:objective counts the change in the value of water. Its optimum is
$J_d (V, omega) - W_d (V, omega)$, so the value in the morning must be added before
averaging.

These equations rest on four simplifications.

- *History.* Units may still have to run or rest in the morning, gates to wait, and
  water is in the rivers. We calculate $J_d$ from one reference state of the machines and rivers. The schedule that is carried out does keep its
  full history at restart. Only the value of later days ignores it. This suits days that
  are long relative to waiting and travel times.
- *River water.* The value $W_d (V^+)$ ignores when water arrives. Every cut
  applies to the reservoir and the water on its way to it together, so a release upstream meets the
  same bends between cuts as the reservoir itself.
- *Feasibility.* From every volume within the limits, some schedule must exist for all
  information that can follow. A reservoir without a spillway may have none when a flood
  finds it full. Then $W_d = -infinity$. Such a volume cannot be left out of a
  calculation from samples, because the cuts would continue to a finite value there. The limit needs a cost
  instead, as in @eq:limitcost. A solve that finds no schedule in time proves nothing about the volume.
- *Seasonal reservoirs.* A reservoir that the days up to $D$ hardly change can be left out of $V$ if
  its limits and spillway stay out of reach. It is then valued by a constant slope and started from a reference volume.
  This also assumes that its slope depends neither on $omega$ nor on the other reservoirs.

A stage must begin when the information arrives. Prices published at noon
for the next day call for stages from noon to noon, and the prices already known beyond
a stage belong to $omega$. The recursion plans production for known prices. It does not choose
bids that must be submitted before the prices are known, since a bid fixes a curve and not a schedule.

== From forecasts to transition probabilities
<sec:transitions>

A forecast gives a distribution of price or inflow for each later day. It does not
give $bb(P)_d$, which also says how one day follows from another. An archive of forecasts and outcomes supplies that.

*One scale for all forecasts.* Let $F_k$ be the distribution that this morning's forecast gives for day $k$,
and $Phi$ the standard normal distribution. A value $y$ on day $k$ has the _score_ $x_k = Phi^(-1) (F_k (y))$: zero at the
median, and about 1.3 at the 90th percentile. If the forecasts are reliable, scores are standard normal on every
day. Percentiles give $F_k$ by interpolation, with an assumption about the tails. An ensemble gives it from its
sorted members, with an outcome outside all of them placed half a member beyond the last. Where $F_k$ jumps, as at a dry day of fixed probability, we use the
middle of the jump. From here on the two formats are treated alike.
Scores or ranks are the usual way to join separate forecasts @schefzik2013 @grothe2023, and Zhao et al.~@zhao2013 use scores for streamflow forecasts.

*Outcome as state.* The simplest chain assumes that the scores of successive days have a correlation $rho_k$:

$ x_(k+1) = rho_k x_k + sqrt(1 - rho_k^2) thin e_(k+1), $ <eq:scorechain>

with independent standard normal $e$. Every $x_k$ is then standard normal, whatever $rho_k$ is, so each later day keeps
the distribution of this morning's forecast. For each archived morning we calculate the scores of the outcomes of days $k$ and $k+1$ in the
distributions issued on that morning, and take their correlation over all mornings. It depends strongly on $k$. Mornings may be pooled, but
not lead times. Price and inflow together form a vector, $rho_k$ a matrix, and the correlation of the two on the same
day must be estimated as well.

*Tomorrow's forecast as state.* Such a planner expects to learn from outcomes only. In reality the next forecasts bring news as well, such as a flood
warning. Let $m_k$ be the mean, over the forecast issued on day $k$ for the next day, of its scores in $F_(k+1)$. For $k >= 2$,

$ x_(k+1) = m_k + b_(k+1), quad m_k = phi_k x_k + a_k, quad
  phi_k^2 + "Var" a_k + "Var" b_(k+1) = 1. $ <eq:update>

Here $a_k$ is the news and $b_(k+1)$ the surprise on the day, both independent and normal with mean zero. This is a small case
of the model of forecast evolution by Heath and Jackson @heath1994. The forecast that supplies $m_k$ must be
the first one issued after the outcome of day $k$ is known, or $phi_k$ comes out too low. A regression of $m_k$ on $x_k$ gives $phi_k$
and $"Var" a_k$. $"Var" b_(k+1)$ is the mean square of $x_(k+1) - m_k$. The three
terms are then divided by their sum, which should be near one before that. It must not be found as the
remainder $1 - phi_k^2 - "Var" a_k$, which is often negative for short archives and small ensembles. We take the mean score and not the
score of the median, because the median stays the same whether a flood has a probability of 1% or 45%. A warning two or more days ahead is
still not represented for later mornings. The paths of an ensemble do not say how much is known a day ahead, and neither do percentiles.
That comes only from successive forecasts.

*Transitions.* Divide the scores into bands. The probability from one band to
another follows from @eq:scorechain or @eq:update by integration. The value of a band is the mean of $F_k^(-1)$ over it, which keeps the
mean of the forecast, but loses some of its spread. Bands should be narrow at the top of the inflow. With five
bands of equal probability, a flood of $40 thin "m"^3"/s"$ with a probability of 12% would become one of $24 thin "m"^3"/s"$ with 20%. For a detailed day, a band also needs a course
over the hours, from a typical ensemble member in the band or an archived day of similar score.

*Less and more information.* If all three use the same probabilities of outcomes and exact solutions, the expected income from a given
storage with @eq:update lies between that with the outcome alone and that with sampled futures, because more
information cannot reduce the optimal income. This holds neither for the slopes, which decide the plan, nor exactly after division
into bands.

*Test.* A dynamic program solves the following model exactly, and it does not obey @eq:scorechain or @eq:update. Floods rise in one or two days, last several and
recede slowly, and are sometimes announced. Prices persist, fall with high inflow and have spikes. Each forecast is the exact distribution given all
that is known, before we distort it. The plans treat price and inflow as independent, which they are not. All methods share the
end value after seven days. The loss of a plan follows from its stationary distribution, without simulation error.

#figure(
  table(
    columns: 5,
    align: (left, right, right, right, right),
    table.header([Forecast], [Not corrected, 2 days], [Corrected, 2 days], [Not corrected, 6 days], [Corrected, 6 days]),
    [Reliable, full distribution], [0.08%], [0.42%], [0.04%], [0.33%],
    [Percentiles 1 to 99], [0.04%], [0.30%], [0.02%], [0.24%],
    [Percentiles 10 to 90], [0.09%], [1.39%], [0.17%], [0.92%],
    [Ensemble of 50], [0.30%], [0.36%], [0.19%], [0.23%],
    [Ensemble of 10], [1.09%], [1.09%], [0.66%], [0.70%],
    [Spread 30% too narrow], [0.17%], [0.74%], [0.19%], [0.53%],
    [Price 8% high, floods 30% low], [2.71%], [0.42%], [2.05%], [0.33%],
  ),
  caption: [Income lost against the optimum with the outcome as state, for reservoirs that empty in 2 and 6 days and an archive of 365 days. The correction maps each
    forecast value to the archived outcome of the same rank. Means of three or four archives.],
) <tab:transitions>

With reliable forecasts the chain is nearly optimal. Independent days lost 0.21% and 0.10%, and 500 sampled futures 0.61% and 0.19%.
Bias costs far more than any choice of state. Correcting it helps, but the correction is itself estimated from few
floods. With a forecast that was already reliable, it cost 1.27% after 60 days of archive, 0.42% after 365 and 0.07% after 1,095, for the smaller
reservoir. Forecasts should be corrected only for errors that the archive shows clearly.

Tomorrow's forecast in the state changed the loss in this model by $-0.05$ to $+0.12$ percentage points, and raised it by up to 0.7 with uncorrected bias. It is not worth its cost here. The forecast of
this morning already contains today's warning, and only the value of future warnings is missing. In a second model all floods last one day
and nine of ten are announced the evening before. There the inflow forecast in the state reduced the loss from 0.45% to 0.16% for the smaller reservoir, and
changed it from 0.21% to 0.24% for the larger one. It is an extension for small reservoirs with short, well-announced floods.

The same comparison with Straum uses the lake and pond of @tab:uncertain, with warnings and with floods that rise, peak and recede. The
forecasts are reliable, and an archive of 365 days gives $rho_k$. All methods look four days ahead to one end value. Over 60 paths of 14 days,
@eq:scorechain with nine bands earned $533 plus.minus 258$ (0.05%) less than cuts from the true probabilities with the pond of 2.2 days,
and $140 plus.minus 142$ (0.01%) less with that of 0.6 days. Nine sampled futures lost $1,138 plus.minus 450$ and $275 plus.minus 185$, a mean
forecast $3,094 plus.minus 890$ and $811 plus.minus 355$. The solver gap alone permits about 0.03%, so the smaller differences are not resolved.

== Cuts from sampled volumes

Working backwards from day $D$, we solve a day from volumes $V^1, dots, V^N$ for
each $omega'$. The terminal income of these solves is itself approximate. Let $hat(J)_(d+1)$ be the
income found with $hat(W)_(d+1)$ in place of $W_(d+1)$, and average

$ w_n (omega) = sum_(omega') bb(P)_d (omega' | omega) thin hat(J)_(d+1) (V^n, omega'). $

The terminal income of a day must be concave to enter as cuts. We use the least
concave function that is nowhere below a sample, as Dias et al.~@dias2010 do for expected
costs. At a volume in the convex hull of the samples it is

$ hat(W)_d (V, omega)
  &= max_(lambda >= 0) {sum_n lambda_n w_n : sum_n lambda_n = 1, sum_n lambda_n V^n = V} \
  &= min_(a, m) {a + m^top V : a + m^top V^n >= w_n "for all" n}. $ <eq:envelope>

The second line is the dual linear program. If the samples span the space of $V$, its vertices are
the cuts $(a,m)$ that the short-term solve accepts. With one reservoir they are the sides of the upper
convex hull of the points $(V^n, w_n)$, found in one pass through
the sorted samples.

Outside the convex hull of the samples, @eq:envelope has no finite value, but its cuts continue linearly. For one
reservoir and a concave $W_d$ with exact samples, this continuation lies above $W_d$ at both ends. It is worst above a
spillway crest, where another cubic metre is worth almost nothing. The samples should therefore
include the ends of the range that can be reached, also above the crest.

The envelope is an approximation, not a bound. If $W_d$ is concave, the envelope of
exact samples lies below it. Start costs, head and spillage make the
true function nonconcave in places, and there the envelope can lie above it. State-dependent
discharge limits have the same effect @schaffer2022. Terminal income from cuts cannot represent
such places.

One could also find the envelope of $hat(J)_(d+1)$ for each $omega'$ and average afterwards. Write $"env"$ for
the operation @eq:envelope. The average of envelopes is concave and nowhere
below the averaged samples, hence

$ "env" (sum_(omega') bb(P)_d thin hat(J)_(d+1) (dot, omega'))
  <= sum_(omega') bb(P)_d thin "env"(hat(J)_(d+1) (dot, omega')). $

With one reservoir and concave samples the two are equal. With several reservoirs the left side can be too
low. Take samples at the corners of the unit square and two equally likely incomes $min(x, y)$ and
$min(1-x, y)$. At the centre their mean is $1/2$. Averaging the envelopes gives $1/2$, but the
envelope of the averages gives $1/4$, because the two incomes join different corners. We average first, which needs
one set of cuts per $omega$ and does not add up the excess of the envelope where the incomes are nonconcave.
For several reservoirs the choice should be tested.

A recursion over $D-1$ days with $S$ states and $N$ volumes solves $(D-1) S N$ cases
of one day. Those of the same day are independent and can be solved in
parallel. The number of volumes needed grows quickly with the number of reservoirs in $V$.
Stochastic dual dynamic programming avoids a grid by visiting the volumes that simulated plans reach, and
takes the slope there from the dual solution of a linear program @pereira @gjelsvik2010. We
could borrow its volumes, but our dispatch problem supplies no such globally valid slope. Löhndorf et
al.~@lohndorf2013 combine cuts between days with a detailed model of trading
within each day.

== Effect of errors in the terminal income

Which errors of $hat(W)_d$ matter? Consider the system of @eq:recursion, where every morning starts
from the reference state of the machines. Let $epsilon_d$ be half the spread, the greatest minus the least value,
of $hat(W)_d - W_d$ over the volumes that a schedule of day $d$ can leave, from any morning that the plan can meet. Let each day be solved to within
an absolute amount $delta_d$ of the optimum for $hat(W)_d$, and let $G_d (V, omega)$ be the expected
income of this plan from day $d$ on, including $W_D$ at the end. Then

$ 0 <= J_1 (V, omega) - G_1 (V, omega) <= sum_(d=1)^D (2 epsilon_d + delta_d). $ <eq:policyloss>

To prove this, compare the chosen schedule $hat(u)$ with an optimal schedule $u^*$ from the same
morning. By the choice of
$hat(u)$, $r(hat(u)) + hat(W)_d (V^+ (hat(u))) + delta_d >= r(u^*) + hat(W)_d (V^+ (u^*))$. Replacing
$hat(W)_d$ by $W_d$ on both sides changes their difference by at most the spread $2 epsilon_d$. Hence

$ J_d (V, omega) - (r(hat(u)) + W_d (V^+ (hat(u)), omega)) <= 2 epsilon_d + delta_d. $

The expression in parentheses exceeds $G_d (V, omega)$ by
$sum_(omega') bb(P)_d (J_(d+1) - G_(d+1))$ at $V^+ (hat(u))$. For $d = D$ this excess is zero, and
induction backwards gives the result.

A constant error is therefore harmless, because a plan depends only on differences between volumes.
Wrong slopes cost income. The errors also accumulate in the recursion, since each day is valued with the
cuts of the next. Suppose that the volumes stay within the hull of the samples, and let $eta_k$ be the greatest
error of the envelope of exact samples of $W_k$. The envelope passes on an error
of its samples without enlarging it, so $epsilon_d <= sum_(k=d)^(D-1) (eta_k + delta_(k+1))$. The bound @eq:policyloss can thus grow
with the square of the number of days. It explains which errors matter, but is no practical
estimate, because $W_d$ is unknown. It covers neither the omitted history nor
wrong probabilities.

== Bounds on the expected income
<sec:expectedbound>

Simulation measures a plan in the system with its full history. It draws the information of
each morning, plans the day with $hat(W)_d$, and passes units, gates and river water on to the
next day. The mean income estimates without bias what the plan earns there, which
cannot exceed the optimum of that system. It is not an estimate of $G_1$ and may even exceed $J_1$, for
example if the reference state has all units stopped and a start is charged every day.

An upper bound must cover the same histories. Let $overline(W)_d (V, omega)$ be at least the optimal expected
income after day $d$, for every history and every division of $V$ between reservoirs and rivers. Let the volumes
in the morning be decisions with price $m$, and maximize also over the history $h$:

$ a(m, omega) = max_(V, thin h, thin u in cal(U)(V, h, omega))
  (r(u, omega) + overline(W)_d (V^+ (u), omega) - m^top V). $ <eq:pricedstart>

Then $a(m, omega) + m^top V$ is at least the optimal income from day $d$ on, for every $V$, every history and every $m$, since each
of them is included in the maximum. An upper bound on $a$ from a relaxation
serves equally well. Averages of such cuts over
$omega'$ are cuts for day $d-1$, so induction gives an upper bound on the first day if
$overline(W)_D$ bounds the given terminal income. Because $V$ includes the river water, its price $m$
also applies there, and the bound gives away no water. It does give away the starts that a favourable
history avoids.

This relaxes the condition that fixes the morning volumes and prices it by $m$. With $m$ from the
dual of the linear relaxation, it is the strengthened Benders cut of Zou et al.~@zou2019. With the $m$ that gives the
lowest value at a volume, it is their Lagrangian cut. Hjelmeland et
al.~@hjelmeland2019 apply both to hydropower with start-up costs. Such cuts can at best reach the
least concave function above each $J_(d+1) (dot, omega')$, and leave a gap where the income is
nonconcave. Straum's bound holds the initial volumes fixed, so it does not yet provide them.

== Simpler treatments of the future

*Sampled futures* draw sequences of information, solve each to the end of the
horizon as if it were known, and average the results. This is the familiar two-stage model. From the second
day on, every plan sees its own future. With exact solutions and in expectation over the
draws, the average is an upper bound on $W_1$, because foresight cannot reduce income.
Its slopes can be too high or too low. More draws remove the noise, but not the foresight. The draws also need a
dependence between days. An ensemble of whole paths has one. Percentiles need @eq:scorechain or the order of archived ranks.

*A mean forecast* replaces every later day by its mean price and inflow. It serves here only as a baseline.
It ignores the option to wait for a better price, and its slopes at a nearly full reservoir are typically too high, because the
mean flood does not spill.

We compared the methods on a lake of half a year above
a pond with a spillway. Each morning reveals one of three price levels
and whether a flood of two days has begun, with a probability of 12% a day.
The plans run over 80 random paths of 20 days. Each method uses the same cuts for a state $omega$ on every
day. "Common end" looks five days ahead to the same $W_D$, which comes from
@eq:recursion over 14 more days and has nearly converged. Its mean forecast
therefore knows about floods beyond the fifth day. The other mean forecast looks 14 days ahead
by itself.

#figure(
  table(
    columns: 3,
    align: (left, right, right),
    table.header([Terminal income], [Pond of 2.2 days], [Pond of 0.6 days]),
    [Mean forecast, common end], [936,297], [904,431],
    [Mean forecast, 14 days], [$-17,303 plus.minus 1,263$], [$-6 plus.minus 17$],
    [Day by day, common end], [$+3,087 plus.minus 813$], [$+922 plus.minus 504$],
    [Twelve sampled futures, common end], [$+2,485 plus.minus 596$], [$+310 plus.minus 279$],
  ),
  caption: [Income over 20 days, relative to the first row. Errors are one standard error of the paired
    difference over paths. The size of a pond is the
    time in which its station empties it at full flow.],
) <tab:uncertain>

With the slow pond, the recursion earns $20,390 plus.minus 1,915$, or 2.2%, more than the mean forecast over 14 days.
Replacing only the end value of the mean forecast recovers 17,303 of this. The fast pond can be lowered on the day when the flood
appears, and there the difference is about 0.1% and not clearly positive. @sec:firstday
explains when such gains can be expected. Sampled futures and the recursion do not differ clearly.

The standard errors cover the 80 paths only. They omit that the twelve futures were drawn once, and that each
day was solved to a relative gap of 0.03% or for one second. In an earlier run of the same kind this left 11 to 12 a day, or
some 230 over 20 days, which matters for the smaller differences. The prices and floods are invented, all methods
use their true probabilities, and the water left on day 20 is valued by the common $W_D$, which favours the
methods that use it.

== The implemented method

Straum computes $hat(W)_1$ from forecasts by @eq:scorechain and @eq:envelope. Today's information is known, so only
the later days need a chain.

*States.* Each uncertain quantity $i$, such as the price or the inflow, has bands of its scores. A state $s$ is one band of each.
The scores of two successive days are taken as jointly normal,

$ vec(x_k, x_(k+1)) tilde cal(N) (0, mat(C_k, D_k^top; D_k, C_(k+1))), $ <eq:jointscores>

where $C_k$ is the correlation of the quantities on day $k$ and $D_k$ that of day $k+1$ with day $k$. All come from the same
mornings of the archive, so they cannot contradict each other. Assumed values can, and are then refused. We
draw at least $2^16$ evenly spread points (Halton's sequence) from @eq:jointscores and count them in a table
$N_(s s')$ of pairs of states.

*Fitting.* Scaling $N$ alternately by rows and columns until it converges gives a table with two properties. Its row sums are the
probabilities of the states on day $k$, and every band of every quantity has on day $k+1$ the
probability that the forecast gives it. Its rows divided by their sums are $bb(P)_k$. Errors of the points
therefore change how days follow each other, but never the distribution of a day.

*Courses.* A forecast is ordered by its mean over the day. For percentiles, a band has the mean of the
quantile function of each hour over the band, linear between percentiles and continued beyond the
outermost, but not below zero for a quantity without negative values. For an ensemble, it has the member nearest to the
mean course of the band. It is moved towards the highest or lowest value of each hour in the band until its mean is that of the band, so it stays
within the forecast. The mean course itself would smooth out the variation
within the day.

*Cuts.* With $R$ reservoirs, the envelope @eq:envelope is the upper side of a convex hull in $R+1$ dimensions. The
simplex method finds the side above the centre of the samples. Each side passes through $R+1$ samples and has a neighbour
across every ridge of $R$ of them. Turning the plane about the ridge until it meets the next sample gives this
neighbour, and so all sides are found from the first. Samples in a common plane are separated by incomes
moved by about $10^(-8)$ of their range. The cuts themselves use the original incomes.

*Accuracy.* The income of a day is $J = "objective" + hat(W)(V)$ at the initial volume, since the objective counts the change of the terminal
income. The objective of a day can be near zero, so the solves stop at an absolute gap, the $delta_d$ of
@eq:policyloss.

The implementation is tested against exact recursions. For a reservoir of constant head and three price levels,
all incomes of three days agree with a dynamic program. For two reservoirs joined by a river with a delay, one
day with the computed cuts earns the same as a joint plan over three certain days.

== When uncertainty changes the first day
<sec:firstday>

A plan for one day with cuts is faster than a plan for the whole horizon. Is it also better? The
reduction to one day adds nothing by itself. Cuts that reproduce the terminal income of a mean forecast give the same
first day as a plan for all days on that forecast. What can improve the first day is
the expectation in @eq:recursion. With the exact $W_1$ and the true probabilities, no plan
that uses only the information available each morning earns more in this model. This includes a plan on the mean forecast that is
renewed every day. Its loss is the value of the stochastic solution @birge1982, applied to repeated planning.
The loss is never negative, but it can be zero.

Uncertainty matters through the slopes. Where the income is differentiable,

$ (partial W_d) / (partial V) (V, omega) =
  sum_(omega') bb(P)_d (omega' | omega) (partial J_(d+1)) / (partial V) (V, omega'). $ <eq:expectedslope>

The value of a cubic metre tonight is the expected value of a cubic metre tomorrow. A mean forecast takes the value at
the mean instead. The two agree if, on every later day, the slope is linear in the volume and the uncertain quantities together, as for
quadratic income without active limits. The limits of a reservoir make it
nonlinear, and prices and floods can act in opposite directions.

- *Prices.* Take a small volume that can be stored and sold on any later day without displacing other water. If the price is seen before
  the sale, it earns $sup_tau bb(E) thin pi_tau$ over all rules $tau$ that choose the day from what is known by then.
  A mean forecast sees only the best fixed day. Since a fixed day is one such rule,
  $ sup_tau bb(E) thin pi_tau >= max_d bb(E) thin pi_d. $
  For such a volume the mean forecast undervalues the option to wait, and sells too early. If the volume displaces other water
  the sign can change.
- *Floods.* Water in a full reservoir is worth nothing if it spills. The mean flood hides
  this if it does not spill itself, and then the mean forecast overvalues water in a nearly full reservoir. Arsenault and Côté @arsenault2019 find
  the same in simulated operation of reservoirs in Québec, where three deterministic methods kept levels too high.
  Without minimum load constraints, raising the forecast inflow by about 5% gave the most energy.

One correction of the mean forecast can thus not repair both errors in general.

Forecasts become less certain with lead time. This alone does not make the first day depend on
the uncertainty. If every reservoir in $V$ will be full, or empty, on some day $k$ whatever is done and whatever happens before,
then all that follows adds the same constant to every first day. What counts is how much
becomes known during the time over which the reservoir can still shift water. Uncertainty beyond that time does
not matter, and information that arrives before the water must be used is an opportunity.

A small model shows the effect without solver error. A reservoir receives two units of water a day and can release up to four.
The price is 32, 48 or 64 with probabilities 1/4, 1/2 and 1/4 in the long run, and each morning reveals
it for one day. A share $alpha$ of today's deviation from the mean remains in the expected price of tomorrow. All volumes are
whole units, so dynamic programming finds the exact optimum. @tab:firstday compares it with a plan on the mean forecast that is
renewed every day. The final uncertainty is the same in every column, but it
grows more slowly to the right.

#figure(
  table(
    columns: 5,
    align: (left, right, right, right, right),
    table.header([Time to empty], [$alpha = 0$], [$alpha = 0.6$], [$alpha = 0.8$], [$alpha = 0.9$]),
    [2 days], [4.2%], [1.3%], [0.5%], [0.1%],
    [6 days], [5.0%], [3.5%], [1.8%], [0.7%],
    [20 days], [5.0%], [5.0%], [4.2%], [2.7%],
  ),
  caption: [Gain of the exact optimum over daily planning on the mean forecast, for uncertain prices and a known inflow.],
) <tab:firstday>

The gain is large where the forecast loses its value before the reservoir is empty, and small where prices change
slowly in comparison. With floods seen only on the day, this order no longer holds for the smallest reservoir. With constant prices and random floods the gain is zero in this
model, because releasing at once is then optimal in any case. Uncertainty needs a reason to wait before it can matter.

Full models agree on the direction, but the size varies widely. Löhndorf et al.~@lohndorf2013 simulate storage plants over a year and gain 0.7% over
a renewed deterministic plan with small turbines and pumps, which is within the simulation error, and 8.5% with large ones. Séguin et al.~@seguin2017 plan with uncertain inflow only,
and gain 0.03 to 0.16% of energy in four of six monthly tests. In one of the others the median forecast, with which they compare, was better.
A single realization can favour either method. The theory concerns the average, for
true probabilities. Wrong probabilities or poor cuts can use up the gain, as @eq:policyloss indicates.

= A forebay with a delayed inflow
<sec:examples>

A known answer separates an error of the method from an error in the data.
We therefore check the storage constraints on a small instance that can be
solved by hand.

Consider a small regulating reservoir, or forebay, feeding a downstream
plant. The forebay has $1000 thin "m"^3$ of usable storage and starts
half full. The upstream unit has stopped. Its last release reaches
the forebay at $20 thin "m"^3"/s"$ during the first half of the hour,
after which the inflow ceases. Let $q$ denote the downstream discharge, held
constant throughout the hour and measured in $"m"^3"/s"$. With volumes in cubic
metres, the two balances give
$ V(0.5) = 500 + 1800(20-q), quad V(1) = 500 + 3600(10-q). $
The upper limit at the half-hour requires $q >= 20-500/1800$, whereas
nonnegative final storage requires $q <= 10+500/3600$. Thus no constant
discharge is feasible. Straum rejects the schedule. Checking the final
volume alone would have admitted $q=10$.

This calculation also explains why refining the decision grid can give
a misleading result. Discharges of 20 and 0 in successive half-hours
would keep the volume constant. That schedule requires a change of
command that the hourly operator cannot make.

The experiment is reproducible with the
#link("https://github.com/monochromatti/straum/blob/930583d1c803dc03c0e5ccdd2b37dcc0c3a95ca6/src/schedule/tests.rs")[schedule tests].

= Discussion

The economic return from a release depends on where the water flows
and when it arrives. In a shared tunnel, increasing one unit's
discharge can lower the head available to other units. The resulting
loss of production reduces the benefit of the additional discharge. In a river cascade, the downstream benefit depends on
whether the receiving reservoir can accommodate the arriving water
and whether it arrives in time to generate.

These interactions determine where the model needs detail. A pressure
change calls for a joint calculation across the connected waterways.
A short-lived inflow peak may require finer integration only at the
receiving reservoir and its pressure system. Keeping the operating
decisions fixed during refinement lets us assess both effects for the
same proposed schedule.

Two limitations govern the interpretation of a result. Replay tests
the time discretization under the supplied equipment curves and river
responses. It cannot detect errors in those inputs. And a verified
schedule can remain far from the best commitment. A numerical gap requires an enclosing bound on the
same finite grid, and closing that gap can dominate the computation.

#block(above: 1.6em, below: 0pt, sticky: true)[
  #line(length: 100%, stroke: 0.5pt + rule)
  #v(6pt)
  #text(size: 9pt, fill: muted, smallcaps[Appendix])
]
#counter(heading).update(0)
#set heading(numbering: "A.1", supplement: [Appendix])

= Representing curves and strengthening bounds
<sec:graphs>

The scheduling problem is a mixed-integer nonlinear program (MINLP).
Fixing unit states and gate positions still leaves a nonconvex problem in
flow, head, efficiency and travel response. SCIP needs algebraic equations
for these functions and relaxations from which to compute upper objective
bounds.

== Algebraic forms of measured curves

Equipment is described by tables, but SCIP relaxes expressions, not table
lookups. A piecewise polynomial can be written as one expression in the
positive part $x_+=(x+abs(x))/2$. Let $p_0$ be the polynomial on the first
cell of the relevant domain and $p_j$ the polynomial immediately to
the right of knot $x_j$. Continuity gives $p_j (x_j)=p_(j-1)(x_j)$.
The interpolant can be written as

$ f(x)=p_0(x)+sum_j sum_(r=1)^d
  frac(p_j^((r))(x_j)-p_(j-1)^((r))(x_j), r!) (x-x_j)_+^r. $ <eq:knotform>

Passing a knot adds the difference between the two cell polynomials.
The formula uses the original coefficients and applies to linear and cubic
cells. Where extrapolation is allowed, end secants are included as affine
cells. Restricting the domain changes which knots appear in the sum.

For a storage table, choose a volume $v_0$ at the start of the relevant
domain. Let $s_0$ be the level slope there and $Delta s_j$ the changes of slope
at subsequent knots. The shifted level and its integral are

$ Z(v)-Z(v_0)&=s_0 (v-v_0)+sum_j Delta s_j (v-v_j)_+, \
  Psi(v)&=frac(s_0,2)(v-v_0)^2+sum_j frac(Delta s_j,2)(v-v_j)_+^2. $

Using a relative level avoids subtracting large absolute potentials. For
endpoint volumes $a,b$, let $H'=H-Z(v_0)$. The mean-head equations are

$ (b-a) H'=Psi(b)-Psi(a), quad H'=Z(a)-Z(v_0)+D(b-a), quad
  frac(min_k s_k,2) <= D <= frac(max_k s_k,2). $ <eq:storagegraph>

The slope bounds follow from
$D=integral_0^1 (1-theta) Z'(a+theta(b-a)) dif theta$.
For $a != b$, the first row fixes the mean. For equal endpoint volumes, the
second row gives $H=Z(a)$. Polynomial levels use @eq:polynomialhead on linear paths and the weighted point evaluations above on curved paths.

Each turbine column is an interpolant in discharge. An ordinary cubic spline
through measured efficiencies can overshoot between the measurements and
promise efficiency that was never measured. Shape-preserving cubic
columns therefore use Fritsch and Butland's interior slopes~@fritsch and clipped one-sided
endpoint slopes~@moler. Write $f_j (q)$ for the resulting column at head $h_j$
and $ell_j (h)$ for its piecewise-linear interpolation weight in head. Then
$eta(q,h)=sum_j ell_j (h)f_j (q)$. At an interior head, only the two neighboring
columns can have positive weight. A one-column table is independent of head.
The same assembly applies to the discharge of a channel with reference-level
columns. For running-unit equations that multiply an interpolant by the unit
state, the off state evaluates the interpolant at a finite point in its
running domain.

== Tunnel and outlet equations

For a tunnel with finite gate positions, binary selectors sum to one.
The opening $b$, open state $o$, and resistance $K(b)$ are sums of the
corresponding position values weighted by the selectors. The equations

$ abs(Q) <= C o, quad o(H_v-H_w)=K(b)Q abs(Q) $

combine @eq:tunnel and @eq:closed. A shut gate gives $Q=0$ and leaves the
head difference free. For a directed outfall the discharge is nonnegative.
A free fall that consists of one rating enters exactly. For other free falls we
tabulate $D(H,b_min)$ from below and $D(H,b_max)$ from above, at every gate position. As $D$ increases, it
lies in $[D(x),D(x')]$ between neighbouring points $x<x'$ of a fine sample. The
largest distance $e$ of such an interval from the table's chord bounds the error,
and we shift the two tables by $-e$ and $e$. Flow-dependent river transfers use the interpolated fraction
times the release, as in @eq:arrival.

== Upper bounds for global optimization

For a requested relative gap $epsilon >= 0$, the optional bounded
solve requires a verified objective $L$ and a numerical upper bound $U$
over all case-permitted commitments on the time steps of the case.
We require $0 <= U-L <= epsilon max(1, abs(L))$. If this is not
reached, the search still returns its best verified schedule, with the gap if
a bound is known. This comparison applies
to the finite model and is subject to the solver's numerical tolerances.

The linear envelopes below are only as close as the ranges of the variables
they enclose, so we first narrow the ranges. For each hydraulic interval, start
with the head ranges induced by reachable storage and the declared junction and
boundary heads. A tunnel between
nodes $i$ and $j$ with capacity $C$ and resistance $R$ satisfies
$abs(h_i-h_j) <= D$ with $D = C^2 max R$ over all open positions,
provided every allowed position is open. Skip a tunnel that can close.
For one-way outfalls use $0 <= h_i-h_j <= D$. For any drop interval
$[a,b]$ intersect the target range with $[L_i-b,U_i-a]$ and the source
range with $[L_j+a,U_j+b]$. Each intersection preserves all feasible
heads. Since every drop interval contains zero, repeating a cycle cannot
improve a path bound. At most $n-1$ passes are needed on $n$ nodes.

A capacity can far exceed what the units draw, and $D$ is then loose. A
junction stores no water, so its tunnels must supply exactly the net draw $q$
of its units. At junction head $H$ and heads $h_e$ at the other ends the supply is

$ Q(H) = sum_e "sign"(h_e-H) sqrt(abs(h_e-H) \/ R_e). $

It falls with $H$ and rises with every $h_e$. Let $Q^"min" (H)$ be its smallest
value, with $h_e$ at its lower bound, the largest resistance of an inflowing
tunnel and the smallest of an outflowing one, and $Q^"max" (H)$ the opposite.
Heads with $Q^"min" (H) > q^"max"$ or $Q^"max" (H) < q^"min"$ cannot occur. We
bisect for the two limits and keep the excluded side of each. A gate that can
close has infinite largest resistance, so it needs no exception, and each flow
stays within its capacity. An outfall through a full tunnel only takes water, so its
term is at most zero. We skip junctions with a free fall or a passage.
Each pass includes this step.
Apply the resulting ranges to the turbine head and power bounds.

Water balance and equipment capacities bound the volumes that each reservoir
can reach. A tunnel at the reservoir limits them further. Its net inflow
$q(macron(h))$ falls as the mean level $macron(h)$ of the reservoir rises. Let
$n$ be the other net inflow over a step of length $T$ and let the first volume lie
in a cell $[a, b]$. Choose any trial volume $U$. Either the final volume $V_1$ is
at least $U$, or the mean level is at most its value $macron(h)(b, U)$ for the
volumes $b$ and $U$. Hence

$ V_1 >= min {U, a + T (min n + min q(macron(h)(b, U)))}. $ <eq:volume-step>

We take the least right side over 16 cells and improve $U$ three times in each.
The greatest volume follows with the signs exchanged. The argument needs no
limit on $T$. A reservoir that can only drain through a tunnel thus cannot fall
faster than the tunnel drains it at its own falling level.

For a storage segment with volumes in this domain, bound the residual
$Z(v)-L(v)$ of an affine approximation $L$. The same residual bounds hold for
the mean level minus the mean of $L$. The mean of $L$ depends affinely on the
endpoint volumes and the arrival corrections. For a tunnel, bounding $K Q abs(Q)-alpha Q$ at endpoints and
stationary points gives a pair of affine bounds on the head difference. The
bounds cover every eligible opening and the permitted head differences of a
shut gate.

Hydraulic work is the product of discharge and net head, which is neither
convex nor concave, so a linear program can only enclose it. For a running unit
let $q_l,q_u,h_l,h_u$ be bounds on discharge and net head.
Let $h_"on"$ be the net head when the unit runs and zero otherwise. Let $w=q h$
when running and $w=0$ when off. The product inequalities are

$ w >= q_l h_"on"+ h_l q - q_l h_l u, quad
  w >= q_u h_"on"+ h_u q - q_u h_u u, \
  w <= q_u h_"on"+ h_l q - q_u h_l u, quad
  w <= q_l h_"on"+ h_u q - q_l h_u u. $

When $u=1$ these are the McCormick inequalities~@mccormick. For example,
$(q-q_l)(h-h_l)>=0$ gives the first lower bound. When $u=0$, both $q$ and
$h_"on"$ are zero. Bounds on efficiency then convert the hydraulic-work bounds
to bounds on electrical output or consumption. For the running head variable $h_"on"$, let $[l,r]$ enclose
the inactive gross head $g$ at zero machine flow. Then
$g - (1-u)r <= h_"on" <= g - (1-u)l$ holds with the corresponding
lower and upper envelopes of $g$. Keeping signed endpoints strengthens
the relaxation for fractional commitment.
An upper bound on pump power
per unit hydraulic work requires a positive lower bound on pump efficiency.

For a generating unit with a measured turbine curve, let $overline(e)$ bound
the electrical efficiency. On the running domain, where hydraulic work and
efficiency are nonnegative, $p^"ub"(q,h)=gamma overline(e) q h eta(q,h)$
is an upper bound on power. It is polynomial within each interpolation cell.
If $a q+b h+c$ bounds $p^"ub"$ throughout the domain, then

$ P <= a q+b h_"on"+c u. $ <eq:support>

The derivatives of $p^"ub"$ supply slopes $(a,b)$ at selected points. To set the
intercept $c$, express $p^"ub"-a q-b h$ in the Bernstein basis on each cell.
The basis weights are nonnegative and sum to one, so the largest coefficient
bounds the entire polynomial from above~@bernstein. Subdividing a cell
tightens the coefficient bound. Taking the maximum across all cells gives one
intercept valid over the full running domain. The physical power equation
still determines generation in the nonlinear model.

=== Storage changes from delayed arrivals

A small forebay may rule out a switch even when the endpoint volumes alone
allow it. Take three consecutive routing vertices $a < b < c$ in one
hydraulic step. Write $theta = (b-a)/(c-a)$ and let $R$ be the reservoir's
physical storage range. The middle volume and the chord joining the outer
volumes both lie in the same storage interval. Hence

$ -R <= D = V_b - (1-theta) V_a - theta V_c <= R. $

This difference annihilates every affine function of time, including
the interpolation of the hydraulic endpoint volumes. Applying it to the
routing corrections alone gives $D = d_0 + sum_k w_k q_k$. For a machine
with commitment $u_k$, discharge lies in $[L_k u_k, U_k u_k]$. For other
flows use their unconditional bounds and set $u_k = 1$. A necessary
condition for the attainable interval to intersect $[-R,R]$ is

$ d_0 + sum_k min(w_k L_k, w_k U_k) u_k <= R, quad
  d_0 + sum_k max(w_k L_k, w_k U_k) u_k >= -R. $

These redundant inequalities expose implications to integer presolve.
The original volume constraints still enforce the joint flow restrictions.
For example, with two half-hour arrivals at rates $q_1$ and $q_2$ in
cubic metres per second, $D = 900 (q_1 - q_2)$ cubic metres. A drop
from five to zero requires at least 4500 cubic metres of usable storage.

For an affine arrival rate with endpoint values $q_0$ and $q_1$ over
$T$ seconds, let $x$ be fractional time. If all local rates are held,
integration gives the difference from the chord as

$ V(x) - (1-x)V(0) - x V(1) = T/2 (q_0 - q_1) x(1-x). $

Its magnitude is largest at the midpoint. This motivates retaining the
midpoint observation on the coarsest operating grid. A linear fall from
five to zero over an hour needs at least 2250 cubic metres. The volume
itself may attain its extremum elsewhere, and arrivals can change slope
within the interval. Reconstruction still checks all represented extrema.

=== Conservation of mechanical energy
<sec:energy>

Water drawn from a reservoir lowers its level and thereby the income from
all later water. Head ranges chosen separately for each step cannot express
this: they value the same stored water at a high level time after time. An
energy balance over each pressure network accounts for it.

Measure heads $h=H-D$ from one datum $D$ below every reachable level of
the network. A discharge $Q$ at head $h$ carries the energy flux $Q h$. For a reservoir with level curve $Z(V)$,
let

$ Psi(V) = integral_(V_0)^V (Z(v)-D) dif v. $

Along any path of volumes, $dif Psi \/ dif t = h (I - W)$ for inflow $I$
and withdrawal $W$. The withdrawals are constant within a hydraulic step
of length $T$. With $macron(h)$ the mean head of the step this gives

$ macron(h) W = (Psi(V_t)-Psi(V_(t+1)))/T + 1/T integral h I dif t. $

This holds with equality for every curve and every storage path. A tunnel
delivers the flux it receives less friction, so that

$ "delivered" = "entering" - ell, quad ell >= R abs(Q)^3, $

and a junction passes on no more than it receives. Summing over a network,
the units share one account of stored energy, inflow and friction.

Let $E_t$ stand for $Psi(V_t)$. The level increases with volume, so $Psi$ is
convex. Its tangents bound $E_t$ from below, and the chord over the
reachable range $[underline(V),overline(V)]$ bounds it from above. The
chord is exact at both ends. Branching on volume replaces it with
chords over two shorter ranges, valid only in their own subtree, and the
largest error falls with the square of the length. Products of a flow and a
bounded head use the McCormick planes~@mccormick, for example
$Q h <= Q h_min + Q_max (h - h_min)$ for $0 <= Q <= Q_max$.

Friction is convex in the discharge, so tangents at a trial flow $x$ give

$ ell >= 3 R x abs(x) Q - 2 R abs(x)^3. $

Such a tangent charges friction for the mean flow of a step. A unit that runs at
flow $q$ for a fraction $u$ of it would pay $R (u q)^3$, although the water loses
$u R q^3$. A solution of the program would then rather run all units at a fraction
than some of them fully. Suppose that all water of the tunnel goes to a set $S$ of
units, and let $C_m$ add up the $m$ largest capacities among them. For a slope
$a = 3 R x^2$, no more than

$ F_m = max_(0 <= q <= C_m) (a q - R q^3) $

is missing from $a abs(Q)$ while $m$ units run. $C_m$ is concave in $m$, and the
maximum is concave and rising in $C_m$, so $F_m$ is concave in $m$. The line
through two neighbours $k$ and $k+1$ then lies above $F_m$ at every other whole $m$,
and

$ ell >= a abs(Q) - F_k - (F_(k+1) - F_k) (sum_(g in S) u_g - k) $ <eq:supplyrow>

holds for every plan. For a single unit this is the perspective cut
$ell >= 3 R x^2 abs(Q) - 2 R abs(x)^3 u$ of @frangioni2006. At a solution
with $k <= sum u_g <= k+1$ we add the row that gives the loss of $k$ units for
one part of the step and $k+1$ for the rest.

The state of a unit also brings the planes of its own product closer. A running unit
draws at least its least flow $a$. With head range $w=h_max-h_min$, the products
$(q - a u)(h_max - h) >= 0$ and $(q - a u)(h-h_min) >= 0$ give two more planes. Because
$u$ is zero or one, $u(h_max-h) >= h_max - h - (1-u) w$, and likewise for $h-h_min$. Hence

$ q h &<= q h_max - a (h_max - h - (1-u) w), \
  q h &>= q h_min + a (h - h_min - (1-u) w). $

At $u=1$ they are the McCormick planes for a flow of at least $a$.

At a node of the search the ranges of flows, heads and volumes are shorter
than those of the case, and we draw the planes again on them. For
$Q in [underline(Q),overline(Q)]$ and $h in [underline(h),overline(h)]$ the
McCormick planes miss the product by at most
$ (overline(Q)-underline(Q)) (overline(h)-underline(h)) \/ 4, $
and the chords and tangents of $Psi$, of the level $Z(V)$ and of the friction
$R Q abs(Q)$ miss by an amount that falls with the square of the length. The
error of these laws therefore vanishes as ranges are divided. Laws that are
bounded over the whole case only, such as the head during delayed arrivals, keep
their error, so that not every gap closes.

=== Power limits at the ends of a step

The variable for power is a mean over the step, but its limit holds at every
instant. The volume ranges are narrowest at the ends of a step, and the
initial volume is known. Let $a_t$ be the least power per unit of discharge
over the heads possible at an end $t$. A unit with state $u$ then satisfies
$ a_t q <= P^max u. $

=== Spill forced by the level

A free fall releases at least $R=F(macron(Z))$ at the mean level $macron(Z)$ of a
step, with $F(Z)=D(Z,a_min)$ its discharge at the narrowest permitted opening. Water
stored above the crest of a spillway, which has no gate, must thus spill.
Without this rule the plan would store water there at no cost. Let $L$ be a
line below $F(Z(V))$ on the reachable volumes, $V_0$ its root and
$macron(V)$ the mean volume of the step. Write
$Z(V)-Z(macron(V))=sigma(V)(V-macron(V))$ with $sigma$ between the smallest
and largest slope of the level curve. Because $V-macron(V)$ has mean zero,

$ abs(macron(Z)-Z(macron(V))) <= delta =
  (sigma_max-sigma_min)/2 dot "mean" abs(V-macron(V)), quad
  R >= L(macron(V)) - delta max F'. $

The row matters only for $macron(V) >= V_0$. A straight path that ends below
$V_max$ then stays above $2V_0-V_max$, and its mean distance from
$macron(V)$ is a quarter of its length. The level curve is nearly straight
there, so $delta$ is small.

=== Least flows met by running units

A river below a plant often needs a least flow. The plant provides it while it
runs, and water must pass the turbines unused while it stands still. The linear
program avoids this loss by running a unit for a fraction of every hour. Write
such a limit with nonnegative parts as

$ sum_g a_g x_g + sum_j b_j z_j >= r, quad 0 <= x_g <= X_g u_g, quad r > 0, $

where $x_g$ is the discharge or power of a unit with state $u_g$, and $z_j$
stands for other flows and for a deviation that is paid for. If a unit with
$a_g X_g >= r$ runs, its term below is already $r$. Otherwise
$a_g x_g <= a_g X_g u_g$ holds for each of the others. Hence every schedule obeys

$ sum_g min(a_g X_g, r) u_g + sum_j b_j z_j >= r. $

For one unit and a bypass $z$ this is $z >= r (1-u)$. Terms with a negative
coefficient are first replaced by their greatest value, which is zero here. This
row is the coefficient tightening of integer programming~@mexi2024, applied after the
bounds $x_g <= X_g u_g$ are inserted.

=== Generation from the energy a unit removes

A unit draws $q$ from a node whose head above its lowest outlet head is $z$,
and removes the flux $x=q z$. Its net head is $n=z-k q^2$. Let $u$ be
its state. For any slopes $alpha,a$ define

$ c = max_(q,n) (P(q,n) - alpha q (n+k q^2) - a q). $

Then $P <= alpha x + a q + c u$ at every operating point, and for the idle
unit. Between the knots of a turbine table each term is a polynomial in $q$
and $n$. Its largest Bernstein coefficient bounds the maximum on that cell,
so $c$ is a bound and not a sample. Given a trial point, we choose the
slopes that cut it off most deeply. Units of one plant share their head,
and their planes are combined in the same way.

=== Listed gate positions

One envelope over all positions would let the relaxation pair the small loss
of a wide opening with the flow it chooses for a narrow one. For a gate with
listed positions $k$, let $w_k$ be the binary choice and divide the discharge
and loss as $Q=sum_k q_k$ and $ell=sum_k ell_k$. With
$w_k Q_k^"min" <= q_k <= w_k Q_k^"max"$ only the chosen position carries
water. Its friction satisfies

$ ell_k w_k^2 >= R_k abs(q_k)^3, $

which is exact at integer choices and jointly convex for $w_k>0$. The
tangent at the ratio $x=q_k\/w_k$ is
$ell_k >= 3 R_k x abs(x) q_k - 2 R_k abs(x)^3 w_k$. For levels known from
storage, lines enclose $h_v-h_w=R_k q_k abs(q_k)$ over the discharges of
the position and leave the difference free where $w_k=0$. A position whose
level difference alone would exceed the tunnel capacity cannot be chosen.

=== Passages in the bound
<sec:passage-bounds>

A passage has no resistance to enter the rows above, and near its sill no
largest loss. Two properties of @eq:conductance replace it. First, no level in
the passage exceeds the higher end level $overline(H)$, so for every element

$ Q^2 = integral G_k dif h <= Delta h_k max_(h <= overline(H)) G_k,
  quad ell >= R abs(Q)^3, quad R = sum_k 1 / (max_(h <= overline(H)) G_k), $

with the gate at its widest opening. This is the friction law of the energy
balance with a constant $R$. For a full passage it is exact.

Second, the flow $Q(H_s, H_r)$ from a supplying to a receiving level rises with
$H_s$ and falls with $H_r$, and $abs(Q)$ grows with the opening. Over the
reachable levels we therefore seek planes

$ Q <= alpha H_s + beta H_r + gamma, quad alpha >= 0 >= beta, $

for the widest opening where $Q > 0$ and the narrowest where $Q < 0$. Exchanging
the ends bounds $-Q$ and thus gives the planes below $Q$. The slopes come from a
linear program over a sample of the law that minimizes the plane at the solution
to be cut. For the constant we use the level $N(H_r, Q)$ that a flow needs, which is
explicit and increases with both arguments. On a cell
$[h_0, h_1] times [q_0, q_1]$ of receiving levels and flows

$ Q - alpha H_s - beta H_r <= q_1 - alpha N(h_0, q_0) - beta h_1. $

We halve the cell with the largest right side until it is within 0.01% of the
flow range of a value that the law attains, and take that right side as $gamma$. It is
valid wherever the division stops, so the slopes need not be exact. A level that
cannot change gets the slope zero: any slope would fit it, and a steep one would
magnify rounding errors. Where
$Q < 0$ the supplying level and the needed receiving level take these roles.
Where both levels can lie at or below the sill, the plane must also exceed
$Q = 0$ there.

With listed positions, let $m$ be the least value of the plane over the
reachable levels. Then $q_k <= alpha H_s + beta H_r + gamma - (1 - w_k) m$ holds
for the chosen position and for one without flow. The planes use linear bounds of the
levels in the volumes and, at a pressure junction, the ends of its head range. A
free fall has the constant target level $z_n$. Its planes follow when a solution
violates them if the passage is dry in the middle of the reachable levels.

For the outlet of a plant, $N_p (H, q)$ in @eq:nethead rises with $H$ and $q$. The
least level behind the machines is thus the receiving level or, below a sill, the
sill. From above we use a line in $H$ for the greatest discharge. It is the chord of
$N_p$ where the losses do not depend on the level, since $N_p$ is then convex.
Otherwise the chord is raised by the largest value of
$N_p (H_(i+1)) - "chord"(H_i)$ over a fine sample $H_i$ of the levels. This suffices
because $N_p <= N_p (H_(i+1))$ between two samples.
The nonlinear network model states each element as it is, except that $Phi^"cd"$ of a
partly full element lies between two tables.

The planes are only as close as the range of levels, because the flow through a
partly full passage is convex in the supplying level. The law holds for the mean
levels over a step. A mean level rises with the volumes before and after, so
it lies between its values at both least and at both greatest volumes. This range is
narrower than that of the levels during the step, and @eq:volume-step
limits the volumes themselves. In the spatial search the opening stays free within
its range, so the bound may choose it anew in every hydraulic step.

=== Pricing the continuous master before branching
<sec:pricing>

Any prices for the rows of the continuous relaxation give a bound on income,
even if they are not optimal. We can thus compare a verified schedule with a
bound before the integer solver completes its root linear program. Let the
scaled affine objective be $c_0 + c^T x$, the variable box be $X$, and
the row constraints be $A x + a in B$, where $B$ is a product of
intervals. Unit flow and power have finite upper bounds even before
conditioning them on commitment. Write
$h_D (v) = sup_(d in D) v^T d$. For every row price vector $y$,
$ c_0 + c^T x
  &= c_0 + y^T (A x + a) - y^T a + (c - A^T y)^T x \
  &<= c_0 + h_B (y) - y^T a + h_X (c - A^T y). $
This is weak Lagrangian duality. It holds for every admissible integer
assignment. Each interval contributes its upper endpoint for a positive
price and its lower endpoint for a negative price, multiplied by that
price. A zero price contributes zero even on an unbounded interval.

We obtain prices from sparse PIQP~@piqp applied to the continuous
relaxation with zero quadratic term (@sec:quadratic-solver). We evaluate the inequality on
the original affine rows with outward rounding, enclosing the reduced
costs before maximizing over each variable interval. This charges for
stationarity error even at an incomplete iterate. We skip this calculation
when the variable box is unbounded or an affine representation is
unavailable, and discard nonfinite results. The enclosure concerns the
represented linear coefficients. The hydraulic envelopes and subsequent
SCIP bounds still carry their own numerical tolerances. Only a verified
trajectory supplies the lower bound. If the gap remains open, the
integer and spatial searches can tighten the upper bound further.

=== Volumes that a better schedule can reach
<sec:narrowing>

The products of flow and head in @sec:energy are only as close as the range of
heads. River capacities would let a lake fill or empty within hours, so the
ranges from water balance alone are wide. Most of them cost more water than a
better schedule can afford. Let $U$ be the bound for the prices $y$, let
$d = c - A^T y$, and let $f_j$ be the end of the range of $x_j$ where
$d_j x_j$ is largest. The same calculation gives for every schedule $x$

$ "income"(x) <= U - sum_j abs(d_j) abs(x_j - f_j). $

A schedule that earns at least the verified income $L$ therefore satisfies
$sum_j abs(d_j) abs(x_j - f_j) <= U - L$. The volume of a lake at time $t$ is a
sum $V_0 + sum_j a_j x_j$ over earlier flows. Its largest value under this one
budget follows without a linear program: start from $x = f$ and move the flows
to their other end in the order of $abs(a_j) \/ abs(d_j)$, the volume gained
per unit of income, until the budget is spent. The smallest value follows in
the same way.

This is the reduced-cost form of optimality-based bounds
tightening~@belotti2010. The argument holds for any prices, so a rough
solution of the first linear program suffices. We then build the relaxation
again with the narrower ranges. Its bound covers every schedule that earns
more than $L$, and the larger of the two values bounds all schedules.

The final solution on these ranges has better prices and a smaller $U$. When only
the bound is wanted, we narrow the ranges with them again and repeat while $U$
falls by more than a tenth of its distance to $L$.

At the root of the search tree, linear programs then find the least and greatest value
of each volume, flow and head whose laws still err by more than their part, in the relaxation with the added row "income is
at least the best verified one plus the requested gap". A schedule outside these ranges
cannot improve on the best one by more than that gap.

=== Commands from the search relaxation
<sec:recovery>

The division into an integer master and a continuous subproblem follows
the structure of outer approximation~@duran1986. Here the hydraulic
subproblem is nonconvex. We use only globally valid inequalities for
the upper bound. A failed local solve supplies neither an infeasibility
proof nor a cut.

The relaxation chooses discharges. The openings that produce them follow
from the physical laws. An adjustable tunnel gate with discharge $Q$ and
loss $ell$ must supply the resistance $ell\/abs(Q)^3$, and we take the
opening whose $K_e (b)$ is nearest.

A commanded withdrawal is held over each operating interval, so the relaxation
equates its values at the hydraulic steps of the interval. For a gate with a nonlinear
law we find the opening that releases the chosen discharge at the relaxation's
reservoir level.
These openings are starting values. Dispatch optimizes the opening held in
each interval.

The bound $U$ holds for the time steps of the case. A plan can need finer steps
to pass replay. Dispatch divides only the steps that carry the error, separately
in each hydraulic system, and the schedule keeps them. The search and its linear
programs stay on the steps of the case.

Let $L$ be the income of the schedule on its own steps, and $L_0$ the
income of the same controls on the steps of the case. The difference $L-L_0$ is the
error of the coarser steps, and $L$ can exceed $U$ by it. If the controls meet all
limits on the steps of the case, they are a feasible point of the model that $U$
bounds. Then $L_0 <= U$, and we report the gap $(U-L_0)\/max(1, abs(L_0))$. If they
miss a limit there, they are no point of that model and we report no gap. Another
schedule that needs finer steps can then earn far more than both $L$ and $U$.
The same relaxation on the steps of the schedule, merged over all hydraulic
systems, gives a bound for the schedules on those steps, and thus a gap.

#block(breakable: false)[
  #bibliography("references.bib", style: "ieee", title: "References")
]
