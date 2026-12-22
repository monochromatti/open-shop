# Reserve products as generic groups

OpenSHOP schedules spinning reserve capacity with generic `ReserveGroup`s.
This note states how the Nordic balancing products used with SHOP map onto
those groups, what the mapping enforces, and what it does not. The executable
reference is `tests/integration/reserve_products.rs`. Market bidding and settlement are out
of scope. Sources: the SHOP reserve-group, generator reserve-capability and
reserve-market documentation.

## Product rules

| Product | Direction | Response | Rule used here |
| --- | --- | --- | --- |
| FCR-N | up and down | about 3 min | One volume, delivered symmetrically: equal up and down bands. |
| FCR-D up / down | one direction each | seconds to about 3 min | Separate up and down products. |
| aFRR | up and down | about 5 min | Separate up and down volumes, often equal. |
| mFRR | up or down | about 15 min | Separate up and down volumes. |

All products held in the same interval are *simultaneous obligations*: each
MW of headroom above (or below) a unit's scheduled power can serve one product
only. The check is conservative: the bands of all groups in one direction are
activated together at one station operating point per direction, so the summed
upward (or downward) activation must be deliverable at once.

## Encoding

- **One group per product and direction set.** `up_requirement` and
  `down_requirement` are the obligations in MW; `response_hours` is the full
  activation time. FCR-N uses one group with equal up and down requirements.
- **Eligibility** is the group's unit list, together with each unit's
  `reserve.available` and the `ReserveAvailable` series. A unit outside the
  list has no allocation variable for that product.
- **Shared headroom.** Allocations of all groups add up per unit:
  `Σ up ≤ P_max − P` and `Σ down ≤ P − P_min`, at the unit's operating limits.
  The activated operating points must also respect discharge limits at the
  scheduled heads.
- **Response.** The fastest response time among a plant's groups and the
  unit and plant power ramps limit the total change that the reserved bands
  may demand.
- **Energy.** A positive `activation_hours` requires per-unit energy
  budgets, which allocations across groups share.
- **Hard or priced.** Without `shortfall_cost`, requirements are hard; with
  it, unserved MW is priced and reported in `ReserveSchedule`.

## Hydraulics

Each station's up and down operating points use the scheduled node heads,
their own total discharge through the common tailrace (`tailwater_curve` or
`tailrace_loss`), and the unit conversion laws. Holding node heads fixed
during the response is an approximation: activation routing, reservoir level
changes and pressure transients during the activation are not modeled.

## What the groups do not encode

- **Per-unit symmetry** (#148). FCR-N symmetry is enforced on the group totals, not
  per unit. A unit can hold more up than down band if another unit compensates.
- **Droop and frequency-proportional activation** (#149). Capacity is a MW band. The
  regulating-strength (MW/Hz) characteristic and the shape of the FCR-D
  activation curve are not represented.
- **Activation-dependent hydraulics** (#150). See above: heads stay at their
  scheduled values.

The test suite checks that a dispatch meeting all four obligations does not
assign the same headroom twice. It also rejects allocations that are feasible
only if headroom sharing, FCR-N symmetry or qualification is ignored, or
reports the shortfall when that requirement is priced.
