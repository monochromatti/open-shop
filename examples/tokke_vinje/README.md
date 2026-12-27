# Tokke–Vinje case

This example reconstructs a hydraulic and generation case from
[SINTEF's public dataset](https://gitlab.sintef.no/energy/open-modelling-tools/open-datasets/tokke-vinje-watercourse/),
pinned to revision `ba2f2fc1f95d18978a04dd2c658aeef79126981b`.
It reads YAML, CSV and literal notebook configuration without executing upstream
Python. Source data and generated cases remain external to the package.

From the package root:

```sh
nix develop .#data -c python3 examples/tokke_vinje/fetch.py
nix develop .#data -c python3 examples/tokke_vinje/import.py --hours 24 --output examples/tokke_vinje/generated
nix develop -c cargo run --release -p openshop --example schedule -- examples/tokke_vinje/generated/tokke_vinje_24h.json 60 > schedule.json
```

The data shell supplies Git, Python and PyYAML. Without Nix, use Python 3 with PyYAML
or Ruby/Psych; Git fetches and verifies the source revision. An existing checkout
can be supplied with `--source /path/to/checkout`. The importer accepts `--start`,
`--hours`, `--output` and `--profile operating|hydraulic`. The default operating
profile includes the current source's seasonal hard release and storage rules;
the hydraulic profile omits those rules. Input dates use UTC. Generated JSON
uses the Rust case schema, with storage in cubic metres.

The reconstruction uses historical prices, scaled historical inflows and
initial reservoir levels. Shared intakes and penstocks are explicit pressure
links. Missing commitment history uses an all-off initial policy.

Each turbine uses its efficiency curve at nominal head for every head. The
source also gives curves at the lowest and highest head, but these are not
measurements: efficiency falls by 5% at the lowest reservoir head, however
narrow the range. At Tokke that range is 3.5 m and leaves out about 13 m of
friction, so the plant would run far below its table at 71–79% efficiency.

Water left at the end is worth the energy it can still produce in the modelled
plants, at the mean price of the week after the horizon. NVE's energy
equivalents continue to the sea; the part produced below Hogga is subtracted,
since water leaving the model earns nothing. Water above the highest regulated
level (HRL) adds no value because it runs over the spillway.

The Vest reach combines Lio discharge, incoming bypass/spill arrivals and natural
inflow. Bandak remains Lio's hydraulic reference; Vest receives the water.
Current annual minimum-release and storage tables are applied to the requested
historical dates; historical rule revisions are not reconstructed.

Bypass, spill and transfer costs come from the source. Where its cost rises with
flow, parallel reaches carry one cost step each, up to 200 m³/s in total.
Reservoirs may rise above HRL, to the end of the source's level curve, and then
spill. Bypasses that the source closes permanently are left out.

Conditional environmental waivers, reserve products and the source's penalties
for exceeded limits are outside this reconstruction. River capacities are hard, and the
dataset supplies no calibrated river delays. Invalid initial storage fails
instead of being clipped.

Lakes that start above their tunnel mouths are kept above them. In winter and
spring Førsvatn and Våmarvatn often start below: then the lake keeps its full
storage range and no water passes that end of the tunnel below the height of the
mouth. Their tunnels normally flow towards these lakes, so the mouth is a sill
without loss: water leaves it without the depth that this takes, and Totak supplies
Våmarvatn as long as it stands above the mouth. A lake that supplies a tunnel
would get a crest instead, whose width is an estimate from the tunnel's
length and friction. With such a crest at Våmarvatn too, income in the January week's first two days is 22% lower. The gap
between schedule and bound is larger for winter starts; see the
[solver benchmarks](../../docs/solver-experiments.md#current-inputs).

Inflows scale each gauge's flow by the published annual volume over the
gauge's own 1991–2020 mean. The source notebook divides by the mean of another
series, which overstates Bandak's inflow by 12%. The first week of September
2024 contains the highest hourly flow on record at the gauge used for Bandak,
so treat that week as a flood case. The source gives the Venemo–Totak tunnel no
gate, so Venemo drains faster in the model than its measured levels show. Generated `metadata.json` records provenance, mappings and
exclusions; consult it before interpreting a result as an operating schedule.

Synthetic importer tests need no external data:

```sh
nix develop .#data -c python3 -m unittest discover -s examples/tokke_vinje -p 'test_*.py'
```

The optional integration check uses an external pinned checkout:

```sh
nix develop .#data -c python3 examples/tokke_vinje/test_import.py --source examples/tokke_vinje/data/tokke-vinje-watercourse
```

No explicit redistribution license was found in the pinned source revision.
Fetch it separately and retain its original terms and provenance.
