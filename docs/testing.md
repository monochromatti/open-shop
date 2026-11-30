# Optimization campaigns

The isolated fuzz campaign uses native case JSON and the Rust scheduling
examples. Each seed varies prices, inflows and available gate positions. A
longer solve first supplies a schedule that passes finer replay. The campaign
uses its discharges, selected gates and river arrivals to construct operating
restrictions, then measures a fresh cold solve under the shorter allowance.
A seed without a verified reference is reported separately because its
feasibility is unknown.

Build the drivers and run the campaign from the repository root:

```sh
nix develop -c cargo build --release -p openshop --example schedule --example rolling_horizon
nix develop .#data -c python3 scripts/fuzz.py \
  --schedule target/release/examples/schedule \
  --replan target/release/examples/rolling_horizon \
  --count 24 --seconds 8 --reference-seconds 60 \
  --output /tmp/openshop-campaign
```

The default inputs are the bundled cascades with pressure loops, delayed
rivers, split and merge connections, and a small forebay. Pass `--input`
once per case to include other networks, pumping schedules, reserve groups,
or an imported Tokke–Vinje case. The output directory must be outside the
repository and new or empty. Each seed retains exact JSON inputs, the
reference and short-budget schedules when available, and process diagnostics.
`runs.jsonl` records wall time, feasibility and objective.

With `--replan`, each seed additionally executes the first half of the
reference schedule and compares cold and warm replanning after a forecast
change, unit outage, or new reservoir ceiling. A case with a fixed commitment
or a window that crosses the restart boundary may require different
replanning inputs. A new operating restriction can make the restarted case
infeasible. The campaign saves that case with the executed reservoir and river
history for investigation. This campaign runs separately from pull
request CI.
