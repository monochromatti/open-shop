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
rivers, split and merge connections, and, in the tabulated one, a small
forebay. Pass `--input` once per case to include other networks, pumping schedules, reserve groups,
or an imported Tokke–Vinje case. The output directory must be outside the
repository and new or empty. Each seed retains exact JSON inputs, the
reference and short-budget schedules when available, and process diagnostics.
`runs.jsonl` records wall time, feasibility and objective.

With `--replan`, each seed additionally executes the first half of the
reference schedule and compares cold and warm replanning after a forecast
change, unit outage, or new reservoir ceiling. A case with prescribed unit states
or a window that crosses the restart boundary may require different
replanning inputs. A new operating restriction can make the restarted case
infeasible. The campaign saves that case with the executed reservoir and river
history for investigation. This campaign runs separately from pull
request CI.

## Comparing solvers

The [benchmark notes](solver-experiments.md) report the first verified
plan, return time and objective on fixed and distributed delays and Tokke–Vinje.

Build the release `schedule` example from each revision and keep the two
executables in separate directories. Run from the upgrade checkout. The output
directory must be new. For example, after importing the Tokke–Vinje files
described in the [import guide](../examples/tokke_vinje/README.md), run

```sh
python3 scripts/benchmark.py /tmp/baseline/schedule /tmp/candidate/schedule \
  --output /tmp/openshop-comparison --repeat 3 --seconds 30 \
  --input /tmp/tokke/tokke_vinje_24h.json \
  --input /tmp/tokke/tokke_vinje_168h.json > /tmp/comparison.jsonl
```

The script generates hourly 24, 168 and 336 hour cases from
[`scripts/watercourses.py`](../scripts/watercourses.py), with two daily price
harmonics and constant inflows:

| Name | Watercourse |
| --- | --- |
| `fixed` | The bundled cascade: two lakes, five fixed river delays, a 200,000 m³ forebay with a spillway |
| `distributed` | The same, each delay spread uniformly with the same mean |
| `small-forebay`, `small-forebay-distributed` | The same two with a 1,000 m³ forebay, no spillway and nearly worthless stored water. A stress test: units can hardly start or stop |
| `joined-lakes` | Two lakes joined by an open tunnel, two units |
| `shared-tunnel` | One lake and four units behind one headrace tunnel |
| `river-lakes` | Three lakes in series, joined by delayed rivers, four units |
| `adjustable-gates` | Two lakes feeding two units through continuously adjustable gates |

Pass `--watercourse NAME`, repeated as needed, to run only some of them.
The script also accepts other JSON inputs. Pass an empty `--hours` list to run
only the supplied files.

`--fixtures` adds the synthetic parity cases in `examples/data/parity`: a
submerged two-reservoir cascade with different terminal water values, a wet
reservoir outlet into a reach with a uniform 0–2 h travel time and 6 h of
pre-horizon release, and a reversible pump/turbine pair with a listed-position
side gate. `tests/integration/parity_fixtures.rs` solves them and checks accounting and
conservation identities from the schedule arrays: the horizon water balance of
every reservoir from machine, tunnel, withdrawal and arrival volumes, reach
inventory against releases and arrivals, and the signed objective from the
reported power, stored water and transit inventory. The reach and power checks
reuse the schedule's own routing and conversion, so transport timing is checked
only by the hand-computed dispersed-reach case. The test also checks that a
transfer changes stored value by the difference of the two water values, and
that removing or misrouting a release fails the water check.

Every record carries an `outcome`. A `schedule` binary gives
`expired_unverified` (no schedule), `replay_failure` (a returned schedule that
fails validation or has no normalized replay error at most one) or
`verified`, and `first_verified_seconds` from the summary line the example
writes to standard error (its `.log` file next to the output). With `--gap G`
the binaries are run as `check_gap CASE cold SECONDS G` and report the upper
bound, relative gap and time to first verified schedule, with outcome
`verified_on_target` or `verified_outside_gap` (from the exit code, since the
printed gap is rounded), `expired_unverified`, or `error` when the binary
fails before solving. For
example

```sh
python3 scripts/benchmark.py target/release/examples/check_gap \
  --output /tmp/parity --fixtures --hours 24 168 336 --seconds 60 --gap 0.01
```

Compare economics between engines only after both schedules pass the same
physical checks. `python3 -m unittest scripts/test_benchmark.py` tests the
outcome classes.

Runs alternate executable order between repetitions. Each record reports
process wall time including preparation and JSON output. Only a successful
exit with a feasible schedule and normalized replay error at most one
receives an objective. The solver performs replay internally. Keep the
schedule and log for each run to investigate failures and unexpected
objective differences. Record the CPU, native library versions and competing
load when comparing time-limited solves.
