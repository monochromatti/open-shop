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
nix develop -c cargo build --release -p straum --example schedule --example rolling_horizon
nix develop .#data -c python3 scripts/fuzz.py \
  --schedule target/release/examples/schedule \
  --replan target/release/examples/rolling_horizon \
  --count 24 --seconds 8 --reference-seconds 60 \
  --output /tmp/straum-campaign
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

## Comparing solver problems

A refactor should pass exactly the same problems to the solvers as before. Two
searches of the same code differ, because plans are dispatched on several
threads. `scripts/compare_problems.py` therefore compares, for each case,

- the first linear program of the plan search: columns, ranges, objective and
  rows, in order,
- every nonlinear dispatch of given controls, first without a starting
  trajectory and then from the controls: algebraic rows, starting values, and
  the physical equations with their values and gradients at nine points,
- every dispatch result: each variable, the status and the number of iterations.

Build the `record` example from each revision and keep the two executables
apart. The output directory must be new.

```sh
git worktree add /tmp/baseline main
(cd /tmp/baseline && nix develop -c cargo build --release -p straum --features record --example record)
nix develop -c cargo build --release -p straum --features record --example record
python3 scripts/compare_problems.py \
  /tmp/baseline/target/release/examples/record target/release/examples/record \
  --output /tmp/problems
```

This takes a few seconds for the bundled cases and the 24 hour cases of
`scripts/watercourses.py`. They have no reserves, terminal value cuts or gate
interlocks. The tests do. Let them save their cases, and compare those as well:

```sh
mkdir /tmp/cases
STRAUM_SAVE_CASES=/tmp/cases nix develop -c cargo nextest run -p straum --features record
python3 scripts/compare_problems.py BASELINE CANDIDATE --output /tmp/test-problems --input /tmp/cases/*.json
```

The report names the first record that differs and its first line. Records of
cases that differ stay in the output directory. Text after `#` in them, such as
the name of a row, is not compared.

The comparison leaves out the cuts added during the search, the programs that
start from a known schedule, the coupled hydraulic equations of the bound, the
settings of SCIP, and the search itself. Both revisions must read the same case
and controls. Physical equations are compared by value, so that their data can
be stored differently. A change that acts only away from the nine points shows
only if it changes a result.

## Comparing solvers

The [benchmark notes](solver-experiments.md) report the first verified
plan, return time and objective on fixed and distributed delays and Tokke–Vinje.

Build the release `schedule` example from each revision and keep the two
executables in separate directories. Run from the repository root. The output
directory must be new. For example, after importing the Tokke–Vinje files
described in the [import guide](../examples/tokke_vinje/README.md), run

```sh
python3 scripts/benchmark.py /tmp/baseline/schedule /tmp/candidate/schedule \
  --output /tmp/straum-comparison --repeat 3 --seconds 30 \
  --input /tmp/tokke/tokke_vinje_24h.json \
  --input /tmp/tokke/tokke_vinje_168h.json > /tmp/comparison.jsonl
```

The script generates hourly 24, 168 and 336 hour cases from
[`scripts/watercourses.py`](../scripts/watercourses.py), with two daily price
harmonics (and constant inflows, except `mixed-valley`):

| Name | Watercourse |
| --- | --- |
| `fixed` | The bundled cascade: two lakes, five fixed river delays, a 200,000 m³ forebay with a spillway |
| `distributed` | The same, each delay spread uniformly with the same mean |
| `small-forebay`, `small-forebay-distributed` | The same two with a 1,000 m³ forebay, no spillway and nearly worthless stored water. A stress test: units can hardly start or stop |
| `joined-lakes` | Two lakes joined by an open tunnel, two units |
| `shared-tunnel` | One lake and four units behind one headrace tunnel |
| `river-lakes` | Three lakes in series, joined by delayed rivers, four units |
| `adjustable-gates` | Two lakes feeding two units through continuously adjustable gates |
| `mixed-valley` | Pressure tunnels, a river whose travel time shortens with flow, and varying inflows |

Pass `--watercourse NAME`, repeated as needed, to run only some of them.
The script also accepts other JSON inputs. Pass an empty `--hours` list to run
only the supplied files.

`--fixtures` adds the synthetic parity cases in `examples/data/parity`: a
submerged two-reservoir cascade, a reservoir outlet into a dispersed reach with
pre-horizon release, and a reversible pump/turbine with a listed-position gate.
`tests/integration/parity_fixtures.rs` checks their water balances, reach
inventory and objective from the schedule arrays.

Every record carries an `outcome`: `verified`, `replay_failure` (a schedule that
fails validation or replay) or `expired_unverified`, with `first_verified_seconds`
from the example's log. With `--gap G` the binaries run as
`check_gap CASE cold SECONDS G`, add the upper bound and gap, and the outcome
becomes `verified_on_target` or `verified_outside_gap`, or `error` when the
binary fails before solving. For example

```sh
python3 scripts/benchmark.py target/release/examples/check_gap \
  --output /tmp/parity --fixtures --hours 24 168 336 --seconds 60 --gap 0.01
```

Compare economics between engines only after both schedules pass the same
physical checks. `python3 -m unittest scripts/test_benchmark.py` tests the
outcome classes.

Runs alternate executable order between repetitions, and wall time includes
preparation and JSON output. Only a verified schedule receives an objective.
Record the CPU, native library versions and competing load when comparing
time-limited solves.
