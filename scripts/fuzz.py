#!/usr/bin/env python3
"""Run isolated scheduling experiments on native JSON watercourses."""

import argparse
import copy
import json
import pathlib
import random
import subprocess
import time


ROOT = pathlib.Path(__file__).resolve().parents[1]


def run(executable, arguments, timeout):
    started = time.monotonic()
    try:
        result = subprocess.run(
            [executable, *map(str, arguments)],
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
    except subprocess.TimeoutExpired:
        return None, {"seconds": time.monotonic() - started, "error": "process timeout"}
    record = {"seconds": time.monotonic() - started, "exit_status": result.returncode}
    try:
        return json.loads(result.stdout), record
    except json.JSONDecodeError:
        record["error"] = result.stderr.strip()[-2000:] or "missing JSON result"
        return None, record


def scaled(series, factor):
    """Multiply a number, or values over time, by the results of `factor`."""
    if not isinstance(series, dict):
        return series * factor()
    return {**series, "values": [value * factor() for value in series["values"]]}


def perturb(base, rng):
    case = copy.deepcopy(base)
    case["prices"] = scaled(case["prices"], lambda: rng.uniform(0.75, 1.25))
    for reservoir in case["system"]["reservoirs"]:
        scale = rng.uniform(0.9, 1.1)
        reservoir["inflow"] = scaled(reservoir.get("inflow", 0.0), lambda: scale)
    for tunnel in case["system"].get("tunnels", []):
        passage = tunnel["passage"]
        if not tunnel.get("gate") and [e["kind"] for e in passage] == ["loss"]:
            # Leave the original geometry available. The solve may try a
            # partially open gate while respecting the actual pressure law.
            passage[0]["movable"] = True
            tunnel["gate"] = dict(openings=[rng.uniform(0.65, 0.95), 1.0])
    return case


def restrict(case, witness, rng):
    """Add limits that the witness meets, so that the case stays feasible."""
    case = copy.deepcopy(case)
    system = case["system"]
    limits = case.setdefault("limits", [])
    starts = case["grid"][:-1]
    cells = [witness["grid"].index(t) for t in starts]

    def add(name, quantity, values, sides):
        series = dict(times=starts, values=values)
        limits.append(dict(name=name, quantity=quantity, **{side: series for side in sides}))

    for u, unit in enumerate(system.get("units", [])):
        if rng.random() < 0.55 and not unit.get("pump_characteristic"):
            add(
                f"{unit['name']} given flow",
                dict(flow=dict(through=[unit["name"]])),
                [witness["unit_flow"][u][t] for t in cells],
                ("min", "max"),
            )
    for e, tunnel in enumerate(system.get("tunnels", [])):
        if tunnel.get("gate") and rng.random() < 0.5:
            add(
                f"{tunnel['name']} given opening",
                dict(opening=tunnel["name"]),
                [witness["tunnel_opening"][e][t] for t in cells],
                ("min", "max"),
            )
    for r, river in enumerate(system.get("rivers", [])):
        if rng.random() < 0.45:
            minima = []
            for j, start in enumerate(cells):
                end = witness["grid"].index(case["grid"][j + 1])
                volume = sum(witness["river_arrival_volume"][r][start:end])
                mean = volume / (3600.0 * (case["grid"][j + 1] - case["grid"][j]))
                minima.append(max(0.0, mean * rng.uniform(0.5, 0.9)))
            add(
                f"{river['name']} least arrival",
                dict(flow=dict(arriving=[river["name"]])),
                minima,
                ("min",),
            )
    return case


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--schedule", type=pathlib.Path, required=True, help="compiled schedule example"
    )
    parser.add_argument("--replan", type=pathlib.Path, help="compiled rolling_horizon example")
    parser.add_argument(
        "--input",
        type=pathlib.Path,
        action="append",
        help="native case JSON; repeat for a diverse case corpus",
    )
    parser.add_argument("--output", type=pathlib.Path, required=True)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--count", type=int, default=24)
    parser.add_argument("--seconds", type=float, default=8.0)
    parser.add_argument("--reference-seconds", type=float, default=60.0)
    args = parser.parse_args()
    args.output = args.output.resolve()
    if (
        args.output.is_relative_to(ROOT)
        or args.count < 1
        or not 0 < args.seconds <= args.reference_seconds
    ):
        parser.error(
            "use an output directory outside the repository and positive ordered allowances"
        )
    args.output.mkdir(parents=True, exist_ok=True)
    for executable in (args.schedule, args.replan):
        if executable is not None and not executable.is_file():
            parser.error(f"missing executable {executable}")
    args.schedule = args.schedule.resolve()
    args.replan = args.replan.resolve() if args.replan else None
    inputs = args.input or sorted((ROOT / "examples/data").glob("*.json"))
    bases = [json.loads(path.read_text()) for path in inputs]
    with (args.output / "runs.jsonl").open("x") as report:
        for i in range(args.count):
            seed = args.seed + i
            directory = args.output / f"seed-{seed}"
            directory.mkdir()
            record = {"seed": seed, "base": str(inputs[i % len(inputs)]), "allowance": args.seconds}
            rng = random.Random(seed)
            case = perturb(bases[i % len(bases)], rng)
            original = directory / "reference_case.json"
            save(original, case)
            reference, record["reference"] = run(
                args.schedule,
                [original, args.reference_seconds],
                args.reference_seconds + 15,
            )
            if reference is not None and reference["validation"]["feasible"]:
                witness = directory / "reference_schedule.json"
                save(witness, reference)
                candidate = directory / "case.json"
                save(candidate, restrict(case, reference, rng))
                result, record["solve"] = run(
                    args.schedule,
                    [candidate, args.seconds],
                    args.seconds + 15,
                )
                if result is not None:
                    save(directory / "schedule.json", result)
                    record["solve"].update(
                        feasible=result["validation"]["feasible"],
                        objective=result["objective"],
                    )
                if args.replan and len(case["grid"]) > 2:
                    scenario = ("forecast", "outage", "restriction")[i % 3]
                    replanned, record["replan"] = run(
                        args.replan,
                        [
                            original,
                            witness,
                            args.seconds,
                            scenario,
                            directory / "restart_case.json",
                        ],
                        2 * args.seconds + 20,
                    )
                    if replanned:
                        record["replan"].update(replanned)
            else:
                record["reference"]["feasible"] = False
            report.write(json.dumps(record, allow_nan=False) + "\n")
            report.flush()
            print(json.dumps(record), flush=True)


if __name__ == "__main__":
    main()
