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
            capture_output=True, text=True, timeout=timeout, check=False,
        )
    except subprocess.TimeoutExpired:
        return None, {"seconds": time.monotonic() - started, "error": "process timeout"}
    record = {"seconds": time.monotonic() - started, "exit_status": result.returncode}
    try:
        return json.loads(result.stdout), record
    except json.JSONDecodeError:
        record["error"] = result.stderr.strip()[-2000:] or "missing JSON result"
        return None, record


def perturb(base, rng):
    case = copy.deepcopy(base)
    case["prices"] = [price * rng.uniform(0.75, 1.25) for price in case["prices"]]
    for rates in case.get("inflows", {}).values():
        scale = rng.uniform(0.9, 1.1)
        rates[:] = [rate * scale for rate in rates]
    case.setdefault("operations", [])
    scheduled = {
        tuple(op["object"].items())[0]
        for op in case["operations"] if op["attribute"] == "opening"
    }
    for tunnel in case["system"].get("tunnels", []):
        opening = tunnel.get("opening", 1.0)
        if (opening == 1.0 and tunnel.get("initial_opening") in (None, 1.0)
                and not tunnel.get("gate_positions")
                and ("tunnel", tunnel["name"]) not in scheduled):
            # Leave the original geometry available. The solve may try a
            # partially open gate while respecting the actual pressure law.
            tunnel["gate_positions"] = [rng.uniform(0.65, 0.95), 1.0]
    return case


def restrict(case, witness, rng):
    case = copy.deepcopy(case)
    system = case["system"]
    operations = case.setdefault("operations", [])
    existing = {(next(iter(op["object"].items())), op["attribute"]) for op in operations}
    cells = [witness["grid"].index(t) for t in case["grid"][:-1]]

    def add(kind, name, attribute, times, values):
        if ((kind, name), attribute) not in existing:
            operations.append(dict(object={kind: name}, attribute=attribute,
                                   times=times, values=values))

    for u, unit in enumerate(system.get("units", [])):
        if rng.random() < 0.55 and not unit.get("pump_characteristic"):
            add("unit", unit["name"], "discharge", case["grid"][:-1],
                [witness["unit_flow"][u][t] for t in cells])
    for e, tunnel in enumerate(system.get("tunnels", [])):
        if tunnel.get("gate_positions") and rng.random() < 0.5:
            add("tunnel", tunnel["name"], "opening", case["grid"][:-1],
                [witness["tunnel_opening"][e][t] for t in cells])
    for r, river in enumerate(system.get("rivers", [])):
        if isinstance(river.get("law"), dict) and river["law"].get("kind") == "delta":
            continue
        if rng.random() < 0.45:
            minima = []
            for j, start in enumerate(cells):
                end = witness["grid"].index(case["grid"][j + 1])
                volume = sum(witness["river_arrival_volume"][r][start:end])
                mean = volume / (3600.0 * (case["grid"][j + 1] - case["grid"][j]))
                minima.append(max(0.0, mean * rng.uniform(0.5, 0.9)))
            operation = river.get("operation", {})
            if operation.get("arrival_policy") != "pointwise" and not operation.get("arrival_window_grid"):
                add("river", river["name"], "min_arrival", case["grid"][:-1], minima)
    return case


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--schedule", type=pathlib.Path, required=True, help="compiled schedule example")
    parser.add_argument("--replan", type=pathlib.Path, help="compiled rolling_horizon example")
    parser.add_argument("--input", type=pathlib.Path, action="append",
                        help="native case JSON; repeat for a diverse case corpus")
    parser.add_argument("--output", type=pathlib.Path, required=True)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--count", type=int, default=24)
    parser.add_argument("--seconds", type=float, default=8.0)
    parser.add_argument("--reference-seconds", type=float, default=60.0)
    args = parser.parse_args()
    args.output = args.output.resolve()
    if args.output.is_relative_to(ROOT) or args.count < 1 or not 0 < args.seconds <= args.reference_seconds:
        parser.error("use an output directory outside the repository and positive ordered allowances")
    args.output.mkdir(parents=True, exist_ok=True)
    for executable in (args.schedule, args.replan):
        if executable is not None and not executable.is_file():
            parser.error(f"missing executable {executable}")
    args.schedule = args.schedule.resolve()
    args.replan = args.replan.resolve() if args.replan else None
    inputs = args.input or sorted((ROOT / "crates/openshop/examples/data").glob("*.json"))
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
                args.schedule, [original, args.reference_seconds], args.reference_seconds + 15,
            )
            if reference is not None and reference["validation"]["feasible"]:
                witness = directory / "reference_schedule.json"
                save(witness, reference)
                candidate = directory / "case.json"
                save(candidate, restrict(case, reference, rng))
                result, record["solve"] = run(
                    args.schedule, [candidate, args.seconds], args.seconds + 15,
                )
                if result is not None:
                    save(directory / "schedule.json", result)
                    record["solve"].update(
                        feasible=result["validation"]["feasible"], objective=result["objective"],
                    )
                if args.replan and len(case["prices"]) >= 2:
                    scenario = ("forecast", "outage", "restriction")[i % 3]
                    replanned, record["replan"] = run(
                        args.replan, [original, witness, args.seconds, scenario, directory / "restart_case.json"],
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
