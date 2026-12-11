#!/usr/bin/env python3
"""Compare release schedule binaries on identical cold starts, one at a time."""

import argparse
import json
import math
from pathlib import Path
import subprocess
import time


def cascade(hours, distributed):
    source = Path(__file__).resolve().parents[1] / "examples/data/cascade.json"
    case = json.loads(source.read_text())
    case["grid"] = list(range(hours + 1))
    case["prices"] = [
        60 + 45 * math.sin((t - 8) * math.pi / 12) + 12 * math.sin(t * math.pi / 6)
        for t in range(hours)
    ]
    case["inflows"] = {"Upper A": [9] * hours, "Upper B": [6] * hours}
    if distributed:
        for river in case["system"]["rivers"]:
            delay = river["transport"]["delay"]
            # Uniform travel time with the same mean as the fixed delay.
            river["transport"] = {
                "kind": "distributed",
                "curves": [{"reference_flow": 0, "edges": [0, 2 * delay], "weights": [1]}],
            }
    return case


def measure(binary, case, seconds, output):
    started = time.monotonic()
    with output.open("wb") as out, output.with_suffix(".log").open("wb") as err:
        result = subprocess.run([binary, case, str(seconds)], stdout=out, stderr=err)
    elapsed = time.monotonic() - started
    schedule = json.loads(output.read_text()) if result.returncode == 0 else {}
    error = (schedule.get("time_error") or {}).get("normalized_max")
    verified = (
        schedule.get("validation", {}).get("feasible", False)
        and error is not None and error <= 1
    )
    return {
        "case": case.name, "binary": str(binary), "output": str(output),
        "seconds": elapsed, "exit": result.returncode, "verified": verified,
        "normalized_error": error, "objective": schedule["objective"] if verified else None,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binaries", nargs="+", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--input", action="append", type=Path, default=[])
    parser.add_argument("--hours", nargs="*", type=int, default=[24, 168, 336])
    parser.add_argument("--seconds", type=float, default=30)
    parser.add_argument("--repeat", type=int, default=1)
    args = parser.parse_args()
    args.output.mkdir(parents=True)
    cases = list(args.input)
    for hours in args.hours:
        for kind in ("fixed", "distributed"):
            path = args.output / f"{kind}-{hours}.json"
            path.write_text(json.dumps(cascade(hours, kind == "distributed")))
            cases.append(path)
    binaries = list(enumerate(args.binaries))
    for trial in range(args.repeat):
        for i, case in enumerate(cases):
            for j, binary in binaries:
                output = args.output / f"schedule-{trial}-{i}-{j}.json"
                record = measure(binary.resolve(), case, args.seconds, output)
                print(json.dumps(record), flush=True)
        binaries.reverse()


if __name__ == "__main__":
    main()
