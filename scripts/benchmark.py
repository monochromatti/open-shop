#!/usr/bin/env python3
"""Compare release schedule binaries on identical cold starts, one at a time.

Each record has an `outcome`: `expired_unverified` (no schedule returned),
`replay_failure` (a schedule that fails validation or finer replay),
`verified` (schedule binaries, no bound), and with `--gap` for bounded
binaries such as the `check_gap` example `verified_on_target` or
`verified_outside_gap`. A bounded run that fails before solving is `error`.
`first_verified_seconds` is measured inside the solve, `seconds` around the
process.
"""

import argparse
import json
import re
import subprocess
import time
from pathlib import Path

from watercourses import CASES, QUARTER_HOUR_CASES


def classify(schedule):
    """Outcome of a `schedule` run from its JSON output (empty if none)."""
    if not schedule:
        return "expired_unverified"
    replay = schedule.get("replay") or {}
    feasible = all(s.get("validation", {}).get("feasible", False) for s in (schedule, replay))
    return "verified" if feasible and normalized_error(schedule) <= 1 else "replay_failure"


def normalized_error(schedule):
    """Largest difference that finer steps made, relative to the accuracy."""
    replay = schedule.get("replay") or {}
    return replay.get("time_error", {}).get("normalized_max", float("inf"))


def parse_bounded(text, exit_code):
    """Fields of a `check_gap` summary line. Its exit code decides the gap
    outcome, since the printed gap is rounded."""
    fields = dict(re.findall(r"(\w+)=(\S+)", text))
    number = lambda key: (
        None if fields.get(key, "none") == "none" else float(fields[key].rstrip("%s"))
    )
    gap = number("gap")
    record = {
        "objective": number("objective"),
        "upper_bound": number("upper"),
        "relative_gap": None if gap is None else gap / 100,
        "first_verified_seconds": number("first_verified"),
    }
    if not fields:
        record["outcome"] = "error"
    elif record["objective"] is None:
        record["outcome"] = "expired_unverified"
    elif exit_code == 0:
        record["outcome"] = "verified_on_target"
    else:
        record["outcome"] = "verified_outside_gap"
    return record


def measure(binary, case, seconds, output, gap=None):
    started = time.monotonic()
    command = [binary, case, str(seconds)]
    if gap is not None:
        command = [binary, case, "cold", str(seconds), str(gap)]
    with output.open("wb") as out, output.with_suffix(".log").open("wb") as err:
        result = subprocess.run(command, stdout=out, stderr=err)
    elapsed = time.monotonic() - started
    record = {
        "case": case.name,
        "binary": str(binary),
        "output": str(output),
        "seconds": elapsed,
        "exit": result.returncode,
    }
    if gap is not None:
        record.update(parse_bounded(output.read_text(), result.returncode))
        return record
    try:
        schedule = json.loads(output.read_text())
    except ValueError:
        schedule = {}
    record["outcome"] = classify(schedule)
    record["normalized_error"] = normalized_error(schedule) if schedule.get("replay") else None
    record["objective"] = schedule.get("objective") if record["outcome"] == "verified" else None
    record["first_verified_seconds"] = first_verified(output.with_suffix(".log").read_text())
    return record


def first_verified(log):
    """Time to first verified schedule from the `schedule` example's summary line."""
    for line in log.splitlines():
        if line.startswith("solve "):
            value = dict(re.findall(r"(\w+)=(\S+)", line)).get("first_verified", "none")
            return None if value == "none" else float(value)
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binaries", nargs="+", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--input", action="append", type=Path, default=[])
    parser.add_argument("--hours", nargs="*", type=int, default=[24, 168, 336])
    parser.add_argument(
        "--watercourse",
        action="append",
        choices=CASES,
        help="synthetic watercourse to run; repeat for several, default hourly cases only",
    )
    parser.add_argument("--seconds", type=float, default=30)
    parser.add_argument("--repeat", type=int, default=1)
    parser.add_argument(
        "--gap", type=float, help="run bounded binaries (check_gap) to this relative gap"
    )
    parser.add_argument("--fixtures", action="store_true", help="add examples/data/parity cases")
    args = parser.parse_args()
    args.output.mkdir(parents=True)
    cases = list(args.input)
    if args.fixtures:
        cases += sorted(
            (Path(__file__).resolve().parents[1] / "examples/data/parity").glob("*.json")
        )
    watercourses = args.watercourse or [name for name in CASES if name not in QUARTER_HOUR_CASES]
    for hours in args.hours:
        for kind in watercourses:
            path = args.output / f"{kind}-{hours}.json"
            path.write_text(json.dumps(CASES[kind](hours)))
            cases.append(path)
    binaries = list(enumerate(args.binaries))
    for trial in range(args.repeat):
        for i, case in enumerate(cases):
            for j, binary in binaries:
                suffix = "txt" if args.gap is not None else "json"
                output = args.output / f"run-{trial}-{i}-{j}.{suffix}"
                record = measure(binary.resolve(), case, args.seconds, output, args.gap)
                print(json.dumps(record), flush=True)
        binaries.reverse()


if __name__ == "__main__":
    main()
