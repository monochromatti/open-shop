#!/usr/bin/env python3
"""Check that two revisions pass the same problems to the solvers.

Give the `record` example built from each revision. For every case, the first
finds controls. Both then record the linear programs from which the plan search
starts, and dispatch these controls. The report names the first record that
differs. Exit code: 0 if all are identical, 1 if some differ, 2 if a case failed
or none could be compared.
"""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import groupby, zip_longest
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from watercourses import CASES, DATA

# To find controls. More time gives better controls, not a better comparison.
SEARCH_SECONDS = 5
# Limit of each dispatch. One that needs a third of it fails, since the clock
# could change its result.
DISPATCH_SECONDS = 300


def run(*command):
    """Standard output of a command, and its errors if it failed."""
    result = subprocess.run([str(c) for c in command], capture_output=True, text=True)
    failure = " ".join(result.stderr.split()) if result.returncode else None
    # The example itself exits with 1. A panic or a signal gives other codes.
    if result.returncode not in (0, 1):
        failure = f"crashed with exit code {result.returncode}: {failure}"
    return result.stdout, failure


def inconclusive(failure):
    """A crash or a search without a schedule says nothing about the problems."""
    causes = ("crashed with exit code", "TimeLimit", "no verified schedule")
    return bool(failure) and any(cause in failure for cause in causes)


def differences(*paths):
    """Pairs of lines that differ, by line number, without the names after `#`."""
    lines = [p.read_text().splitlines() if p.exists() else [] for p in paths]
    pairs = enumerate(zip_longest(*lines, fillvalue="(missing)"), 1)
    return [(i, a, b) for i, (a, b) in pairs if a.split("  # ")[0] != b.split("  # ")[0]]


def compare(before, after):
    """What differs between two folders of records. Later records of one group
    (the linear programs, or the dispatches from one start) follow from earlier
    ones, so only the first of each group is described."""
    names = {p.relative_to(root) for root in (before, after) for p in root.rglob("*.txt")}
    report = []
    for _, group in groupby(sorted(names), key=lambda name: name.parent):
        for name in group:
            found = differences(before / name, after / name)
            if found:
                i, a, b = found[0]
                # Rows can be long, so start shortly before the difference.
                start = max(0, len(os.path.commonprefix([a, b])) - 200)
                report.append(f"{name.with_suffix('')} differs in {len(found)} lines, first {i}:")
                report += [f"    {sign} {x[start:][:300]}" for sign, x in (("-", a), ("+", b))]
                break
    return report


def check(case, binaries, output):
    """Compare one case. Returns an outcome and lines that explain it."""
    folder = output / case.stem
    folder.mkdir()
    controls = folder / "controls.json"
    text, failure = run(binaries[0], "controls", case, SEARCH_SECONDS)
    notes, given = [], []
    if failure and failure.startswith("crashed"):
        return "failed", [f"no controls: {failure}"]
    if failure:
        # Many cases of the tests have no schedule by design.
        notes.append(f"no controls, so no dispatch: {failure}")
    else:
        controls.write_text(text)
        given = [controls]
    folders = [folder / "baseline", folder / "candidate"]
    failures = [
        run(binary, "problems", case, DISPATCH_SECONDS, records, *given)[1]
        for binary, records in zip(binaries, folders)
    ]
    notes += [f"{r.name} fails: {f}" for r, f in zip(folders, failures) if f]
    if any(map(inconclusive, failures)):
        return "failed", notes
    report = compare(*folders)
    if report or failures[0] != failures[1]:
        return "differs", notes + report
    # An invalid case fails the same way in both.
    if any(failures):
        return "rejected by both", notes
    # Keep the records only where there is something to look at.
    for records in folders:
        shutil.rmtree(records)
    return ("identical" if given else "identical without dispatch"), notes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binaries", nargs=2, type=Path, metavar=("baseline", "candidate"))
    parser.add_argument("--output", type=Path, required=True, help="new folder for the records")
    parser.add_argument(
        "--input",
        nargs="+",
        type=Path,
        help="case JSON files, instead of the bundled and synthetic cases",
    )
    parser.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    parser.add_argument("--verbose", action="store_true", help="list every case")
    args = parser.parse_args()
    binaries = [b.resolve(strict=True) for b in args.binaries]
    cases = [c.resolve(strict=True) for c in args.input or sorted(DATA.rglob("*.json"))]
    if len({c.stem for c in cases}) < len(cases):
        parser.error("cases need different file names")
    args.output.mkdir(parents=True)
    if not args.input:
        for name, case in CASES.items():
            path = args.output / f"{name}-24h.json"
            path.write_text(json.dumps(case(24)))
            cases.append(path)
    counts = Counter()
    with ThreadPoolExecutor(args.jobs) as pool:
        outcomes = pool.map(lambda c: check(c, binaries, args.output), cases)
        for case, (outcome, lines) in zip(cases, outcomes):
            counts[outcome] += 1
            if args.verbose or outcome in ("differs", "failed"):
                print(f"{case.stem}: {outcome}", *lines, sep="\n  ", flush=True)
    print(", ".join(f"{n} {outcome}" for outcome, n in sorted(counts.items())))
    compared = any(outcome.startswith("identical") for outcome in counts)
    sys.exit(1 if "differs" in counts else 2 if "failed" in counts or not compared else 0)


if __name__ == "__main__":
    main()
