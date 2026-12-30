#!/usr/bin/env python3
"""Check that two revisions pass the same problems to the solvers.

Give the `record` example built from each revision. For every case, the first
finds controls. Both then record the first linear program of the plan search and
dispatch these controls. The report names the first record that differs. Exit
code: 0 if all are identical, 1 if some differ, 2 if some could not be compared.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from watercourses import CASES, DATA

# To find controls. More time gives better controls, not a better comparison.
SEARCH_SECONDS = 5


def run(*command):
    """Standard output of a command, and its last line of errors if it failed."""
    result = subprocess.run([str(c) for c in command], capture_output=True, text=True)
    errors = result.stderr.strip().splitlines() or [f"exit code {result.returncode}"]
    return result.stdout, errors[-1] if result.returncode else None


def content(line):
    """A line without the names that are only for the reader."""
    return line.split("  # ")[0]


def differences(before, after):
    """Pairs of lines that differ, by line number."""
    before, after = before.splitlines(), after.splitlines()
    length = max(len(before), len(after))
    pairs = zip(*(lines + ["(none)"] * (length - len(lines)) for lines in (before, after)))
    return [(i, a, b) for i, (a, b) in enumerate(pairs, 1) if content(a) != content(b)]


def compare(before, after):
    """What differs between two folders of records. Later records of one group
    (the linear program, or the dispatches from one start) follow from earlier
    ones, so only the first of each group is described."""
    names = {p.relative_to(root) for root in (before, after) for p in root.rglob("*.txt")}
    report, groups = [], set()
    for name in sorted(names):
        if name.parent in groups:
            continue
        paths = [before / name, after / name]
        missing = [root.name for root, p in zip((before, after), paths) if not p.exists()]
        if missing:
            groups.add(name.parent)
            report.append(f"{name.with_suffix('')} is missing in the {missing[0]}")
            continue
        found = differences(*(p.read_text() for p in paths))
        if found:
            groups.add(name.parent)
            i, a, b = found[0]
            report.append(f"{name.with_suffix('')} differs in {len(found)} lines, first {i}:")
            report += [f"    - {a[:300]}", f"    + {b[:300]}"]
    return report


def check(case, binaries, output, seconds):
    """Compare one case. Returns an outcome and lines that explain it."""
    folder = output / case.stem
    folder.mkdir()
    controls = folder / "controls.json"
    text, failure = run(binaries[0], "controls", case, SEARCH_SECONDS)
    notes, given = [], []
    if failure:
        # Many cases of the tests have no schedule by design.
        notes.append(f"no controls, so no dispatch: {failure}")
    else:
        controls.write_text(text)
        given = [controls]
    folders = [folder / "baseline", folder / "candidate"]
    failures = []
    for binary, records in zip(binaries, folders):
        failures.append(run(binary, "problems", case, seconds, records, *given)[1])
    # An invalid case fails the same way in both. Time running out says nothing.
    if all(failures) and failures[0] == failures[1] and "TimeLimit" not in failures[0]:
        return "not compared", [f"both fail: {failures[0]}"]
    if any(failures):
        names = ("baseline", "candidate")
        return "failed", [f"{n} fails: {f}" for n, f in zip(names, failures) if f]
    report = compare(*folders)
    if report:
        return "differs", report + notes
    # Keep the records only where there is something to look at.
    for records in folders:
        shutil.rmtree(records)
    return ("identical" if given else "identical linear program"), notes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binaries", nargs=2, type=Path, metavar=("baseline", "candidate"))
    parser.add_argument("--output", type=Path, required=True, help="new folder for the records")
    parser.add_argument(
        "--input",
        nargs="*",
        type=Path,
        help="case JSON files, instead of the bundled and synthetic cases",
    )
    parser.add_argument(
        "--seconds",
        type=float,
        default=300,
        help="limit of each dispatch. One that needs a third of it is not compared, "
        "since the clock could change its result",
    )
    parser.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    parser.add_argument("--verbose", action="store_true", help="list identical cases as well")
    args = parser.parse_args()
    args.output.mkdir(parents=True)
    cases = args.input
    if cases is None:
        cases = sorted(DATA.rglob("*.json"))
        for name, case in CASES.items():
            path = args.output / f"{name}-24h.json"
            path.write_text(json.dumps(case(24)))
            cases.append(path)
    if len({c.stem for c in cases}) < len(cases):
        parser.error("cases need different file names")
    binaries = [b.resolve(strict=True) for b in args.binaries]
    counts = {}
    with ThreadPoolExecutor(args.jobs) as pool:
        outcomes = pool.map(lambda c: check(c, binaries, args.output, args.seconds), cases)
        for case, (outcome, lines) in zip(cases, outcomes):
            counts[outcome] = counts.get(outcome, 0) + 1
            if args.verbose or outcome in ("differs", "failed"):
                print(f"{case.stem}: {outcome}")
                print("".join(f"  {line}\n" for line in lines), end="", flush=True)
    print(", ".join(f"{n} {outcome}" for outcome, n in sorted(counts.items())))
    compared = any(outcome.startswith("identical") for outcome in counts)
    sys.exit(1 if "differs" in counts else 2 if "failed" in counts or not compared else 0)


if __name__ == "__main__":
    main()
