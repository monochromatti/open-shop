#!/usr/bin/env python3
"""Build a documented OpenSHOP case from SINTEF's public data.

This independent importer reads facts and literal notebook configuration; it
never imports or executes upstream Python/pySHOP. Upstream files stay external.
The resulting generation/hydraulic profile is NOT a complete SHOP case import.
See the generated metadata for every restriction, policy and excluded attribute.
"""
from __future__ import annotations

import argparse
import ast
import bisect
import collections
import copy
import csv
import datetime as dt
import hashlib
import json
import math
import pathlib
import platform
import re
import subprocess

from case_json import schedule_case

SOURCE_URL = "https://gitlab.sintef.no/energy/open-modelling-tools/open-datasets/tokke-vinje-watercourse"
PINNED_COMMIT = "ba2f2fc1f95d18978a04dd2c658aeef79126981b"
UTC = dt.timezone.utc
RIVER_MINIMUM_FILES = {
    "b_Bandak": "qfomin_7870.csv",
    "b_Vinjevatn": "qfomin_7871.csv",
    "b_Hyljelihyl": "qfomin_7876.csv",
    "b_Kjelavatn": "qfomin_7883.csv",
    "b_Byrtevatn": "qfomin_7895.csv",
}
RESERVOIR_MINIMUM_FILES = {
    "Totak": "mamin_7874.csv",
    "Staavatn": "mamin_7885.csv",
    "Byrtevatn": "mamin_7895.csv",
}
VEST_NAME = "r_Vest_Vassdraget"
VEST_RIVERS = ("s_Byrtevatn", "b_Byrtevatn", "s_Botnedalsvatn", "b_Botnedalsvatn")
# The source prices releases above 200 m3/s at 500 or more per (m3/s)h, against
# about 300 for the water itself, so no schedule benefits from them.
LARGEST_STEPPED_FLOW = 200.0
VALUATION_HOURS = 168
# Manning's n (s/m^(1/3)) of an unlined rock tunnel, for estimated mouth widths.
ROCK_ROUGHNESS = 0.033


def yaml_data(path):
    try:
        import yaml
    except ImportError:
        # Ruby/Psych is part of the host's standard runtime; no YAML parser is
        # reimplemented and no scientific Python environment is required.
        script = "puts JSON.generate(YAML.safe_load(File.read(ARGV[0]), permitted_classes: [], aliases: false))"
        return json.loads(
            subprocess.check_output(
                ["ruby", "-ryaml", "-rjson", "-e", script, str(path)]
            )
        )
    return yaml.safe_load(path.read_text())


def timestamp(value):
    parsed = dt.datetime.fromisoformat(value.strip().replace("Z", "+00:00"))
    return (
        parsed.replace(tzinfo=UTC) if parsed.tzinfo is None else parsed.astimezone(UTC)
    )


def linear(xs, ys, value):
    i = max(0, min(len(xs) - 2, bisect.bisect_right(xs, value) - 1))
    return ys[i] + (value - xs[i]) * (ys[i + 1] - ys[i]) / (xs[i + 1] - xs[i])


def cubic_four_points(xs, ys, value):
    # Four points with not-a-knot end conditions determine a single cubic.
    # This independently reproduces the documented four-point spline samples.
    return sum(
        y * math.prod((value - xj) / (xi - xj) for j, xj in enumerate(xs) if j != i)
        for i, (xi, y) in enumerate(zip(xs, ys))
    )


def literal(node, env):
    """Accept data literals/arithmetic only, never arbitrary notebook code."""
    if isinstance(node, ast.Constant):
        return node.value
    if isinstance(node, ast.Name):
        return copy.deepcopy(env[node.id])
    if isinstance(node, (ast.List, ast.Tuple)):
        value = [literal(x, env) for x in node.elts]
        return tuple(value) if isinstance(node, ast.Tuple) else value
    if isinstance(node, ast.Dict):
        return {
            literal(k, env): literal(v, env) for k, v in zip(node.keys, node.values)
        }
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
        value = literal(node.operand, env)
        return -value if isinstance(node.op, ast.USub) else value
    if isinstance(node, ast.BinOp):
        a, b = literal(node.left, env), literal(node.right, env)
        if isinstance(node.op, ast.Add):
            return a + b
        if isinstance(node.op, ast.Sub):
            return a - b
        if isinstance(node.op, ast.Mult):
            return a * b
        if isinstance(node.op, ast.Div):
            return a / b
    raise ValueError("not literal configuration")


def notebook_nodes(path):
    for block in re.findall(r"```python\s*\n(.*?)```", path.read_text(), flags=re.S):
        for node in ast.parse(block).body:
            yield node


def deep_update(target, updates):
    for key, value in updates.items():
        if isinstance(value, dict) and isinstance(target.get(key), dict):
            deep_update(target[key], value)
        elif isinstance(value, dict) and isinstance(target.get(key), list):
            deep_update(target[key][0], value)
        else:
            target[key] = copy.deepcopy(value)


def topology(source):
    data = yaml_data(source / "data/input_data/SEnDHub/draft_topology.yaml")
    original_counts = {k: len(v) for k, v in data["model"].items()}
    env = {}
    generator_parameters = {}
    for node in notebook_nodes(source / "Tokke_topology_manual_modification.md"):
        if (
            isinstance(node, ast.Assign)
            and len(node.targets) == 1
            and isinstance(node.targets[0], ast.Name)
        ):
            try:
                env[node.targets[0].id] = literal(node.value, env)
            except (ValueError, KeyError, TypeError):
                # The only whitelisted calculation call produces numerical
                # efficiency samples from literal public source measurements.
                call = node.value
                if (
                    isinstance(call, ast.Call)
                    and isinstance(call.func, ast.Attribute)
                    and call.func.attr == "create_base_model_turb_efficiency"
                ):
                    xs, ys = [literal(x, env) for x in call.args[:2]]
                    kw = {x.arg: literal(x.value, env) for x in call.keywords}
                    xx = [x / xs[-1] * 100 for x in xs]
                    percentages = list(
                        range(
                            kw["start_percent"], kw["end_percent"] + 1, kw["interval"]
                        )
                    )
                    env[node.targets[0].id] = {
                        "x": percentages,
                        "y": [cubic_four_points(xx, ys, x) for x in percentages],
                    }
        if not isinstance(node, ast.Expr) or not isinstance(node.value, ast.Call):
            continue
        call = node.value
        if not isinstance(call.func, ast.Attribute):
            continue
        operation = call.func.attr
        if (
            isinstance(call.func.value, ast.Name)
            and call.func.value.id == "create_final_topology"
        ):
            kw = {}
            for key in call.keywords:
                try:
                    kw[key.arg] = literal(key.value, env)
                except (ValueError, KeyError, TypeError):
                    pass
            if operation == "remove_objects_from_yaml":
                removed = kw["objects_to_remove"]
                for objects in data["model"].values():
                    for name in list(objects):
                        if any(rem in name for rem in removed):
                            del objects[name]
                data["connections"] = [
                    c
                    for c in data["connections"]
                    if not any(rem in c["from"] or rem in c["to"] for rem in removed)
                ]
            elif operation == "split_reservoirs_from_yaml":
                for instruction in kw["split_instructions"]:
                    name = instruction["reservoir_name"]
                    old = data["model"]["reservoir"].pop(name)
                    for new, fraction, lo, hi in zip(
                        instruction["new_names"],
                        instruction["percentages"],
                        instruction["lrls"],
                        instruction["hrls"],
                    ):
                        obj = copy.deepcopy(old)
                        obj.update(
                            max_vol=round(old["max_vol"] * fraction, 1), lrl=lo, hrl=hi
                        )
                        curve = obj.setdefault("vol_head", {"ref": 0})
                        if (
                            old.get("vol_head")
                            and lo == old.get("lrl")
                            and hi == old.get("hrl")
                        ):
                            curve["x"] = [round(x * fraction, 1) for x in curve["x"]]
                        else:
                            original_x = old.get("vol_head", {}).get(
                                "x", [0.0, old["max_vol"]]
                            )
                            curve.update(
                                x=[
                                    round(original_x[0] * fraction, 1),
                                    round(original_x[-1] * fraction, 1),
                                ],
                                y=[lo, hi],
                            )
                        data["model"]["reservoir"][new] = obj
                    data["connections"] = [
                        c
                        for c in data["connections"]
                        if not (
                            c["from_type"] == "reservoir"
                            and c["from"] == name
                            or c["to_type"] == "reservoir"
                            and c["to"] == name
                        )
                    ]
            elif operation == "replace_names_in_yaml":
                mappings = {
                    "reservoir": kw["reservoir_mapping"],
                    "plant": kw["plant_mapping"],
                    "river": kw["river_mapping"],
                }

                def renamed(kind, name):
                    if kind == "generator":
                        for old, new in mappings["plant"].items():
                            name = name.replace(old, new)
                    elif kind == "river":
                        name = mappings[kind].get(name, name)
                        for old, new in mappings["reservoir"].items():
                            name = name.replace(old, new)
                    else:
                        name = mappings.get(kind, {}).get(name, name)
                    return name

                for kind, objects in data["model"].items():
                    data["model"][kind] = {
                        renamed(kind, name): value for name, value in objects.items()
                    }
                for connection in data["connections"]:
                    for side in ("from", "to"):
                        connection[side] = renamed(
                            connection[side + "_type"], connection[side]
                        )
            elif operation == "update_attributes_in_yaml":
                for update in kw["updates"]:
                    obj = (
                        data["model"]
                        .setdefault(update["type"], {})
                        .setdefault(update["name"], {})
                    )
                    deep_update(obj, update["attributes"])
            elif operation == "apply_reservoir_heuristics_in_yaml":
                for obj in data["model"]["reservoir"].values():
                    curve = obj["vol_head"]
                    x0, x1 = curve["x"][-2:]
                    y0, y1 = curve["y"][-2:]
                    extra = 0.1 * x1
                    curve["x"].append(round(x1 + extra, 2 if extra > 0.01 else 4))
                    curve["y"].append(
                        round(y1 + 0.99 * (y1 - y0) / (x1 - x0) * extra, 2)
                    )
            elif operation == "apply_river_heuristics_in_yaml":
                base = kw["base_model_flow_cost"]
                x0, x1 = base["x"][-2:]
                y0, y1 = base["y"][-2:]
                curvature = (y1 - y0) / (x1 - x0) ** 2
                edges = kw["q_intervals"]
                marginal = [1.0] + [
                    round(curvature * (a + b - 2 * x0))
                    for a, b in zip(edges[1:-1], edges[2:])
                ]
                for name in kw["river_names"]:
                    obj = data["model"]["river"][name]
                    obj.pop("max_flow_const", None)
                    obj.pop("flow_cost_const", None)
                    obj["flow_cost_curve"] = {
                        "ref": 0,
                        "x": edges,
                        "y": marginal + [marginal[-1]],
                    }
            elif operation == "apply_spillway_heuristics_in_yaml":
                for name, crest in kw["crest_lengths"].items():
                    curve = data["model"]["reservoir"][name]["vol_head"]
                    x0, x1 = curve["x"][-2:]
                    y0, y1 = curve["y"][-2:]
                    lengths = crest if isinstance(crest, list) else [crest]
                    suffixes = (
                        ["_" + x for x in kw["downstream_mapping"][name]]
                        if isinstance(crest, list)
                        else [""]
                    )
                    for width, suffix in zip(lengths, suffixes):
                        discharge = round(3 * width * (y1 - y0) ** 1.5, 2)
                        discharge = max(discharge, round((x1 - x0) / 0.0864, 2))
                        data["model"]["river"]["s_" + name + suffix][
                            "up_head_flow_curve"
                        ] = [{"ref": 0, "x": [y0, y1], "y": [0.0, discharge]}]
            elif operation == "apply_generator_heuristics_in_yaml":
                generator_parameters = {
                    x["generator_name"]: x for x in kw["generators_attributes"]
                }
                for name, params in generator_parameters.items():
                    obj = data["model"]["generator"][name]
                    nominal = obj["turb_eff_curves"][0]["ref"]
                    qmax = obj["turb_eff_curves"][0]["x"][-1]
                    base = kw["efficiency_types"][params["efficiency_type"]]
                    age = kw["current_year"] - params["install_year"]
                    degradation = params["recovery_factor"] ** (
                        age // params["refurbishment_interval"]
                    ) * math.exp(-0.001 * (age % params["refurbishment_interval"]))
                    flows = [qmax * x / 100 for x in base["x"]]
                    efficiency = [y * degradation for y in base["y"]]
                    # Upstream also scales this curve by 0.95 at the lowest
                    # reservoir head, over as little as 3.5 m and without
                    # friction. That is no measured response to head.
                    obj["turb_eff_curves"] = [
                        {
                            "ref": nominal,
                            "x": [round(x, 2) for x in flows],
                            "y": [round(y, 2) for y in efficiency],
                        }
                    ]
                    obj["p_min"] = round(
                        obj["p_max"]
                        * base["y"][0]
                        * flows[0]
                        / (base["y"][-1] * flows[-1]),
                        1,
                    )
                    obj["gen_eff_curve"]["x"][0] = obj["p_min"]
        elif operation == "connect_to":

            def endpoint(expression):
                if not isinstance(expression, ast.Subscript) or not isinstance(
                    expression.value, ast.Attribute
                ):
                    raise ValueError("unsupported literal connection")
                return expression.value.attr, literal(expression.slice, env)

            a_kind, a_name = endpoint(call.func.value)
            b_kind, b_name = endpoint(call.args[0])
            data["connections"].append(
                {
                    "from": a_name,
                    "from_type": a_kind,
                    "to": b_name,
                    "to_type": b_kind,
                    "connection_type": "connection_standard",
                    "order": 0,
                }
            )
    # Repeated notebook connections denote one graph edge; no duplicate flow.
    unique = {}
    for connection in data["connections"]:
        unique[tuple(connection[k] for k in ("from_type", "from", "to_type", "to"))] = (
            connection
        )
    data["connections"] = list(unique.values())
    expected = {"reservoir": 17, "plant": 9, "generator": 14, "river": 37, "tunnel": 5}
    reconstructed = {k: len(v) for k, v in data["model"].items()}
    if reconstructed != expected:
        raise ValueError(f"reviewed topology inventory changed: {reconstructed}")
    return data, generator_parameters, original_counts


def level_samples(source, at):
    result = {}
    evidence = {}
    for path in (source / "data/input_data/Sildre/reservoir_level").glob("*.csv"):
        with path.open(encoding="utf-8-sig") as stream:
            name = stream.readline().lstrip("#").split(",")[0].split(" ")[0]
            name = name.translate(
                str.maketrans(
                    {"æ": "ae", "ø": "oe", "å": "aa", "Æ": "Ae", "Ø": "Oe", "Å": "Aa"}
                )
            )
            if name == "Kjela":
                name = "Kjelavatn"
            before = after = None
            for row in csv.DictReader(stream, delimiter=";"):
                value = row.get("Vannstand (m)", "").replace(",", ".")
                if not value:
                    continue
                time = timestamp(row["Tidspunkt"])
                sample = (time, float(value))
                if time <= at and (before is None or time > before[0]):
                    before = sample
                if time >= at and (after is None or time < after[0]):
                    after = sample
            if (
                before is None
                or after is None
                or (after[0] - before[0]).total_seconds() > 31 * 86400
            ):
                continue
            value = (
                before[1]
                if before[0] == after[0]
                else before[1]
                + (after[1] - before[1])
                * (at - before[0]).total_seconds()
                / (after[0] - before[0]).total_seconds()
            )
            result[name] = round(value, 2)
            evidence[name] = {
                "file": str(path.relative_to(source)),
                "bracket": [x[0].isoformat() for x in (before, after)],
                "interpolated_level_m": result[name],
            }
    result["Hyljelihyl"] = 704.2
    result["Vatjern"] = 836.5
    result["Vaamarvatn"] = round(
        677.0 + (result["Totak"] - 680.0) / (687.3 - 680.0) * (687.3 - 677.0), 2
    )
    evidence.update(
        {
            "Hyljelihyl": {"policy": "upstream documented constant 704.2 m"},
            "Vatjern": {"policy": "upstream documented constant 836.5 m"},
            "Vaamarvatn": {
                "policy": "upstream documented proportional Totak extension"
            },
        }
    )
    return result, evidence


def historical_inputs(source, at, hours):
    env = {}
    for node in notebook_nodes(source / "Tokke_time_series_manual_modification.md"):
        if (
            isinstance(node, ast.Assign)
            and len(node.targets) == 1
            and isinstance(node.targets[0], ast.Name)
            and node.targets[0].id == "reservoir_mapping"
        ):
            env = literal(node.value, {})
            break
    if len(env) != 18:
        raise ValueError("unexpected public reservoir inflow mapping")
    # The week after the horizon supplies the price for water left at its end.
    price_hours = hours + VALUATION_HOURS
    end = at + dt.timedelta(hours=price_hours)
    prices = {}
    with (
        source / "data/input_data/SEnDHub/Historical_day_ahead_price.csv"
    ).open() as stream:
        for row in csv.DictReader(stream):
            time = timestamp(row["date"])
            if at <= time < end:
                prices.setdefault(time, float(row["Day-ahead price (EUR/MWh)"]))
    inflows = {}
    factors = {}
    for station in sorted({s for _, s in env.values()}):
        sums = collections.defaultdict(float)
        hourly = {}
        path = source / f"data/input_data/SEnDHub/{station}_combined_DETD_Sildre.csv"
        with path.open() as stream:
            for row in csv.DictReader(stream):
                time = timestamp(row["date"])
                # Scale the series that is used. The source notebook divides by
                # the DETD mean instead, which is 11% lower at Horte and made
                # Bandak's long-term inflow exceed its published volume.
                if 1991 <= time.year <= 2020:
                    sums[time.year] += 0.0036 * float(row["Combined inflow (m3/s)"] or 0.0)
                if (
                    at <= time < at + dt.timedelta(hours=hours)
                    and row["Combined inflow (m3/s)"]
                ):
                    hourly[time] = float(row["Combined inflow (m3/s)"])
        mean = sum(sums.values()) / len(sums)
        factors[station] = {
            "mean_annual_combined_Mm3_1991_2020": mean,
            "source_file": str(path.relative_to(source)),
        }
        for name, (annual, mapped_station) in env.items():
            if mapped_station == station:
                inflows[name] = [
                    round(annual / mean * hourly[at + dt.timedelta(hours=t)], 2)
                    for t in range(hours)
                ]
    selected_prices = [prices[at + dt.timedelta(hours=t)] for t in range(price_hours)]
    if any(x < 0 for values in inflows.values() for x in values):
        raise ValueError("negative historical inflow")
    return selected_prices, inflows, factors


def read_seasonal_rule(path):
    """Read the source's annually recurring UTC step rule, without execution.

    The public procedure treats a December 31 row as the January 1 baseline.
    Storage values in mamin files are Mm³; they are not water levels.
    """
    result = []
    with path.open() as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != ["tid", "verdi"]:
            raise ValueError(f"unsupported environmental rule schema: {path}")
        for row in reader:
            date = dt.date.fromisoformat(row["tid"])
            month_day = (date.month, date.day)
            if month_day == (12, 31):
                month_day = (1, 1)
            value = float(row["verdi"])
            if not math.isfinite(value) or value < 0:
                raise ValueError(f"invalid environmental rule value: {path}")
            result.append(
                {
                    "month": month_day[0],
                    "day": month_day[1],
                    "value": value,
                    "source_date": row["tid"],
                }
            )
    dates = [(r["month"], r["day"]) for r in result]
    if not dates or dates[0] != (1, 1) or any(a >= b for a, b in zip(dates, dates[1:])):
        raise ValueError(
            f"environmental rules need an ordered January baseline: {path}"
        )
    return result


def seasonal_value(rule, time):
    time = time.astimezone(UTC)
    dates = [(r["month"], r["day"]) for r in rule]
    index = bisect.bisect_right(dates, (time.month, time.day)) - 1
    return rule[index]["value"]


def seasonal_series(rule, at, hours):
    """Keep the initial value and every interior UTC midnight change."""
    end = at + dt.timedelta(hours=hours)
    knots = [(0.0, seasonal_value(rule, at))]
    for year in range(at.year, end.year + 1):
        for row in rule:
            changed = dt.datetime(year, row["month"], row["day"], tzinfo=UTC)
            if at < changed < end:
                knots.append(((changed - at).total_seconds() / 3600, row["value"]))
    knots.sort()
    return [t for t, _ in knots], [value for _, value in knots]


def apply_operating_rules(case, source, at, hours, inflows):
    """Attach hard current storage and reach-release rules."""
    folder = source / "data/input_data/SEnDHub"
    rivers = {r["name"] for r in case["rivers"]}
    reservoirs = {r["name"]: r for r in case["reservoirs"]}
    coverage = []
    for name, filename in RIVER_MINIMUM_FILES.items():
        if name not in rivers:
            raise ValueError(f"missing environmentally constrained river: {name}")
        rule = read_seasonal_rule(folder / filename)
        times, values = seasonal_series(rule, at, hours)
        case["operations"].append(
            {
                "object": name,
                "attribute": "min_release",
                "times": times,
                "values": values,
            }
        )
        coverage.append(
            {
                "object": name,
                "attribute": "min_release",
                "unit": "m3/s",
                "source_file": f"data/input_data/SEnDHub/{filename}",
                "annual_rule": rule,
                "times": times,
                "values": values,
            }
        )
    for name, filename in RESERVOIR_MINIMUM_FILES.items():
        reservoir = reservoirs[name]
        rule = read_seasonal_rule(folder / filename)
        times, raw_values = seasonal_series(rule, at, hours)
        values = [max(reservoir["vmin"], value) for value in raw_values]
        if any(value > reservoir["vmax"] for value in values):
            raise ValueError(f"environmental minimum exceeds physical maximum: {name}")
        if reservoir["v0"] < values[0]:
            raise ValueError(
                f"{name}: preserved historical initial storage {reservoir['v0']} "
                f"is below environmental minimum {values[0]}; no waiver applied"
            )
        case["operations"].append(
            {"object": name, "attribute": "vmin", "times": times, "values": values}
        )
        coverage.append(
            {
                "object": name,
                "attribute": "vmin",
                "unit": "Mm3",
                "source_file": f"data/input_data/SEnDHub/{filename}",
                "annual_rule": rule,
                "times": times,
                "raw_values": raw_values,
                "values": values,
                "physical_minimum": reservoir["vmin"],
            }
        )
    missing = (set(VEST_RIVERS) | {VEST_NAME}) - rivers
    units = [g["name"] for g in case["generators"] if g["plant"] == "Lio"]
    if missing or units != ["Lio_G1"]:
        raise ValueError(
            f"unexpected Vest source terms: {units}, missing {missing}"
        )
    rule = read_seasonal_rule(folder / "qmin_7891.csv")
    times, values = seasonal_series(rule, at, hours)
    rates = inflows.get(VEST_NAME, [])[:hours]
    if len(rates) != hours or any(not math.isfinite(x) or x < 0 for x in rates):
        raise ValueError("missing or invalid dated Vest local inflow")
    # The physical reach already combines Lio, four tributaries and its dated
    # natural inflow. Its release is the environmental measurement; a separate
    # aggregate observation would duplicate this conservation relationship.
    case["operations"].append(
        {"object": VEST_NAME, "attribute": "min_release", "times": times, "values": values}
    )
    coverage.append(
        {
            "object": VEST_NAME,
            "attribute": "min_release",
            "unit": "m3/s",
            "source_file": "data/input_data/SEnDHub/qmin_7891.csv",
            "annual_rule": rule,
            "times": times,
            "values": values,
            "observation": "total release of the retained Vest reach",
            "local_inflow": "enters Vest once and reaches Bandak through river transport",
        }
    )
    return coverage


def river_flow_steps(obj, capacity):
    """Capacity and usage cost of each part of a river's release.

    A constant cost gives one part. Rising marginal costs give parallel parts;
    the cheapest fill first, so their sum has the source's convex cost.
    """
    curve = obj.get("flow_cost_curve")
    if curve is None:
        return [(capacity, float(obj.get("flow_cost_const", 0.0)))]
    edges, costs = curve["x"], curve["y"]
    if edges[0] != 0 or any(a > b for a, b in zip(costs, costs[1:])):
        raise ValueError("river usage cost must start at zero flow and not decrease")
    return [
        (min(hi, LARGEST_STEPPED_FLOW) - lo, float(cost))
        for lo, hi, cost in zip(edges, edges[1:], costs)
        if lo < LARGEST_STEPPED_FLOW
    ]


def mouth_weir_coefficient(tunnel):
    """Inlet weir coefficient C (m^1.5/s) of a tunnel mouth, Q = C h^1.5.

    The source gives no mouth width. The width is taken as the diameter D of a
    circular tunnel with the source's length L and loss factor R under Manning
    friction, R = 10.29 n^2 L / D^(16/3), and C = 1.7 D for a broad crest.
    """
    diameter = (
        10.29 * ROCK_ROUGHNESS**2 * tunnel["length"] / tunnel["loss_factor"]
    ) ** (3 / 16)
    return round(1.7 * diameter, 2)


def compile_case(data, params, levels, prices, inflows, hours, source):
    model = data["model"]
    edges = data["connections"]
    case = {
        "grid": list(map(float, range(hours + 1))),
        "prices": prices[:hours],
        "reservoirs": [],
        "junctions": [],
        "boundaries": [],
        "tunnels": [],
        "plants": [],
        "generators": [],
        "rivers": [],
        "operations": [],
    }
    origins = {
        "Bandak": "HOGGA",
        "Vinjevatn": "TOKKE",
        "Byrtevatn": "LIO",
        "Botnedalsvatn": "BYRTE",
        "Totak": "VINJE",
        "Vaamarvatn": "VINJE",
        "Langeidvatn": "HAUKELI",
        "Vatjern": "HAUKELI",
        "Songavatn": "SONGA+BITDAL",
        "Bitdalsvatn": "SONGA+BITDAL",
        "Bordalsvatn": "KJELA",
        "Foersvatn": "KJELA",
        "Kjelavatn": "VESLE KJELA",
        "Staavatn": "STAAVATN",
        "Venemo": "VENEMO",
        "Langesae": "LANGESAE",
        "Hyljelihyl": "HYLJELIHYL",
    }
    with (source / "data/input_data/SEnDHub/moduledata.csv").open() as stream:
        energy = {
            r["modnavn"]: (float(r["enekv_global"]) * 1000, float(r["enekv"]) * 1000)
            for r in csv.DictReader(stream)
        }
    # NVE's energy equivalents continue to the sea. Water leaving this model
    # earns nothing, so stored water must not be credited with energy from
    # plants below Hogga either; otherwise Hogga would be paid to stand still.
    downstream = energy["HOGGA"][0] - energy["HOGGA"][1]
    terminal = prices[hours : hours + VALUATION_HOURS]
    terminal_price = sum(terminal) / len(terminal)
    # Lakes that start above their tunnel mouths are kept above them.
    # A lake that starts below a mouth cannot keep it submerged: it gets the
    # full storage range, and the tunnel end an explicit mouth law instead.
    minimum_wet_head = collections.defaultdict(float)
    dry_starts = {}
    for name, obj in model["tunnel"].items():
        for side, height in (("from", obj["start_height"]), ("to", obj["end_height"])):
            end = "source_mouth" if side == "from" else "target_mouth"
            matching = [
                e
                for e in edges
                if e["to" if side == "from" else "from"] == name
                and e["to_type" if side == "from" else "from_type"] == "tunnel"
                and e[side + "_type"] == "reservoir"
            ]
            for edge in matching:
                lake = edge[side]
                curve = model["reservoir"][lake]["vol_head"]
                # Compare volumes, as the storage bound does: levels are rounded.
                if linear(curve["y"], curve["x"], levels[lake]) < linear(
                    curve["y"], curve["x"], height
                ):
                    dry_starts[name, end] = {
                        "elevation": height,
                        "weir_coefficient": mouth_weir_coefficient(obj),
                    }
                else:
                    minimum_wet_head[lake] = max(minimum_wet_head[lake], height)
    restrictions = []
    for name, obj in model["reservoir"].items():
        curve = obj["vol_head"]
        initial = linear(curve["y"], curve["x"], levels[name])
        lower_head = max(obj["lrl"], minimum_wet_head[name])
        vmin = linear(curve["y"], curve["x"], lower_head)
        # The curve continues above the highest regulated level (HRL), where
        # the spillway crest is. Water may rise there and run over the crest.
        vmax = curve["x"][-1]
        regulated = min(obj["max_vol"], linear(curve["y"], curve["x"], obj["hrl"]))
        if not vmin <= initial <= vmax:
            raise ValueError(
                f"{name}: historical storage {initial} outside restricted [{vmin},{vmax}]"
            )
        if lower_head > obj["lrl"]:
            restrictions.append(
                {
                    "object": name,
                    "attribute": "vmin",
                    "source_lrl_m": obj["lrl"],
                    "restricted_min_head_m": lower_head,
                    "reason": "keep documented tunnel mouths submerged",
                }
            )
        rates = inflows[name][:hours]
        case["reservoirs"].append(
            {
                "name": name,
                "v0": initial,
                "vmin": vmin,
                "vmax": vmax,
                "inflow": rates[0],
                "regulated_max": regulated,
                "water_value": terminal_price
                * (energy[origins[name]][0] - downstream),
                "level_curve": {"x": curve["x"], "y": curve["y"]},
            }
        )
        case["operations"].append(
            {
                "object": name,
                "attribute": "inflow",
                "times": list(map(float, range(hours))),
                "values": rates,
            }
        )
    reservoirs = {r["name"]: r for r in case["reservoirs"]}
    node_head_bounds = {
        name: tuple(
            linear(r["level_curve"]["x"], r["level_curve"]["y"], v)
            for v in (r["vmin"], r["vmax"])
        )
        for name, r in reservoirs.items()
    }
    intake_bound_provenance = []

    def junction(name, lo=0.0, hi=1100.0):
        if not any(j["name"] == name for j in case["junctions"]):
            case["junctions"].append({"name": name, "hmin": lo, "hmax": hi})
        node_head_bounds[name] = (lo, hi)
        return name

    def loss_intake(name, source_node, resistance, cap):
        source_lo, source_hi = node_head_bounds[source_node]
        lo = source_lo - resistance * cap**2
        junction(name, lo, source_hi)
        intake_bound_provenance.append(
            {
                "node": name,
                "source_node": source_node,
                "source_head_bounds_m": [source_lo, source_hi],
                "aggregate_discharge_upper_m3_s": cap,
                "loss_factor": resistance,
                "head_bounds_m": [lo, source_hi],
                "formula": "H_intake = H_source - k*Q^2; 0 <= Q <= sum(unit qmax)",
            }
        )
        return name

    def tunnel(name, a, b, loss, cap, mouths=None):
        case["tunnels"].append(
            {
                "name": name,
                "source": a,
                "target": b,
                "resistance": loss,
                "capacity": cap,
                "opening": 1.0,
                **(mouths or {}),
            }
        )

    group_map = {}
    for name, plant in model["plant"].items():
        units = [
            n
            for n in model["generator"]
            if any(
                e["from"] == n and e["to"] == name and e["from_type"] == "generator"
                for e in edges
            )
        ]
        inputs = [
            e
            for e in edges
            if e["to"] == name
            and e["to_type"] == "plant"
            and e["from_type"] in ("reservoir", "tunnel")
        ]
        if len(inputs) == 1 and inputs[0]["from_type"] == "reservoir":
            upstream = inputs[0]["from"]
        elif inputs and all(e["from_type"] == "tunnel" for e in inputs):
            feeding = [
                e["from"]
                for e in edges
                if e["from_type"] == "reservoir"
                and e["to_type"] == "tunnel"
                and e["to"] in {x["from"] for x in inputs}
            ]
            # The feeding tunnels' outlet mouths must stay submerged in this
            # declared profile. A flowing merge can sit below its source heads.
            floor = max(model["tunnel"][x["from"]]["end_height"] for x in inputs)
            ceiling = max(node_head_bounds[n][1] for n in feeding)
            upstream = junction("__" + name + "_tunnel_merge", floor, ceiling)
            intake_bound_provenance.append(
                {
                    "node": upstream,
                    "source_reservoirs": feeding,
                    "head_bounds_m": [floor, ceiling],
                    "formula": "lower = maximum feeding outlet-mouth elevation (pressurized profile); upper = maximum supplying reservoir head; nonnegative aggregate generation outflow",
                }
            )
        else:
            raise ValueError(f"ambiguous plant input: {name}")
        supply_reservoirs = (
            [upstream]
            if upstream in reservoirs
            else [
                e["from"]
                for e in edges
                if e["from_type"] == "reservoir"
                and e["to_type"] == "tunnel"
                and e["to"] in {x["from"] for x in inputs}
            ]
        )
        if not supply_reservoirs:
            raise ValueError(f"missing reservoir head bound: {name}")
        source_head_max = max(
            linear(
                reservoirs[n]["level_curve"]["x"],
                reservoirs[n]["level_curve"]["y"],
                reservoirs[n]["vmax"],
            )
            for n in supply_reservoirs
        )
        outputs = [
            e
            for e in edges
            if e["from"] == name
            and e["from_type"] == "plant"
            and e["to_type"] in ("reservoir", "river")
        ]
        if len(outputs) == 1:
            downstream = (
                "Bandak"
                if outputs[0]["to"] == "r_Vest_Vassdraget"
                else outputs[0]["to"]
            )
        elif name == "Hogga" and not outputs:
            downstream = "__Hogga_tail_boundary"
            case["boundaries"].append(
                {"name": downstream, "head": plant["outlet_line"]}
            )
        else:
            raise ValueError(f"ambiguous plant output: {name}")
        if downstream in reservoirs:
            receiver = reservoirs[downstream]
            tail_head_min = linear(
                receiver["level_curve"]["x"],
                receiver["level_curve"]["y"],
                receiver["vmin"],
            )
        else:
            tail_head_min = plant["outlet_line"]
        # Positive generation flow only loses head through shared waterways.
        # The upstream HRL and receiver minimum therefore give a conservative
        # physical upper bound, independently of turbine reference heads.
        operating_head_max = source_head_max - max(tail_head_min, plant["outlet_line"])
        if operating_head_max <= 0:
            raise ValueError(f"nonpositive physical head domain: {name}")
        total = sum(
            max(c["x"][-1] for c in model["generator"][u]["turb_eff_curves"])
            for u in units
        )
        loss = plant["main_loss"]
        if len(loss) != 1 or loss[0] <= 0:
            raise ValueError(f"unsupported shared main loss: {name}")
        intake = loss_intake("__" + name + "_main_intake", upstream, loss[0], total)
        tunnel("__" + name + "_main_loss", upstream, intake, loss[0], total)
        groups = collections.defaultdict(list)
        for unit in units:
            groups[model["generator"][unit]["penstock"]].append(unit)
        group_map[name] = []
        for number, members in sorted(groups.items()):
            coefficient = (
                plant["penstock_loss"][number - 1]
                if number <= len(plant["penstock_loss"])
                else 0.0
            )
            group_name = name if len(groups) == 1 else name + f"_penstock_{number}"
            group_map[name].append(group_name)
            node = intake
            if coefficient > 0:
                cap = sum(
                    max(c["x"][-1] for c in model["generator"][u]["turb_eff_curves"])
                    for u in members
                )
                node = loss_intake(
                    "__" + group_name + "_intake", intake, coefficient, cap
                )
                tunnel("__" + group_name + "_loss", intake, node, coefficient, cap)
            plant_case = {
                "name": group_name,
                "source": node,
                "target": downstream,
                "pmax": sum(model["generator"][u]["p_max"] for u in members),
                "outlet_head_floor": plant["outlet_line"],
            }
            if len(outputs) == 1 and outputs[0]["to_type"] == "river":
                plant_case["discharge_river"] = outputs[0]["to"]
            case["plants"].append(plant_case)
            for unit in members:
                obj = model["generator"][unit]
                [curve] = obj["turb_eff_curves"]
                discharges = curve["x"]
                efficiencies = [y / 100 for y in curve["y"]]
                if not all(0 < eta <= 1 for eta in efficiencies):
                    raise ValueError(f"invalid reconstructed efficiency {unit}")
                electrical = obj["gen_eff_curve"]
                ex = list(electrical["x"])
                ey = [y / 100 for y in electrical["y"]]
                if ex[0] > 0:
                    ey.insert(0, linear(ex, ey, 0.0))
                    ex.insert(0, 0.0)
                case["generators"].append(
                    {
                        "name": unit,
                        "plant": group_name,
                        "qmin": discharges[0],
                        "qmax": discharges[-1],
                        "pmin": obj["p_min"],
                        "pmax": obj["p_max"],
                        "min_efficiency": 0.0,
                        "hmin": 1e-3,
                        "hmax": operating_head_max,
                        "initial_on": 0,
                        "initial_age": 1000.0,
                        "minup": 0.0,
                        "mindown": 0.0,
                        "startup": obj["startcost_const"],
                        "shutdown": obj["stopcost_const"],
                        "turbine_table": {
                            "heads": [curve["ref"]],
                            "discharge": discharges,
                            "efficiency": [[eta] for eta in efficiencies],
                            "qmin": [discharges[0]],
                            "qmax": [discharges[-1]],
                            "interpolation": "linear",
                            "head_extrapolation": "constant",
                        },
                        "generator_efficiency_curve": {"x": ex, "y": ey},
                    }
                )
    for name, obj in model["tunnel"].items():
        incoming = [e for e in edges if e["to"] == name and e["to_type"] == "tunnel"]
        outgoing = [
            e for e in edges if e["from"] == name and e["from_type"] == "tunnel"
        ]
        if len(incoming) != 1 or len(outgoing) != 1:
            raise ValueError(f"ambiguous tunnel: {name}")
        a = incoming[0]["from"]
        b = (
            outgoing[0]["to"]
            if outgoing[0]["to_type"] == "reservoir"
            else "__" + outgoing[0]["to"] + "_tunnel_merge"
        )

        def head_range(node):
            if node in reservoirs:
                r = reservoirs[node]
                c = r["level_curve"]
                return linear(c["x"], c["y"], r["vmin"]), linear(
                    c["x"], c["y"], r["vmax"]
                )
            j = next(j for j in case["junctions"] if j["name"] == node)
            return j["hmin"], j["hmax"]

        mouths = {
            end: dry_starts[name, end]
            for end in ("source_mouth", "target_mouth")
            if (name, end) in dry_starts
        }
        # A dry end acts at its mouth elevation, not at the lower lake level.
        alo, ahi = (
            max(h, mouths.get("source_mouth", {"elevation": h})["elevation"])
            for h in head_range(a)
        )
        blo, bhi = (
            max(h, mouths.get("target_mouth", {"elevation": h})["elevation"])
            for h in head_range(b)
        )
        cap = math.sqrt(max(abs(ahi - blo), abs(bhi - alo)) / obj["loss_factor"]) + 1e-6
        tunnel(name, a, b, obj["loss_factor"], cap, mouths)
    sink_name = "__downstream_river_boundary"
    river_meta = []
    for name, obj in model["river"].items():
        if name == "r_Vest_Vassdraget":
            continue
        incoming = [e for e in edges if e["to"] == name and e["to_type"] == "river"]
        outgoing = [e for e in edges if e["from"] == name and e["from_type"] == "river"]
        if len(incoming) != 1 or incoming[0]["from_type"] != "reservoir":
            raise ValueError(f"unsupported river source: {name}")
        src = incoming[0]["from"]
        target = outgoing[0]["to"] if len(outgoing) == 1 else sink_name
        if target not in reservoirs and target not in model["river"] and target != sink_name:
            raise ValueError(f"unsupported river target: {name}")
        discharge_curve = obj.get("up_head_flow_curve")
        if discharge_curve:
            dc = discharge_curve[0]
            r = reservoirs[src]
            c = r["level_curve"]
            low = linear(c["x"], c["y"], r["vmin"])
            xx = list(dc["x"])
            yy = list(dc["y"])
            if low < xx[0]:
                xx.insert(0, low)
                yy.insert(0, 0.0)
            cap = max(1.0, max(yy))
            law = "weir"
            curve = {"x": xx, "y": yy}
        else:
            cap = max(1.0, obj.get("max_flow_const", 1000.0))
            law = "controlled"
            curve = None
        # A bypass the source closes permanently carries no water.
        steps = [] if obj.get("max_flow_const") == 0 else river_flow_steps(obj, cap)
        for number, (capacity, cost) in enumerate(steps, 1):
            case["rivers"].append(
                {
                    "name": name if len(steps) == 1 else f"{name}_{number}",
                    "source": src,
                    "target": target,
                    "capacity": capacity,
                    "law": law,
                    "flow_cost": cost,
                    "deterministic_delay": 0.0,
                    "water_value": 0.0,
                    "discharge_curve": curve,
                }
            )
        river_meta.append(
            {
                "name": name,
                "source": src,
                "target": target,
                "source_attributes": list(obj),
                "capacity_and_cost_parts": steps,
                "source_soft_max_treated_as_hard": "max_flow_const" in obj,
            }
        )
    # Retain the mixed plant/tributary reach with a capacity enclosing all
    # configured supplies. The source supplies no separate reach capacity.
    incoming = [e for e in edges if e["to"] == VEST_NAME and e["to_type"] == "river"]
    outgoing = [e for e in edges if e["from"] == VEST_NAME and e["from_type"] == "river"]
    expected = {("plant", "Lio")} | {("river", name) for name in VEST_RIVERS}
    if (
        len(incoming) != len(expected)
        or {(e["from_type"], e["from"]) for e in incoming} != expected
        or len(outgoing) != 1
        or (outgoing[0]["to_type"], outgoing[0]["to"]) != ("reservoir", "Bandak")
    ):
        raise ValueError("unexpected Vest river connections")
    rates = inflows[VEST_NAME][:hours]
    if len(rates) != hours or any(not math.isfinite(q) or q < 0 for q in rates):
        raise ValueError("missing or invalid dated Vest local inflow")
    outfall_plants = {p["name"] for p in case["plants"] if p.get("discharge_river") == VEST_NAME}
    capacity = sum(r["capacity"] for r in case["rivers"] if r["target"] == VEST_NAME)
    capacity += sum(g["qmax"] for g in case["generators"] if g["plant"] in outfall_plants)
    capacity += max(rates)
    case["rivers"].append({
        "name": VEST_NAME, "source": "auto", "target": "Bandak", "law": "junction",
        "capacity": capacity, "inflow": rates[0], "water_value": 0.0,
        "deterministic_delay": 0.0,
    })
    case["operations"].append({
        "object": VEST_NAME, "attribute": "inflow",
        "times": list(map(float, range(hours))), "values": rates,
    })
    river_meta.append({
        "name": VEST_NAME, "source": "mixed", "target": "Bandak",
        "source_attributes": list(model["river"][VEST_NAME]),
        "capacity_policy": "sum of upstream reach capacities, unit qmax and maximum dated local inflow",
    })
    if any(r["target"] == sink_name for r in case["rivers"]):
        # River arrival is delivered out of the modeled watercourse. This head
        # is unused by the supplied upstream-only river discharge laws.
        case["boundaries"].append(
            {"name": sink_name, "head": model["plant"]["Hogga"]["outlet_line"]}
        )
    return case, {
        "terminal_price_EUR_MWh": terminal_price,
        "pressurized_domain_restrictions": restrictions,
        "dry_tunnel_mouths": [
            {"tunnel": name, "end": end, **mouth}
            for (name, end), mouth in dry_starts.items()
        ],
        "hydraulic_head_bound_provenance": intake_bound_provenance,
        "original_to_compiled_plants": group_map,
        "river_coverage": river_meta,
        "downstream_river_boundary": sink_name,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    root = pathlib.Path(__file__).resolve().parent
    parser.add_argument(
        "--source", type=pathlib.Path, default=root / "data/tokke-vinje-watercourse"
    )
    parser.add_argument("--output", type=pathlib.Path, default=root / "generated")
    parser.add_argument("--start", default="2024-09-01T00:00:00+00:00")
    parser.add_argument("--hours", type=int, nargs="+", default=[2, 6, 24])
    parser.add_argument(
        "--profile",
        choices=("operating", "hydraulic"),
        default="operating",
        help="operating includes current hard environmental rules; hydraulic reproduces the earlier restricted profile",
    )
    args = parser.parse_args()
    at = timestamp(args.start)
    if at.minute or at.second or at.microsecond:
        raise ValueError("historical case start must be an exact UTC hour")
    if (
        not args.hours
        or any(h <= 0 for h in args.hours)
        or len(set(args.hours)) != len(args.hours)
    ):
        raise ValueError("horizons must be distinct positive integer hours")
    commit = subprocess.check_output(
        ["git", "-C", str(args.source), "rev-parse", "HEAD"], text=True
    ).strip()
    if commit != PINNED_COMMIT:
        raise ValueError(
            f"expected reviewed source commit {PINNED_COMMIT}, got {commit}"
        )
    unchanged = subprocess.run(
        [
            "git",
            "-C",
            str(args.source),
            "-c",
            "filter.lfs.smudge=",
            "-c",
            "filter.lfs.process=",
            "-c",
            "filter.lfs.required=false",
            "diff",
            "--quiet",
            "HEAD",
            "--",
        ]
    ).returncode
    if unchanged:
        raise ValueError("reviewed source checkout has modified tracked files")
    data, params, original = topology(args.source)
    levels, level_provenance = level_samples(args.source, at)
    prices, inflows, stations = historical_inputs(
        args.source, at, max(args.hours)
    )
    args.output.mkdir(parents=True, exist_ok=True)
    metadata = {
        "source_url": SOURCE_URL,
        "source_commit": commit,
        "profile": "restricted hydraulic-generation case; source attributes are mapped explicitly",
        "source_license": "no explicit LICENSE/COPYING/NOTICE found; external data not bundled with published library",
        "start_utc": at.isoformat(),
        "input_generator_python": platform.python_version(),
        "source_draft_inventory": original,
        "documented_final_inventory": {k: len(v) for k, v in data["model"].items()},
        "historical_level_provenance": level_provenance,
        "inflow_scaling": stations,
        "terminal_policy": {
            "method": "mean historical price of the 168 hours after the horizon × energy the water can still produce down to and including Hogga (NVE DETD enekv_global less the part below Hogga); storage above HRL adds no value",
            "unit_conversion": "kWh/m3 × 1000 = MWh/Mm3",
            "equivalence": "explicit reconstruction policy; not SHOP's internal energy_value_input conversion or the upstream filling-percentile policy",
        },
        "declarations": [
            "All 17 documented reservoirs, 14 physical generating units and 5 documented tunnels are retained.",
            "Turbine efficiency curves are reconstructed from the upstream documented heuristic at nominal head; they are not measured plant efficiency data. Efficiency does not depend on head: the upstream curves at other heads are a fixed 5% penalty at the lowest reservoir head, however narrow the head range.",
            "Nominal turbine knots are preserved with piecewise-linear interpolation in discharge; SHOP spline semantics are not claimed.",
            "All source main losses and shared penstocks are compiled into exact quadratic tunnel/junction blocks; per-penstock plant groups preserve the sum of original unit power limits.",
            "Source outlet_line is represented by the exact outlet_head_floor field of OpenSHOP.",
            "Startup and shutdown costs are preserved; initial commitment is an explicit all-off reconstruction policy with no dwell restrictions because source history is absent.",
            "No physical travel-time attribute is supplied; zero delay is used, not an invented calibrated delay.",
            "The source's r_Vest_Vassdraget reach is retained: Lio discharge, four bypass/spill arrivals and dated local inflow merge before reaching Bandak. Zero delay preserves the earlier eliminated-reach physics.",
            "Environmental constraints, reserves and source soft-bound penalty semantics are excluded from this generation/hydraulic profile.",
            "Source river maximum flows are hard. Reservoirs may rise above HRL to the end of the source's extended level curve and spill over the crest at the source's spill cost.",
            "Storage lower bounds are tightened where needed to keep documented inter-reservoir tunnel mouths submerged. A lake that starts below a mouth keeps its full storage range, and that tunnel end follows a wet/dry mouth law with an estimated inlet width (dry_tunnel_mouths).",
            "No artificial minimum efficiency is imposed; all supplied physical low-efficiency points are retained.",
            "Historical water levels use documented <=31-day interpolation plus Hyljelihyl/Vatjern constants and the Totak-derived Vaamarvatn extension.",
            "The dataset's final output_data is gitignored; topology is independently reconstructed from literal public notebook configuration without licensed SHOP.",
            "Downstream rivers terminate at a fixed external Boundary; its head is unused by the supplied upstream-only river discharge laws.",
        ],
        "attribute_coverage": {
            "reservoir": {
                "max_vol": "volume at HRL; storage above it adds no terminal value",
                "lrl": "minimum storage via inverse vol_head, tightened for submerged mouths where declared",
                "hrl": "spillway crest; limits terminal value, not storage",
                "vol_head": "preserved source knots plus documented extra flood point; historic-max extension not needed for selected start",
            },
            "plant": {
                "outlet_line": "exact outlet_head_floor",
                "main_loss": "exact additional shared quadratic tunnel",
                "penstock_loss": "exact additional shared-penstock tunnel and grouped physical units",
            },
            "generator": {
                "penstock": "exact unit membership in shared loss groups",
                "p_min": "preserved documented heuristic result",
                "p_max": "preserved",
                "p_nom": "equal to p_max in this dataset; metadata only",
                "startcost_const": "exact startup",
                "stopcost_const": "exact shutdown",
                "gen_eff_curve": "on-domain points preserved; linear numerical extension added at zero MW",
                "turb_eff_curves": "reconstructed nominal-head knots, linear in discharge and independent of head; curves at other heads omitted",
            },
            "tunnel": {
                "length": "only for the estimated width of explicit mouths",
                "start_height": "storage bound, or explicit mouth where the lake starts below it",
                "end_height": "storage bound, or explicit mouth where the lake starts below it",
                "loss_factor": "exact q|q| loss equation",
            },
            "river": {
                "upstream_elevation": "bypass-bed domain implicit in source reservoir LRL; spill curve defines crest",
                "max_flow_const": "treated as hard; source soft-bound semantics excluded",
                "flow_cost_const": "exact usage cost per (m3/s)h",
                "flow_cost_curve": "exact marginal steps as parallel reaches, up to 200 m3/s in total",
                "main_river": "metadata only; routing is zero delay",
                "up_head_flow_curve": "exact supplied piecewise-linear nonnegative discharge curve with zero below crest",
            },
        },
        "cases": [],
    }
    metadata["declarations"].append(
        "Turbine reference heads are not operating limits. Head bounds use positive head and a conservative upstream-HRL minus minimum outlet bound."
    )
    metadata["declarations"].append(
        "Shared main and penstock intake bounds propagate H_intake = H_source - k*Q^2 with 0 <= Q <= sum(unit qmax): lower = source_lower - k*Qmax^2, upper = source_upper. Exact equations and feasible physical domain are preserved; every interval and formula is recorded."
    )
    # Classification is exhaustive for the reconstructed static attributes.
    # A newly introduced upstream field must be reviewed before proceeding.
    metadata["source_object_attribute_inventory"] = {}
    for kind, objects in data["model"].items():
        metadata["source_object_attribute_inventory"][kind] = {
            name: sorted(obj) for name, obj in objects.items()
        }
        actual = {key for obj in objects.values() for key in obj}
        unknown = actual - metadata["attribute_coverage"][kind].keys()
        if unknown:
            raise ValueError(
                f"unclassified source {kind} attributes: {sorted(unknown)}"
            )
    metadata["time_series_coverage"] = {
        "Historical_day_ahead_price.csv": "exact dated hourly price samples",
        "combined_DETD_Sildre.csv": "documented station assignment; annual volumes scaled by the 1991-2020 mean of the same combined series",
        "reservoir_level/*.csv": "dated level samples and explicit initial-state reconstruction",
        "environmental_constraints": "excluded: time-varying river minimum flow and minimum/maximum storage",
        "initial_unit_state": "absent from public source; explicit all-off reconstruction policy",
        "terminal_water_value": "mean price of the week after the horizon × energy produced within the model",
        "reserves": "excluded from this profile",
    }
    if args.profile == "operating":
        metadata["profile"] = (
            "restricted hydraulic-generation with current hard operating rules; not full SHOP equivalence"
        )
        metadata["declarations"] = [
            text.replace(
                "Environmental constraints, reserves and source soft-bound penalty semantics are excluded from this generation/hydraulic profile.",
                "Current raw environmental minimum flows and storage thresholds are hard constraints; reserves and source soft-bound penalty semantics remain excluded.",
            )
            for text in metadata["declarations"]
        ]
        metadata["declarations"].extend(
            [
                "Annual environmental steps use UTC month/day recurrence from the current qfomin, qmin and mamin files; the source December 31 baseline is mapped to January 1. The notebook's Old version schedules are not imported.",
                "Current source annual rule tables are applied to historical case dates; historical rule revisions are not reconstructed.",
                "Raw mamin values are storage in Mm3. They are retained directly, combined with physical storage minima; rounded prose elevations are not substituted for raw thresholds.",
                "Vest minimum flow constrains total release of its retained physical reach, including Lio, four tributaries and dated natural inflow. No separate aggregate observation is added.",
                "Conditional extraordinary-inflow waivers are unsupported and never applied automatically. Historical initial states are preserved; a violated initial minimum causes an error.",
                "No current extra environmental maximum-storage schedule is supplied in the reviewed raw inputs; physical nominal maxima remain in force.",
            ]
        )
        metadata["time_series_coverage"][
            "environmental_constraints"
        ] = "included: five bypass minimum-flow schedules, three minimum-storage schedules and the Vest reach minimum release; conditional waivers and soft semantics excluded"
    metadata["operating_rule_policy"] = {
        "enabled": args.profile == "operating",
        "hard_minimum_semantics": True,
        "recurrence": "annual UTC month/day steps, inclusive from 00:00 on each effective date",
        "storage_units": "raw mamin values are Mm3, not water levels",
        "conditional_waivers": "unsupported; none applied",
        "maximum_storage": "no current additional raw environmental maximum rule supplied",
    }
    tracked = (
        subprocess.check_output(
            ["git", "-C", str(args.source), "ls-files", "-z"], text=True
        )
        .rstrip("\0")
        .split("\0")
    )
    metadata["source_file_inventory"] = [
        {"path": name, "checkout_bytes": (args.source / name).stat().st_size}
        for name in tracked
    ]
    for hours in args.hours:
        case, coverage = compile_case(
            data, params, levels, prices, inflows, hours, args.source
        )
        if args.profile == "operating":
            coverage["operating_rules"] = apply_operating_rules(
                case, args.source, at, hours, inflows
            )
        path = args.output / f"tokke_vinje_{hours}h.json"
        output = schedule_case(case)
        text = json.dumps(output, indent=2, allow_nan=False) + "\n"
        path.write_text(text)
        metadata["cases"].append(
            {
                "hours": hours,
                "file": str(path),
                "sha256": hashlib.sha256(text.encode()).hexdigest(),
                "compiled_inventory": {
                    k: len(output["system"][k])
                    for k in (
                        "reservoirs",
                        "junctions",
                        "boundaries",
                        "tunnels",
                        "plants",
                        "units",
                        "rivers",
                    )
                },
                **coverage,
            }
        )
    (args.output / "metadata.json").write_text(
        json.dumps(metadata, indent=2, allow_nan=False) + "\n"
    )
    print(
        json.dumps(
            {
                "start": metadata["start_utc"],
                "source_commit": commit,
                "cases": [
                    {
                        "hours": c["hours"],
                        "file": c["file"],
                        "inventory": c["compiled_inventory"],
                    }
                    for c in metadata["cases"]
                ],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
