"""Serialize the reconstructed Tokke–Vinje watercourse as a Straum case."""

CUBIC_METRES_PER_MILLION = 1_000_000.0


def bounds(lower, upper):
    return {"min": lower, "max": upper}


def steps(op, factor=1.0):
    return {"times": op["times"], "values": [value * factor for value in op["values"]]}


def flow(name):
    return {"flow": {"through": [name]}}


def crest(elevation, width):
    """The end of a tunnel in the lake that supplies it, at least this high."""
    return dict(
        kind="opening",
        floor=elevation,
        section=dict(width=dict(x=[0.0, 1.0], y=[width, width]), open_top=True),
    )


def schedule_case(case):
    volume = CUBIC_METRES_PER_MILLION
    grid = case["grid"]
    reservoirs = [
        dict(
            name=r["name"],
            storage=bounds(r["vmin"] * volume, r["vmax"] * volume),
            initial_storage=r["v0"] * volume,
            level=dict(
                kind="table", x=[x * volume for x in r["level_curve"]["x"]], y=r["level_curve"]["y"]
            ),
        )
        for r in case["reservoirs"]
    ]
    # Water up to the highest regulated level keeps its value. Water above the
    # spillway crest cannot be held, so the second cut stops the income there.
    terminal_values = []
    for r in case["reservoirs"]:
        full = r["water_value"] * r["regulated_max"]
        terminal_values.append(
            dict(
                name=r["name"],
                slices=[
                    dict(
                        cuts=[
                            dict(
                                rhs=0.0, storage={r["name"]: dict(value_per_mm3=r["water_value"])}
                            ),
                            dict(rhs=full, storage={r["name"]: dict(value_per_mm3=0.0)}),
                        ]
                    )
                ],
            )
        )
    plants = [
        dict(
            name=p["name"],
            source=p["source"],
            target=p["target"],
            outlet=[dict(kind="sill", level=p["outlet_level"])],
            discharge_river=p.get("discharge_river"),
        )
        for p in case["plants"]
    ]
    limits = [
        dict(
            name=f"{p['name']} power",
            quantity=dict(power=[p["name"]]),
            window="always",
            max=p["pmax"],
        )
        for p in case["plants"]
        if p["pmax"] is not None
    ]
    units = []
    for unit in case["generators"]:
        table = unit["turbine_table"]
        curves = [
            dict(x=table["discharge"], y=[row[j] for row in table["efficiency"]])
            for j in range(len(table["heads"]))
        ]
        # The unit was in its first state for `initial_age` hours.
        start, age = grid[0], unit["initial_age"]
        on = dict(times=[start - age, start], values=[unit["initial_on"]])
        units.append(
            dict(
                name=unit["name"],
                plant=unit["plant"],
                flow=bounds(unit["qmin"], unit["qmax"]),
                power=bounds(unit["pmin"], unit["pmax"]),
                head=bounds(unit["hmin"], unit["hmax"]),
                efficiency=dict(
                    kind="table",
                    heads=table["heads"],
                    curves=curves,
                    flow=[
                        bounds(lo, hi) for lo, hi in zip(table["qmin"], table["qmax"], strict=True)
                    ],
                    options=dict(
                        interpolation="linear", head_extrapolation=table["head_extrapolation"]
                    ),
                ),
                minimum_efficiency=unit["min_efficiency"],
                electrical_efficiency=unit["generator_efficiency_curve"],
                history=dict(on=on),
                switching=dict(
                    minimum_up_time=unit["minup"],
                    minimum_down_time=unit["mindown"],
                    startup_cost=unit["startup"],
                    shutdown_cost=unit["shutdown"],
                ),
            )
        )

    # A mixed reach collects its tributaries at a river node. Plant outfalls
    # still name the receiving reach and retain their own hydraulic reference.
    merge_nodes = {
        r["name"]: f"__river_merge__{r['name']}" for r in case["rivers"] if r["law"] == "junction"
    }
    tunnels = [
        dict(
            name=t["name"],
            source=t["source"],
            target=t["target"],
            capacity=t["capacity"],
            passage=[
                *([crest(**t["source_mouth"])] if "source_mouth" in t else []),
                *([dict(kind="loss", factor=t["resistance"])] if t["resistance"] else []),
                # Above the lake there, water falls freely from the tunnel.
                *(
                    [dict(kind="sill", level=t["target_mouth"]["elevation"])]
                    if "target_mouth" in t
                    else []
                ),
            ],
        )
        for t in case["tunnels"]
    ]
    rivers = []
    for r in case["rivers"]:
        name, law = r["name"], r["law"]
        source = merge_nodes.get(name, r["source"])
        if law == "weir":
            # Water falls over the crest into a river that starts below it.
            tunnels.append(
                dict(
                    name=f"{name} crest",
                    source=source,
                    target=name,
                    capacity=r["capacity"],
                    passage=[dict(kind="rating", openings=[1.0], discharge=[r["discharge_curve"]])],
                )
            )
            source = f"Below {name} crest"
        elif law not in {"controlled", "junction"}:
            raise ValueError(f"{name}: unsupported discharge law {law}")
        rivers.append(
            dict(
                name=name,
                source=source,
                target=merge_nodes.get(r["target"], r["target"]),
                capacity=r["capacity"],
                inflow=r.get("inflow", 0.0),
                transport=dict(kind="fixed", delay=r["deterministic_delay"]),
                water_value=r["water_value"] / volume,
            )
        )
        # The source charges currency per (m³/s)·h of released water.
        if cost := r.get("flow_cost"):
            limits.append(
                dict(
                    name=f"{r['name']} use",
                    quantity=flow(r["name"]),
                    max=dict(value=0.0, price=cost / 3600.0),
                )
            )

    reservoir_by_name = {r["name"]: r for r in reservoirs}
    river_by_name = {r["name"]: r for r in rivers}
    for op in case["operations"]:
        name, attribute = op["object"], op["attribute"]
        if name in reservoir_by_name and attribute == "inflow":
            reservoir_by_name[name]["inflow"] = steps(op)
        elif name in reservoir_by_name and attribute == "vmin":
            limits.append(
                dict(
                    name=f"{name} least storage", quantity=dict(storage=name), min=steps(op, volume)
                )
            )
        elif name in river_by_name and attribute == "inflow":
            river_by_name[name]["inflow"] = steps(op)
        elif name in river_by_name and attribute == "min_release":
            limits.append(dict(name=f"{name} least release", quantity=flow(name), min=steps(op)))
        else:
            raise ValueError(f"{name}: unsupported operating attribute {attribute}")

    # The ranges of the other heads follow from the levels around each junction.
    limits.extend(
        dict(name=f"{j['name']} submerged", quantity=dict(level=j["name"]), min=j["floor"])
        for j in case["junctions"]
        if "floor" in j
    )
    return dict(
        system=dict(
            reservoirs=reservoirs,
            plants=plants,
            units=units,
            rivers=rivers,
            boundaries=case["boundaries"],
            tunnels=tunnels,
        ),
        grid=grid,
        prices=dict(times=grid[:-1], values=case["prices"]),
        limits=limits,
        terminal_values=terminal_values,
    )
