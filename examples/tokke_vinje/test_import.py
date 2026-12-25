#!/usr/bin/env python3
"""Repeatable importer checks; synthetic rule fixtures need no external data.

Pass --source to also check the pinned historical operating and seasonal cases.
The integration check reads the pinned external source.
"""
import argparse
import copy
import csv
import importlib.util
import pathlib
import sys
import tempfile
import unittest

HERE = pathlib.Path(__file__).resolve().parent
sys.dont_write_bytecode = True
SPEC = importlib.util.spec_from_file_location("tokke_importer", HERE / "import.py")
IMPORTER = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(IMPORTER)
SOURCE = None


class RuleTests(unittest.TestCase):
    def rule(self, text):
        with tempfile.TemporaryDirectory() as directory:
            path = pathlib.Path(directory) / "rule.csv"
            path.write_text(text)
            return IMPORTER.read_seasonal_rule(path)

    def test_annual_baseline_and_inclusive_utc_transition(self):
        rule = self.rule("tid,verdi\n1990-12-31,3\n1991-06-17,7\n1991-11-18,3\n")
        for year in (2023, 2024, 2025):
            self.assertEqual(
                IMPORTER.seasonal_value(
                    rule, IMPORTER.timestamp(f"{year}-01-01T00:00Z")
                ),
                3,
            )
            self.assertEqual(
                IMPORTER.seasonal_value(
                    rule, IMPORTER.timestamp(f"{year}-06-16T23:00Z")
                ),
                3,
            )
            self.assertEqual(
                IMPORTER.seasonal_value(
                    rule, IMPORTER.timestamp(f"{year}-06-17T00:00Z")
                ),
                7,
            )
        # A timezone offset changes the effective UTC date.
        self.assertEqual(
            IMPORTER.seasonal_value(rule, IMPORTER.timestamp("2024-06-17T01:00+02:00")),
            3,
        )

    def test_interior_steps_and_terminal_boundary(self):
        rule = self.rule("tid,verdi\n1990-12-31,3\n1991-09-16,7\n")
        at = IMPORTER.timestamp("2024-09-15T12:00Z")
        self.assertEqual(IMPORTER.seasonal_series(rule, at, 48), ([0.0, 12.0], [3, 7]))
        # A change at the final instant belongs to the next horizon.
        self.assertEqual(IMPORTER.seasonal_series(rule, at, 12), ([0.0], [3]))
        at = IMPORTER.timestamp("2024-12-31T12:00Z")
        self.assertEqual(IMPORTER.seasonal_series(rule, at, 24), ([0.0, 12.0], [7, 3]))

    def test_reject_invalid_source_rules(self):
        for text in (
            "date,value\n1990-12-31,3\n",
            "tid,verdi\n1991-06-17,3\n",
            "tid,verdi\n1990-12-31,3\n1991-06-17,7\n1992-06-17,9\n",
            "tid,verdi\n1990-12-31,nan\n",
            "tid,verdi\n1990-12-31,-1\n",
        ):
            with self.subTest(text=text), self.assertRaises(ValueError):
                self.rule(text)

    def fixture(self, source):
        folder = source / "data/input_data/SEnDHub"
        folder.mkdir(parents=True)
        for filename in IMPORTER.RIVER_MINIMUM_FILES.values():
            (folder / filename).write_text("tid,verdi\n1990-12-31,3\n1991-09-16,7\n")
        for filename in IMPORTER.RESERVOIR_MINIMUM_FILES.values():
            (folder / filename).write_text(
                "tid,verdi\n1990-12-31,0\n1991-07-01,10\n1991-09-16,0\n"
            )
        (folder / "qmin_7891.csv").write_text("tid,verdi\n1990-12-31,6\n1991-09-16,9\n")
        return self.case_fixture()

    def case_fixture(self):
        rivers = set(IMPORTER.RIVER_MINIMUM_FILES) | set(IMPORTER.VEST_RIVERS) | {IMPORTER.VEST_NAME}
        return {
            "name": "fixture",
            "operations": [],
            "rivers": [{"name": n} for n in sorted(rivers)],
            "reservoirs": [
                {"name": n, "v0": 20.0, "vmin": 2.0, "vmax": 50.0}
                for n in IMPORTER.RESERVOIR_MINIMUM_FILES
            ],
            "generators": [{"name": "Lio_G1", "plant": "Lio"}],
        }

    def test_storage_units_and_physical_reach_minimum(self):
        with tempfile.TemporaryDirectory() as directory:
            source = pathlib.Path(directory)
            case = self.fixture(source)
            before = copy.deepcopy(case)
            inflows = {IMPORTER.VEST_NAME: [1.25] * 48}
            coverage = IMPORTER.apply_operating_rules(
                case, source, IMPORTER.timestamp("2024-09-15T12:00Z"), 48, inflows
            )
            self.assertEqual(len(coverage), 9)
            self.assertEqual(case["reservoirs"], before["reservoirs"])
            self.assertEqual(case["rivers"], before["rivers"])
            self.assertEqual(case["generators"], before["generators"])
            storage = next(x for x in case["operations"] if x["object"] == "Totak")
            self.assertEqual(storage["values"], [10.0, 2.0])
            self.assertNotIn("flow_requirements", case)
            minimum = next(
                x
                for x in case["operations"]
                if x["object"] == IMPORTER.VEST_NAME and x["attribute"] == "min_release"
            )
            self.assertEqual(minimum["times"], [0.0, 12.0])
            self.assertEqual(minimum["values"], [6, 9])
            self.assertFalse(any(z["object"] == IMPORTER.VEST_NAME and
                z["attribute"] == "inflow" for z in case["operations"]))

    def test_invalid_initial_state_is_rejected_without_clipping(self):
        with tempfile.TemporaryDirectory() as directory:
            source = pathlib.Path(directory)
            case = self.fixture(source)
            case["reservoirs"][0]["v0"] = 9.0
            with self.assertRaisesRegex(ValueError, "no waiver applied"):
                IMPORTER.apply_operating_rules(
                    case,
                    source,
                    IMPORTER.timestamp("2024-07-02T00:00Z"),
                    2,
                    {IMPORTER.VEST_NAME: [1.0, 1.0]},
                )
            self.assertEqual(case["reservoirs"][0]["v0"], 9.0)

    def test_vest_rule_rejects_missing_inflow_or_named_terms(self):
        with tempfile.TemporaryDirectory() as directory:
            source = pathlib.Path(directory)
            case = self.fixture(source)
            with self.assertRaisesRegex(ValueError, "dated Vest local inflow"):
                IMPORTER.apply_operating_rules(
                    case,
                    source,
                    IMPORTER.timestamp("2024-09-01T00:00Z"),
                    2,
                    {IMPORTER.VEST_NAME: [1.0]},
                )
            case = self.case_fixture()
            case["generators"] = []
            with self.assertRaisesRegex(ValueError, "source terms"):
                IMPORTER.apply_operating_rules(
                    case,
                    source,
                    IMPORTER.timestamp("2024-09-01T00:00Z"),
                    2,
                    {IMPORTER.VEST_NAME: [1.0, 1.0]},
                )


    def test_mouth_width_reproduces_the_tunnel_friction(self):
        tunnel = {"length": 8688, "loss_factor": 0.001555}
        diameter = IMPORTER.mouth_weir_coefficient(tunnel) / 1.7
        area = 3.141592653589793 * diameter**2 / 4
        # Manning: head loss per (m3/s)^2 of a full circular tunnel.
        loss = (0.033 / (area * (diameter / 4) ** (2 / 3))) ** 2 * tunnel["length"]
        self.assertAlmostEqual(loss / tunnel["loss_factor"], 1, delta=0.01)

    def test_rising_river_cost_becomes_parallel_parts(self):
        curve = {"flow_cost_curve": {"x": [0, 40, 100, 200, 400], "y": [1, 65, 239, 590, 590]}}
        self.assertEqual(IMPORTER.river_flow_steps(curve, 1000.0),
                         [(40, 1.0), (60, 65.0), (100, 239.0)])
        self.assertEqual(IMPORTER.river_flow_steps({"flow_cost_const": 10}, 8.0), [(8.0, 10.0)])
        curve["flow_cost_curve"]["y"][1] = 0
        with self.assertRaises(ValueError):
            IMPORTER.river_flow_steps(curve, 1000.0)


class ExternalInputTests(unittest.TestCase):
    def test_lakes_below_their_tunnel_mouths_get_explicit_mouths(self):
        if SOURCE is None:
            self.skipTest("pass --source for the external-data integration check")
        data, params, _ = IMPORTER.topology(SOURCE)
        names = [*data["model"]["reservoir"], IMPORTER.VEST_NAME]
        for start, dry in (
            ("2024-03-15T00:00Z", {"Foersvatn", "Vaamarvatn"}),
            ("2024-09-01T00:00Z", set()),
        ):
            with self.subTest(start=start):
                levels, _ = IMPORTER.level_samples(SOURCE, IMPORTER.timestamp(start))
                case, _ = IMPORTER.compile_case(
                    data, params, levels, [50.0] * 169, {n: [1.0] for n in names}, 1, SOURCE
                )
                system = IMPORTER.schedule_case(case)["system"]
                lakes = {r["name"]: r for r in system["reservoirs"]}
                mouths = {t["target"]: t["target_mouth"] for t in system["tunnels"]
                          if "target_mouth" in t}
                self.assertEqual(set(mouths), dry)
                self.assertFalse(any("source_mouth" in t for t in system["tunnels"]))
                for name in ("Foersvatn", "Vaamarvatn"):
                    self.assertEqual(lakes[name]["storage"]["min"] == 0, name in dry)
                if dry:
                    self.assertEqual(mouths["Foersvatn"]["elevation"], 852)
                    self.assertEqual(mouths["Vaamarvatn"]["elevation"], 680)

    def test_scaled_inflow_keeps_the_published_annual_volume(self):
        if SOURCE is None:
            self.skipTest("pass --source for the external-data integration check")
        # One year of the series that is scaled, against its reported mean.
        at = IMPORTER.timestamp("2019-01-01T00:00Z")
        _, inflows, factors = IMPORTER.historical_inputs(SOURCE, at, 8760)
        gauge = 0.0
        with (SOURCE / factors["horte"]["source_file"]).open() as stream:
            for row in csv.DictReader(stream):
                if row["date"].startswith("2019"):
                    gauge += 0.0036 * float(row["Combined inflow (m3/s)"])
        mean = factors["horte"]["mean_annual_combined_Mm3_1991_2020"]
        self.assertAlmostEqual(0.0036 * sum(inflows["Bandak"]), 514.8 * gauge / mean, delta=0.5)

    def test_real_initial_states_and_seasonal_crossing(self):
        if SOURCE is None:
            self.skipTest("pass --source for the external-data integration check")
        data, params, _ = IMPORTER.topology(SOURCE)
        for start, hours in (("2024-09-01T00:00Z", 24), ("2024-09-29T12:00Z", 48)):
            with self.subTest(start=start):
                at = IMPORTER.timestamp(start)
                levels, _ = IMPORTER.level_samples(SOURCE, at)
                prices, inflows, _ = IMPORTER.historical_inputs(
                    SOURCE, at, hours
                )
                case, _ = IMPORTER.compile_case(
                    data, params, levels, prices, inflows, hours, SOURCE
                )
                before = copy.deepcopy(case)
                coverage = IMPORTER.apply_operating_rules(
                    case, SOURCE, at, hours, inflows
                )
                self.assertEqual(case["reservoirs"], before["reservoirs"])
                self.assertEqual(len(coverage), 9)
                self.assertNotIn("flow_requirements", case)
                self.assertEqual(len(case["generators"]), 14)
                self.assertEqual(len(case["reservoirs"]), 17)
                # Holding water in Bandak earns only what Hogga can produce.
                price = sum(prices[hours:hours + 168]) / 168
                self.assertAlmostEqual(case["reservoirs"][
                    [r["name"] for r in case["reservoirs"]].index("Bandak")
                ]["water_value"], 28.0 * price)
                for r in case["reservoirs"]:
                    self.assertLessEqual(r["regulated_max"], r["vmax"])
                bandak = next(r for r in case["reservoirs"] if r["name"] == "Bandak")
                self.assertEqual(bandak["inflow"], inflows["Bandak"][0])
                bandak_inflow = next(z for z in case["operations"] if
                    z["object"] == "Bandak" and z["attribute"] == "inflow")
                self.assertEqual(bandak_inflow["values"], inflows["Bandak"][:hours])
                vest = next(r for r in case["rivers"] if r["name"] == IMPORTER.VEST_NAME)
                self.assertEqual(vest["source"], "auto")
                self.assertEqual(vest["target"], "Bandak")
                self.assertEqual(vest["law"], "junction")
                self.assertEqual(vest["deterministic_delay"], 0.0)
                self.assertEqual(vest["inflow"], inflows[IMPORTER.VEST_NAME][0])
                self.assertEqual({r["name"] for r in case["rivers"] if
                    r["target"] == IMPORTER.VEST_NAME}, set(IMPORTER.VEST_RIVERS))
                lio = next(p for p in case["plants"] if p["name"] == "Lio")
                self.assertEqual(lio["target"], "Bandak")
                self.assertEqual(lio["discharge_river"], IMPORTER.VEST_NAME)
                expected_cap = sum(r["capacity"] for r in case["rivers"] if
                    r["target"] == IMPORTER.VEST_NAME)
                expected_cap += next(g["qmax"] for g in case["generators"] if g["name"] == "Lio_G1")
                expected_cap += max(inflows[IMPORTER.VEST_NAME][:hours])
                self.assertEqual(vest["capacity"], expected_cap)
                output = IMPORTER.schedule_case(case)
                rust_vest = next(r for r in output["system"]["rivers"]
                                 if r["name"] == IMPORTER.VEST_NAME)
                self.assertEqual(rust_vest["inflow"], inflows[IMPORTER.VEST_NAME][0])
                self.assertEqual({r["name"] for r in output["system"]["rivers"]
                                  if r["target"] == rust_vest["source"]},
                                 set(IMPORTER.VEST_RIVERS))
                rust_bandak = next(r for r in output["system"]["reservoirs"]
                                   if r["name"] == "Bandak")
                self.assertAlmostEqual(rust_bandak["initial_storage"], bandak["v0"] * 1e6)
                original_minimums = [op["values"] for op in case["operations"]
                                     if op["attribute"] == "vmin"]
                rust_minimums = [op["values"] for op in output["operations"]
                                 if op["attribute"] == "storage_min"]
                self.assertEqual(rust_minimums, [[v * 1e6 for v in values]
                                                for values in original_minimums])

                self.assertEqual(sum(z["object"] == IMPORTER.VEST_NAME and
                    z["attribute"] == "inflow" for z in case["operations"]), 1)
                if hours == 48:
                    rule = next(
                        x
                        for x in case["operations"]
                        if x["object"] == "b_Bandak" and x["attribute"] == "min_release"
                    )
                    self.assertEqual(rule["times"], [0.0, 12.0])
                    self.assertEqual(rule["values"], [5.0, 4.0])
                    rule = next(
                        x
                        for x in case["operations"]
                        if x["object"] == "Staavatn" and x["attribute"] == "vmin"
                    )
                    self.assertEqual(rule["values"], [46.32, 0.0])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("--source", type=pathlib.Path)
    args, remaining = parser.parse_known_args()
    SOURCE = args.source
    unittest.main(argv=[sys.argv[0], *remaining])
