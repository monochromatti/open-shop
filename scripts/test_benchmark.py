"""Outcome classification of scripts/benchmark.py; run with python3 -m unittest."""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from benchmark import classify, first_verified, parse_bounded  # noqa: E402
from watercourses import CASES  # noqa: E402


class Outcomes(unittest.TestCase):
    def test_schedule_runs(self):
        self.assertEqual(classify({}), "expired_unverified")
        good = {"validation": {"feasible": True}, "time_error": {"normalized_max": 0.5}}
        self.assertEqual(classify(good), "verified")
        coarse = {"validation": {"feasible": True}, "time_error": {"normalized_max": 3}}
        self.assertEqual(classify(coarse), "replay_failure")
        self.assertEqual(classify({"validation": {"feasible": False}}), "replay_failure")

    def test_first_verified_from_schedule_log(self):
        log = "0.040s Proposal { termination: \"Optimal\" }\nsolve first_verified=1.250 elapsed=3.000 objective=10\n"
        self.assertEqual(first_verified(log), 1.25)
        self.assertIsNone(first_verified("solve first_verified=none elapsed=3.000 objective=0\n"))
        self.assertIsNone(first_verified("Error: TimeLimit\n"))

    def test_bounded_runs(self):
        line = "objective=100.00 upper=100.50 gap=0.500% first_verified=1.250s bounding=1s elapsed=3s"
        on = parse_bounded(line, 0)
        self.assertEqual(on["outcome"], "verified_on_target")
        self.assertAlmostEqual(on["relative_gap"], 0.005)
        self.assertEqual(on["first_verified_seconds"], 1.25)
        # check_gap exits nonzero when the exact gap misses the target.
        self.assertEqual(parse_bounded(line, 1)["outcome"], "verified_outside_gap")
        none = "objective=none upper=120.00 gap=none controls_available=false first_verified=none"
        self.assertEqual(parse_bounded(none, 1)["outcome"], "expired_unverified")
        self.assertEqual(parse_bounded("", 1)["outcome"], "error")


class Watercourses(unittest.TestCase):
    def test_every_series_covers_the_horizon_and_names_resolve(self):
        for name, build in CASES.items():
            with self.subTest(name=name):
                case = build(48)
                system = case["system"]
                self.assertEqual(case["grid"], list(range(49)))
                self.assertEqual(len(case["prices"]["values"]), 48)
                lakes = {r["name"]: r for r in system["reservoirs"]}
                for lake in lakes.values():
                    self.assertLessEqual(lake["storage"]["min"], lake["initial_storage"])
                    self.assertLessEqual(lake["initial_storage"], lake["storage"]["max"])
                plants = {p["name"] for p in system["plants"]}
                self.assertTrue(all(u["plant"] in plants for u in system["units"]))

    def test_only_the_stress_case_has_a_tiny_forebay(self):
        def seconds(name):
            system = CASES[name](24)["system"]
            forebay = next(r for r in system["reservoirs"] if r["name"] == "Forebay")
            flow = next(u for u in system["units"] if u["name"] == "Lower")["flow"]["max"]
            return forebay["storage"]["max"] / flow

        self.assertGreater(seconds("fixed"), 3600)
        self.assertLess(seconds("small-forebay"), 60)


    def test_mixed_valley_has_tunnels_flow_dependent_river_and_varying_inflow(self):
        system = CASES["mixed-valley"](48)["system"]
        self.assertTrue(
            any(
                passage["kind"] == "loss"
                for tunnel in system["tunnels"]
                for passage in tunnel["passage"]
            )
        )
        self.assertTrue(
            any(
                river.get("transport", {}).get("kind") == "distributed"
                and len(river["transport"]["curves"]) >= 2
                for river in system["rivers"]
            )
        )
        varying = [
            r["inflow"]["values"]
            for r in system["reservoirs"]
            if isinstance(r.get("inflow"), dict)
        ]
        self.assertTrue(varying)
        self.assertTrue(all(len(v) == 48 and len(set(v)) > 1 for v in varying))


if __name__ == "__main__":
    unittest.main()
