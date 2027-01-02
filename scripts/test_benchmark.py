"""Outcome classification of scripts/benchmark.py; run with python3 -m unittest."""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from benchmark import classify, first_verified, parse_bounded
from watercourses import CASES, QUARTER_HOUR_CASES


class Outcomes(unittest.TestCase):
    def test_schedule_runs(self):
        self.assertEqual(classify({}), "expired_unverified")

        def run(replay_feasible, error):
            replay = {
                "validation": {"feasible": replay_feasible},
                "time_error": {"normalized_max": error},
            }
            return {"validation": {"feasible": True}, "replay": replay}

        self.assertEqual(classify(run(True, 0.5)), "verified")
        self.assertEqual(classify(run(True, 3)), "replay_failure")
        self.assertEqual(classify(run(False, 0.5)), "replay_failure")
        self.assertEqual(classify({"validation": {"feasible": True}}), "replay_failure")
        self.assertEqual(classify({"validation": {"feasible": False}}), "replay_failure")

    def test_first_verified_from_schedule_log(self):
        log = '0.040s Proposal { termination: "Optimal" }\nsolve first_verified=1.250 elapsed=3.000 objective=10\n'
        self.assertEqual(first_verified(log), 1.25)
        self.assertIsNone(first_verified("solve first_verified=none elapsed=3.000 objective=0\n"))
        self.assertIsNone(first_verified("Error: no verified schedule after 0 attempts\n"))

    def test_bounded_runs(self):
        line = (
            "objective=100.00 upper=100.50 gap=0.500% first_verified=1.250s bounding=1s elapsed=3s"
        )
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
                steps_per_hour = 4 if name in QUARTER_HOUR_CASES else 1
                self.assertEqual(
                    case["grid"], [step / steps_per_hour for step in range(48 * steps_per_hour + 1)]
                )
                self.assertEqual(len(case["prices"]["values"]), 48)
                lakes = {r["name"]: r for r in system["reservoirs"]}
                for lake in lakes.values():
                    self.assertLessEqual(lake["storage"]["min"], lake["initial_storage"])
                    self.assertLessEqual(lake["initial_storage"], lake["storage"]["max"])
                    if isinstance(lake.get("inflow"), dict):
                        times = lake["inflow"]["times"]
                        self.assertEqual(times[0], 0)
                        self.assertLess(times[-1], case["grid"][-1])
                        self.assertEqual(times, sorted(set(times)))
                        self.assertEqual(len(lake["inflow"]["values"]), len(times))
                plants = {p["name"] for p in system["plants"]}
                rivers = {r["name"] for r in system.get("rivers", [])}
                self.assertTrue(all(u["plant"] in plants for u in system["units"]))
                self.assertTrue(
                    all(
                        p["discharge_river"] in rivers
                        for p in system["plants"]
                        if "discharge_river" in p
                    )
                )

    def test_forked_headrace_has_an_outage_in_each_week_on_the_control_grid(self):
        case = CASES["forked-headrace"](336)
        availability = case["limits"][0]["max"]
        outages = [
            (start, end)
            for start, end, available in zip(
                availability["times"], availability["times"][1:], availability["values"]
            )
            if not available
        ]
        self.assertEqual(len(outages), 2)
        for week, (start, end) in enumerate(outages):
            self.assertIn(start, case["grid"])
            self.assertIn(end, case["grid"])
            self.assertLess(week * 168, start)
            self.assertLess(start, end)
            self.assertLess(end, (week + 1) * 168)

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
        flow_rivers = [
            river
            for river in system["rivers"]
            if river.get("transport", {}).get("kind") == "distributed"
            and len(river["transport"]["curves"]) >= 2
        ]
        self.assertTrue(flow_rivers)
        for river in flow_rivers:
            curves = river["transport"]["curves"]
            self.assertEqual(curves[0]["reference_flow"], 0.0)
            self.assertEqual(curves[-1]["reference_flow"], river["capacity"])
            for curve in curves:
                self.assertAlmostEqual(sum(curve["weights"]), 1.0)
            max_delay = max(curve["edges"][-1] for curve in curves)
            self.assertLessEqual(river["history"]["times"][0], -max_delay)
        varying = [
            r["inflow"]["values"] for r in system["reservoirs"] if isinstance(r.get("inflow"), dict)
        ]
        self.assertTrue(varying)
        self.assertTrue(all(len(v) == 48 and len(set(v)) > 1 for v in varying))


if __name__ == "__main__":
    unittest.main()
