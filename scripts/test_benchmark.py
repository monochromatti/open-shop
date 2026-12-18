"""Outcome classification of scripts/benchmark.py; run with python3 -m unittest."""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from benchmark import classify, first_verified, parse_bounded  # noqa: E402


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


if __name__ == "__main__":
    unittest.main()
