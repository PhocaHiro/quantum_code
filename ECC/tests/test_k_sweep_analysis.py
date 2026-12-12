"""Statistical and cost checks for selecting k after an exploratory sweep."""
import math
import unittest

from analysis.analyze_semantic_k_sweep import interval, trajectory_cost, upper
from semantic_ecadd import failure_upper
from sweep_semantic_k import challenge_seed


class SweepAnalysisTest(unittest.TestCase):
    def test_exact_binomial_limits_and_extreme_confidence(self):
        self.assertAlmostEqual(upper(1, 2, .05), math.sqrt(.95))
        for failures, shots in ((0, 102400), (1, 102400), (200, 8192), (8191, 8192)):
            for delta in (.05, 2.0**-128):
                self.assertAlmostEqual(upper(failures, shots, delta),
                                       failure_upper(failures, shots, delta), places=11)
        self.assertEqual(upper(8, 8), 1)

    def test_family_adjustment_requires_more_evidence(self):
        self.assertLess(upper(12, 32768, .05), upper(12, 32768, .05/9))
        self.assertGreater(upper(0, 8192, .05/9), 0)
        lo, hi = interval(3, 100)
        self.assertLess(lo, .03)
        self.assertGreater(hi, .03)

    def test_invalid_samples_do_not_produce_certificates(self):
        for args in ((0, 0), (-1, 10), (11, 10), (0, 10, 0), (0, 10, 1)):
            with self.assertRaises(ValueError):
                upper(*args)

    def test_small_gate_savings_can_lose_to_retries(self):
        baseline, smaller = 39677025, 39677025-8276
        self.assertLess(trajectory_cost(smaller, 0, 32), trajectory_cost(baseline, 0, 32))
        self.assertGreater(trajectory_cost(smaller, .0001, 32), trajectory_cost(baseline, 0, 32))
        self.assertEqual(trajectory_cost(123, 0, 16), 16*123)

    def test_holdout_inputs_are_separate_for_the_same_circuit(self):
        sha = "12"*32
        first = challenge_seed(sha, "pilot", 20, 1)
        second = challenge_seed(sha, "confirm", 20, 1)
        self.assertNotEqual(first, second)
        self.assertEqual(first, challenge_seed(sha, "pilot", 20, 1))


if __name__ == "__main__":
    unittest.main()
