import math
import unittest

import numpy as np

from scripts.run_primary_association_analysis import (
    _bootstrap_cells,
    _classify_vectorized,
    _sample_arrays,
    _summarize_bootstrap_vector,
    baseline_sample_size,
    construct_pair_cluster_cells,
    delta_log_odds_ratio,
    e2_cells_estimable,
    log_odds_ratio,
    nearest_rank_interval,
    round_half_up,
    select_from_shared_order,
    spearman_rank_correlation,
)
from scripts.summarize_preassociation_diagnostics import SampleCall


class LogOddsRatioTests(unittest.TestCase):
    def test_finite_log_or(self):
        self.assertAlmostEqual(log_odds_ratio([10, 5, 2, 8]), math.log(8.0))

    def test_zero_cells_produce_signed_infinity_or_undefined(self):
        self.assertEqual(log_odds_ratio([0, 2, 3, 4]), -math.inf)
        self.assertEqual(log_odds_ratio([2, 0, 0, 4]), math.inf)
        self.assertTrue(math.isnan(log_odds_ratio([0, 0, 3, 4])))

    def test_delta_of_equal_infinities_is_undefined(self):
        self.assertTrue(math.isnan(delta_log_odds_ratio(math.inf, math.inf)))
        self.assertEqual(delta_log_odds_ratio(-math.inf, math.inf), math.inf)

    def test_vectorized_log_or_status_keeps_infinity_and_undefined(self):
        values, status = _classify_vectorized(
            np.asarray([[0, 2, 3, 4], [2, 0, 0, 4], [0, 0, 2, 3]], dtype=float)
        )
        self.assertEqual(values[0], -math.inf)
        self.assertEqual(values[1], math.inf)
        self.assertTrue(math.isnan(values[2]))
        np.testing.assert_array_equal(status, [1, 1, 2])


class IntervalAndEstimabilityTests(unittest.TestCase):
    def test_undefined_replicate_makes_interval_unavailable(self):
        lo, hi, status = nearest_rank_interval([1.0, math.inf, 2.0, math.nan])
        self.assertTrue(math.isnan(lo) and math.isnan(hi))
        self.assertEqual(status, "unavailable_undefined_replicate")

    def test_combined_nonfinite_rate_flags_pair_instability(self):
        values = np.zeros(2_000, dtype=float)
        values[:21] = np.nan
        summary = _summarize_bootstrap_vector(values)
        self.assertEqual(summary["undefined_replicates"], 21)
        self.assertEqual(summary["infinite_replicates"], 0)
        self.assertTrue(summary["interval_unstable"])
        self.assertFalse(summary["infinite_rate_unstable"])
        self.assertEqual(summary["interval_status"], "unavailable_undefined_replicate")

    def test_infinities_are_ordered_and_retained(self):
        values = [-math.inf] + [float(x) for x in range(1, 1999)] + [math.inf]
        lo, hi, status = nearest_rank_interval(values)
        self.assertEqual(status, "available")
        self.assertEqual(lo, 49.0)
        self.assertEqual(hi, 1949.0)

    def test_e2_threshold_checks_all_four_cells(self):
        self.assertTrue(e2_cells_estimable([5, 5, 5.1, 7]))
        self.assertFalse(e2_cells_estimable([5, 4.999, 9, 9]))
        self.assertFalse(e2_cells_estimable([5, 5, 5]))

    def test_round_half_up_and_pair_size_rules(self):
        self.assertEqual(round_half_up(2.5), 3)
        self.assertEqual(round_half_up(2.49), 2)
        self.assertEqual(baseline_sample_size(2.5, 10), (3, "valid", False))
        self.assertEqual(baseline_sample_size(50, 10), (9, "valid", True))
        self.assertEqual(baseline_sample_size(2, 2), (None, "invalid_pair_n_below_3", False))


class CellWeightTests(unittest.TestCase):
    def test_2x2_cells_and_cluster_weights_sum_to_one(self):
        samples = [
            SampleCall("a1", "A", frozenset({"a", "b"}), frozenset()),
            SampleCall("a2", "A", frozenset({"a"}), frozenset()),
            SampleCall("a3", "A", frozenset({"b"}), frozenset()),
            SampleCall("b1", "B", frozenset(), frozenset()),
            SampleCall("u1", None, frozenset({"a", "b"}), frozenset()),
        ]
        positive, unevaluable, cluster_names, cluster_index, _ = _sample_arrays(samples, ["a", "b"])
        cells, weighted, pair_indices = construct_pair_cluster_cells(
            positive, unevaluable, cluster_index, np.asarray([0]), np.asarray([1]), len(cluster_names)
        )
        np.testing.assert_array_equal(cells[:, 0, :], [[1, 1, 1, 0], [0, 0, 0, 1]])
        np.testing.assert_allclose(weighted.sum(axis=2), [[1.0], [1.0]])
        self.assertEqual(len(pair_indices[0]), 4)  # unclustered excluded from E2

    def test_shared_baseline_order_selection(self):
        order = np.asarray([3, 1, 4, 0, 2])
        pair_evaluable = np.asarray([0, 2, 3])
        selected = select_from_shared_order(order, pair_evaluable, 2)
        np.testing.assert_array_equal(selected, [3, 0])


class BootstrapTests(unittest.TestCase):
    def test_bootstrap_is_reproducible_and_shared_across_identical_pairs(self):
        record = np.zeros((3, 2, 4), dtype=np.int32)
        weighted = np.zeros((3, 2, 4), dtype=np.float32)
        record[:, 0, :] = [[5, 1, 2, 4], [2, 3, 1, 4], [1, 2, 3, 4]]
        record[:, 1, :] = record[:, 0, :]
        weighted[:, 0, :] = [[0.4, 0.1, 0.2, 0.3], [0.2, 0.3, 0.1, 0.4], [0.1, 0.2, 0.3, 0.4]]
        weighted[:, 1, :] = weighted[:, 0, :]
        first = _bootstrap_cells(record, weighted, seed=19, replicates=40, pair_chunk_size=1)
        second = _bootstrap_cells(record, weighted, seed=19, replicates=40, pair_chunk_size=2)
        for left, right in zip(first, second):
            np.testing.assert_equal(left, right)
        np.testing.assert_equal(first[0][:, 0], first[0][:, 1])
        np.testing.assert_equal(first[1][:, 0], first[1][:, 1])
        np.testing.assert_equal(first[2][:, 0], first[2][:, 1])

    def test_shared_resampling_can_create_infinite_and_undefined_results(self):
        record = np.asarray([[[1, 0, 0, 1]], [[0, 1, 1, 0]]], dtype=np.int32)
        weighted = np.asarray([[[0.5, 0, 0, 0.5]], [[0, 0.5, 0.5, 0]]], dtype=np.float32)
        e1, e2, delta = _bootstrap_cells(record, weighted, seed=3, replicates=50)
        self.assertTrue(np.isinf(e1).any() or np.isnan(e1).any())
        self.assertTrue(np.isinf(e2).any() or np.isnan(e2).any())
        self.assertTrue(np.isnan(delta).any())


class RankCorrelationTests(unittest.TestCase):
    def test_spearman_is_rank_based_with_ties(self):
        self.assertAlmostEqual(spearman_rank_correlation([1, 2, 2, 4], [2, 4, 4, 8]), 1.0)


if __name__ == "__main__":
    unittest.main()
