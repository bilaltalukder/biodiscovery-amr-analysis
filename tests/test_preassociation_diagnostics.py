import unittest

from scripts.summarize_preassociation_diagnostics import (
    SampleCall,
    calculate_pair_cluster_weight_diagnostic,
    calculate_record_level_prevalence,
)


class RecordLevelPrevalenceTests(unittest.TestCase):
    def test_uses_complete_positive_numerator_and_excludes_unevaluable(self):
        samples = [
            SampleCall("C1", "cluster-1", frozenset({"g"}), frozenset()),
            SampleCall("C2", "cluster-1", frozenset(), frozenset({"g"})),
            SampleCall("U1", None, frozenset(), frozenset()),
        ]
        rows = calculate_record_level_prevalence(samples, ["g"])
        by_stratum = {row["stratum"]: row for row in rows}

        self.assertEqual(by_stratum["clustered"]["complete_positive_biosamples"], 1)
        self.assertEqual(by_stratum["clustered"]["evaluable_biosamples"], 1)
        self.assertEqual(by_stratum["clustered"]["prevalence"], 1.0)
        self.assertEqual(by_stratum["unclustered"]["evaluable_biosamples"], 1)
        self.assertEqual(by_stratum["unclustered"]["no_reported_detection_biosamples"], 1)
        self.assertEqual(by_stratum["all"]["complete_positive_biosamples"], 1)
        self.assertEqual(by_stratum["all"]["evaluable_biosamples"], 2)
        self.assertEqual(by_stratum["all"]["prevalence"], 0.5)

    def test_rejects_overlapping_complete_and_unevaluable_call(self):
        samples = [
            SampleCall("C1", "cluster-1", frozenset({"g"}), frozenset({"g"}))
        ]
        with self.assertRaisesRegex(ValueError, "both COMPLETE and unevaluable"):
            calculate_record_level_prevalence(samples, ["g"])


class PairClusterWeightTests(unittest.TestCase):
    def test_counts_pair_evaluable_clusters_without_using_gene_cooccurrence(self):
        samples = [
            # One evaluable sample for the pair.
            SampleCall("A1", "one", frozenset({"a"}), frozenset({"b"})),
            SampleCall("A2", "one", frozenset(), frozenset()),
            # Two evaluable samples for the pair.
            SampleCall("B1", "two", frozenset(), frozenset({"a"})),
            SampleCall("B2", "two", frozenset({"b"}), frozenset()),
            SampleCall("B3", "two", frozenset(), frozenset()),
            # Three evaluable samples for the pair.
            SampleCall("C1", "three", frozenset(), frozenset({"b"})),
            SampleCall("C2", "three", frozenset({"a"}), frozenset()),
            SampleCall("C3", "three", frozenset(), frozenset()),
            SampleCall("C4", "three", frozenset(), frozenset()),
            # Unclustered records do not contribute to E2 clusters.
            SampleCall("U1", None, frozenset({"a", "b"}), frozenset()),
        ]
        rows, summary = calculate_pair_cluster_weight_diagnostic(
            samples, [("a", "b")], ["a", "b"]
        )

        self.assertEqual(rows[0]["clusters_1_evaluable_biosample"], 1)
        self.assertEqual(rows[0]["clusters_2_evaluable_biosamples"], 1)
        self.assertEqual(rows[0]["clusters_3plus_evaluable_biosamples"], 1)
        self.assertEqual(rows[0]["total_pair_evaluable_clusters"], 3)
        self.assertAlmostEqual(
            rows[0]["e2_weight_percent_from_clusters_1or2"], 200 / 3
        )
        self.assertEqual(summary["pair_cluster_cells_n1or2"], 2)
        self.assertEqual(summary["total_pair_cluster_cells"], 3)


if __name__ == "__main__":
    unittest.main()
