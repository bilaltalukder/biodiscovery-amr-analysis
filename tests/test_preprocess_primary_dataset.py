import unittest

from scripts.preprocess_primary_dataset import (
    SampleCalls,
    build_gene_eligibility,
    eligible_gene_pairs,
    parse_core_gene_calls,
)


class ParseCoreGeneCallsTests(unittest.TestCase):
    def test_complete_is_presence_and_excluded_methods_are_unevaluable(self):
        complete, excluded, counts = parse_core_gene_calls(
            '["blaA=COMPLETE", "blaB=PARTIAL", "blaC=HMM", "gyrA_S83I=POINT"]'
        )
        self.assertEqual(complete, {"blaA"})
        self.assertEqual(excluded, {"blaB", "blaC", "gyrA_S83I"})
        self.assertEqual(counts["COMPLETE"], 1)
        self.assertEqual(counts["PARTIAL"], 1)
        self.assertEqual(counts["HMM"], 1)
        self.assertEqual(counts["POINT"], 1)

    def test_complete_call_takes_precedence_for_same_identifier(self):
        complete, excluded, _ = parse_core_gene_calls(
            '["blaA=COMPLETE", "blaA=PARTIAL"]'
        )
        self.assertIn("blaA", complete)
        self.assertIn("blaA", excluded)

    def test_rejects_malformed_json_and_unknown_method(self):
        with self.assertRaisesRegex(ValueError, "invalid JSON"):
            parse_core_gene_calls("not-json")
        with self.assertRaisesRegex(ValueError, "unexpected detection method"):
            parse_core_gene_calls('["gene=UNKNOWN"]')


class EligibilityTests(unittest.TestCase):
    def test_equal_cluster_weighting_and_evaluability_threshold(self):
        samples = []
        # Cluster A has one positive among two evaluable calls. Cluster B has
        # one positive among one evaluable call. Equal-cluster prevalence is
        # (0.5 + 1.0) / 2 = 0.75, not the sample-weighted 2/3.
        samples.extend(
            [
                SampleCalls("A1", "A", {"g"}, set()),
                SampleCalls("A2", "A", set(), set()),
                SampleCalls("B1", "B", {"g"}, {"g"}),  # COMPLETE wins
            ]
        )
        # Add unevaluable-only target calls in 28 distinct clusters so the
        # gene reaches 30 evaluable clusters only when these have calls that
        # are not marked unevaluable; they should not contribute here.
        for i in range(28):
            samples.append(SampleCalls(f"U{i}", f"U{i}", set(), {"g"}))

        result = build_gene_eligibility(
            samples,
            ["g"],
            min_evaluable_clusters=2,
            min_prevalence=0.70,
            max_prevalence=0.80,
        )[0]
        self.assertEqual(result["evaluable_cluster_count"], 2)
        self.assertAlmostEqual(result["cluster_weighted_prevalence"], 0.75)
        self.assertTrue(result["eligible"])
        self.assertEqual(result["unevaluable_biosamples_clustered"], 28)

    def test_unclustered_samples_do_not_contribute_to_eligibility(self):
        samples = [SampleCalls("U", None, {"g"}, set())]
        result = build_gene_eligibility(samples, ["g"], min_evaluable_clusters=1)[0]
        self.assertEqual(result["evaluable_cluster_count"], 0)
        self.assertFalse(result["eligible"])

    def test_pair_set_is_all_unordered_pairs(self):
        self.assertEqual(
            eligible_gene_pairs(["b", "a", "c"]),
            [("a", "b"), ("a", "c"), ("b", "c")],
        )


if __name__ == "__main__":
    unittest.main()
