"""Tests for scoring thresholds, missing evidence, tiers, and ranking.

Written with unittest so they run under both `python -m unittest` and pytest.
"""

import math
import unittest

import pandas as pd

from missense_variant_toolkit.scoring import (
    DAMAGING,
    MISSING,
    NEUTRAL,
    SUPPORTING,
    assign_tier,
    funnel_summary,
    score_variants,
    vote_for_tool,
)


def row(**kwargs):
    base = {"variant_id": "V1", "gene": "GENE", "protein_change": "p.Ala1Val"}
    base.update(kwargs)
    return pd.Series(base)


class TestThresholds(unittest.TestCase):
    def test_sift_boundary(self):
        self.assertEqual(vote_for_tool("sift", row(sift_score=0.05)), DAMAGING)
        self.assertEqual(vote_for_tool("sift", row(sift_score=0.051)), SUPPORTING)

    def test_polyphen2_zones_and_class(self):
        self.assertEqual(vote_for_tool("polyphen2", row(polyphen2_score=0.85)), DAMAGING)
        self.assertEqual(vote_for_tool("polyphen2", row(polyphen2_score=0.5)), NEUTRAL)
        self.assertEqual(vote_for_tool("polyphen2", row(polyphen2_score=0.14)), SUPPORTING)
        self.assertEqual(
            vote_for_tool("polyphen2", row(polyphen2_class="probably_damaging")),
            DAMAGING,
        )
        self.assertEqual(
            vote_for_tool("polyphen2", row(polyphen2_class="possibly damaging")),
            NEUTRAL,
        )
        self.assertEqual(
            vote_for_tool("polyphen2", row(polyphen2_class="benign")), SUPPORTING
        )

    def test_cadd_zones(self):
        self.assertEqual(vote_for_tool("cadd", row(cadd_phred=20)), DAMAGING)
        self.assertEqual(vote_for_tool("cadd", row(cadd_phred=15)), NEUTRAL)
        self.assertEqual(vote_for_tool("cadd", row(cadd_phred=9.9)), SUPPORTING)

    def test_provean_mutpred2_boundaries(self):
        self.assertEqual(vote_for_tool("provean", row(provean_score=-2.5)), DAMAGING)
        self.assertEqual(vote_for_tool("provean", row(provean_score=-2.4)), SUPPORTING)
        self.assertEqual(vote_for_tool("mutpred2", row(mutpred2_score=0.5)), DAMAGING)
        self.assertEqual(vote_for_tool("mutpred2", row(mutpred2_score=0.49)), SUPPORTING)

    def test_alphamissense_classes(self):
        self.assertEqual(
            vote_for_tool("alphamissense", row(alphamissense_score=0.564)), DAMAGING
        )
        self.assertEqual(
            vote_for_tool("alphamissense", row(alphamissense_score=0.45)), NEUTRAL
        )
        self.assertEqual(
            vote_for_tool("alphamissense", row(alphamissense_score=0.34)), SUPPORTING
        )

    def test_conservation_and_consurf_fallback(self):
        self.assertEqual(
            vote_for_tool("conservation", row(conservation_score=0.8)), DAMAGING
        )
        self.assertEqual(
            vote_for_tool("conservation", row(conservation_score=0.5)), NEUTRAL
        )
        self.assertEqual(vote_for_tool("conservation", row(consurf_score=9)), DAMAGING)
        self.assertEqual(vote_for_tool("conservation", row(consurf_score=2)), SUPPORTING)

    def test_stability_sign_convention(self):
        self.assertEqual(vote_for_tool("stability", row(stability_ddg=1.0)), DAMAGING)
        self.assertEqual(vote_for_tool("stability", row(stability_ddg=0.2)), NEUTRAL)
        self.assertEqual(vote_for_tool("stability", row(stability_ddg=-1.5)), SUPPORTING)


class TestMissingEvidence(unittest.TestCase):
    def test_missing_is_not_benign(self):
        self.assertEqual(vote_for_tool("sift", row()), MISSING)
        self.assertEqual(vote_for_tool("sift", row(sift_score=float("nan"))), MISSING)

    def test_no_evidence_variant(self):
        df = pd.DataFrame(
            [{"variant_id": "V1", "gene": "G", "protein_change": "p.Ala1Val"}]
        )
        scored = score_variants(df)
        self.assertEqual(scored.loc[0, "tier"], "Insufficient evidence")
        self.assertEqual(scored.loc[0, "evidence_present"], 0)
        self.assertTrue(math.isnan(scored.loc[0, "consensus_score"]))

    def test_two_damaging_tools_still_insufficient(self):
        df = pd.DataFrame(
            [
                {
                    "variant_id": "V1",
                    "gene": "G",
                    "protein_change": "p.Ala1Val",
                    "sift_score": 0.0,
                    "cadd_phred": 35,
                }
            ]
        )
        scored = score_variants(df)
        self.assertEqual(scored.loc[0, "consensus_score"], 1.0)
        self.assertEqual(scored.loc[0, "tier"], "Insufficient evidence")

    def test_neutral_votes_are_not_decisive(self):
        df = pd.DataFrame(
            [
                {
                    "variant_id": "V1",
                    "gene": "G",
                    "protein_change": "p.Ala1Val",
                    "polyphen2_score": 0.5,
                    "cadd_phred": 15,
                    "alphamissense_score": 0.45,
                }
            ]
        )
        scored = score_variants(df)
        self.assertEqual(scored.loc[0, "evidence_present"], 3)
        self.assertEqual(scored.loc[0, "decisive_tools"], 0)
        self.assertEqual(scored.loc[0, "tier"], "Insufficient evidence")


class TestTiersAndRanking(unittest.TestCase):
    def test_assign_tier(self):
        self.assertEqual(assign_tier(1.0, 2), "Insufficient evidence")
        self.assertEqual(assign_tier(1.0, 3), "Moderate")  # needs 4 for High
        self.assertEqual(assign_tier(0.75, 4), "High")
        self.assertEqual(assign_tier(0.5, 5), "Moderate")
        self.assertEqual(assign_tier(0.49, 5), "Low")

    def test_half_weight_for_conservation_and_stability(self):
        df = pd.DataFrame(
            [
                {
                    "variant_id": "V1",
                    "gene": "G",
                    "protein_change": "p.Ala1Val",
                    "sift_score": 0.01,          # damaging, weight 1
                    "cadd_phred": 30,            # damaging, weight 1
                    "provean_score": -4,         # damaging, weight 1
                    "conservation_score": 0.1,   # supporting, weight 0.5
                    "stability_ddg": -2.0,       # supporting, weight 0.5
                }
            ]
        )
        scored = score_variants(df)
        self.assertAlmostEqual(scored.loc[0, "consensus_score"], 3 / 4)
        self.assertEqual(scored.loc[0, "tier"], "High")

    def test_ranking_order(self):
        df = pd.DataFrame(
            [
                {"variant_id": "LOW", "gene": "G", "protein_change": "p.A1V",
                 "sift_score": 0.9, "cadd_phred": 1, "provean_score": 0,
                 "mutpred2_score": 0.1},
                {"variant_id": "HIGH", "gene": "G", "protein_change": "p.A2V",
                 "sift_score": 0.0, "cadd_phred": 30, "provean_score": -5,
                 "mutpred2_score": 0.9},
                {"variant_id": "NONE", "gene": "G", "protein_change": "p.A3V"},
                {"variant_id": "MOD", "gene": "G", "protein_change": "p.A4V",
                 "sift_score": 0.0, "cadd_phred": 30, "provean_score": 0,
                 "mutpred2_score": 0.1},
            ]
        )
        scored = score_variants(df)
        self.assertEqual(
            list(scored["variant_id"]), ["HIGH", "MOD", "LOW", "NONE"]
        )
        self.assertEqual(list(scored["rank"]), [1, 2, 3, 4])

    def test_funnel_counts(self):
        df = pd.DataFrame(
            [
                {"variant_id": "A", "gene": "G", "protein_change": "p.A1V",
                 "sift_score": 0.0, "cadd_phred": 30, "provean_score": -5,
                 "mutpred2_score": 0.9},
                {"variant_id": "B", "gene": "G", "protein_change": "p.A2V"},
            ]
        )
        funnel = funnel_summary(score_variants(df))
        self.assertEqual(list(funnel["variants_retained"]), [2, 1, 1, 1, 1])
        self.assertEqual(funnel.loc[1, "excluded_at_this_stage"], 1)


class TestValidation(unittest.TestCase):
    def test_missing_required_column(self):
        with self.assertRaises(ValueError):
            score_variants(pd.DataFrame([{"variant_id": "V1"}]))

    def test_duplicate_variant_id(self):
        df = pd.DataFrame(
            [
                {"variant_id": "V1", "gene": "G", "protein_change": "p.A1V"},
                {"variant_id": "V1", "gene": "G", "protein_change": "p.A2V"},
            ]
        )
        with self.assertRaises(ValueError):
            score_variants(df)

    def test_empty_input(self):
        df = pd.DataFrame(columns=["variant_id", "gene", "protein_change"])
        with self.assertRaises(ValueError):
            score_variants(df)


if __name__ == "__main__":
    unittest.main()
