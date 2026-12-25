"""Check score normalization and ranking with incomplete evidence."""

import unittest

from tools.ranking.scoring import (
    assessment_sort_key,
    score_assessment,
    target_compound_score,
)


class PairScoreTest(unittest.TestCase):
    """Exercise boundary scores, weight coverage and evidence flags."""

    def test_weighted_score_and_provisional_order(self):
        """A fully assessed score sorts ahead of a higher provisional score.

        Returns
        -------
        None
            For example, a fully assessed score of 5 precedes a
            provisional score of 9.
        """
        orientation = {
            "anchor": {
                "is_specific": True,
                "tumor_median_tpm": 10,
                "tumor_coverage": 0.5,
                "healthy_fold_change": 4,
                "systemic_fold_change": 2,
            },
            "effector": {"median_gene_effect": -0.5},
            "biological_tier": 2,
            "safety": {"safety_score": 5, "evidence_status": "sufficient"},
        }
        complete = score_assessment(orientation, "RIPTAC-like", 5, False)
        self.assertEqual(complete["score"], 5)
        self.assertEqual(complete["assessed_weight"], 100)
        self.assertFalse(complete["provisional"])

        orientation["anchor"]["tumor_median_tpm"] = None
        provisional = score_assessment(orientation, "RIPTAC-like", 10, False)
        self.assertEqual(provisional["assessed_weight"], 80)
        self.assertGreater(provisional["score"], complete["score"])
        self.assertEqual(provisional["incomplete_components"], ["specificity"])
        self.assertLess(assessment_sort_key(complete),
                        assessment_sort_key(provisional))

    def test_missing_activity_preserves_catalog_score(self):
        """Keep the catalog score while marking unavailable PROTAC activity.

        Returns
        -------
        None
            For example, a structural match with missing activity yields
            5 points and an incomplete flag.
        """
        lookup = {
            "status": "matched",
            "matches": {"TPD-1": [{"source_file": "PROTAC_main_table.txt"}]},
        }
        compounds = {"TPD-1": {"SMILES": "CC"}}
        sources = {"PROTAC_activity.txt": {"status": "missing"}}
        self.assertEqual(target_compound_score(lookup, compounds, sources),
                         (5, True))
        sources["PROTAC_activity.txt"]["status"] = "ok"
        self.assertEqual(target_compound_score(lookup, compounds, sources),
                         (5, False))

    def test_measured_zero_is_scored(self):
        """Distinguish zero measured suitability from an unknown lookup.

        Returns
        -------
        None
            For example, a completed search without matches yields
            0 points and a complete flag.
        """
        self.assertEqual(
            target_compound_score(
                {"status": "no_match", "matches": {}}, {}, {}
            ),
            (0, False),
        )
        self.assertEqual(
            target_compound_score(
                {"status": "unknown", "matches": {}}, {}, {}
            ),
            (None, True),
        )
