"""Verify the SL safety gate without making external source requests."""

import unittest
from unittest.mock import call, patch

from tools.safety.screen import screen_sl_safety


class SLSafetyTests(unittest.TestCase):
    """Exercise exclusion, evidence retention, and per-run caching."""

    @patch("tools.safety.screen.assess_target_safety")
    def test_only_red_flags_exclude_and_both_targets_are_assessed(self, assess):
        flag = {"reason": "Lethal phenotype", "evidence_ids": ["burden-1"]}
        results = {
            "A": {"status": "error", "red_flags": [flag]},
            "B": {"status": "ok", "red_flags": [], "a3_items": {
                "lof": {"status": "ok", "points": 1},
            }, "safety_status": "Concern identified"},
            "C": {"status": "error", "red_flags": [],
                  "safety_status": "Insufficient evidence"},
            "D": {"status": "ok", "red_flags": [flag]},
            "E": {"status": "ok", "red_flags": [],
                  "safety_status": "No concern identified"},
        }
        targets = {
            accession: {"uniprot_id": accession} for accession in results
        }
        pairs = [
            {
                "pair_id": f"{first}:{second}",
                "target_a": targets[first],
                "target_b": targets[second],
                "cancer_context": {"tier": 1},
            }
            for first, second in [
                ("B", "C"), ("A", "C"), ("B", "D"), ("A", "D"),
                ("B", "E"), ("A", "B"),
            ]
        ]
        disease = {"id": "MONDO_0005105"}
        assess.side_effect = lambda target, disease: results[
            target["uniprot_id"]
        ]

        screened = screen_sl_safety(pairs, disease=disease)

        self.assertEqual(assess.call_args_list, [
            call(targets[accession], disease=disease)
            for accession in ("B", "C", "A", "D", "E")
        ])
        eligible = screened["eligible_pairs"]
        excluded = screened["excluded_pairs"]
        self.assertEqual([pair["pair_id"] for pair in eligible], ["B:C", "B:E"])
        self.assertEqual([pair["pair_id"] for pair in excluded], [
            "A:C", "B:D", "A:D", "A:B",
        ])
        self.assertEqual(eligible[0]["safety"], {
            "target_a": results["B"], "target_b": results["C"],
            "safety_score": None, "red_flags": [], "exclusion_reason": None,
        })
        self.assertEqual(excluded[2]["safety"], {
            "target_a": results["A"], "target_b": results["D"],
            "safety_score": None,
            "red_flags": [
                {**flag, "target": "target_a", "target_id": "A"},
                {**flag, "target": "target_b", "target_id": "D"},
            ],
            "exclusion_reason": "target_red_flag",
        })
        self.assertEqual(excluded[0]["cancer_context"], {"tier": 1})
        self.assertTrue(all("safety" not in pair for pair in pairs))

    @patch("tools.adapters.safety.run")
    def test_adapter_concern_and_error_without_flags_keep_pair(self, run):
        run.side_effect = [
            {
                "status": "ok", "red_flags": [],
                "a3_items": {"lof": {"status": "ok", "points": 1}},
            },
            {"status": "error", "caveats": ["Source unavailable"]},
        ]
        pair = {
            "pair_id": "P12345:Q67890",
            "target_a": {"uniprot_id": "P12345", "gene_symbol": "GENE1"},
            "target_b": {"uniprot_id": "Q67890", "gene_symbol": "GENE2"},
        }

        screened = screen_sl_safety([pair])

        self.assertEqual(run.call_count, 2)
        self.assertEqual(screened["excluded_pairs"], [])
        eligible, = screened["eligible_pairs"]
        safety = eligible["safety"]
        self.assertEqual(
            safety["target_a"]["safety_status"], "Concern identified"
        )
        self.assertEqual(
            safety["target_b"]["safety_status"], "Insufficient evidence"
        )
        self.assertEqual(safety["target_b"]["caveats"], ["Source unavailable"])
        self.assertIsNone(safety["target_a"]["safety_score"])
        self.assertIsNone(safety["target_b"]["safety_score"])
        self.assertIsNone(safety["safety_score"])
        self.assertIsNone(safety["exclusion_reason"])

    @patch("tools.adapters.safety.run")
    def test_pair_uses_lower_normalized_target_score(self, run):
        run.side_effect = [
            {
                "status": "ok",
                "a3_items": {
                    name: {"status": "ok", "points": value}
                    for name, value in zip(
                        ("phewas", "lof", "expression", "knockout"), points
                    )
                },
            }
            for points in [(8, 3, 3, 3), (0, 3, 3, 3)]
        ]
        pair = {
            "pair_id": "P12345:Q67890",
            "target_a": {"uniprot_id": "P12345", "gene_symbol": "GENE1"},
            "target_b": {"uniprot_id": "Q67890", "gene_symbol": "GENE2"},
        }

        screened = screen_sl_safety([pair])

        self.assertEqual(screened["excluded_pairs"], [])
        eligible, = screened["eligible_pairs"]
        safety = eligible["safety"]
        self.assertEqual(safety["target_a"]["safety_score"], 10.0)
        self.assertEqual(safety["target_b"]["safety_score"], 5.29)
        self.assertEqual(safety["safety_score"], 5.29)
        self.assertEqual(safety["target_b"]["a3_items"]["phewas"]["points"], 0)

    @patch("tools.safety.screen.assess_target_safety")
    def test_empty_input_skips_assessment(self, assess):
        self.assertEqual(
            screen_sl_safety([]), {"eligible_pairs": [], "excluded_pairs": []}
        )
        assess.assert_not_called()
