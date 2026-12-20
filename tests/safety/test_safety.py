"""Verify the SL safety gate without making external source requests."""

import unittest
from unittest.mock import call, patch

from tools.safety.screen import screen_riptac_safety, screen_sl_safety


class SLSafetyTests(unittest.TestCase):
    """Exercise exclusion, evidence retention, and per-run caching."""

    @patch("tools.safety.screen.assess_target_safety")
    def test_only_red_flags_exclude_and_both_targets_are_assessed(self, assess):
        flag = {"reason": "Lethal phenotype", "evidence_ids": ["burden-1"]}
        results = {
            "A": {"status": "error", "red_flags": [flag],
                  "evidence_status": "insufficient"},
            "B": {"status": "ok", "red_flags": [], "a3_items": {
                "lof": {"status": "ok", "points": 1},
            }, "safety_status": "Concern identified",
                "evidence_status": "insufficient"},
            "C": {"status": "error", "red_flags": [],
                  "safety_status": "Insufficient evidence",
                  "evidence_status": "insufficient"},
            "D": {"status": "ok", "red_flags": [flag],
                  "evidence_status": "sufficient", "safety_score": 3.0},
            "E": {"status": "ok", "red_flags": [],
                  "safety_status": "No concern identified",
                  "evidence_status": "sufficient", "safety_score": 10.0},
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
            "safety_score": None, "evidence_status": "insufficient",
            "red_flags": [], "exclusion_reason": None,
        })
        self.assertEqual(excluded[2]["safety"], {
            "target_a": results["A"], "target_b": results["D"],
            "safety_score": None,
            "evidence_status": "insufficient",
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
        self.assertEqual(safety["target_a"]["safety_score"], 3.33)
        self.assertEqual(safety["target_a"]["baseline_component_count"], 1)
        self.assertIsNone(safety["target_b"]["safety_score"])
        self.assertIsNone(safety["safety_score"])
        self.assertEqual(safety["target_a"]["evidence_status"], "insufficient")
        self.assertEqual(safety["target_b"]["evidence_status"], "insufficient")
        self.assertEqual(safety["evidence_status"], "insufficient")
        self.assertIsNone(safety["exclusion_reason"])

    @patch("tools.adapters.safety.run")
    def test_pair_uses_lower_normalized_target_score(self, run):
        run.side_effect = [
            {
                "status": "ok",
                "a3_items": {
                    **{name: {"status": "ok", "points": 3}
                       for name in ("lof", "expression", "knockout")},
                    "phewas": {"status": "ok", "points": None,
                               "evidence_state": state, "penalty": penalty},
                },
            }
            for state, penalty in [("reassuring", 0), ("harmful", 5)]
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
        self.assertEqual(safety["target_b"]["safety_score"], 5.0)
        self.assertEqual(safety["safety_score"], 5.0)
        self.assertEqual(safety["evidence_status"], "sufficient")
        self.assertEqual(safety["target_b"]["evidence_status"], "sufficient")
        self.assertEqual(
            safety["target_b"]["safety_status"], "Concern identified"
        )
        self.assertIsNone(safety["target_b"]["a3_items"]["phewas"]["points"])

    @patch("tools.safety.screen.assess_target_safety")
    def test_empty_input_skips_assessment(self, assess):
        self.assertEqual(
            screen_sl_safety([]), {"eligible_pairs": [], "excluded_pairs": []}
        )
        assess.assert_not_called()


class RiptacSafetyTests(unittest.TestCase):
    """Verify that the gate follows the anchor of each orientation."""

    @patch("tools.safety.screen.assess_target_safety")
    def test_reverse_orientation_is_decided_by_its_own_anchor(self, assess):
        flag = {"reason": "Lethal phenotype", "evidence_ids": ["burden-1"]}
        results = {
            "A": {"safety_status": "Concern identified", "safety_score": 2.0,
                  "evidence_status": "sufficient",
                  "red_flags": [flag]},
            "B": {"safety_status": "Concern identified", "safety_score": 7.0,
                  "evidence_status": "sufficient",
                  "red_flags": []},
            "C": {"safety_status": "Insufficient evidence",
                  "evidence_status": "insufficient",
                  "safety_score": None, "red_flags": []},
        }
        targets = {
            accession: {"uniprot_id": accession} for accession in "ABCD"
        }
        orientations = [
            {
                "pair_id": ":".join(sorted((anchor, effector))),
                "orientation_id": f"LUAD:{anchor}>{effector}",
                "anchor_id": anchor,
                "anchor": targets[anchor],
                "effector": targets[effector],
                "anchor_safety_status": "not_run",
            }
            for anchor, effector in [("A", "B"), ("B", "A"), ("A", "D"),
                                     ("C", "D"), ("B", "D")]
        ]
        assess.side_effect = lambda target, disease: results[
            target["uniprot_id"]
        ]
        disease = {"id": "EFO_0000571"}

        screened = screen_riptac_safety(orientations, disease=disease)

        self.assertEqual(assess.call_args_list, [
            call(targets[accession], disease=disease) for accession in "ABC"
        ])
        eligible = screened["eligible_orientations"]
        excluded = screened["excluded_orientations"]
        self.assertEqual([row["orientation_id"] for row in eligible], [
            "LUAD:B>A", "LUAD:C>D", "LUAD:B>D",
        ])
        self.assertEqual([row["orientation_id"] for row in excluded], [
            "LUAD:A>B", "LUAD:A>D",
        ])
        self.assertEqual(eligible[0]["pair_id"], excluded[0]["pair_id"])
        self.assertEqual(eligible[0]["safety"], {
            "anchor": results["B"], "safety_score": 7.0,
            "evidence_status": "sufficient",
            "exclusion_reason": None,
        })
        self.assertEqual(excluded[0]["safety"], {
            "anchor": results["A"], "safety_score": 2.0,
            "evidence_status": "sufficient",
            "exclusion_reason": "anchor_red_flag",
        })
        self.assertIsNone(eligible[1]["safety"]["safety_score"])
        self.assertEqual(eligible[1]["safety"]["evidence_status"], "insufficient")
        self.assertEqual(
            eligible[1]["anchor_safety_status"], "Insufficient evidence"
        )
        self.assertTrue(all(
            row["anchor_safety_status"] == "not_run" for row in orientations
        ))

    @patch("tools.safety.screen.assess_target_safety")
    def test_empty_shortlist_skips_assessment(self, assess):
        self.assertEqual(screen_riptac_safety([]), {
            "eligible_orientations": [], "excluded_orientations": [],
        })
        assess.assert_not_called()
