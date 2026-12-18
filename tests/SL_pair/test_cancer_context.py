"""Verify the SL ranking handoff and Open Targets fallback."""

import unittest
from unittest.mock import Mock, patch

import pandas as pd
import requests

from tools.SL_pair.cancer_context import rank_sl_pairs
from tools.SL_pair.seed import load_disease_associations
from tools.SL_pair.synergy import merge_synergy
from tests.SL_pair.test_synlethdb import CANCER, DISEASE_ID, EDGE, MODEL
from tools.SL_pair.synlethdb import search_synlethdb


class CancerContextTests(unittest.TestCase):
    @patch("tools.specificity.xena.load_specificity")
    def test_both_specific_targets_boost_only_within_tier(self, load):
        load.return_value = pd.DataFrame({
            "ensembl_id": ["ENSG1", "ENSG2", "ENSG3"],
            "is_specific": pd.array([True, True, False], dtype="boolean"),
        })
        base_evidence = {
            "gene_a": "SEED",
            "references": [
                {"seed_gene": "SEED", "seed_disease_id": DISEASE_ID},
            ],
        }
        pairs = [
            {
                "pair_id": pair_id,
                "target_a": {"gene_symbol": "SEED", "ensembl_id": "ENSG1"},
                "target_b": {"gene_symbol": gene, "ensembl_id": ensembl_id},
                "evidence": [{**base_evidence, "gene_b": gene, **context}],
            }
            for pair_id, gene, ensembl_id, context in [
                ("specific", "SPECIFIC", "ENSG2.1", {}),
                ("failed", "FAILED", "ENSG3", {}),
                ("unknown", "UNKNOWN", "ENSG4", {}),
                ("experimental", "FAILED", "ENSG3", {
                    "depmap_id": MODEL["depmap_id"],
                    "evidence_type": "direct double perturbation",
                }),
            ]
        ]
        lookup = Mock(return_value={
            "ENSG2.1": 0.2, "ENSG3": 0.7, "ENSG4": 0.8,
        })
        ranked = rank_sl_pairs(
            CANCER, [MODEL], pairs, association_lookup=lookup,
            data_dir="processed",
        )
        load.assert_called_once_with("MEL", "processed")
        self.assertEqual([pair["pair_id"] for pair in ranked], [
            "experimental", "specific", "unknown", "failed",
        ])
        self.assertEqual([
            pair["expression_specificity"]["both_targets_specific"]
            for pair in ranked
        ], [False, True, None, False])
        self.assertEqual(
            ranked[2]["expression_specificity"]["target_b"]
            ["specificity_reason"], "no_processed_evidence",
        )
        self.assertTrue(
            all("expression_specificity" not in pair for pair in pairs)
        )
        without_expression = rank_sl_pairs(
            CANCER, [MODEL], pairs, association_lookup=lookup,
        )
        self.assertEqual([pair["pair_id"] for pair in without_expression], [
            "experimental", "unknown", "failed", "specific",
        ])
        self.assertTrue(all(
            "expression_specificity" not in pair for pair in without_expression
        ))

    @patch("tools.SL_pair.synlethdb._get_json")
    def test_ranks_merged_pairs_and_caches_fallback(self, get):
        get.return_value = [
            {**EDGE, "y_name": "ASSAY", "rel_source": "CRISPR/CRISPRi;Text Mining"},
            {**EDGE, "y_name": "PRED", "relation": "Computed_SL",
             "cell_lines": MODEL["depmap_id"], "rel_source": "PTGNN;DDGCN"},
            {**EDGE, "y_name": "KNOWN", "cell_lines": "A549", "cancers": "MEL"},
            {**EDGE, "y_name": "MISSING", "cell_lines": ""},
        ]
        models = [MODEL]
        rows = search_synlethdb(
            CANCER, models, seed_lookup=lambda _: [("BRAF", DISEASE_ID)],
        )["records"]
        targets = {
            name: {"found": True, "gene_symbol": name, "uniprot_id": name}
            for name in ("BRAF", "ASSAY", "PRED", "KNOWN", "MISSING")
        }
        targets["KNOWN"]["ensembl_id"] = "ENSG123"
        pairs, unresolved = merge_synergy("MEL", rows, targets)
        self.assertFalse(unresolved)
        lookup = Mock(return_value={"ENSG123": 0.2})
        ranked = rank_sl_pairs(CANCER, models, pairs, association_lookup=lookup)
        lookup.assert_called_once_with(DISEASE_ID)
        self.assertEqual([pair["pair_id"] for pair in ranked], [
            "ASSAY:BRAF", "BRAF:PRED", "BRAF:KNOWN", "BRAF:MISSING",
        ])
        self.assertEqual(ranked[0]["evidence"][0]["evidence_sources"], [
            "CRISPR/CRISPRi", "Text Mining",
        ])
        self.assertEqual(ranked[0]["evidence"][0]["references"], rows[0]["references"])
        self.assertEqual(ranked[1]["cancer_context"]["matched_evidence"][0]["depmap_ids"],
                         [MODEL["depmap_id"]])
        self.assertEqual(ranked[2]["cancer_context"]["best_partner_association_score"], 0.2)
        self.assertEqual(ranked[2]["cancer_context"]["cell_line_status"], "unmatched")
        self.assertEqual(ranked[3]["cancer_context"]["cell_line_status"], "unavailable")
        self.assertEqual(ranked[3]["cancer_context"]["partner_associations"][0]["status"],
                         "no_known_association")
        self.assertTrue(all("cancer_context" not in pair for pair in pairs))

    def test_failed_lookup_keeps_both_seed_orientations_and_pair(self):
        pair = {
            "pair_id": "A:B", "target_a": {"gene_symbol": "A"},
            "target_b": {"gene_symbol": "B"},
            "evidence": [{
                "gene_a": "A", "gene_b": "B",
                "references": [
                    {"seed_gene": seed, "seed_disease_id": DISEASE_ID}
                    for seed in ("A", "B")
                ],
            }],
        }
        lookup = Mock(side_effect=requests.Timeout("timeout"))
        ranked, = rank_sl_pairs(CANCER, [], [pair], association_lookup=lookup)
        lookup.assert_called_once_with(DISEASE_ID)
        context = ranked["cancer_context"]
        self.assertEqual(context["tier"], 5)
        self.assertEqual(
            [(row["partner_gene"], row["status"], row["score"])
             for row in context["partner_associations"]],
            [("A", "error", None), ("B", "error", None)],
        )

    def test_legacy_alias_collision_and_crispr_model_id(self):
        other = {
            **MODEL, "name": "OTHER", "depmap_id": "ACH-123456",
            "oncotree_code": "LUAD",
        }
        pair = {
            "pair_id": "A:B", "target_a": {}, "target_b": {},
            "evidence": [
                {"evidence_type": "prediction", "cell_line": "A 375"},
                {"evidence_type": "direct double perturbation",
                 "depmap_id": MODEL["depmap_id"]},
            ],
        }
        lookup = Mock()
        ranked, = rank_sl_pairs(
            CANCER, [MODEL, other], [pair], association_lookup=lookup,
        )
        lookup.assert_not_called()
        self.assertEqual(ranked["cancer_context"]["tier"], 1)
        self.assertEqual(ranked["cancer_context"]["matched_evidence"], [{
            "evidence_index": 1, "depmap_ids": [MODEL["depmap_id"]],
            "category": "experimental",
        }])

    @patch("tools.SL_pair.seed._query")
    def test_association_lookup_reaches_later_pages(self, query):
        def payload(rows):
            return {"disease": {"associatedTargets": {"rows": rows}}}

        query.side_effect = [
            payload([
                {"score": 0.8, "target": {"id": f"ENSG{i}", "approvedSymbol": f"G{i}"}}
                for i in range(100)
            ]),
            payload([
                {"score": 0.2, "target": {"id": "ENSG100", "approvedSymbol": "PARTNER"}},
                {"score": 0, "target": {"id": "ENSG101", "approvedSymbol": "UNSCORED"}},
            ]),
        ]
        scores = load_disease_associations(DISEASE_ID)
        self.assertEqual(scores["partner"], 0.2)
        self.assertEqual(scores["ENSG100"], 0.2)
        self.assertNotIn("unscored", scores)
        self.assertEqual([call.args[1]["index"] for call in query.call_args_list], [0, 1])
