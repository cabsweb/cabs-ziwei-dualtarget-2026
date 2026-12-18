"""Check directed identity, provisional tiers, and exact shortlist ranking."""

import unittest
from unittest.mock import patch

import pandas as pd

from tools.riptac.candidates import (
    generate_riptac_pairs,
    identify_anchors,
    identify_effectors,
    rank_riptac_pairs,
)


def feature(gene, *, specific=True, dependent=True):
    """Build the processed feature fixture for one gene.

    Parameters
    ----------
    gene : str
        Stable Ensembl identifier.
    specific, dependent : bool or None
        RNA specificity and dependency decisions.

    Returns
    -------
    dict
        Example abbreviated row: {"ensembl_id": "ENSG00000000001",
        "is_specific": True, "is_dependent": True}.
    """
    return {
        "ensembl_id": gene,
        "gene_symbol": gene,
        "is_specific": specific,
        "is_dependent": dependent,
        "systemic_fold_change": 3.0,
        "healthy_fold_change": 5.0,
        "tumor_coverage": 0.75,
        "median_gene_effect": -0.8,
        "dependency_coverage": 0.7,
        "protein_support": "supported",
    }


class CandidateTests(unittest.TestCase):
    """Verify pool selection, directionality, and ranking behavior."""

    def test_select_pools_by_confirmed_flags(self):
        """Use nullable evidence to build independent candidate pools."""
        features = pd.DataFrame([
            feature("a", specific=True, dependent=None),
            feature("b", specific=None, dependent=True),
            feature("c", specific=False, dependent=False),
        ])
        self.assertEqual(identify_anchors(features)["ensembl_id"].tolist(),
                         ["a"])
        self.assertEqual(identify_effectors(features)["ensembl_id"].tolist(),
                         ["b"])

    def test_reverse_orientations_share_pair_id(self):
        """Exclude self pairs and identify both directions independently."""
        both = [
            {**feature("a"), "uniprot_id": "P12345"},
            {**feature("b"), "uniprot_id": "Q67890"},
        ]
        pairs = list(generate_riptac_pairs(both, both, "LUAD"))
        self.assertEqual({pair["pair_id"] for pair in pairs},
                         {"P12345:Q67890"})
        self.assertEqual([pair["orientation_id"] for pair in pairs],
                         ["LUAD:P12345>Q67890", "LUAD:Q67890>P12345"])
        self.assertTrue(all(pair["biological_tier"] == 1 for pair in pairs))

    def test_unknown_secondary_properties_keep_provisional_tier(self):
        """Use the best supported tier while retaining unknown properties."""
        anchors = [
            {**feature("a", dependent=None), "uniprot_id": "P12345"}
        ]
        effectors = [
            {**feature("b"), "uniprot_id": "Q67890"},
            {**feature("c", specific=None), "uniprot_id": "Q67891"},
        ]
        pairs = list(generate_riptac_pairs(anchors, effectors, "LUAD"))
        self.assertEqual([pair["biological_tier"] for pair in pairs], [2, 3])
        self.assertTrue(all(pair["biological_tier_provisional"]
                            for pair in pairs))
        self.assertIsNone(pairs[0]["anchor"]["is_dependent"])

    def test_ties_at_limit_are_compared_using_model_coverage(self):
        """Allow model evidence to break a tie at the shortlist boundary."""
        features = pd.DataFrame([
            feature("a", dependent=False),
            feature("b", specific=False),
            feature("c", specific=False),
            feature("d", specific=False),
        ])
        targets = {
            gene: {"uniprot_id": accession, "gene_symbol": gene}
            for gene, accession in (("a", "P12345"), ("b", "Q67890"),
                                    ("c", "Q67891"), ("d", "Q67892"))
        }
        with (
            patch("tools.riptac.candidates.build_protein_features",
                  return_value=features),
            patch("tools.riptac.candidates.candidate_targets",
                  return_value=targets),
            patch("tools.riptac.candidates.load_localization",
                  return_value={}),
            patch("tools.riptac.candidates.assess_spatial_codistribution",
                  return_value={"spatial_score": 2}),
            patch("tools.riptac.candidates.dependency_settings",
                  return_value={"gene_effect": -0.5}),
            patch("tools.riptac.candidates.assess_coexpression",
                  side_effect=[{"coexpression_coverage": fraction}
                               for fraction in (0.3, 0.2, 0.9)]),
        ):
            result = rank_riptac_pairs({"cancer_id": "LUAD"}, "data", limit=1)
        self.assertEqual(result["orientation_count"], 3)
        self.assertEqual(result["pairs"][0]["effector_id"], "Q67892")
        self.assertEqual(result["pairs"][0]["anchor_safety_status"], "not_run")
