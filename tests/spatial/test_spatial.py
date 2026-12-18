"""Regression checks for spatial colocalization and co-expression."""

import unittest
from unittest.mock import patch

import pandas as pd

from tools.spatial.coexpression import assess_coexpression
from tools.spatial.localization import assess_spatial_codistribution


ANCHOR = "ENSG00000000001"
EFFECTOR = "ENSG00000000002"


class SpatialTests(unittest.TestCase):
    """Check spatial compatibility and paired model denominators."""

    def test_compartment_scores(self):
        """Distinguish exact, broad, absent, and uncertain overlaps."""
        anchor = {"ensembl_id": ANCHOR}
        effector = {"ensembl_id": EFFECTOR}
        trusted = {
            "reliability": "Supported", "gene_identity": "source_ensembl_id",
        }
        cases = [
            ("Nucleoplasm", "Supported", 2),
            ("Nucleus", "Supported", 1),
            ("Cytosol", "Supported", 0),
            ("Nucleoplasm", "Uncertain", None),
        ]
        for location, reliability, score in cases:
            with self.subTest(location=location, reliability=reliability):
                evidence = {
                    ANCHOR: [{**trusted, "compartment": "Nucleoplasm"}],
                    EFFECTOR: [{
                        **trusted, "compartment": location,
                        "reliability": reliability,
                    }],
                }
                result = assess_spatial_codistribution(
                    anchor, effector, "data", localization=evidence
                )
                self.assertEqual(result["spatial_score"], score)

    def test_model_denominators_preserve_missing_measurements(self):
        """Require both RNA values and a measured effect for joint coverage."""
        rna = pd.DataFrame(
            {ANCHOR: [10, 10, 1, None], EFFECTOR: [10, 11, 11, 11]},
            index=["a", "b", "c", "d"],
        )
        effect = pd.DataFrame(
            {EFFECTOR: [-0.5, None, -1.0]}, index=["a", "b", "c"]
        )
        with (
            patch("tools.spatial.coexpression.cohort_model_ids",
                  return_value=["a", "b", "c", "d", "e"]),
            patch("tools.spatial.coexpression.read_model_values",
                  side_effect=[rna, effect]),
        ):
            result = assess_coexpression(
                {"ensembl_id": ANCHOR}, {"ensembl_id": EFFECTOR},
                {"cancer_id": "LUAD"}, "data", effect_threshold=-0.5,
            )
        self.assertEqual(result["selected_model_count"], 5)
        self.assertEqual(result["evaluated_model_count"], 3)
        self.assertAlmostEqual(result["coexpression_coverage"], 2 / 3)
        self.assertEqual(result["compatible_models"], ["a", "b"])
        self.assertEqual(result["joint_evaluated_model_count"], 2)
        self.assertEqual(result["joint_coverage"], 0.5)
        self.assertEqual(result["joint_compatible_models"], ["a"])
