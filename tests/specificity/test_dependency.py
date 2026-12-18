"""Regression checks for DepMap dependency decisions."""

import unittest
from unittest.mock import patch

import pandas as pd

from tools.specificity.depmap import load_dependency


ANCHOR = "ENSG00000000001"
EFFECTOR = "ENSG00000000002"
SETTINGS = {
    "gene_effect": -0.5,
    "measured_models": 3,
    "dependency_coverage": 0.5,
}


class DependencyTests(unittest.TestCase):
    """Check reclassification using measured DepMap rows."""

    def test_cutoff_override_recomputes_coverage(self):
        """Measure coverage at the new cutoff using the gene-effect matrix."""
        stored = pd.DataFrame({
            "ensembl_id": [EFFECTOR],
            "median_gene_effect": [-0.8],
            "measured_model_count": [3],
            "dependency_coverage": [1.0],
        })
        matrix = pd.DataFrame(
            {EFFECTOR: [-0.9, -0.8, -0.6]}, index=["a", "b", "c"]
        )
        with (
            patch("tools.specificity.depmap.dependency_settings",
                  side_effect=[{**SETTINGS, "gene_effect": -0.85}, SETTINGS]),
            patch("tools.specificity.depmap.pd.read_parquet",
                  return_value=stored),
            patch("tools.specificity.depmap.cohort_model_ids",
                  return_value=list(matrix.index)),
            patch("tools.specificity.depmap.read_model_values",
                  return_value=matrix),
        ):
            result = load_dependency("LUAD", "data", ensembl_id=EFFECTOR)
        row = result.iloc[0]
        self.assertAlmostEqual(row["dependency_coverage"], 1 / 3)
        self.assertEqual(row["dependency_status"], "not_dependent")

    def test_missing_measurements_stay_unknown(self):
        """Keep insufficient or unavailable values distinct from false."""
        frame = pd.DataFrame({
            "ensembl_id": [ANCHOR, EFFECTOR],
            "median_gene_effect": [-0.8, -0.8],
            "measured_model_count": [2, 3],
            "dependency_coverage": [1.0, float("nan")],
        })
        with (
            patch("tools.specificity.depmap.dependency_settings",
                  return_value=SETTINGS),
            patch("tools.specificity.depmap.pd.read_parquet",
                  return_value=frame),
        ):
            result = load_dependency("LUAD", "data")
        self.assertTrue(result["is_dependent"].isna().all())
