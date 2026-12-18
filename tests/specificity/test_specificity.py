"""Unit tests for RNA specificity, HPA evidence, and the cohort handoff."""

import json
import unittest
from argparse import Namespace
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

from tools.data_processors import COUNTS, summarize_matrix
from tools.specificity.features import build_specificity_features
from tools.specificity.hpa import STAINING, assess_protein_expression
from tools.specificity.xena import (
    assess_specificity,
    classify_bbb_candidates,
    classify_specificity,
    load_specificity,
)


GENE = "ENSG00000000001"
CANCER = {"cancer_id": "LUAD"}
DATA_DIR = Path("fixture-data")
CRITERIA = {
    "median_tpm": 10,
    "min_coverage": 0.5,
    "healthy_fold": 4,
    "systemic_fold": 2,
    "min_samples": 10,
    "coverage_tpm": 10,
}
COHORT_MAP = {
    "gtex_normal_sample_ids_by_tissue": {"Lung": [], "Liver": []},
    "cancers": {
        "LUAD": {
            "hpa_category": "lung cancer",
            "hpa_category_scope": "category_context",
        },
    },
}


def xena_row(**overrides):
    """Return Xena metrics on the inclusive boundary for each criterion.

    Parameters
    ----------
    **overrides : object
        Fields to replace in the fixture.

    Returns
    -------
    dict
        For example, {"ensembl_id": "ENSG00000000001",
        "tumor_median_tpm": 10}.
    """
    return {
        "ensembl_id": GENE,
        "cancer_type": "LUAD",
        "tumor_median_tpm": 10,
        "tumor_coverage": 0.5,
        "healthy_fold_change": 4,
        "systemic_fold_change": 2,
        "tumor_sample_count": 10,
        "tumor_sample_count_deseq2": 10,
        "healthy_normal_sample_count_deseq2": 10,
        "deseq2_normal_tissues_with_data": 2,
        **overrides,
    }


def hpa_row(counts=(1, 1, 0, 2), **overrides):
    """Return HPA evidence with two detections among four tumors.

    Parameters
    ----------
    counts : tuple
        Four ordinal staining counts in the order given by STAINING.
    **overrides : object
        Fields to replace in the fixture.

    Returns
    -------
    dict
        For example, {"measurement_type": "cancer_ihc",
        "staining_high_count": 1}.
    """
    return {
        "ensembl_id": GENE,
        "measurement_type": "cancer_ihc",
        "tissue_or_cancer_type": "lung cancer",
        "cell_type": None,
        "expression_level": None,
        "reliability": "Approved",
        "gene_identity": "source_ensembl_id",
        "source": "HPA test fixture",
        **dict(zip(STAINING, counts)),
        **overrides,
    }


class XenaSpecificityTests(unittest.TestCase):
    """Exercise thresholds, evidence gaps, and per-target lookups."""

    def test_threshold_boundaries_and_evidence_gaps(self):
        """Keep threshold failures distinct from unavailable measurements."""
        frame = pd.DataFrame([
            xena_row(),
            xena_row(tumor_median_tpm=9.99),
            xena_row(tumor_sample_count=9),
            xena_row(deseq2_normal_tissues_with_data=1),
            xena_row(healthy_fold_change=None),
            xena_row(tumor_coverage=1.1),
        ], index=[7, 8, 9, 10, 11, 12]).convert_dtypes()
        actual = classify_specificity(frame, CRITERIA, normal_tissue_count=2)
        expected = pd.Series(
            [True, False, pd.NA, pd.NA, pd.NA, pd.NA],
            index=frame.index,
            dtype="boolean",
            name="is_specific",
        )
        pd.testing.assert_series_equal(actual["is_specific"], expected)
        self.assertEqual(actual["specificity_reason"].tolist(), [
            "criteria_met", "threshold_failed", "insufficient_samples",
            "incomplete_normal_reference", "missing_or_invalid_metrics",
            "missing_or_invalid_metrics",
        ])

    def test_invalid_criteria_raise(self):
        """Reject invalid coverage, sample counts, and tissue counts."""
        frame = pd.DataFrame([xena_row()])
        cases = [
            ({"min_coverage": 1.1}, 2),
            ({"min_samples": 1.5}, 2),
            ({"healthy_fold": float("inf")}, 2),
            ({}, 0),
        ]
        for overrides, tissues in cases:
            with self.subTest(overrides=overrides, tissues=tissues):
                with self.assertRaises(ValueError):
                    classify_specificity(frame, {**CRITERIA, **overrides},
                                         tissues)

    def test_bbb_candidates_require_only_systemic_failure_and_non_cns_origin(
        self,
    ):
        """Keep the alternate rule separate from the ordinary RNA flag."""
        origin = {
            "cancers": {
                "BRAIN": {"descendant_codes": ["GB"]},
                "LUAD": {"tcga_status": "explicit"},
                "GB": {"tcga_status": "explicit"},
            },
            "gtex_normal_sample_ids_by_tissue": {"Lung": [], "Brain": []},
        }
        example = xena_row(
            systemic_fold_change=1.5,
            systemic_fc_excl_brain=2.0,
            deseq2_excl_brain_tissues_with_data=1,
        )
        frame = pd.DataFrame([
            example,
            {**example, "cancer_type": "GB"},
            {**example, "cancer_type": "OTHER"},
            {**example, "tumor_median_tpm": 9},
            {**example, "systemic_fc_excl_brain": 1.99},
            {**example, "deseq2_excl_brain_tissues_with_data": 0},
            {**example, "systemic_fold_change": 2},
            {**example, "tumor_sample_count": 1},
        ]).convert_dtypes()
        frame["is_specific"] = classify_specificity(
            frame, CRITERIA, 2
        )["is_specific"]
        actual = classify_bbb_candidates(frame, CRITERIA, origin, ["Brain"])
        expected = pd.Series(
            [True, False, pd.NA, False, False, pd.NA, False, pd.NA],
            dtype="boolean",
        )
        pd.testing.assert_series_equal(actual, expected)
        old_run = classify_bbb_candidates(frame, CRITERIA, origin, None)
        self.assertIs(old_run.iloc[0], pd.NA)
        strict = classify_bbb_candidates(
            frame, {**CRITERIA, "systemic_fold_excl_brain": 2.1},
            origin, ["Brain"],
        )
        self.assertFalse(strict.iloc[0])
        unchanged = frame.assign(
            systemic_fc_excl_brain=frame["systemic_fold_change"]
        )
        relaxed = classify_bbb_candidates(
            unchanged, {**CRITERIA, "systemic_fold_excl_brain": 1.0},
            origin, ["Brain"],
        )
        self.assertFalse(relaxed.iloc[0])

    def test_brain_excluded_fold_change_uses_retained_tissue_medians(self):
        """Use normalized counts and retain spinal cord by default."""
        medians = {
            "Brain - Amygdala": 60,
            "Brain - Cortex": 50,
            "Brain - Spinal Cord (Cervical C-1)": 20,
            "Nerve - Tibial": 15,
            "Pituitary": 14,
            "Lung": 10,
        }
        cohort_map = {"gtex_normal_sample_ids_by_tissue": medians}
        stats = {
            ("normal", tissue): np.array([[value, np.nan, 5]])
            for tissue, value in medians.items()
        }
        for role, value in (("tumor", 40), ("adjacent", 15), ("healthy", 10)):
            stats[role, "LUAD"] = np.array([[value, np.nan, 10]])
        subcases = [
            (False, 20, "Brain - Spinal Cord (Cervical C-1)", 4),
            (True, 15, "Nerve - Tibial", 3),
        ]
        for exclude_spinal, maximum, tissue, count in subcases:
            with self.subTest(exclude_spinal=exclude_spinal):
                with patch("tools.data_processors.matrix_statistics",
                           return_value=[([GENE], stats, {})]):
                    _, frame, _ = summarize_matrix(
                        Path(COUNTS), cohort_map, {}, ["LUAD"],
                        Namespace(
                            coverage_tpm=10, limit=None, fold_pseudocount=1,
                            exclude_spinal_cord=exclude_spinal,
                        ),
                    )
                row = frame.iloc[0]
                self.assertAlmostEqual(row["systemic_fold_change"], 41 / 61)
                self.assertAlmostEqual(row["systemic_fc_excl_brain"],
                                       41 / (maximum + 1))
                self.assertEqual(row["max_count_normal_tissue_name_excl_brain"],
                                 tissue)
                self.assertEqual(row["deseq2_excl_brain_tissues_with_data"],
                                 count)

    def test_target_lookup_normalizes_ids_and_uses_overrides(self):
        """Filter by stable ID and preserve the recorded coverage TPM."""
        audit = json.dumps({"thresholds": CRITERIA})
        files = [audit, json.dumps(COHORT_MAP)]
        with patch.object(Path, "read_text", side_effect=files):
            with patch("tools.specificity.xena.pd.read_parquet") as read:
                read.return_value = pd.DataFrame([xena_row()])
                result = assess_specificity(
                    {"ensembl_id": f"{GENE}.4"},
                    {"cancer_id": " luad "},
                    DATA_DIR,
                    thresholds={"median_tpm": 11},
                )
        self.assertIs(result["is_specific"], False)
        self.assertEqual(result["ensembl_id"], GENE)
        self.assertEqual(result["coverage_tpm_threshold"], 10)
        read.assert_called_once_with(
            DATA_DIR / "cancer_specificity.parquet",
            filters=[("cancer_type", "==", "LUAD"),
                     ("ensembl_id", "==", GENE)],
        )

    def test_missing_target_or_cohort_returns_unknown(self):
        """Report missing identifiers and unavailable cohort rows."""
        missing_id = assess_specificity({}, CANCER, DATA_DIR)
        self.assertEqual(missing_id["specificity_reason"], "missing_ensembl_id")
        with patch("tools.specificity.xena.load_specificity") as load:
            load.return_value = pd.DataFrame()
            missing_cohort = assess_specificity(
                {"ensembl_id": GENE}, {"cancer_id": "MEL"}, DATA_DIR
            )
        self.assertIsNone(missing_cohort["is_specific"])
        self.assertEqual(missing_cohort["specificity_reason"],
                         "no_processed_evidence")

    def test_duplicate_rows_and_unsupported_overrides_raise(self):
        """Reject ambiguous processed rows and raw coverage overrides."""
        audit = json.dumps({"thresholds": CRITERIA})
        files = [audit, json.dumps(COHORT_MAP)]
        with patch.object(Path, "read_text", side_effect=files):
            with self.assertRaisesRegex(ValueError, "Unsupported"):
                load_specificity("LUAD", DATA_DIR,
                                 thresholds={"coverage_tpm": 20})
        with patch.object(Path, "read_text", side_effect=files):
            with patch("tools.specificity.xena.pd.read_parquet") as read:
                read.return_value = pd.DataFrame([xena_row(), xena_row()])
                with self.assertRaisesRegex(ValueError, "Duplicate gene IDs"):
                    load_specificity("LUAD", DATA_DIR)


class HpaEvidenceTests(unittest.TestCase):
    """Exercise contextual staining and identifier safeguards."""

    def test_tumor_counts_and_normal_reliability(self):
        """Report tumor staining and retain reliable normal cell evidence."""
        frame = pd.DataFrame([
            hpa_row(),
            hpa_row(measurement_type="normal_ihc",
                    tissue_or_cancer_type="Lung", cell_type="pneumocytes",
                    expression_level="Low"),
            hpa_row(measurement_type="normal_ihc", expression_level="High",
                    reliability="Uncertain"),
            hpa_row(measurement_type="normal_ihc", expression_level="High",
                    gene_identity="symbol_discrepancy"),
        ])
        with patch.object(Path, "read_text",
                          return_value=json.dumps(COHORT_MAP)):
            with patch("tools.specificity.hpa.pd.read_parquet") as read:
                read.return_value = frame
                result = assess_protein_expression(
                    {"ensembl_id": f"{GENE}.2"}, CANCER, DATA_DIR
                )
        self.assertEqual(result["protein_support"], "supported")
        self.assertEqual(result["hpa_tumor_sample_count"], 4)
        self.assertEqual(result["hpa_tumor_detected_count"], 2)
        self.assertEqual(result["hpa_highest_normal_level"], "Low")
        self.assertEqual(result["hpa_symbol_discrepancy_count"], 1)
        self.assertEqual(result["hpa_category_scope"], "category_context")
        cells = result["hpa_expressing_normal_cells"]
        self.assertEqual([cell["cell_type"] for cell in cells], ["pneumocytes"])
        filters = read.call_args.kwargs["filters"]
        self.assertIn(("tissue_or_cancer_type", "==", "lung cancer"),
                      filters[1])

    def test_zero_staining_and_unusable_tumor_records(self):
        """Distinguish an assessed negative from inconclusive evidence."""
        cases = [
            ([hpa_row((0, 0, 0, 3))], "discordant", 3),
            ([hpa_row((0, 0, 0, 2))], "rna_only", 2),
            ([hpa_row((0, 0, 0, None))], "rna_only", None),
            ([hpa_row(gene_identity="symbol_discrepancy")], "rna_only", None),
            ([hpa_row(), hpa_row((0, 0, 0, 4))], "rna_only", None),
        ]
        for rows, support, count in cases:
            with self.subTest(support=support, count=count):
                with patch.object(Path, "read_text",
                                  return_value=json.dumps(COHORT_MAP)):
                    with patch("tools.specificity.hpa.pd.read_parquet",
                               return_value=pd.DataFrame(rows)):
                        result = assess_protein_expression(
                            {"ensembl_id": GENE}, CANCER, DATA_DIR
                        )
                self.assertEqual(result["protein_support"], support)
                self.assertEqual(result["hpa_tumor_sample_count"], count)


class SpecificityFeatureTests(unittest.TestCase):
    """Exercise the cohort interface used by anchor selection."""

    def test_hpa_is_attached_to_both_candidate_sets(self):
        """Preserve RNA flags and attach HPA evidence to both candidate sets."""
        frame = pd.DataFrame({
            "ensembl_id": [GENE, "ENSG00000000002", "ENSG00000000003"],
            "is_specific": pd.array([True, False, pd.NA], dtype="boolean"),
            "is_bbb_dependent_candidate": [False, True, False],
        })
        evidence = {"protein_support": "discordant"}
        overrides = {"median_tpm": 12}
        with patch("tools.specificity.features.load_specificity",
                   return_value=frame) as load_xena:
            with patch("tools.specificity.features.load_protein_expression",
                       return_value={GENE: evidence}) as load_hpa:
                result = build_specificity_features(
                    CANCER, DATA_DIR, thresholds=overrides, min_hpa_samples=4
                )
        load_xena.assert_called_once_with(
            "LUAD", DATA_DIR, thresholds=overrides
        )
        code, genes, directory = load_hpa.call_args.args
        self.assertEqual((code, list(genes), directory),
                         ("LUAD", [GENE, "ENSG00000000002"], DATA_DIR))
        self.assertEqual(load_hpa.call_args.kwargs, {"min_samples": 4})
        pd.testing.assert_series_equal(result["is_specific"],
                                       frame["is_specific"])
        self.assertEqual(result["hpa_evidence"].tolist(),
                         [evidence, None, None])
        self.assertEqual(result["protein_support"].dropna().tolist(),
                         ["discordant"])


if __name__ == "__main__":
    unittest.main()
