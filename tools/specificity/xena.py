"""Evaluate cancer specificity from processed UCSC Xena measurements."""

import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd


METRICS = {
    "tumor_median_tpm": "median_tpm",
    "tumor_coverage": "min_coverage",
    "healthy_fold_change": "healthy_fold",
    "systemic_fold_change": "systemic_fold",
}
SAMPLE_COUNTS = (
    "tumor_sample_count", "tumor_sample_count_deseq2",
    "healthy_normal_sample_count_deseq2",
)
SYSTEMIC_FOLD_EXCL_BRAIN = 2.0
BRAIN_TISSUES = frozenset({
    "Brain - Amygdala",
    "Brain - Anterior Cingulate Cortex (Ba24)",
    "Brain - Caudate (Basal Ganglia)",
    "Brain - Cerebellar Hemisphere",
    "Brain - Cerebellum",
    "Brain - Cortex",
    "Brain - Frontal Cortex (Ba9)",
    "Brain - Hippocampus",
    "Brain - Hypothalamus",
    "Brain - Nucleus Accumbens (Basal Ganglia)",
    "Brain - Putamen (Basal Ganglia)",
    "Brain - Substantia Nigra",
})
SPINAL_CORD = "Brain - Spinal Cord (Cervical C-1)"


def classify_specificity(frame, criteria, normal_tissue_count):
    """Calculate nullable specificity flags and the reasons for each outcome.

    Parameters
    ----------
    frame : pandas.DataFrame
        Gene and cohort metrics from preprocess_expression() or its Parquet output.
    criteria : dict
        Minimum median TPM, coverage fraction, healthy and systemic fold changes,
        and integer minimum per sample group.
    normal_tissue_count : int
        Number of GTEx normal tissue groups from the processed cohort mapping.

    Returns
    -------
    pandas.DataFrame
        Columns aligned to frame.index, for example::

            DataFrame({"is_specific": [True], "specificity_tier": ["specific"],
                       "specificity_reason": ["criteria_met"]})
    """
    if normal_tissue_count < 1:
        raise ValueError(
            "Specificity requires at least one GTEx reference tissue")
    for key in (*METRICS.values(), "min_samples"):
        value = criteria[key]
        if isinstance(value, bool) or not math.isfinite(value) or value < 0:
            raise ValueError(f"Invalid specificity threshold: {key}")
    if (criteria["min_coverage"] > 1 or criteria["min_samples"] < 1
            or int(criteria["min_samples"]) != criteria["min_samples"]):
        raise ValueError(
            "Use a coverage fraction and a positive sample minimum")

    # Separate measurement availability from the results of numerical thresholds.
    values = frame[list(METRICS)].to_numpy(dtype=float, na_value=np.nan)
    valid_metrics = (
        np.isfinite(values).all(axis=1) & (values >= 0).all(axis=1)
        & (values[:, 1] <= 1)
    )
    enough_samples = frame[list(SAMPLE_COUNTS)].ge(criteria["min_samples"]).fillna(
        False
    ).all(axis=1)
    complete_reference = frame["deseq2_normal_tissues_with_data"].eq(
        normal_tissue_count
    ).fillna(False)
    sufficient = np.asarray(
        enough_samples & complete_reference) & valid_metrics
    passes = (values >= [criteria[key]
              for key in METRICS.values()]).all(axis=1)

    # An unknown result stays null even when one observed metric fails a threshold.
    return pd.DataFrame({
        "is_specific": pd.Series(passes, index=frame.index, dtype="boolean")
        .where(sufficient),
        "specificity_tier": np.select(
            [sufficient & passes, sufficient], [
                "specific", "not_specific"], "unknown"
        ),
        "specificity_reason": np.select(
            [~np.asarray(enough_samples), ~np.asarray(complete_reference),
             ~valid_metrics, passes],
            ["insufficient_samples", "incomplete_normal_reference",
             "missing_or_invalid_metrics", "criteria_met"],
            "threshold_failed",
        ),
    }, index=frame.index)


def classify_bbb_candidates(frame, criteria, cohort_map, excluded_tissues):
    """Flag RNA-specificity failures rescued by the brain-excluded reference.

    Parameters
    ----------
    frame : pandas.DataFrame
        Xena metrics with is_specific from classify_specificity().
    criteria : dict
        Thresholds passed to classify_specificity(), with an optional
        systemic_fold_excl_brain override.
    cohort_map : dict
        The cohort mapping emitted by tools.data_processors.
    excluded_tissues : list of str or None
        GTEx labels excluded during preprocessing, or None for an old run.

    Returns
    -------
    pandas.Series
        For example, Series([True, False, pd.NA], dtype="boolean").
    """
    cutoff = criteria.get("systemic_fold_excl_brain", SYSTEMIC_FOLD_EXCL_BRAIN)
    if isinstance(cutoff, bool) or not math.isfinite(cutoff) or cutoff < 0:
        raise ValueError("Invalid threshold: systemic_fold_excl_brain")

    # Only a measured failure of the full systemic rule can enter this group.
    other_metrics = list(METRICS)[:-1]
    remaining_pass = frame[other_metrics].ge(
        [criteria[METRICS[metric]] for metric in other_metrics]
    ).fillna(False).all(axis=1)
    eligible = (
        frame["is_specific"].eq(False).fillna(False) & remaining_pass
        & frame["systemic_fold_change"].lt(criteria["systemic_fold"])
    ).fillna(False)
    result = pd.Series(False, index=frame.index, dtype="boolean")
    result.loc[frame["is_specific"].isna()] = pd.NA

    # Only known, explicitly mapped cancers outside the OncoTree CNS subtree
    # can be classified as candidates. Unknown origins keep a null flag.
    cancers = cohort_map["cancers"]
    brain = cancers.get("BRAIN")
    cns = {"BRAIN", *brain["descendant_codes"]} if brain else set()
    known_outside_cns = {
        code for code, cancer in cancers.items()
        if cancer.get("tcga_status") == "explicit" and code not in cns
    } if brain else set()
    result.loc[eligible & ~frame["cancer_type"].isin(cns)] = pd.NA
    eligible &= frame["cancer_type"].isin(known_outside_cns)
    required = {"systemic_fc_excl_brain", "deseq2_excl_brain_tissues_with_data"}
    if excluded_tissues is None or not required <= set(frame.columns):
        return result

    expected = len(
        cohort_map["gtex_normal_sample_ids_by_tissue"].keys()
        - set(excluded_tissues)
    )
    if expected < 1:
        return result
    alternative = frame["systemic_fc_excl_brain"]
    finite = np.isfinite(alternative.to_numpy(dtype=float, na_value=np.nan))
    complete = (
        frame["deseq2_excl_brain_tissues_with_data"].eq(expected)
        & alternative.ge(0) & finite
    ).fillna(False)
    evaluable = eligible & complete
    # A lower alternate cutoff alone cannot create a brain-dependent result.
    rescued = alternative.ge(cutoff) & alternative.gt(
        frame["systemic_fold_change"]
    )
    result.loc[evaluable] = rescued.loc[evaluable]
    return result


def load_specificity(cancer_id, data_dir, *, thresholds=None, ensembl_id=None):
    """Load one cancer's Xena metrics and apply the recorded or supplied criteria.

    Parameters
    ----------
    cancer_id : str
        Explicit OncoTree code from resolve_cancer().
    data_dir : pathlib.Path
        Output directory of tools.data_processors.
    thresholds : dict or None
        Overrides for median_tpm, min_coverage, healthy_fold, systemic_fold,
        systemic_fold_excl_brain and min_samples. Changing the per-sample
        coverage TPM requires preprocessing.
    ensembl_id : str or None
        Stable Ensembl gene ID from the target resolver, or None for the whole cohort.

    Returns
    -------
    pandas.DataFrame
        For example, DataFrame({"ensembl_id": ["ENSG00000000001"],
        "is_specific": [True], "specificity_status": ["specific"]}).
    """
    directory = Path(data_dir)
    audit = json.loads(
        (directory / "xena_preprocessing_audit.json").read_text())
    cohort_map = json.loads(
        (directory / "cancer_cohort_mapping.json").read_text())
    criteria = audit["thresholds"].copy()
    overrides = thresholds or {}
    unknown = overrides.keys() - {
        *METRICS.values(), "min_samples", "systemic_fold_excl_brain",
    }
    if unknown:
        raise ValueError(
            f"Unsupported specificity overrides: {sorted(unknown)}")
    criteria.update(overrides)

    # Filter both keys in Parquet so unrelated cancer and gene rows stay on disk.
    filters = [("cancer_type", "==", cancer_id.strip().upper())]
    if ensembl_id is not None:
        filters.append(("ensembl_id", "==", ensembl_id))
    frame = pd.read_parquet(
        directory / "cancer_specificity.parquet", filters=filters)
    if frame["ensembl_id"].duplicated().any():
        raise ValueError(
            f"Duplicate gene IDs in cancer specificity for {cancer_id}")
    classified = classify_specificity(
        frame, criteria, len(cohort_map["gtex_normal_sample_ids_by_tissue"])
    )
    frame[list(classified)] = classified
    frame["specificity_status"] = frame["specificity_tier"]
    frame["coverage_tpm_threshold"] = criteria["coverage_tpm"]
    frame["is_bbb_dependent_candidate"] = classify_bbb_candidates(
        frame, criteria, cohort_map, audit.get("brain_excluded_tissues")
    )
    if "systemic_fc_excl_brain" not in frame:
        frame["systemic_fc_excl_brain"] = np.nan
    return frame


def assess_specificity(
    target, cancer, data_dir, *, thresholds=None, cohort=None
):
    """Return Xena specificity for a resolved target and cancer.

    Parameters
    ----------
    target : dict
        Result from resolve_targets() with an Ensembl gene ID.
    cancer : dict
        Cancer record from resolve_cancer() with its OncoTree cancer_id.
    data_dir : pathlib.Path
        Processor output directory passed to load_specificity().
    thresholds : dict or None
        Optional classification overrides passed to load_specificity().
    cohort : pandas.DataFrame or None
        Optional output of load_specificity() for the same cancer and
        thresholds, indexed by Ensembl gene ID with the ID column retained.
        When supplied, use the preclassified rows for repeated assessments.

    Returns
    -------
    dict
        Target identity, classification, and available expression metrics.

    Examples
    --------
    An abbreviated assessment for a target that meets the criteria::

        {"ensembl_id": "ENSG00000000001", "cancer_id": "LUAD",
         "is_specific": True, "specificity_status": "specific",
         "tumor_median_tpm": 24.0}
    """
    raw_id = target.get("ensembl_id")
    match = re.fullmatch(r"(ENSG[0-9]+)(?:\.[0-9]+)?", raw_id or "")
    cancer_id = cancer["cancer_id"].strip().upper()
    identity = {"ensembl_id": match[1]
                if match else None, "cancer_id": cancer_id}
    assessment = {
        **identity,
        "is_specific": None,
        "is_bbb_dependent_candidate": None,
        "systemic_fc_excl_brain": None,
        "specificity_status": "unknown",
    }
    if not match:
        return {**assessment, "specificity_reason": "missing_ensembl_id"}

    # Reuse the classified cohort when scoring multiple targets.
    if cohort is None:
        evidence = load_specificity(
            cancer_id, data_dir, thresholds=thresholds, ensembl_id=match[1]
        )
    else:
        evidence = cohort.loc[cohort.index.intersection([match[1]])]
    if evidence.empty:
        return {**assessment, "specificity_reason": "no_processed_evidence"}
    record = evidence.astype(object).where(
        evidence.notna(), None).iloc[0].to_dict()
    return {**record, **identity, "source": "UCSC Xena Toil"}
