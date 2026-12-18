"""Evaluate co-expression and effector dependency in the same DepMap models."""

import math
from pathlib import Path

from tools.specificity.depmap import (
    cohort_model_ids,
    dependency_settings,
    read_model_values,
)


def assess_coexpression(anchor, effector, cancer, data_dir, *,
                        anchor_tpm=10.0, effector_tpm=10.0,
                        effect_threshold=None):
    """Evaluate a directed pair against model-level RNA and gene effects.

    Parameters
    ----------
    anchor, effector : dict
        Target resolver records for the two candidate roles.
    cancer : dict
        Cancer record returned by resolve_cancer().
    data_dir : path-like
        Directory containing the processed DepMap matrices and cohort mapping.
    anchor_tpm, effector_tpm : float
        Minimum model TPM for each role.
    effect_threshold : float or None
        Maximum effector gene effect. None uses the preprocessing audit.

    Returns
    -------
    dict
        Example: {"selected_model_count": 4, "evaluated_model_count": 3,
        "coexpression_coverage": 0.6667, "compatible_models": ["ACH-000001",
        "ACH-000002"], "joint_evaluated_model_count": 2,
        "joint_coverage": 0.5, "joint_compatible_models": ["ACH-000001"]}.
    """
    if any(not math.isfinite(value) or value < 0
           for value in (anchor_tpm, effector_tpm)):
        raise ValueError("TPM thresholds must be finite and nonnegative")
    if effect_threshold is None:
        effect_threshold = dependency_settings(data_dir)["gene_effect"]
    if not math.isfinite(effect_threshold):
        raise ValueError("Gene-effect cutoff must be finite")

    code = cancer["cancer_id"].strip().upper()
    anchor_id = (anchor.get("ensembl_id") or "").partition(".")[0]
    effector_id = (effector.get("ensembl_id") or "").partition(".")[0]
    genes = [anchor_id, effector_id]
    directory = Path(data_dir)
    selected = cohort_model_ids(code, directory)
    result = {
        "cancer_id": code,
        "anchor_ensembl_id": anchor_id or None,
        "effector_ensembl_id": effector_id or None,
        "selected_model_count": len(selected),
        "evaluated_model_count": 0,
        "compatible_models": [],
        "coexpression_coverage": None,
        "joint_evaluated_model_count": 0,
        "joint_compatible_models": [],
        "joint_coverage": None,
        "anchor_tpm_threshold": anchor_tpm,
        "effector_tpm_threshold": effector_tpm,
        "effector_gene_effect_threshold": effect_threshold,
    }
    if not selected or not all(genes) or anchor_id == effector_id:
        return result

    # Both measured RNA values are necessary for the co-expression denominator.
    rna = read_model_values(
        directory / "cancer_model_expression.parquet", genes, selected
    )
    if not set(genes) <= set(rna.columns):
        return result
    rna = rna.dropna(subset=genes).sort_index()
    if rna.empty:
        return result
    expressed = (
        rna[anchor_id].ge(anchor_tpm) & rna[effector_id].ge(effector_tpm)
    )
    result.update(
        evaluated_model_count=len(rna),
        compatible_models=rna.index[expressed].tolist(),
        coexpression_coverage=float(expressed.mean()),
    )

    # The joint denominator also requires a measured effector gene effect.
    effects = read_model_values(
        directory / "cancer_model_gene_effect.parquet", [effector_id],
        rna.index,
    )
    if effector_id not in effects:
        return result
    measured = effects[effector_id].dropna().reindex(rna.index).dropna()
    if not measured.empty:
        combined = (
            expressed.loc[measured.index] & measured.le(effect_threshold)
        )
        result.update(
            joint_evaluated_model_count=len(measured),
            joint_compatible_models=measured.index[combined].tolist(),
            joint_coverage=float(combined.mean()),
        )
    return result
