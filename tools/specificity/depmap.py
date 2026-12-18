"""Assess cancer dependency using processed DepMap evidence."""

import json
import math
from pathlib import Path

import pandas as pd

from tools.data_processors import summarize_dependency


def dependency_settings(data_dir, overrides=None):
    """Read the recorded DepMap criteria and apply optional overrides.

    Parameters
    ----------
    data_dir : path-like
        Directory written by the preprocessing CLI.
    overrides : dict or None
        Changes to gene_effect, measured_models, or dependency_coverage.

    Returns
    -------
    dict
        Example: {"gene_effect": -0.5, "measured_models": 3,
        "dependency_coverage": 0.5}.
    """
    path = Path(data_dir) / "depmap_preprocessing_audit.json"
    criteria = json.loads(path.read_text())["dependency_thresholds"]
    overrides = overrides or {}
    unknown = overrides.keys() - criteria.keys()
    if unknown:
        raise ValueError(f"Unsupported DepMap thresholds: {sorted(unknown)}")
    settings = {**criteria, **overrides}
    effect = settings["gene_effect"]
    models = settings["measured_models"]
    coverage = settings["dependency_coverage"]
    if (not math.isfinite(effect) or not math.isfinite(models)
            or isinstance(models, bool) or models < 1
            or int(models) != models or not 0 <= coverage <= 1):
        raise ValueError("Expected finite effect, positive model count, "
                         "and coverage in [0, 1]")
    return settings


def cohort_model_ids(cancer_id, data_dir):
    """Look up model IDs for a resolved OncoTree cohort.

    Parameters
    ----------
    cancer_id : str
        Code from resolve_cancer().
    data_dir : path-like
        Directory containing the cohort mapping from preprocessing.

    Returns
    -------
    list of str
        Example: ["ACH-000001", "ACH-000002"].
    """
    path = Path(data_dir) / "cancer_cohort_mapping.json"
    cancers = json.loads(path.read_text())["cancers"]
    return sorted(cancers.get(cancer_id.strip().upper(), {}).get(
        "depmap_models", {}
    ))


def read_model_values(path, ensembl_ids, model_ids=None):
    """Read the requested columns and model rows of a wide Parquet matrix.

    Parameters
    ----------
    path : path-like
        Model expression or gene-effect Parquet from preprocessing.
    ensembl_ids : iterable of str or None
        Requested Ensembl columns. None selects every Ensembl column.
    model_ids : iterable of str or None
        Selected model IDs from cohort_model_ids(), or None for all models.

    Returns
    -------
    pandas.DataFrame
        For example, a frame indexed by ACH-000001 with one column
        ENSG00000000001 and value -0.6. Unavailable requested columns are
        absent from the frame.
    """
    from pyarrow.parquet import read_schema

    available = set(read_schema(path).names)
    genes = (
        sorted(name for name in available if name.startswith("ENSG"))
        if ensembl_ids is None else
        [gene for gene in dict.fromkeys(ensembl_ids) if gene in available]
    )
    filters = None if model_ids is None else [
        ("model_id", "in", list(model_ids)),
    ]
    return pd.read_parquet(
        path, columns=["model_id", *genes], filters=filters
    ).set_index("model_id", verify_integrity=True)


def load_dependency(cancer_id, data_dir, *, thresholds=None, ensembl_id=None):
    """Return cancer dependency metrics and nullable decisions for a cohort.

    Parameters
    ----------
    cancer_id : str
        OncoTree code from resolve_cancer().
    data_dir : path-like
        Directory containing the processed DepMap artifacts.
    thresholds : dict or None
        Overrides accepted by dependency_settings().
    ensembl_id : str or None
        Stable ID from the target resolver or None for all genes.

    Returns
    -------
    pandas.DataFrame
        Example columns include ensembl_id, median_gene_effect,
        measured_model_count, and dependency_status with value "dependent".
    """
    directory = Path(data_dir)
    code = cancer_id.strip().upper()
    settings = dependency_settings(directory, thresholds)
    filters = [("cancer_type", "==", code)]
    if ensembl_id is not None:
        filters.append(("ensembl_id", "==", ensembl_id))
    frame = pd.read_parquet(
        directory / "cancer_dependency.parquet", filters=filters
    )
    # Coverage depends on the effect cutoff used for each measured model.
    old_settings = dependency_settings(directory)
    changed_cutoff = settings["gene_effect"] != old_settings["gene_effect"]
    if frame.empty or changed_cutoff:
        if changed_cutoff:
            frame["dependency_coverage"] = float("nan")
        models = cohort_model_ids(code, directory)
        if models:
            genes = None if ensembl_id is None else [ensembl_id]
            matrix = read_model_values(
                directory / "cancer_model_gene_effect.parquet", genes
            )
            if len(matrix.columns):
                frame = summarize_dependency(
                    matrix, {code: models}, settings["gene_effect"],
                    settings["measured_models"],
                    settings["dependency_coverage"],
                )
    if frame["ensembl_id"].duplicated().any():
        raise ValueError(f"Duplicate DepMap genes for {code}")

    median = frame["median_gene_effect"]
    coverage = frame["dependency_coverage"]
    sufficient = (
        frame["measured_model_count"].ge(settings["measured_models"])
        & median.notna() & coverage.notna()
    )
    passes = (
        median.le(settings["gene_effect"])
        & coverage.ge(settings["dependency_coverage"])
    )
    frame["is_dependent"] = passes.astype("boolean").where(sufficient)
    frame["dependency_status"] = frame["is_dependent"].map(
        {True: "dependent", False: "not_dependent"}
    ).fillna("unknown")
    return frame


def assess_dependency(target, cancer, data_dir, *, thresholds=None):
    """Return DepMap evidence for one resolved target.

    Parameters
    ----------
    target : dict
        Target resolver record with an Ensembl ID.
    cancer : dict
        Cancer record from resolve_cancer().
    data_dir : path-like
        Directory passed to load_dependency().
    thresholds : dict or None
        Overrides passed to load_dependency().

    Returns
    -------
    dict
        Example: {"ensembl_id": "ENSG00000000001", "cancer_id": "LUAD",
        "is_dependent": True, "dependency_status": "dependent"}.
    """
    gene = (target.get("ensembl_id") or "").partition(".")[0]
    code = cancer["cancer_id"].strip().upper()
    identity = {"ensembl_id": gene or None, "cancer_id": code}
    unknown = {
        **identity, "is_dependent": None, "dependency_status": "unknown",
    }
    if not gene:
        return {**unknown, "dependency_reason": "missing_ensembl_id"}
    frame = load_dependency(
        code, data_dir, thresholds=thresholds, ensembl_id=gene
    )
    if frame.empty:
        return {**unknown, "dependency_reason": "no_processed_evidence"}
    row = frame.astype(object).where(frame.notna(), None).iloc[0].to_dict()
    return {**row, **identity, "source": "DepMap CRISPR gene effect"}
