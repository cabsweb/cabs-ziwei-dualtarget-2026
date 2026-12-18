"""Summarize contextual Human Protein Atlas evidence for anchor candidates."""

import json
from pathlib import Path

import pandas as pd


STAINING = (
    "staining_high_count", "staining_medium_count", "staining_low_count",
    "staining_not_detected_count",
)
EXPRESSION_RANK = {"Not detected": 0, "Low": 1, "Medium": 2, "High": 3}
ACCEPTED_RELIABILITY = {"Enhanced", "Supported", "Approved"}


def load_protein_expression(cancer_id, ensembl_ids, data_dir, *, min_samples=3):
    """Summarize HPA tumor and normal tissue evidence by stable Ensembl gene ID.

    Parameters
    ----------
    cancer_id : str
        OncoTree code from resolve_cancer().
    ensembl_ids : iterable of str
        Stable gene IDs selected from load_specificity().
    data_dir : pathlib.Path
        Output directory of tools.data_processors.
    min_samples : int
        Provisional minimum assessed cases for interpreting tumor staining counts.

    Returns
    -------
    dict
        Example with abbreviated result fields::

            {"ENSG00000000001": {"protein_support": "supported",
                                "hpa_tumor_detected_count": 6,
                                "hpa_highest_normal_level": "Low"}}
    """
    if (isinstance(min_samples, bool) or int(min_samples) != min_samples
            or min_samples < 1):
        raise ValueError(
            "Use a positive integer for the minimum HPA sample count")
    ids = sorted(set(ensembl_ids))
    if not ids:
        return {}
    directory = Path(data_dir)
    cohort_map = json.loads(
        (directory / "cancer_cohort_mapping.json").read_text())
    cohort = cohort_map["cancers"].get(cancer_id.strip().upper(), {})
    category = cohort.get("hpa_category")
    keys = [("ensembl_id", "in", ids)]
    filters = [keys + [("measurement_type", "==", "normal_ihc")]]
    if category:
        filters.append(keys + [
            ("measurement_type", "==", "cancer_ihc"),
            ("tissue_or_cancer_type", "==", category),
        ])
    columns = [
        "ensembl_id", "measurement_type", "tissue_or_cancer_type", "cell_type",
        "expression_level", "reliability", "gene_identity", "source", *STAINING,
    ]
    evidence = pd.read_parquet(directory / "protein_expression_evidence.parquet",
                               columns=columns, filters=filters)

    # Preserve identifier discrepancies for review without using them as support.
    usable = evidence["gene_identity"].eq("source_ensembl_id")
    conflicting = evidence["gene_identity"].eq("symbol_discrepancy")
    tumor = evidence.loc[usable &
                         evidence["measurement_type"].eq("cancer_ihc")]
    normal = evidence.loc[
        usable & evidence["measurement_type"].eq("normal_ihc")
        & evidence["reliability"].isin(ACCEPTED_RELIABILITY)
        & evidence["expression_level"].isin(EXPRESSION_RANK)
    ]
    tumor_by_id = dict(tuple(tumor.groupby("ensembl_id", sort=False)))
    normal_by_id = dict(tuple(normal.groupby("ensembl_id", sort=False)))
    conflicts = evidence.loc[conflicting, "ensembl_id"].value_counts()

    results = {}
    for gene in ids:
        normal_rows = normal_by_id.get(gene)
        highest = None
        expressing = []
        normal_count = 0
        if normal_rows is not None:
            normal_count = len(normal_rows)
            highest = max(
                normal_rows["expression_level"], key=EXPRESSION_RANK.get)
            records = normal_rows.loc[
                normal_rows["expression_level"].ne("Not detected"),
                ["tissue_or_cancer_type", "cell_type", "expression_level",
                 "reliability", "source"],
            ]
            expressing = records.astype(object).where(records.notna(), None).to_dict(
                "records"
            )

        # HPA cancer categories can be broader than the TCGA/OncoTree cohort.
        tumor_rows = tumor_by_id.get(gene)
        detected = assessed = None
        support = "rna_only"
        if tumor_rows is not None:
            counts = tumor_rows[list(STAINING)].drop_duplicates()
            if len(counts) == 1 and counts.notna().all(axis=None):
                counts = counts.iloc[0]
                if (counts >= 0).all():
                    detected = int(sum(counts[column]
                                   for column in STAINING[:3]))
                    assessed = detected + int(counts[STAINING[-1]])
                    if assessed >= min_samples:
                        support = "supported" if detected else "discordant"

        results[gene] = {
            "protein_support": support,
            "hpa_category": category,
            "hpa_category_scope": cohort.get("hpa_category_scope"),
            "hpa_tumor_sample_count": assessed,
            "hpa_tumor_detected_count": detected,
            "hpa_highest_normal_level": highest,
            "hpa_normal_ihc_row_count": normal_count,
            "hpa_expressing_normal_cells": expressing,
            "hpa_symbol_discrepancy_count": int(conflicts.get(gene, 0)),
        }
    return results


def assess_protein_expression(target, cancer, data_dir, *, min_samples=3):
    """Retrieve contextual HPA evidence for a resolved target and cancer.

    Parameters
    ----------
    target : dict
        Shared resolver output with a stable Ensembl gene ID.
    cancer : dict
        Cancer record from resolve_cancer() with its OncoTree cancer_id.
    data_dir : pathlib.Path
        Processor output directory passed to load_protein_expression().
    min_samples : int
        Provisional minimum HPA sample count passed to load_protein_expression().

    Returns
    -------
    dict
        For example, {"ensembl_id": "ENSG00000000001", "cancer_id": "LUAD",
        "protein_support": "rna_only", "hpa_tumor_sample_count": None}.
    """
    gene = target.get("ensembl_id")
    if gene:
        gene = gene.partition(".")[0]
    cancer_id = cancer["cancer_id"].strip().upper()
    identity = {"ensembl_id": gene, "cancer_id": cancer_id}
    if not gene:
        return {
            **identity, "protein_support": "rna_only", "hpa_tumor_sample_count": None,
        }
    evidence = load_protein_expression(
        cancer_id, [gene], data_dir, min_samples=min_samples
    )
    return {**identity, **evidence[gene]}
