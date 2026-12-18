"""Assess shared HPA compartments for a resolved protein pair."""

import re
from pathlib import Path

import pandas as pd


LOCATION_COLUMNS = {
    "main_location": "main",
    "additional_location": "additional",
    "extracellular_location": "extracellular",
}
RELIABLE = {"Enhanced", "Supported", "Approved"}
BROAD_COMPARTMENTS = {
    "Nucleus": {"Nucleoplasm", "Nucleoli", "Nucleoli fibrillar center",
                "Nuclear bodies", "Nuclear speckles", "Nuclear membrane"},
    "Cytoplasm": {"Cytosol"},
}


def load_localization(ensembl_ids, data_dir):
    """Read HPA localization evidence for stable gene IDs.

    Parameters
    ----------
    ensembl_ids : iterable of str
        Stable Ensembl IDs from resolved targets.
    data_dir : path-like
        Directory written by tools.data_processors.

    Returns
    -------
    dict
        Example: {"ENSG00000000001": [{"compartment": "Nucleoplasm",
        "role": "main", "reliability": "Supported", "go_id": "GO:0005654"}]}.
    """
    genes = sorted(set(filter(None, ensembl_ids)))
    if not genes:
        return {}
    columns = [
        "ensembl_id", "gene_identity", "reliability", "go_cellular_component",
        "enhanced_location", "supported_location", "approved_location",
        "uncertain_location", *LOCATION_COLUMNS, "source",
    ]
    frame = pd.read_parquet(
        Path(data_dir) / "protein_expression_evidence.parquet",
        columns=columns,
        filters=[
            ("ensembl_id", "in", genes),
            ("measurement_type", "==", "subcellular_localization"),
        ],
    ).fillna("")
    records = {gene: [] for gene in genes}
    for row in frame.to_dict("records"):
        go_ids = dict(re.findall(
            r"(?:^|;)\s*([^;]+?)\s*\((GO:\d+)\)",
            row["go_cellular_component"],
        ))
        levels = {
            value.strip(): reliability
            for reliability in (
                "Enhanced", "Supported", "Approved", "Uncertain",
            )
            for value in row[f"{reliability.lower()}_location"].split(";")
            if value.strip()
        }
        # Keep each source location with its own reliability when available.
        for column, role in LOCATION_COLUMNS.items():
            for compartment in map(str.strip, row[column].split(";")):
                if compartment:
                    records[row["ensembl_id"]].append({
                        "compartment": compartment,
                        "role": role,
                        "reliability": levels.get(
                            compartment, row["reliability"]
                        ),
                        "go_id": go_ids.get(compartment),
                        "gene_identity": row["gene_identity"],
                        "source": row["source"],
                    })
    return records


def assess_spatial_codistribution(target_a, target_b, data_dir, *,
                                 localization=None):
    """Score exact and broad compartment matches from HPA annotations.

    Parameters
    ----------
    target_a, target_b : dict
        Target resolver records with Ensembl IDs.
    data_dir : path-like
        Directory passed to load_localization().
    localization : dict or None
        Optional batch result from load_localization() for both genes.

    Returns
    -------
    dict
        Example: {"spatial_score": 2, "spatial_match": "shared_compartment",
        "shared_compartments": ["Nucleoplasm"]}.
    """
    genes = [
        (target.get("ensembl_id") or "").partition(".")[0]
        for target in (target_a, target_b)
    ]
    evidence = localization
    if evidence is None:
        evidence = load_localization(genes, data_dir)
    first, second = (evidence.get(gene, []) for gene in genes)
    a, b = (
        {item["compartment"] for item in records
         if item["reliability"] in RELIABLE
         and item["gene_identity"] == "source_ensembl_id"}
        for records in (first, second)
    )
    shared = a & b
    specific = shared - BROAD_COMPARTMENTS.keys()
    broad = {
        parent for parent, members in BROAD_COMPARTMENTS.items()
        if (parent in a and members & b) or (parent in b and members & a)
    } | (shared & BROAD_COMPARTMENTS.keys())

    # Preserve uncertain annotations in the payload while scoring vetted ones.
    score, match = None, "unknown"
    if specific:
        score, match = 2, "shared_compartment"
    elif broad:
        score, match = 1, "broad_overlap"
    elif a and b:
        score, match = 0, "no_observed_overlap"
    return {
        "ensembl_id_a": genes[0] or None,
        "ensembl_id_b": genes[1] or None,
        "spatial_score": score,
        "spatial_match": match,
        "shared_compartments": sorted(shared),
        "broad_compartments": sorted(broad),
        "localization_a": first,
        "localization_b": second,
    }
