"""Retrieve cancer-seeded synthetic-lethality records from SynLethDB."""

from collections.abc import Callable, Iterable
import math
import re

import requests

from ..cancer_resolution.depmap import (
    index_cell_line_names,
    normalize_cell_line,
)
from .seed import find_seed_genes


API = "https://api2.synlethdb.com/api"
VERSION = "3.0"
EXPERIMENTAL_SOURCES = {
    "CRISPR/CRISPRi", "RNAi", "RNAi Screen", "GenomeRNAi",
    "Drug inhibition", "High Throughput",
}


def _get_json(session: requests.Session, route: str, **params):
    """Fetch one response using the public SynLethDB REST API.

    Parameters
    ----------
    session : requests.Session
        HTTP session reused for the lookup.
    route : str
        Endpoint path relative to the API base URL.
    **params
        GET query parameters.

    Returns
    -------
    object
        Decoded JSON response.

    Examples
    --------
    An abbreviated partner response::

        [{"x_name": "BRAF", "y_name": "PARTNER", "relation": "SL"}]
    """
    response = session.get(f"{API}{route}", params=params, timeout=(5, 15))
    response.raise_for_status()
    return response.json()


def _cancer_key(value: str) -> str:
    """Normalize a cancer annotation for exact context matching.

    Parameters
    ----------
    value : str
        Name, code, or SynLethDB annotation with a MeSH suffix.

    Returns
    -------
    str
        Case-folded words with punctuation normalized.

    Examples
    --------
    >>> _cancer_key("Melanoma_D008545")
    'melanoma'
    """
    name = re.sub(r"_D\d+$", "", value.strip(), flags=re.IGNORECASE)
    return " ".join(re.findall(r"[^\W_]+", name.casefold()))


def _evidence(
    edge, disease_ids, seed_gene, cancer_keys, model_names, models_by_id,
    scoped_model_ids,
) -> dict:
    """Convert a SynLethDB edge into a normalized evidence record.

    Parameters
    ----------
    edge : dict
        Raw result from the gene-to-partner endpoint.
    disease_ids : set of str
        Source disease identifiers associated with the seed gene.
    seed_gene : str
        Gene submitted to SynLethDB.
    cancer_keys : set of str
        Normalized names and codes in the cancer scope.
    model_names : dict of str to set of str
        Output of index_cell_line_names() for the supplied DepMap models.
    models_by_id : dict of str to dict
        Models from find_cell_models() indexed by DepMap ID.
    scoped_model_ids : set of str
        DepMap IDs in the selected OncoTree scope.

    Returns
    -------
    dict
        Evidence with database confidence, cell lines, and seed provenance.

    Examples
    --------
    Abbreviated result for an edge reported in two cell lines::

        {
            "gene_a": "GENE_ID1",
            "gene_b": "GENE_ID2",
            "cell_line": "CELL_LINE1;CELL_LINE2",
            "depmap_id": None,
            "cell_lines": [
                {"name": "CELL_LINE1", "depmap_id": "ACH-000001",
                 "oncotree_code": "MEL"},
                {"name": "CELL_LINE2", "depmap_id": None,
                 "oncotree_code": None},
            ],
        }
    """
    cancers = (edge.get("cancers") or "").strip()
    reported_lines = (edge.get("cell_lines") or "").strip()
    labels = dict.fromkeys(
        label.strip() for label in reported_lines.split(";") if label.strip()
    )
    cell_lines = []
    # Keep every reported label. Assign a DepMap ID only on a unique match.
    for label in labels:
        ids = model_names.get(normalize_cell_line(label), set())
        model_id = label.upper() if label.upper() in models_by_id else (
            next(iter(ids)) if len(ids) == 1 else None
        )
        model = models_by_id.get(model_id, {})
        cell_lines.append({
            "name": label,
            "depmap_id": model_id,
            "oncotree_code": model.get("oncotree_code"),
        })

    # A mapped model from another cancer still provides context for
    # specificity, but it cannot establish direct evidence in this scope.
    matches_context = any(
        line["depmap_id"] in scoped_model_ids for line in cell_lines
    ) or any(
        _cancer_key(name) in cancer_keys for name in cancers.split(";")
    )
    sources = [
        source.strip() for source in (edge.get("rel_source") or "").split(";")
        if source.strip()
    ]
    experimental = next(
        (source for source in sources if source in EXPERIMENTAL_SOURCES), None
    )
    if edge["relation"] == "Computed_SL":
        evidence_type = "prediction"
    elif experimental:
        evidence_type = experimental
    else:
        evidence_type = "database association"
    score = edge.get("score")
    confidence = float(score) if score not in ("", None) else None
    if confidence is not None and not math.isfinite(confidence):
        confidence = None
    direct = (
        matches_context
        and edge["relation"] == "SL"
        and experimental is not None
    )
    genes = (edge["x_name"], edge["y_name"])
    gene_keys = [gene.strip().casefold() for gene in genes]
    seed_key = seed_gene.strip().casefold()
    partner = (
        genes[1 - gene_keys.index(seed_key)]
        if gene_keys.count(seed_key) == 1 else None
    )
    return {
        "gene_a": edge["x_name"],
        "gene_b": edge["y_name"],
        "evidence_type": evidence_type,
        "evidence_sources": sources,
        "cancer_match": "direct" if direct else "indirect",
        "reported_cancer": cancers or None,
        "cell_line": reported_lines or None,
        "depmap_id": (
            cell_lines[0]["depmap_id"] if len(cell_lines) == 1 else None
        ),
        "cell_lines": cell_lines,
        "synergy_score": None,
        "score_method": None,
        "confidence_score": confidence,
        "p_value": None,
        "fdr": None,
        "references": [{
            "source_database": "SynLethDB",
            "source_version": VERSION,
            "source_record_id": str(edge["edge_index"]),
            "pmid_doi": edge.get("pubmed_ids") or None,
            "seed_gene": seed_gene,
            "partner_gene": partner,
            "seed_disease_id": disease_id,
        } for disease_id in sorted(disease_ids)],
    }


def search_synlethdb(
    cancer: dict,
    cell_models: list[dict],
    *,
    seed_lookup: Callable[[dict], Iterable[tuple[str, str]]] | None = None,
) -> dict:
    """Query the public SynLethDB API for partners of cancer-associated genes.

    Parameters
    ----------
    cancer : dict
        The Cancer record returned by resolve_cancer().
    cell_models : list of dict
        DepMap records in the format returned by find_cell_models().
        Additional models may be supplied to map cell lines from other
        cancers. The Cancer record defines which models are in scope.
    seed_lookup : callable, optional
        Configured cancer-to-gene lookup returning (symbol, disease ID)
        pairs. The default is seed.find_seed_genes(), which queries Open
        Targets for up to five associations.

    Returns
    -------
    dict
        Evidence records and a source report. Partner requests use GET
        and return complete arrays under the current REST contract.

    Examples
    --------
    The shape of an indirect match, with record fields abbreviated::

        {
            "records": [{
                "gene_a": "GENE_ID1", "gene_b": "GENE_ID2",
                "cancer_match": "indirect", "confidence_score": 0.87,
                "synergy_score": None,
                "cell_lines": [{
                    "name": "CELL_LINE1", "depmap_id": "ACH-000001",
                    "oncotree_code": "OTHER_CANCER_CODE",
                }],
                "references": [{
                    "source_database": "SynLethDB",
                    "seed_gene": "GENE_ID1",
                    "seed_disease_id": "DISEASE_ID1",
                }]
            }],
            "report": {
                "status": "ok", "record_count": 1, "message": None,
                "unmatched_cell_lines": []
            }
        }
    """
    records = []
    report = {
        "status": "empty", "record_count": 0, "message": None,
        "unmatched_cell_lines": [],
    }
    result = {"records": records, "report": report}
    # These keys match cancer annotations on returned partner evidence.
    cancer_keys = {
        _cancer_key(value) for value in (
            cancer["name"], cancer["cancer_id"], *cancer.get("aliases", []),
            *cancer.get("descendant_codes", []),
        ) if value
    }
    model_names = index_cell_line_names(cell_models)
    models_by_id = {model["depmap_id"]: model for model in cell_models}
    cancer_codes = {cancer["cancer_id"], *cancer.get("descendant_codes", [])}
    scoped_model_ids = {
        model_id for model_id, model in models_by_id.items()
        if model.get("oncotree_code", cancer["cancer_id"]) in cancer_codes
    }
    errors = []
    with requests.Session() as session:
        try:
            # Use Open Targets for the cancer-to-gene step. Keep the
            # injected provider available for alternate sources and tests.
            lookup = find_seed_genes if seed_lookup is None else seed_lookup
            by_gene = {}
            for symbol, disease_id in lookup(cancer):
                by_gene.setdefault(symbol, set()).add(disease_id)
        except (
            requests.RequestException, ValueError, KeyError, TypeError,
        ) as exc:
            report.update(status="error", message=f"Seed lookup failed: {exc}")
            return result
        if not by_gene:
            report.update(
                status="no_coverage",
                message="The seed lookup returned no cancer-associated genes.",
            )
            return result
        for gene, disease_ids in sorted(by_gene.items()):
            try:
                edges = _get_json(session, "/search_sl", gene=gene)
                if not isinstance(edges, list):
                    raise ValueError("Expected a SynLethDB edge array.")
                for edge in edges:
                    if edge["relation"] in {"SL", "Computed_SL"}:
                        records.append(_evidence(
                            edge, disease_ids, gene, cancer_keys, model_names,
                            models_by_id, scoped_model_ids,
                        ))
            except (
                requests.RequestException, ValueError, KeyError, TypeError,
            ) as exc:
                errors.append(f"{gene}: {exc}")

    report["record_count"] = len(records)
    report["unmatched_cell_lines"] = sorted({
        line["name"] for record in records for line in record["cell_lines"]
        if line["depmap_id"] is None
    })
    if errors:
        report.update(status="error", message=" | ".join(errors))
    elif records:
        report["status"] = "ok"
    return result
