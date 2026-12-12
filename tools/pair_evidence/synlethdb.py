"""Retrieve cancer-seeded synthetic-lethality records from SynLethDB."""

from collections.abc import Callable, Iterable
import math
import re

import requests

from ..cancer_resolution.depmap import (
    index_cell_line_names,
    normalize_cell_line,
)


API = "https://api2.synlethdb.com/api"
VERSION = "3.0"
DISEASE_RELATION = "Gene_associatedWith_Disease"
EXPERIMENTAL_SOURCES = {"CRISPR/CRISPRi", "RNAi", "Drug inhibition"}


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
    """
    response = session.get(f"{API}{route}", params=params, timeout=(5, 15))
    response.raise_for_status()
    return response.json()


def _graph_seeds(
    session: requests.Session, cancer: dict
) -> list[tuple[str, str]]:
    """Look for disease-associated seeds in the public graph response.

    Parameters
    ----------
    session : requests.Session
        HTTP session for graph requests.
    cancer : dict
        Resolved cancer name and aliases.

    Returns
    -------
    list of tuple
        Gene symbols and the source disease ID for each association.
    """
    # Use the resolved OncoTree name and aliases as candidate node names.
    # For example, MEL supplies Melanoma through the OncoTree catalog.
    names = (cancer["name"], *cancer.get("aliases", []))
    # SynLethDB matches node names exactly. Try each original spelling and
    # its case-folded form, such as Melanoma and melanoma, once each.
    stored_names = dict.fromkeys(
        variant for name in names for variant in (name, name.casefold())
    )
    for name in stored_names:
        graph = _get_json(
            session, "/find/", name=name, steps=1,
            cancer_types=DISEASE_RELATION,
        )
        if not isinstance(graph, dict):
            raise ValueError("Expected a SynLethDB graph object.")
        nodes = {node["id"]: node for node in graph["nodes"]}
        # Require a disease or cancer node with the requested name.
        # For example, Melanoma can also label a phenotype node.
        diseases = {
            node_id: node["properties"].get("id") or name
            for node_id, node in nodes.items()
            if {"Disease", "Cancer"}.intersection(node["labels"])
            and node["properties"]["name"] == name
        }
        seeds = set()
        for edge in graph["edges"]:
            if edge["type"] != DISEASE_RELATION or edge["end"] not in diseases:
                continue
            gene = nodes.get(edge["start"], {})
            if "Gene" in gene.get("labels", []):
                seeds.add((gene["properties"]["name"], diseases[edge["end"]]))
        if seeds:
            return sorted(seeds)
    return []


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
    """
    name = re.sub(r"_D\d+$", "", value.strip(), flags=re.IGNORECASE)
    return " ".join(re.findall(r"[^\W_]+", name.casefold()))


def _evidence(edge, disease_ids, seed_gene, cancer_keys, model_names) -> dict:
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
        Scoped DepMap IDs by normalized cell-line name.

    Returns
    -------
    dict
        Evidence with database confidence and seed provenance.
    """
    cancers = (edge.get("cancers") or "").strip()
    cell_lines = (edge.get("cell_lines") or "").strip()
    labels = [
        label.strip() for label in cell_lines.split(";") if label.strip()
    ]
    matched_ids = set()
    for label in labels:
        ids = model_names.get(normalize_cell_line(label), set())
        if len(ids) == 1:
            matched_ids.update(ids)
    matches_context = bool(matched_ids) or any(
        _cancer_key(name) in cancer_keys for name in cancers.split(";")
    )
    source = edge.get("rel_source") or ""
    if edge["relation"] == "Computed_SL":
        evidence_type = "prediction"
    elif source in EXPERIMENTAL_SOURCES:
        evidence_type = source
    else:
        evidence_type = "database association"
    score = edge.get("score")
    confidence = float(score) if score not in ("", None) else None
    if confidence is not None and not math.isfinite(confidence):
        confidence = None
    direct = (
        matches_context
        and edge["relation"] == "SL"
        and source in EXPERIMENTAL_SOURCES
    )
    return {
        "gene_a": edge["x_name"],
        "gene_b": edge["y_name"],
        "evidence_type": evidence_type,
        "cancer_match": "direct" if direct else "indirect",
        "reported_cancer": cancers or None,
        "cell_line": cell_lines or None,
        "depmap_id": (
            next(iter(matched_ids))
            if len(labels) == 1 and len(matched_ids) == 1 else None
        ),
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
        Resolved cancer record with name, code, aliases, and descendant codes.
    cell_models : list of dict
        Scoped DepMap cell models for experimental context matching.
    seed_lookup : callable, optional
        Configured cancer-to-gene lookup returning (symbol, disease ID)
        pairs. The default checks the SynLethDB graph, whose public
        expansion is bounded and follows outgoing edges.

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
                "gene_a": "BRCA1", "gene_b": "PARP2",
                "cancer_match": "indirect", "confidence_score": 0.87,
                "synergy_score": None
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
    errors = []
    with requests.Session() as session:
        try:
            seeds = (
                _graph_seeds(session, cancer)
                if seed_lookup is None else seed_lookup(cancer)
            )
            by_gene = {}
            for symbol, disease_id in seeds:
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
                            edge, disease_ids, gene, cancer_keys, model_names
                        ))
            except (
                requests.RequestException, ValueError, KeyError, TypeError,
            ) as exc:
                errors.append(f"{gene}: {exc}")

    report["record_count"] = len(records)
    if errors:
        report.update(status="error", message=" | ".join(errors))
    elif records:
        report["status"] = "ok"
    return result
