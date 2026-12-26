"""Rank merged synthetic lethality pairs by evidence in the queried cancer."""

from collections.abc import Callable
from pathlib import Path

import requests

from ..cancer_resolution.depmap import (
    index_cell_line_names,
    normalize_cell_line,
)
from .seed import load_disease_associations
from .synlethdb import EXPERIMENTAL_SOURCES


MATCH_TIERS = {
    "experimental": 1,
    "computational": 2,
    "other": 3,
}


def _matching_models(record, model_names, scoped_ids):
    """Find reported models in the resolved cancer scope.

    Parameters
    ----------
    record : dict
        One merged observation from merge_synergy().
    model_names : dict of str to set of str
        Normalized aliases from index_cell_line_names().
    scoped_ids : set of str
        DepMap IDs from find_cell_models() in the query cancer scope.

    Returns
    -------
    set of str
        Matched DepMap model IDs.

    Examples
    --------
    >>> _matching_models({"depmap_id": "ACH-000219"}, {}, {"ACH-000219"})
    {'ACH-000219'}
    """
    # Prefer the model IDs already assigned by the evidence adapters.
    lines = record.get("cell_lines")
    if lines:
        return {line.get("depmap_id") for line in lines} & scoped_ids
    if record.get("depmap_id"):
        return {record["depmap_id"]} & scoped_ids

    # Resolve legacy labels only when the alias identifies a unique model.
    matched = set()
    for label in (record.get("cell_line") or "").split(";"):
        model_id = label.strip().upper()
        if model_id in scoped_ids:
            matched.add(model_id)
            continue
        ids = model_names.get(normalize_cell_line(label), set())
        if len(ids) == 1:
            matched.update(ids & scoped_ids)
    return matched


def _partner_queries(pair):
    """Collect disease and partner identifiers from each seed orientation.

    Parameters
    ----------
    pair : dict
        Resolved target pair from merge_synergy().

    Returns
    -------
    list of tuple
        Sorted unique triples of Open Targets disease ID, partner symbol,
        and Ensembl gene ID. An empty ID denotes an unmapped partner.

    Examples
    --------
    An abbreviated result for a resolved partner::

        [("MONDO_0005105", "BRAF", "ENSG00000157764")]
    """
    # Index both targets so source aliases can resolve to stable gene IDs.
    targets = {}
    for target in (pair["target_a"], pair["target_b"]):
        for symbol in (
            target.get("query"), target.get("gene_symbol"),
            *target.get("aliases", []),
        ):
            if symbol:
                key = symbol.strip().casefold()
                targets.setdefault(key, []).append(target)

    # Recover the partner from the reference or the original gene symbols.
    queries = set()
    for record in pair["evidence"]:
        for ref in record.get("references", []):
            seed = (ref.get("seed_gene") or "").strip().casefold()
            disease_id = ref.get("seed_disease_id")
            if not (seed and disease_id):
                continue
            partner = ref.get("partner_gene")
            if not partner:
                genes = [record["gene_a"], record["gene_b"]]
                keys = [gene.strip().casefold() for gene in genes]
                if keys.count(seed) != 1:
                    continue
                partner = genes[1 - keys.index(seed)]
            key = partner.strip().casefold()
            candidates = targets.get(key, [])
            if candidates and all(
                target == candidates[0] for target in candidates
            ):
                target = candidates[0]
                symbol = target.get("gene_symbol") or partner
                ensembl_id = target.get("ensembl_id")
            else:
                symbol, ensembl_id = partner, None
            queries.add((disease_id, symbol.strip().upper(), ensembl_id or ""))
    return sorted(queries)


def rank_sl_pairs(
    cancer: dict,
    cell_models: list[dict],
    pairs: list[dict],
    *,
    association_lookup: Callable[[str], dict | None] | None = None,
    data_dir: str | Path | None = None,
    progress: Callable[[str], None] | None = None,
) -> list[dict]:
    """Annotate and rank pairs from merge_synergy without mutating inputs.

    Parameters
    ----------
    cancer : dict
        Cancer record from resolve_cancer() with its OncoTree scope.
    cell_models : list of dict
        DepMap records from find_cell_models(). Additional models can
        help disambiguate aliases.
    pairs : list of dict
        Resolved pairs from merge_synergy().
    association_lookup : callable, optional
        Replacement for load_disease_associations(). Takes a disease ID
        and returns positive direct scores keyed by Ensembl ID and
        case-folded approved symbol, or None if the disease is unavailable.
    data_dir : str or pathlib.Path, optional
        Output directory of tools.data_processors. When supplied, assess
        both targets using the processed Xena cohort for the query cancer.
    progress : callable or None, optional
        Receives occasional progress messages during ranking.

    Returns
    -------
    list of dict
        Pairs ordered by cancer-context tier, confirmed specificity of
        both targets when assessed, partner score, and pair ID.

    Examples
    --------
    A pair with matched experimental evidence, shown with abbreviated
    target and evidence fields::

        [{
            "pair_id": "P12345:Q67890",
            "cancer_context": {
                "tier": 1,
                "cell_line_status": "matched",
                "matched_evidence": [{
                    "evidence_index": 0,
                    "depmap_ids": ["ACH-000219"],
                    "category": "experimental",
                }],
                "partner_associations": [],
                "best_partner_association_score": None,
            },
        }]
    """
    # Load the expression cohort once for all pairs in the ranking.
    cohort = None
    if data_dir is not None and pairs:
        from ..specificity.xena import assess_specificity, load_specificity

        cohort = load_specificity(cancer["cancer_id"], data_dir).set_index(
            "ensembl_id", drop=False
        )

    # Include the selected cancer and all of its OncoTree descendants.
    scope = {cancer["cancer_id"], *cancer.get("descendant_codes", [])}
    scoped_ids = {
        model["depmap_id"] for model in cell_models
        if model.get("oncotree_code", cancer["cancer_id"]) in scope
    }
    model_names = index_cell_line_names(cell_models)
    lookup = (
        load_disease_associations
        if association_lookup is None else association_lookup
    )
    cache = {}
    specificity = {}
    ranked = []
    for number, pair in enumerate(pairs, 1):
        if progress and (number == 1 or number % 250 == 0):
            progress(f"Ranking SL pairs ({number:,}/{len(pairs):,})")
        # Rank the evidence attached to each matched model.
        matches = []
        reported_lines = False
        for index, record in enumerate(pair["evidence"]):
            # Keep the evidence index for matches. Any reported label or
            # model ID sets this flag for the rest of the pair's records.
            # This distinguishes unmatched models from unavailable labels.
            reported_lines |= bool(
                record.get("cell_line")
                or record.get("cell_lines")
                or record.get("depmap_id")
            )
            model_ids = _matching_models(record, model_names, scoped_ids)
            if not model_ids:
                continue
            evidence_type = record.get("evidence_type")
            if (
                evidence_type in EXPERIMENTAL_SOURCES
                or evidence_type == "direct double perturbation"
            ):
                category = "experimental"
            elif evidence_type == "prediction":
                category = "computational"
            else:
                category = "other"
            matches.append({
                "evidence_index": index,
                "depmap_ids": sorted(model_ids),
                "category": category,
            })

        associations = []
        best_score = None
        if matches:
            tier = min(MATCH_TIERS[match["category"]] for match in matches)
        else:
            # Share each disease lookup across all unmatched partners.
            for disease_id, symbol, ensembl_id in _partner_queries(pair):
                if disease_id not in cache:
                    try:
                        scores = lookup(disease_id)
                        cache[disease_id] = (scores, None)
                    except (
                        requests.RequestException, ValueError, KeyError,
                        TypeError,
                    ) as exc:
                        cache[disease_id] = (None, str(exc))
                scores, error = cache[disease_id]
                score = None
                if scores is None:
                    status = (
                        "error" if error is not None else "disease_unavailable"
                    )
                else:
                    key = ensembl_id or symbol.casefold()
                    score = scores.get(key)
                    status = (
                        "associated" if score is not None
                        else "no_known_association"
                    )
                associations.append({
                    "disease_id": disease_id,
                    "partner_gene": symbol,
                    "ensembl_id": ensembl_id or None,
                    "score": score,
                    "status": status,
                    "message": error,
                })
            best_score = max(
                (row["score"] for row in associations
                 if row["score"] is not None),
                default=None,
            )
            tier = 4 if best_score is not None else 5

        result = {**pair, "cancer_context": {
            "tier": tier,
            "cell_line_status": (
                "matched" if matches
                else "unmatched" if reported_lines else "unavailable"
            ),
            "matched_evidence": matches,
            "partner_associations": associations,
            "best_partner_association_score": best_score,
        }}
        if cohort is not None:
            # Reuse genes shared by several pairs while keeping both assessments.
            for side in ("target_a", "target_b"):
                target = pair[side]
                gene_id = target.get("ensembl_id")
                if gene_id not in specificity:
                    specificity[gene_id] = assess_specificity(
                        target, cancer, data_dir, cohort=cohort
                    )
            expression_a = specificity[pair["target_a"].get("ensembl_id")].copy()
            expression_b = specificity[pair["target_b"].get("ensembl_id")].copy()
            decisions = (
                expression_a["is_specific"], expression_b["is_specific"],
            )
            both_specific = None
            if False in decisions:
                both_specific = False
            elif decisions == (True, True):
                both_specific = True
            result["expression_specificity"] = {
                "target_a": expression_a,
                "target_b": expression_b,
                "both_targets_specific": both_specific,
            }

        ranked.append(result)

    # Python compares tuple keys from left to right, with lower values first.
    return sorted(ranked, key=lambda pair: (
        pair["cancer_context"]["tier"],
        # Within a tier, confirmed pairs get False and sort before True.
        # When expression is disabled, this key is False for every pair.
        (
            cohort is not None
            and not pair["expression_specificity"]["both_targets_specific"]
        ),
        # Negate the score so higher scores come first. Pair ID breaks ties.
        -(pair["cancer_context"]["best_partner_association_score"] or 0),
        pair["pair_id"],
    ))
