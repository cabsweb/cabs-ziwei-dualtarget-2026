"""Protein target safety adapter for the screening workflow."""

from ..safety.judge import A3_POINTS, target_safety_score
from ..safety.run_for_targetcheckup import run


def assess_target_safety(target, disease=None, *, phewas=None):
    """Assess a resolved target, optionally using the cancer ontology term.

    Parameters
    ----------
    target : dict
        Target from resolve_targets() with its available identifiers.
    disease : dict or None, optional
        Disease context for run(), with an ontology identifier in `id`.
    phewas : dict or None, optional
        Configuration for supplemental burden sources, passed to run().

    Returns
    -------
    dict
        Target evidence, component assessments, screening status, evidence
        coverage status, and nullable safety score on a 0–10 scale.

    Examples
    --------
    An abbreviated assessment with complete component evidence::

        {"target_id": "P12345", "safety_status": "No concern identified",
         "evidence_status": "sufficient",
         "safety_score": 10.0, "red_flags": [], "exclusion_reason": None}
    """
    if target.get("found") is False or target.get("ambiguous"):
        symbol = None
    else:
        symbol = target.get("gene_symbol")
    target_id = target.get("uniprot_id") or target.get("ensembl_id") or symbol
    result = run({
        "status": "ok",
        "target": {
            "symbol": symbol,
            "ensembl": target.get("ensembl_id"),
            "uniprot": target.get("uniprot_id"),
        },
        "disease": disease,
        **({"phewas": phewas} if phewas is not None else {}),
    })
    flags = result.get("red_flags", [])
    items = result.get("a3_items", {})
    # Coverage and concern can differ when a source reports partial evidence.
    score = target_safety_score(items)
    sufficient = result["status"] == "ok" and score is not None
    concern = flags or any(
        item["points"] is not None and item["points"] < A3_POINTS[name]
        for name, item in items.items()
    )
    if concern:
        safety_status = "Concern identified"
    elif not sufficient:
        safety_status = "Insufficient evidence"
    else:
        safety_status = "No concern identified"
    return {
        **result,
        "target_id": target_id,
        "safety_score": score,
        "safety_status": safety_status,
        "evidence_status": "sufficient" if sufficient else "insufficient",
        "red_flags": flags,
        "findings": result.get("findings", {}),
        "exclusion_reason": None,
    }
