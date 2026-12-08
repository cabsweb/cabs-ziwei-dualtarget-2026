"""Protein target safety adapter for the screening workflow."""

from ..safety.judge import A3_POINTS
from ..safety.run_for_targetcheckup import run


def assess_target_safety(target, disease=None):
    """Assess a resolved target, optionally using the cancer ontology term."""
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
    })
    flags = result.get("red_flags", [])
    items = result.get("a3_items", {})
    concern = flags or any(
        item["points"] is not None and item["points"] < A3_POINTS[name]
        for name, item in items.items()
    )
    if concern:
        safety_status = "Concern identified"
    elif result["status"] != "ok" or any(item["status"] != "ok" for item in items.values()):
        safety_status = "Insufficient evidence"
    else:
        safety_status = "No concern identified"
    return {
        **result,
        "target_id": target_id,
        "safety_score": None,
        "safety_status": safety_status,
        "red_flags": flags,
        "findings": result.get("findings", {}),
        "exclusion_reason": None,
    }
