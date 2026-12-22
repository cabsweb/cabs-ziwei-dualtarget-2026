"""Join the safety-screen outputs and run existing-degrader lookup."""

from .degrader_search.degraders import (
    classify_coverage,
    find_degraders,
    find_dual_degraders,
    load_degrader_catalog,
)
from .literature.literature import search_literature as search_candidate_literature


def merge_candidate_pairs(eligible_pairs, eligible_orientations):
    """Group eligible observations by cancer and unordered protein pair.

    Parameters
    ----------
    eligible_pairs : list of dict
        The eligible_pairs output of screen_sl_safety().
    eligible_orientations : list of dict
        The eligible_orientations output of screen_riptac_safety().

    Returns
    -------
    list of dict
        Example: [{"cancer_id": "LUAD", "pair_id": "P12345:Q67890",
        "target_a": {"uniprot_id": "P12345"},
        "target_b": {"uniprot_id": "Q67890"}, "discovery_pathway": "SL",
        "sl_pairs": [{"pair_id": "P12345:Q67890"}],
        "riptac_orientations": []}]. Source records retain their original
        target roles, ranking evidence and safety assessments.
    """
    candidates = {}
    pathways = (
        (eligible_pairs, "sl_pairs", "target_a", "target_b"),
        (eligible_orientations, "riptac_orientations", "anchor", "effector"),
    )
    for records, pathway, first, second in pathways:
        for record in records:
            # Reject unscreened records and records with an exclusion reason.
            safety = record.get("safety")
            if safety is None or "exclusion_reason" not in safety:
                raise ValueError("Pass the eligible outputs of the safety screens.")
            if safety["exclusion_reason"] is not None:
                raise ValueError("Safety-excluded records cannot enter degrader lookup.")

            target_a, target_b = sorted(
                (record[first], record[second]), key=lambda target: target["uniprot_id"]
            )
            pair_id = ":".join((target_a["uniprot_id"], target_b["uniprot_id"]))
            key = (record["cancer_id"], pair_id)
            candidate = candidates.setdefault(key, {
                "cancer_id": key[0],
                "pair_id": pair_id,
                "target_a": target_a,
                "target_b": target_b,
                "sl_pairs": [],
                "riptac_orientations": [],
            })
            candidate[pathway].append(record)

    for candidate in candidates.values():
        if candidate["sl_pairs"] and candidate["riptac_orientations"]:
            candidate["discovery_pathway"] = "both"
        else:
            candidate["discovery_pathway"] = (
                "SL" if candidate["sl_pairs"] else "RIPTAC-like"
            )
    return list(candidates.values())


def search_candidate_degraders(
    eligible_pairs, eligible_orientations, *, raw_dir="data/raw", crosswalk=None
):
    """Look up existing degraders for both proteins in each eligible pair.

    Parameters
    ----------
    eligible_pairs : list of dict
        The eligible_pairs output of screen_sl_safety().
    eligible_orientations : list of dict
        The eligible_orientations output of screen_riptac_safety().
    raw_dir : str or pathlib.Path, optional
        Directory containing the local degrader exports.
    crosswalk : str or pathlib.Path or None, optional
        Existing HGNC-annotated JSONL crosswalk from preprocess_identifiers().
        Defaults to gene_crosswalk_hgnc.jsonl alongside the raw directory.

    Returns
    -------
    dict
        Example for empty eligible inputs:
        {"pairs": [], "targets": {}, "compounds": {}, "sources": {}}.
        Nonempty reports include pair coverage, individual compound IDs,
        and dual-degrader evidence linked to shared compound records.
    """
    pairs = merge_candidate_pairs(eligible_pairs, eligible_orientations)
    report = {"pairs": pairs, "targets": {}, "compounds": {}, "sources": {}}
    if not pairs:
        return report

    # Keep one lookup per accession across cancers and pathway orientations.
    catalog = load_degrader_catalog(raw_dir, crosswalk=crosswalk)
    report["sources"] = catalog["sources"]
    for pair in pairs:
        results = []
        for field in ("target_a", "target_b"):
            target = pair[field]
            accession = target["uniprot_id"]
            if accession not in report["targets"]:
                report["targets"][accession] = find_degraders(target, catalog)
            results.append(report["targets"][accession])
        result_a, result_b = results
        pair["coverage"] = classify_coverage(result_a, result_b)
        pair["compound_ids_a"] = list(result_a["matches"])
        pair["compound_ids_b"] = list(result_b["matches"])
        pair["dual_degraders"] = find_dual_degraders(result_a, result_b)
    report["compounds"] = {
        compound_id: catalog["compounds"][compound_id]
        for compound_id in dict.fromkeys(
            compound_id for result in report["targets"].values()
            for compound_id in result["matches"]
        )
    }
    return report
