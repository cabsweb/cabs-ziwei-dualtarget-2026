"""Screen SL pairs and RIPTAC-like orientations for safety red flags."""

from ..adapters.safety import assess_target_safety


def screen_sl_safety(
    pairs: list[dict], disease: dict | None = None, *,
    phewas: dict | None = None,
) -> dict:
    """Assess both targets and exclude pairs with a genetic red flag.

    Parameters
    ----------
    pairs : list of dict
        Resolved SL pairs from rank_sl_pairs(). Each target record carries
        the UniProt accession assigned by the shared identifier resolver.
    disease : dict or None, optional
        Disease context for assess_target_safety(). Supply an Open Targets
        ontology ID in the `id` field when available.
    phewas : dict or None, optional
        Supplemental source configuration passed to assess_target_safety().

    Returns
    -------
    dict
        Annotated `eligible_pairs` and `excluded_pairs` in input order
        within each list. Each pair contains a `safety` record with both
        target assessments, the lower target score when both are scored,
        evidence coverage, attributed flags, and an exclusion reason.

    Examples
    --------
    An excluded pair with abbreviated target assessments::

        {"eligible_pairs": [], "excluded_pairs": [{
            "pair_id": "P12345:Q67890",
            "safety": {
                "target_a": {"target_id": "P12345", "red_flags": [{
                    "reason": "Harmful loss-of-function association.",
                    "evidence_ids": ["burden-1"],
                }]},
                "target_b": {"target_id": "Q67890", "red_flags": []},
                "safety_score": None,
                "evidence_status": "insufficient",
                "red_flags": [{
                    "target": "target_a", "target_id": "P12345",
                    "reason": "Harmful loss-of-function association.",
                    "evidence_ids": ["burden-1"],
                }],
                "exclusion_reason": "target_red_flag",
            },
        }]}
    """
    result = {"eligible_pairs": [], "excluded_pairs": []}
    assessments_by_accession = {}
    options = {"phewas": phewas} if phewas is not None else {}
    for pair in pairs:
        assessments = {}
        flags = []
        # Assess each protein once for this run's disease context.
        for slot in ("target_a", "target_b"):
            target = pair[slot]
            accession = target["uniprot_id"]
            if accession not in assessments_by_accession:
                assessments_by_accession[accession] = assess_target_safety(
                    target, disease=disease, **options
                )
            assessment = assessments_by_accession[accession]
            assessments[slot] = assessment
            flags.extend(
                {**flag, "target": slot, "target_id": accession}
                for flag in assessment["red_flags"]
            )

        # Use the lower score so one target cannot offset the other's risk.
        scores = [assessment.get("safety_score")
                  for assessment in assessments.values()]
        pair_score = min(scores) if None not in scores else None
        sufficient = all(
            assessment["evidence_status"] == "sufficient"
            for assessment in assessments.values()
        )
        safety = {
            **assessments,
            "safety_score": pair_score,
            "evidence_status": "sufficient" if sufficient else "insufficient",
            "red_flags": flags,
            "exclusion_reason": "target_red_flag" if flags else None,
        }
        group = "excluded_pairs" if flags else "eligible_pairs"
        result[group].append({**pair, "safety": safety})
    return result


def screen_riptac_safety(
    orientations: list[dict], disease: dict | None = None, *,
    phewas: dict | None = None
) -> dict:
    """Screen the anchor of each ranked RIPTAC-like orientation.

    Parameters
    ----------
    orientations : list of dict
        The `pairs` list returned by rank_riptac_pairs(). Orientations
        carry an anchor target record and its UniProt accession.
    disease : dict or None, optional
        Disease context for assess_target_safety(). Supply an Open Targets
        ontology ID in the `id` field when available.
    phewas : dict or None, optional
        Supplemental source configuration passed to assess_target_safety().

    Returns
    -------
    dict
        Annotated `eligible_orientations` and `excluded_orientations` in
        input order within each list. The anchor assessment determines the
        orientation's evidence coverage, safety score, and red-flag decision.

    Examples
    --------
    An eligible orientation with abbreviated evidence::

        {"eligible_orientations": [{
            "orientation_id": "LUAD:P12345>Q67890",
            "anchor_safety_status": "No concern identified",
            "safety": {
                "anchor": {"target_id": "P12345", "red_flags": [],
                           "safety_score": 10.0},
                "safety_score": 10.0,
                "evidence_status": "sufficient",
                "exclusion_reason": None,
            },
        }], "excluded_orientations": []}
    """
    result = {"eligible_orientations": [], "excluded_orientations": []}
    assessments_by_accession = {}
    options = {"phewas": phewas} if phewas is not None else {}
    for orientation in orientations:
        # Reuse the assessment when an anchor appears with many effectors.
        accession = orientation["anchor_id"]
        if accession not in assessments_by_accession:
            assessments_by_accession[accession] = assess_target_safety(
                orientation["anchor"], disease=disease, **options
            )
        assessment = assessments_by_accession[accession]

        # Keep the reverse orientation eligible if its own anchor has no flag.
        flags = assessment["red_flags"]
        group = "excluded_orientations" if flags else "eligible_orientations"
        result[group].append({
            **orientation,
            "anchor_safety_status": assessment["safety_status"],
            "safety": {
                "anchor": assessment,
                "safety_score": assessment["safety_score"],
                "evidence_status": assessment["evidence_status"],
                "exclusion_reason": "anchor_red_flag" if flags else None,
            },
        })
    return result
