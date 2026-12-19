"""Screen ranked synthetic lethality pairs for target safety red flags."""

from ..adapters.safety import assess_target_safety


def screen_sl_safety(pairs: list[dict], disease: dict | None = None) -> dict:
    """Assess both targets and exclude pairs with a genetic red flag.

    Parameters
    ----------
    pairs : list of dict
        Resolved SL pairs from rank_sl_pairs(). Each target record carries
        the UniProt accession assigned by the shared identifier resolver.
    disease : dict or None, optional
        Disease context for assess_target_safety(). Supply an Open Targets
        ontology ID in the `id` field when available.

    Returns
    -------
    dict
        Annotated `eligible_pairs` and `excluded_pairs` in input order
        within each list. Each pair contains a `safety` record with both
        target assessments, the lower target score when both are scored,
        attributed flags, and an exclusion reason.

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
    for pair in pairs:
        assessments = {}
        flags = []
        # Assess each protein once for this run's disease context.
        for slot in ("target_a", "target_b"):
            target = pair[slot]
            accession = target["uniprot_id"]
            if accession not in assessments_by_accession:
                assessments_by_accession[accession] = assess_target_safety(
                    target, disease=disease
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
        safety = {
            **assessments,
            "safety_score": pair_score,
            "red_flags": flags,
            "exclusion_reason": "target_red_flag" if flags else None,
        }
        group = "excluded_pairs" if flags else "eligible_pairs"
        result[group].append({**pair, "safety": safety})
    return result
