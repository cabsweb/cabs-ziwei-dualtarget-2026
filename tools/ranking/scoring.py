"""Score eligible SL pairs and RIPTAC-like orientations."""

from collections import defaultdict
from math import inf, isfinite
from statistics import median

from tools.degrader_search.degraders import (
    ACTIVITY_BY_MODALITY,
    TPD_MODALITIES,
)


COMPONENTS = {
    "effect": ("Biological effect strength", 30),
    "tier": ("Evidence tier", 15),
    "safety": ("Target safety", 20),
    "specificity": ("Cancer specificity", 20),
    "compound": ("Compound suitability", 15),
}
SPECIFICITY_ANCHORS = {
    "tumor_median_tpm": (0, 10, 20),
    "tumor_coverage": (0, 0.5, 0.9),
    "healthy_fold_change": (1, 4, 8),
    "systemic_fold_change": (1, 2, 4),
}
SL_TIERS = {1: 10, 2: 7.5, 3: 5, 4: 2.5, 5: 0}
RIPTAC_TIERS = {1: 10, 2: 5, 3: 0}


def scaled(value, lower, middle, upper):
    """Map three increasing measurement anchors to 0, 5 and 10.

    Parameters
    ----------
    value : float or None
        Measurement to score.
    lower, middle, upper : float
        Input values corresponding to scores of 0, 5 and 10.

    Returns
    -------
    float or None
        For example, scaled(15, 0, 10, 20) returns 7.5.
    """
    if value is None or not isfinite(value):
        return None
    if value <= middle:
        return max(0.0, 5 * (value - lower) / (middle - lower))
    return min(10.0, 5 + 5 * (value - middle) / (upper - middle))


def sl_effect(pair):
    """Measure SL strength from compatible observations in matched models.

    Parameters
    ----------
    pair : dict
        SL record from rank_sl_pairs(), retained in the degrader report.

    Returns
    -------
    float or None
        For example, a matched model with interaction score −0.5 gives 5.
    """
    by_model = defaultdict(list)
    evidence = pair.get("evidence", ())
    # Use the ranker's matched contexts and give each model equal weight.
    for match in pair.get("cancer_context", {}).get("matched_evidence", ()):
        row = evidence[match["evidence_index"]]
        value = row.get("synergy_score")
        if (row.get("score_method") == "mean normalized genetic interaction"
                and value is not None and isfinite(value)):
            for model in match["depmap_ids"]:
                by_model[model].append(value)

    if not by_model:
        return None
    interaction = median(median(values) for values in by_model.values())
    return scaled(-interaction, 0, 0.5, 1.5)


def target_specificity(target):
    """Score the weakest of a target's four tumor-specificity measurements.

    Parameters
    ----------
    target : dict
        Xena assessment from rank_sl_pairs() or anchor from rank_riptac_pairs.

    Returns
    -------
    float or None
        For example, a target at all four screening thresholds scores 5.
    """
    if target.get("is_specific") is None:
        return None
    scores = [scaled(target.get(key), *anchors)
              for key, anchors in SPECIFICITY_ANCHORS.items()]
    if any(score is None for score in scores):
        return None
    return min(scores)


def target_compound_score(target, compounds, sources):
    """Find the strongest compound evidence for an exact target.

    Parameters
    ----------
    target : dict
        Accession-specific result from find_degraders() in the degrader report.
    compounds, sources : dict
        Compound index and export status from search_candidate_degraders().

    Returns
    -------
    tuple of float or None and bool
        For example, (5, True) is a SMILES match with missing activity.
    """
    if target["status"] == "unknown":
        return None, True

    best = 0
    possible_with_missing = 0
    # Check whether missing activity data could improve the best match.
    for compound_id, observations in target["matches"].items():
        structure = 2 if compounds[compound_id].get("SMILES") else 0
        evidence_score = 3
        for observation in observations:
            curated = observation.get("curated_evidence") or {}
            quantitative = any(
                isinstance(curated.get(key), (int, float))
                and 0 < curated[key] <= 100
                for key in ("dmax_pct", "reduction_at_tested_dose_pct")
            ) or any(
                row.get("is_degradation")
                for row in observation.get("activities", ())
            )
            if quantitative:
                evidence_score = 8
            elif (
                curated.get("activity_assay")
                and curated.get("activity_source")
            ):
                evidence_score = max(evidence_score, 6)

            modality = TPD_MODALITIES.get(observation.get("source_file"))
            if modality:
                activity_file = ACTIVITY_BY_MODALITY[modality]
                if sources.get(activity_file, {}).get("status") != "ok":
                    possible_with_missing = max(
                        possible_with_missing, 8 + structure
                    )
        best = max(best, evidence_score + structure)
    return best, possible_with_missing > best


def score_assessment(record, pathway, compound, compound_incomplete):
    """Calculate one weighted assessment with its evidence status.

    Parameters
    ----------
    record : dict
        One safety-screened SL pair or directed orientation from the report.
    pathway : str
        SL or RIPTAC-like.
    compound : float or None
        Mean of both target scores from target_compound_score(), if available.
    compound_incomplete : bool
        Whether incomplete compound evidence could affect the result.

    Returns
    -------
    dict
        For example, {"score": 5.0, "assessed_weight": 100,
        "provisional": False, "components": {"effect": 5.0, "tier": 5.0,
        "safety": 5.0, "specificity": 5.0, "compound": 5.0},
        "incomplete_components": []}.
    """
    # Score pathway-specific evidence before combining the common components.
    incomplete = set()
    if pathway == "SL":
        effect = sl_effect(record)
        context = record.get("cancer_context", {})
        tier = SL_TIERS.get(context.get("tier"))
        if context.get("tier") == 5:
            associations = context.get("partner_associations", ())
            if not associations or any(
                item.get("status") != "no_known_association"
                for item in associations
            ):
                tier = None
        expression = record.get("expression_specificity", {})
        a = target_specificity(expression.get("target_a", {}))
        b = target_specificity(expression.get("target_b", {}))
        specificity = min(a, b) if a is not None and b is not None else None
    else:
        gene_effect = record["effector"].get("median_gene_effect")
        loss = -gene_effect if gene_effect is not None else None
        effect = scaled(loss, 0, 0.5, 1)
        tier = RIPTAC_TIERS.get(record.get("biological_tier"))
        if record.get("biological_tier_provisional"):
            incomplete.add("tier")
        specificity = target_specificity(record["anchor"])

    safety = record.get("safety", {})
    if safety.get("evidence_status") != "sufficient":
        incomplete.add("safety")
    if compound_incomplete:
        incomplete.add("compound")
    values = {
        "effect": effect, "tier": tier, "safety": safety.get("safety_score"),
        "specificity": specificity, "compound": compound,
    }

    # Retain numeric but provisional evidence and normalize over scored weight.
    incomplete.update(key for key, value in values.items() if value is None)
    assessed_weight = sum(COMPONENTS[key][1] for key, value in values.items()
                          if value is not None)
    points = sum(value * COMPONENTS[key][1] for key, value in values.items()
                 if value is not None)
    return {
        "score": points / assessed_weight if assessed_weight else None,
        "assessed_weight": assessed_weight,
        "provisional": bool(incomplete),
        "components": values,
        "incomplete_components": [
            key for key in COMPONENTS if key in incomplete
        ],
    }


def assessment_sort_key(ranking):
    """Order complete, provisional and unscored results in that order.

    Parameters
    ----------
    ranking : dict or None
        Output of score_assessment(), or None for an older report.

    Returns
    -------
    tuple
        For example, a complete 7.5 gives (False, -7.5, -100).
    """
    if ranking is None or ranking["score"] is None:
        return True, inf, 0
    return (
        ranking["provisional"], -ranking["score"], -ranking["assessed_weight"]
    )


def rank_pairs(report):
    """Return a scored degrader report sorted by the best pair assessment.

    Parameters
    ----------
    report : dict
        Eligible candidates, target matches, compounds and export statuses
        from search_candidate_degraders().

    Returns
    -------
    dict
        For example, an empty report returns {"pairs": [], "targets": {},
        "compounds": {}, "sources": {}}. Nonempty pathway records and pairs
        receive a ranking object from score_assessment().
    """
    # A target's catalog evidence can be reused across both pathways.
    compound_scores = {
        accession: target_compound_score(
            target, report["compounds"], report["sources"]
        )
        for accession, target in report["targets"].items()
    }
    scored = []
    for pair in report["pairs"]:
        a, incomplete_a = compound_scores[pair["target_a"]["uniprot_id"]]
        b, incomplete_b = compound_scores[pair["target_b"]["uniprot_id"]]
        compound = (a + b) / 2 if a is not None and b is not None else None
        result = pair.copy()
        rankings = []
        for field, pathway in (
            ("sl_pairs", "SL"), ("riptac_orientations", "RIPTAC-like")
        ):
            result[field] = []
            for record in pair[field]:
                ranking = score_assessment(
                    record, pathway, compound, incomplete_a or incomplete_b
                )
                result[field].append({**record, "ranking": ranking})
                rankings.append(ranking)
        result["ranking"] = min(
            rankings, key=assessment_sort_key, default=None
        )
        scored.append(result)

    # Break ties deterministically using the same order as the report view.
    scored.sort(key=lambda pair: (
        *assessment_sort_key(pair["ranking"]),
        pair["cancer_id"], pair["pair_id"],
    ))
    return {**report, "pairs": scored}
