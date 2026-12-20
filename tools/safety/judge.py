"""Pure scoring rules for protein target safety.

The thresholds derive from the October 2026 draft handoff. See
``docs/safety_checker.md`` for the rules used by this project.
"""

import re

RULE_BASIS = "baowen-v1.1-draft"

A3_POINTS = {
    "lof": 3,
    "expression": 3,
    "knockout": 3,
}

ORGAN_PENALTIES = ((1, 2.5), (2, 5.0))
REASSURING_OR_UPPER = 1.5
CONTRADICTED_SIGNAL_DEDUCTS = False
PHEWAS_P = None
TA_NOT_ORGAN = ("EFO_0000651", "OTAR_0000018")
LOEUF_BINS = (0.45, 0.6)
HPA_POINTS = {
    "Detected in single": 3,
    "Detected in some": 3,
    "Detected in many": 2,
    "Detected in all": 1,
}
KO_ALLELE_KEEP = ("<tm", "(IMPC)")
KO_SEVERE_CLASSES = ("mortality/aging", "reproductive system phenotype")
KO_NORMAL_CLASS = "normal phenotype"

# Draft lethal phenotypes from the handoff. MI and stroke are deliberately
# absent (user decision 2026-11-09); they are surfaced as a caveat instead.
LETHAL_PHENOTYPES = {
    "HP_0001699": "sudden death",
    "MONDO_0004992": "malignant neoplasm",
    "MONDO_0005252": "heart failure",
    "MONDO_0100192": "liver failure",
    "MONDO_0000190": "ventricular fibrillation",
    "EFO_0009492": "cardiac arrest",
    "EFO_0004278": "sudden cardiac arrest",
}
RED_FLAG_P = 5e-8


def target_score_details(items: dict) -> dict:
    """Normalize available baseline components and apply the PheWAS penalty.

    Parameters
    ----------
    items : dict
        The `a3_items` component results from run_for_targetcheckup.run().

    Returns
    -------
    dict
        Baseline and final scores on a 0–10 scale, the penalty on that
        scale, and coverage. Scores are None when no baseline is available.

    Examples
    --------
    >>> result = target_score_details({
    ...     "lof": {"status": "ok", "points": 3},
    ...     "phewas": {"penalty": 2.5},
    ... })
    >>> {key: result[key] for key in ("baseline_score", "safety_score")}
    {'baseline_score': 10.0, 'safety_score': 7.5}
    """
    # Use the maximum for each available baseline component.
    available = {
        name: items[name]["points"] for name in A3_POINTS
        if items.get(name, {}).get("status") == "ok"
        and items[name].get("points") is not None
    }
    penalty = items.get("phewas", {}).get("penalty", 0.0)
    baseline = final = None
    if available:
        maximum = sum(A3_POINTS[name] for name in available)
        raw_baseline = 10 * sum(available.values()) / maximum
        baseline = round(raw_baseline, 2)
        final = round(max(0.0, raw_baseline - penalty), 2)
    return {
        "baseline_score": baseline,
        "phewas_penalty": penalty,
        "safety_score": final,
        "baseline_component_count": len(available),
    }


def target_safety_score(items: dict) -> float | None:
    """Return the final target score from the assembled components.

    Parameters
    ----------
    items : dict
        The `a3_items` results from run_for_targetcheckup.run().

    Returns
    -------
    float or None
        Final safety score on a 0–10 scale.

    Examples
    --------
    >>> target_safety_score({"lof": {"status": "ok", "points": 3}})
    10.0
    """
    return target_score_details(items)["safety_score"]


def _organ_name(row):
    """Return the first organ-like therapeutic area of an association.

    Parameters
    ----------
    row : dict
        Association with ``therapeutic_areas`` (list of ``{id, name}``).

    Returns
    -------
    str or None
        Area name or id, skipping ``TA_NOT_ORGAN``; ``None`` when every
        area is non-organ, in which case the row is display only.
    """
    for area in row.get("therapeutic_areas") or []:
        if area.get("id") not in TA_NOT_ORGAN:
            return area.get("name") or area.get("id")
    return None


def reassuring_phewas(row):
    """Check whether a QC-passing LoF test bounds the adverse odds ratio.

    Parameters
    ----------
    row : dict
        Normalized supplemental result from phewas.normalize_association().

    Returns
    -------
    bool
        True for a mapped pLoF/PTV test with a valid upper 95% OR bound
        below the risk threshold and no qualifying adverse signal in the row.

    Examples
    --------
    >>> reassuring_phewas({"phenotype_id": "EFO_0000571", "qc_status": "pass",
    ...     "variant_class": "plof", "odds_ratio": 1.0, "p_value": 0.9,
    ...     "odds_ratio_ci_upper": 1.2})
    True
    """
    # Only a bound on the adverse odds-ratio scale can establish precision.
    upper = row.get("odds_ratio_ci_upper")
    odds = row.get("odds_ratio")
    p = row.get("p_value")
    return (
        bool(row.get("phenotype_id")) and row.get("qc_status") == "pass"
        and row.get("variant_class") == "plof"
        and row.get("adverse_direction") in (None, "increase")
        and (row.get("scoring") or {}).get("score", 0) <= 0
        and p is not None and 0 < p <= 1
        and odds is not None and upper is not None
        and 0 < odds <= upper < REASSURING_OR_UPPER
    )


def item_phewas(associations, manual_rows, query_disease, additional=(), *,
                organ_penalties=ORGAN_PENALTIES):
    """Classify phenome-wide evidence and calculate the organ penalty.

    Parameters
    ----------
    associations : list of dict
        Output of ``fetch_genetics.burden_associations``.
    manual_rows : list of dict
        Verified rows from ``genetic_safety_manual.csv``.
    query_disease : dict
        Query disease object whose own ID is omitted from the penalty.
    additional : iterable of dict, optional
        Normalized records from phewas.collect_associations().
    organ_penalties : sequence of pairs, optional
        Ascending minimum organ counts and nondecreasing deductions on the
        0–10 scale, from the query's `phewas.organ_penalties` option.

    Returns
    -------
    dict
        Evidence state for each phenotype, distinct affected organ systems,
        and the configured penalty. `points` is null for this component.

    Examples
    --------
    >>> item_phewas([], [], None)["evidence_state"]
    'insufficient'
    """
    # Check tier order so each affected-organ count has one deduction.
    if not isinstance(organ_penalties, (list, tuple)):
        raise ValueError("PheWAS organ_penalties must be a sequence of tiers.")
    last_count, last_penalty = 0, 0.0
    for tier in organ_penalties:
        if not isinstance(tier, (list, tuple)) or len(tier) != 2:
            raise ValueError(
                "Each PheWAS tier needs an organ count and penalty."
            )
        count, penalty = tier
        if (
            type(count) is not int or count <= last_count
            or type(penalty) not in (float, int)
            or not last_penalty <= penalty <= 10
        ):
            raise ValueError(
                "PheWAS tier counts must strictly increase and penalties "
                "must be nondecreasing between 0 and 10."
            )
        last_count, last_penalty = count, penalty

    rows = list(associations or []) + list(manual_rows or [])
    disease_id = (query_disease or {}).get("id")
    organs = set()
    harmful = set()
    reassuring = set()
    assessed = set()
    covered_phenotypes = set()

    # Legacy burden and curated records retain their eligibility rules.
    for row in rows:
        ids = _disease_ids(row.get("disease_id"))
        if disease_id and disease_id in ids:
            continue
        label = row.get("disease_name") or row.get("phenotype")
        keys = ids or ([label] if label else [])
        assessed.update(keys)
        if not _is_harmful(row):
            continue
        if row.get("contradicted_by") and not CONTRADICTED_SIGNAL_DEDUCTS:
            continue
        p_value = row.get("p_value")
        if PHEWAS_P is not None and (
            p_value is None or p_value >= PHEWAS_P
        ):
            continue
        harmful.update(keys)
        organ = _organ_name(row)
        if organ:
            organs.add(organ.casefold().removesuffix(" disease"))
            covered_phenotypes.update(ids)

    # Keep one organ contribution across models and cohorts. Existing
    # burden/curated organ mappings take precedence for the same phenotype.
    for row in additional:
        phenotype_id = row.get("phenotype_id")
        if disease_id and phenotype_id == disease_id:
            continue
        key = phenotype_id
        if not key and row.get("source_phenotype_id"):
            key = f"{row['source']}:{row['source_phenotype_id']}"
        if key:
            assessed.add(key)
        score = (row.get("scoring") or {}).get("score", 0)
        organ = row.get("organ")
        if score > 0:
            if key:
                harmful.add(key)
            if organ and phenotype_id not in covered_phenotypes:
                organs.add(organ.casefold().removesuffix(" disease"))
                if phenotype_id:
                    covered_phenotypes.add(phenotype_id)
        elif reassuring_phewas(row):
            reassuring.add(phenotype_id)

    # Harmful findings take precedence for a phenotype across data sources.
    states = {
        key: "harmful" if key in harmful else
        "reassuring" if key in reassuring else "insufficient"
        for key in sorted(assessed)
    }
    evidence_state = (
        "harmful" if harmful or organs else
        "reassuring" if reassuring else "insufficient"
    )
    count = len(organs)
    penalty = max((value for minimum, value in organ_penalties
                   if minimum <= count), default=0.0)
    return {
        "status": "empty" if evidence_state == "insufficient" else "ok",
        "points": None,
        "evidence_state": evidence_state,
        "phenotype_evidence": states,
        "affected_organs": sorted(organs),
        "penalty": penalty,
        "evidence_ids": [],
    }


def item_lof(gnomad_row):
    """Score loss-of-function tolerance from LOEUF.

    Parameters
    ----------
    gnomad_row : dict or None
        Output of ``fetch_genetics.gnomad``.

    Returns
    -------
    dict
        ``{status, points, evidence_ids}``; ``empty`` when no LOEUF.
    """
    loeuf = (gnomad_row or {}).get("LOEUF")
    if loeuf is None:
        return {"status": "empty", "points": None, "evidence_ids": []}
    low, high = LOEUF_BINS
    if loeuf >= high:
        points = A3_POINTS["lof"]
    elif loeuf >= low:
        points = 2
    else:
        points = 1
    return {"status": "ok", "points": points, "evidence_ids": []}


def allele_is_multigene(allele):
    """Return True when one allele notation changes more than one gene.

    Parameters
    ----------
    allele : str
        ``allelicComposition`` value, for example ``Lta/Tnf<tm1Eug>``.

    Returns
    -------
    bool
        True when the part before the first ``<`` names several genes
        (split on ``/`` or ``;``). Homozygous forms such as
        ``Tnf<tm1Gkl>/Tnf<tm1Gkl>`` are not multi-gene.
    """
    prefix = str(allele or "").split("<", 1)[0]
    genes = [part for part in re.split(r"[/;]", prefix) if part]
    return len(genes) > 1


def allele_is_kept(allele):
    """Return True when an allele counts as a loss-of-function model.

    Parameters
    ----------
    allele : str
        ``allelicComposition`` value.

    Returns
    -------
    bool
        True when it matches ``KO_ALLELE_KEEP`` and changes only one gene
        (``Lta/Tnf<tm1Eug>`` is excluded, appendix §8.14).
    """
    text = str(allele or "")
    if allele_is_multigene(text):
        return False
    return any(token in text for token in KO_ALLELE_KEEP)


def kept_knockout_rows(mouse_rows):
    """Keep mouse phenotypes whose model counts as a loss-of-function allele.

    Parameters
    ----------
    mouse_rows : list of dict
        Output of ``fetch_genetics.mouse_phenotypes``.

    Returns
    -------
    list of dict
        Rows with at least one model whose ``allelic_composition`` matches
        ``KO_ALLELE_KEEP`` and is not multi-gene.
    """
    kept = []
    for row in mouse_rows or []:
        models = row.get("models") or []
        if any(
            allele_is_kept(model.get("allelic_composition"))
            for model in models
        ):
            kept.append(row)
    return kept


def excluded_alleles(mouse_rows):
    """List allele notations ignored by the knockout scoring.

    Parameters
    ----------
    mouse_rows : list of dict
        Output of ``fetch_genetics.mouse_phenotypes``.

    Returns
    -------
    list of str
        Unique, sorted ``allelicComposition`` values that are not kept, so
        they can be disclosed in ``caveats`` (handoff §3, constant table).
    """
    alleles = set()
    for row in mouse_rows or []:
        for model in row.get("models") or []:
            allele = model.get("allelic_composition")
            if allele and not allele_is_kept(allele):
                alleles.add(str(allele))
    return sorted(alleles)


def item_expression(hpa):
    """Score tissue expression breadth from HPA.

    Parameters
    ----------
    hpa : dict or None
        Output of ``fetch_genetics.tissue_breadth``.

    Returns
    -------
    dict
        ``{status, points, evidence_ids}``; ``empty`` when the HPA class is
        missing or not in ``HPA_POINTS``.
    """
    distribution = (hpa or {}).get("distribution")
    points = HPA_POINTS.get(distribution)
    if points is None:
        return {"status": "empty", "points": None, "evidence_ids": []}
    return {"status": "ok", "points": points, "evidence_ids": []}


def item_knockout(mouse_rows):
    """Score mouse knockout phenotypes after allele filtering.

    Parameters
    ----------
    mouse_rows : list of dict
        Output of ``fetch_genetics.mouse_phenotypes``.

    Returns
    -------
    dict
        ``{status, points, evidence_ids}``: mortality or reproductive
        classes score 1, other abnormal classes 2, only normal phenotype 3,
        and no kept row ``empty``.
    """
    kept = kept_knockout_rows(mouse_rows)
    if not kept:
        return {"status": "empty", "points": None, "evidence_ids": []}
    classes = set()
    for row in kept:
        classes.update(row.get("classes") or [])
    if any(label in classes for label in KO_SEVERE_CLASSES):
        points = 1
    elif classes == {KO_NORMAL_CLASS}:
        points = 3
    else:
        points = 2
    return {"status": "ok", "points": points, "evidence_ids": []}


def _disease_ids(value):
    """Split a disease-id field that may hold several IDs.

    Parameters
    ----------
    value : object
        One ID or several separated by ``；``, ``;`` or ``,``.

    Returns
    -------
    list of str
        Stripped non-empty IDs.
    """
    text = str(value or "")
    for separator in ("；", ";", ","):
        text = text.replace(separator, "；")
    return [part.strip() for part in text.split("；") if part.strip()]


def _is_harmful(association):
    """Return True when an association points to higher risk.

    Parameters
    ----------
    association : dict
        Burden or manual row with ``odds_ratio`` / ``beta``, or
        ``direction``.

    Returns
    -------
    bool
        OR > 1, or beta > 0 when OR is missing, or an explicit
        ``loss_increases_risk`` direction.
    """
    if association.get("direction") == "loss_increases_risk":
        return True
    odds = association.get("odds_ratio")
    if odds is not None:
        return odds > 1
    beta = association.get("beta")
    return beta is not None and beta > 0


def red_flags(associations, manual_rows):
    """Collect significant harmful associations with lethal phenotypes.

    Parameters
    ----------
    associations : list of dict
        Human rare-variant burden records.
    manual_rows : list of dict
        Verified genetic evidence from the manual literature table.

    Returns
    -------
    list of dict
        The first qualifying flag and its evidence IDs, or an empty list.
    """
    flags = []
    for row in list(associations or []) + list(manual_rows or []):
        p_value = row.get("p_value")
        diseases = _disease_ids(row.get("disease_id"))
        lethal = [item for item in diseases if item in LETHAL_PHENOTYPES]
        if (
            lethal
            and p_value is not None
            and p_value < RED_FLAG_P
            and _is_harmful(row)
        ):
            phenotype_id = lethal[0]
            phenotype = LETHAL_PHENOTYPES[phenotype_id]
            flags.append(
                {
                    "reason": (
                        "Genetically reduced target function is associated "
                        f"with {phenotype} ({phenotype_id})."
                    ),
                    "evidence_ids": list(row.get("evidence_ids") or []),
                }
            )
            break
    return flags
