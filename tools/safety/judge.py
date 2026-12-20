"""Pure scoring rules for protein target safety.

The thresholds derive from the October 2026 draft handoff. See
``docs/safety_checker.md`` for the rules used by this project.
"""

import re

RULE_BASIS = "baowen-v1.0-draft"

A3_POINTS = {
    "phewas": 8,
    "lof": 3,
    "expression": 3,
    "knockout": 3,
}

PHEWAS_DEDUCT_PER_ORGAN = 4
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


def target_safety_score(items: dict) -> float | None:
    """Normalize the four target safety components to a 0–10 scale.

    Parameters
    ----------
    items : dict
        The `a3_items` component results from run_for_targetcheckup.run().

    Returns
    -------
    float or None
        Earned points divided by maximum points, multiplied by 10 and
        rounded to two decimals. None indicates incomplete component data.

    Examples
    --------
    >>> target_safety_score({
    ...     name: {"status": "ok", "points": points}
    ...     for name, points in A3_POINTS.items()
    ... })
    10.0
    """
    # Require each component so scores share the same denominator.
    points = []
    for name in A3_POINTS:
        item = items.get(name, {})
        value = item.get("points")
        if item.get("status") != "ok" or value is None:
            return None
        points.append(value)
    return round(10 * sum(points) / sum(A3_POINTS.values()), 2)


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


def item_phewas(associations, manual_rows, query_disease, additional=()):
    """Score the minimal PheWAS (burden data + manual literature rows).

    Parameters
    ----------
    associations : list of dict
        Output of ``fetch_genetics.burden_associations``.
    manual_rows : list of dict
        Verified rows from ``genetic_safety_manual.csv``.
    query_disease : dict
        Query disease object; its own id is not deducted.
    additional : iterable of dict, optional
        Normalized records from phewas.collect_associations() with eligible
        adverse association scores and reviewed organ mappings.

    Returns
    -------
    dict
        ``{status, points, evidence_ids}``. Four points are deducted per
        organ system with a "target loss raises risk" signal, floored at 0.
        Supplemental deductions scale with their evidence scores.

    Examples
    --------
    >>> item_phewas([], [], None)
    {'status': 'empty', 'points': None, 'evidence_ids': []}
    """
    rows = list(associations or []) + list(manual_rows or [])
    disease_id = (query_disease or {}).get("id")
    organs = {}
    covered_phenotypes = set()
    for row in rows:
        if not _is_harmful(row):
            continue
        if disease_id and disease_id in _disease_ids(row.get("disease_id")):
            continue
        if row.get("contradicted_by") and not CONTRADICTED_SIGNAL_DEDUCTS:
            continue
        p_value = row.get("p_value")
        if PHEWAS_P is not None and (
            p_value is None or p_value >= PHEWAS_P
        ):
            continue
        organ = _organ_name(row)
        if organ:
            organs[organ] = 1.0
            covered_phenotypes.update(_disease_ids(row.get("disease_id")))

    # Use the maximum contribution per organ across model and cohort repeats.
    legacy_organ_keys = {
        organ.casefold().removesuffix(" disease") for organ in organs
    }
    for row in additional:
        score = (row.get("scoring") or {}).get("score", 0)
        organ = row.get("organ")
        phenotype_id = row.get("phenotype_id")
        if (
            score <= 0 or not organ or phenotype_id == disease_id
            or phenotype_id in covered_phenotypes
        ):
            continue
        key = organ.casefold().removesuffix(" disease")
        if key not in legacy_organ_keys:
            organs[key] = max(organs.get(key, 0), score)
    if not rows and not organs:
        return {"status": "empty", "points": None, "evidence_ids": []}
    points = max(
        0,
        A3_POINTS["phewas"] - PHEWAS_DEDUCT_PER_ORGAN * sum(organs.values()),
    )
    return {"status": "ok", "points": points, "evidence_ids": []}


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
