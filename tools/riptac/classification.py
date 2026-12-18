"""Assign biological tiers and rank RIPTAC-like orientations."""


def classify_riptac_tier(anchor, effector):
    """Classify the additional properties of an eligible orientation.

    Parameters
    ----------
    anchor, effector : dict
        Candidate records from identify_anchors() and identify_effectors().

    Returns
    -------
    dict
        Example: {"biological_tier": 2, "biological_tier_provisional": True}.
    """
    # Eligibility requires anchor specificity and effector dependency.
    if (anchor["is_specific"] is not True
            or effector["is_dependent"] is not True):
        raise ValueError("Expected a specific anchor and a dependent effector")
    additional = (anchor["is_dependent"], effector["is_specific"])
    return {
        "biological_tier": 3 - sum(value is True for value in additional),
        "biological_tier_provisional": any(
            value is None for value in additional
        ),
    }


def biological_rank_key(pair):
    """Return the ranking criteria available before model co-expression.

    Parameters
    ----------
    pair : dict
        Orientation from generate_riptac_pairs() with its spatial score.

    Returns
    -------
    tuple
        Example: (2, False, -2, -3.5, -6.0, -0.9).
    """
    anchor = pair["anchor"]
    spatial = pair["spatial"]["spatial_score"]
    # Numeric scores are ordered ahead of unavailable evidence.
    return (
        pair["biological_tier"],
        pair["biological_tier_provisional"],
        1 if spatial is None else -spatial,
        -anchor["systemic_fold_change"],
        -anchor["healthy_fold_change"],
        pair["effector"]["median_gene_effect"],
    )


def riptac_rank_key(pair):
    """Return the full ascending sort key for a scored orientation.

    Parameters
    ----------
    pair : dict
        Spatially scored orientation with assess_coexpression() results.

    Returns
    -------
    tuple
        Example: (2, False, -2, -3.5, -6.0, -0.9, -0.6, -0.8, 0, "A>B").
    """
    anchor = pair["anchor"]
    coverage = pair["coexpression"]["coexpression_coverage"]
    protein = {"supported": 0, "rna_only": 1, "discordant": 2}
    return (
        *biological_rank_key(pair),
        1 if coverage is None else -coverage,
        -anchor["tumor_coverage"],
        protein.get(anchor["protein_support"], 1),
        pair["orientation_id"],
    )
