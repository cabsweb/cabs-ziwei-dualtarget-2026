"""Generate and rank RIPTAC-like orientations from local cancer evidence."""

import argparse
import heapq
import json
from collections import Counter
from pathlib import Path

from tools.riptac.classification import (
    biological_rank_key,
    classify_riptac_tier,
    riptac_rank_key,
)
from tools.spatial.coexpression import assess_coexpression
from tools.spatial.localization import (
    assess_spatial_codistribution,
    load_localization,
)
from tools.specificity.depmap import dependency_settings
from tools.specificity.features import build_protein_features


CANDIDATE_FIELDS = (
    "ensembl_id", "gene_symbol", "is_specific", "is_dependent",
    "systemic_fold_change", "healthy_fold_change", "tumor_coverage",
    "tumor_median_tpm",
    "median_gene_effect", "dependency_coverage", "protein_support",
)


def identify_anchors(features):
    """Select genes with confirmed RNA specificity.

    Parameters
    ----------
    features : pandas.DataFrame
        One cancer's output from build_protein_features().

    Returns
    -------
    pandas.DataFrame
        Example row: {"ensembl_id": "ENSG00000000001", "is_specific": True}.
    """
    return features.loc[features["is_specific"].eq(True).fillna(False)]


def identify_effectors(features):
    """Select genes with confirmed DepMap dependency.

    Parameters
    ----------
    features : pandas.DataFrame
        One cancer's output from build_protein_features().

    Returns
    -------
    pandas.DataFrame
        Example row: {"ensembl_id": "ENSG00000000002", "is_dependent": True}.
    """
    return features.loc[features["is_dependent"].eq(True).fillna(False)]


def candidate_targets(ensembl_ids, data_dir):
    """Load unambiguous protein accessions for genes selected for either role.

    Parameters
    ----------
    ensembl_ids : iterable of str
        Genes selected by identify_anchors() or identify_effectors().
    data_dir : path-like
        Output directory containing the annotated gene crosswalk.

    Returns
    -------
    dict
        Example: {"ENSG00000000001": {"uniprot_id": "P12345",
        "gene_symbol": "EXAMPLE"}}.
    """
    selected = set(ensembl_ids)
    targets = {}
    owners = Counter()
    path = Path(data_dir) / "gene_crosswalk_gencode_v23.jsonl"
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            record = json.loads(line)
            gene = record["ensembl_id"]
            accession = record["uniprot_accession"]
            if accession:
                owners[accession] += 1
                if gene in selected:
                    targets[gene] = {
                        "uniprot_id": accession,
                        "gene_symbol": record["approved_gene_symbol"],
                    }
    # Avoid collapsing different Ensembl genes onto one protein accession.
    return {
        gene: target for gene, target in targets.items()
        if owners[target["uniprot_id"]] == 1
    }


def candidate_records(frame, targets):
    """Attach protein identities and convert missing metrics to Python None.

    Parameters
    ----------
    frame : pandas.DataFrame
        One candidate pool from identify_anchors() or identify_effectors().
    targets : dict
        Protein accessions from candidate_targets(), keyed by Ensembl ID.

    Returns
    -------
    list of dict
        Example: [{"ensembl_id": "ENSG00000000001", "uniprot_id": "P12345",
        "gene_symbol": "EXAMPLE", "is_specific": True}].
    """
    # Older feature frames can lack median TPM, which leaves scoring provisional.
    rows = frame.loc[frame["ensembl_id"].isin(targets)].reindex(
        columns=CANDIDATE_FIELDS
    )
    records = rows.astype(object).where(rows.notna(), None).to_dict("records")
    for record in records:
        target = targets[record["ensembl_id"]]
        record["uniprot_id"] = target["uniprot_id"]
        record["gene_symbol"] = target["gene_symbol"] or record["gene_symbol"]
    return records


def generate_riptac_pairs(anchors, effectors, cancer_id):
    """Yield eligible directed pairs and retain the unordered pair identifier.

    Parameters
    ----------
    anchors, effectors : list of dict
        Role-specific records returned by candidate_records().
    cancer_id : str
        OncoTree code returned by resolve_cancer().

    Yields
    ------
    dict
        Example identity fields: {"pair_id": "P12345:Q67890",
        "orientation_id": "LUAD:P12345>Q67890", "anchor_id": "P12345",
        "effector_id": "Q67890", "anchor_safety_status": "not_run"}.
    """
    for anchor in anchors:
        for effector in effectors:
            anchor_id = anchor["uniprot_id"]
            effector_id = effector["uniprot_id"]
            if (anchor_id == effector_id
                    or anchor["ensembl_id"] == effector["ensembl_id"]):
                continue
            yield {
                "pair_id": ":".join(sorted((anchor_id, effector_id))),
                "orientation_id": f"{cancer_id}:{anchor_id}>{effector_id}",
                "cancer_id": cancer_id,
                "anchor_id": anchor_id,
                "effector_id": effector_id,
                "anchor": anchor,
                "effector": effector,
                **classify_riptac_tier(anchor, effector),
                "anchor_safety_status": "not_run",
            }


def spatially_scored_pairs(anchors, effectors, cancer_id, data_dir, evidence):
    """Attach spatial scores from a batch of HPA annotations.

    Parameters
    ----------
    anchors, effectors : list of dict
        Candidate records passed to generate_riptac_pairs().
    cancer_id : str
        OncoTree code passed to generate_riptac_pairs().
    data_dir : path-like
        Output directory passed to assess_spatial_codistribution().
    evidence : dict
        Batch result from load_localization().

    Yields
    ------
    dict
        An orientation with spatial evidence, for example
        {"orientation_id": "LUAD:P12345>Q67890",
        "spatial": {"spatial_score": 2}}.
    """
    for pair in generate_riptac_pairs(anchors, effectors, cancer_id):
        pair["spatial"] = assess_spatial_codistribution(
            pair["anchor"], pair["effector"], data_dir, localization=evidence,
        )
        yield pair


def rank_riptac_pairs(cancer, data_dir, *, limit=20,
                      specificity_thresholds=None, dependency_thresholds=None,
                      anchor_tpm=10.0, effector_tpm=10.0, progress=None):
    """Screen one cancer and return the highest-ranked orientations.

    Parameters
    ----------
    cancer : dict
        Cancer record returned by resolve_cancer().
    data_dir : path-like
        Preprocessing outputs for build_protein_features() and pair evidence.
    limit : int
        Maximum number of ranked orientations to return.
    specificity_thresholds, dependency_thresholds : dict or None
        Runtime overrides passed to build_protein_features().
    anchor_tpm, effector_tpm : float
        Model expression thresholds passed to assess_coexpression().
    progress : callable or None, optional
        Receives occasional progress messages during ranking.

    Returns
    -------
    dict
        Example abbreviated result: {"cancer_id": "LUAD", "anchor_count": 2,
        "effector_count": 4, "orientation_count": 7, "pairs": []}.
    """
    if isinstance(limit, bool) or not isinstance(limit, int) or limit < 1:
        raise ValueError("limit must be a positive integer")
    code = cancer["cancer_id"].strip().upper()
    if progress:
        progress("Loading RIPTAC-like expression and dependency evidence")
    features = build_protein_features(
        cancer, data_dir, specificity_thresholds=specificity_thresholds,
        dependency_thresholds=dependency_thresholds,
    )
    anchor_pool = identify_anchors(features)
    effector_pool = identify_effectors(features)
    genes = set(anchor_pool["ensembl_id"]) | set(effector_pool["ensembl_id"])
    targets = candidate_targets(genes, data_dir) if genes else {}
    anchors = candidate_records(anchor_pool, targets)
    effectors = candidate_records(effector_pool, targets)
    anchor_ids = {anchor["uniprot_id"] for anchor in anchors}
    effector_ids = {effector["uniprot_id"] for effector in effectors}
    count = len(anchors) * len(effectors) - len(anchor_ids & effector_ids)
    report = {
        "cancer_id": code,
        "anchor_count": len(anchors),
        "effector_count": len(effectors),
        "anchors_without_unique_protein": len(anchor_pool) - len(anchors),
        "effectors_without_unique_protein": (
            len(effector_pool) - len(effectors)
        ),
        "orientation_count": count,
        "pairs": [],
    }
    if not count:
        return report

    if progress:
        progress(f"Ranking {count:,} RIPTAC-like orientations")
    evidence = load_localization(targets, data_dir)
    pairs = spatially_scored_pairs(
        anchors, effectors, code, data_dir, evidence
    )
    shortlist = heapq.nsmallest(limit + 1, pairs, key=biological_rank_key)
    if len(shortlist) > limit:
        boundary = biological_rank_key(shortlist[limit - 1])
        if biological_rank_key(shortlist[limit]) == boundary:
            # Evaluate every orientation tied at the cutoff before ranking.
            shortlist = [
                pair for pair in spatially_scored_pairs(
                    anchors, effectors, code, data_dir, evidence,
                )
                if biological_rank_key(pair) <= boundary
            ]
        else:
            shortlist.pop()
    effect_threshold = dependency_settings(
        data_dir, dependency_thresholds
    )["gene_effect"]
    for number, pair in enumerate(shortlist, 1):
        if progress:
            progress(f"Checking RIPTAC-like model evidence ({number:,}/{len(shortlist):,})")
        pair["coexpression"] = assess_coexpression(
            pair["anchor"], pair["effector"], cancer, data_dir,
            anchor_tpm=anchor_tpm, effector_tpm=effector_tpm,
            effect_threshold=effect_threshold,
        )
    report["pairs"] = sorted(shortlist, key=riptac_rank_key)[:limit]
    return report


def main():
    """Print a JSON screening result for an explicit OncoTree code.

    Returns
    -------
    None
        Example output fields: {"cancer_id": "LUAD", "pairs": []}.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cancer", help="OncoTree code such as LUAD")
    parser.add_argument("--limit", type=int, default=20)
    parser.add_argument("--data-dir", type=Path,
                        default=Path(__file__).resolve().parents[2] / "data")
    args = parser.parse_args()
    if args.limit < 1:
        parser.error("--limit must be positive")
    result = rank_riptac_pairs(
        {"cancer_id": args.cancer}, args.data_dir, limit=args.limit
    )
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
