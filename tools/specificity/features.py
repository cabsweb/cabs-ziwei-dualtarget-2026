"""Build cohort specificity evidence for downstream RIPTAC-like screening."""

import argparse
from pathlib import Path

import pandas as pd

from .depmap import load_dependency
from .hpa import load_protein_expression
from .xena import load_specificity


def build_specificity_features(cancer, data_dir, *, thresholds=None,
                               min_hpa_samples=3):
    """Return the cohort's Xena classifications with supplemental HPA evidence.

    Parameters
    ----------
    cancer : dict
        Cancer record returned by resolve_cancer(), containing cancer_id.
    data_dir : pathlib.Path
        Output directory of tools.data_processors with the processed Parquet tables.
    thresholds : dict or None
        Classification overrides passed to load_specificity().
    min_hpa_samples : int
        Provisional minimum HPA sample count passed to load_protein_expression().

    Returns
    -------
    pandas.DataFrame
        Example with abbreviated columns::

            DataFrame({"ensembl_id": ["ENSG00000000001"], "is_specific": [True],
                       "specificity_status": ["specific"],
                       "protein_support": ["rna_only"]})
    """
    cancer_id = cancer["cancer_id"]
    frame = load_specificity(cancer_id, data_dir, thresholds=thresholds)
    candidate_flags = frame["is_specific"].fillna(False)
    if "is_bbb_dependent_candidate" in frame:
        candidate_flags |= frame["is_bbb_dependent_candidate"].fillna(False)
    candidates = frame.loc[candidate_flags, "ensembl_id"]
    # Batch HPA evidence for both sets of candidates.
    protein = load_protein_expression(
        cancer_id, candidates, data_dir, min_samples=min_hpa_samples
    )
    return frame.assign(
        protein_support=pd.array(
            [protein.get(gene, {}).get("protein_support")
             for gene in frame["ensembl_id"]],
            dtype="string",
        ),
        hpa_evidence=[protein.get(gene) for gene in frame["ensembl_id"]],
    )


def build_protein_features(cancer, data_dir, *, specificity_thresholds=None,
                           dependency_thresholds=None, min_hpa_samples=3):
    """Join cohort RNA specificity with DepMap dependency for both roles.

    Parameters
    ----------
    cancer : dict
        Cancer record returned by resolve_cancer().
    data_dir : path-like
        Directory containing the processed Xena, HPA and DepMap tables.
    specificity_thresholds, dependency_thresholds : dict or None
        Overrides passed to build_specificity_features() and load_dependency().
    min_hpa_samples : int
        Minimum HPA evidence count passed to build_specificity_features().

    Returns
    -------
    pandas.DataFrame
        Example row: {"ensembl_id": "ENSG00000000001", "cancer_type": "LUAD",
        "is_specific": True, "is_dependent": None}.
    """
    specificity = build_specificity_features(
        cancer, data_dir, thresholds=specificity_thresholds,
        min_hpa_samples=min_hpa_samples,
    )
    dependency = load_dependency(
        cancer["cancer_id"], data_dir, thresholds=dependency_thresholds
    )
    # An outer join preserves genes with evidence for only one role.
    result = specificity.merge(
        dependency, on=["ensembl_id", "cancer_type"], how="outer",
        validate="one_to_one",
    )
    for status in ("specificity_status", "specificity_tier", "dependency_status"):
        result[status] = result[status].fillna("unknown")
    return result


def main():
    """Print a cohort summary without changing the processed data.

    Returns
    -------
    None
        Example output: LUAD: {'specific': 1, 'unknown': 2}
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cancer", help="OncoTree cancer code, such as LUAD")
    parser.add_argument("--data-dir", type=Path,
                        default=Path(__file__).resolve().parents[2] / "data")
    args = parser.parse_args()
    result = build_specificity_features({"cancer_id": args.cancer}, args.data_dir)
    code = args.cancer.strip().upper()
    if result.empty:
        print(f"{code} has no processed specificity rows.")
    else:
        specificity = result["specificity_status"].value_counts().to_dict()
        support = result["protein_support"].value_counts().to_dict()
        print(f"{code} RNA specificity {specificity}")
        print(f"{code} BBB-dependent candidates: "
              f"{result['is_bbb_dependent_candidate'].sum()}")
        print(f"{code} HPA support {support}")


if __name__ == "__main__":
    main()
