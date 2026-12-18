"""Find cancer-associated seed genes through Open Targets."""

import requests

from tools.cancer_resolution.cancer import _normalize_name


API = "https://api.2612.platform.opentargets.org/graphql"
DEFAULT_LIMIT = 5
DISEASE_SEARCH = """
query DiseaseSearch($name: String!) {
  search(queryString: $name, entityNames: ["disease"]) {
    hits { id name }
  }
}
"""
ASSOCIATED_TARGETS = """
query DiseaseTargets($diseaseId: String!, $limit: Int!, $index: Int = 0) {
  disease(efoId: $diseaseId) {
    id
    associatedTargets(
      page: {index: $index, size: $limit}
      sort: {key: "score", direction: DESCENDING}
      indirectWeight: 0
    ) {
      rows { score target { id approvedSymbol } }
    }
  }
}
"""


def load_disease_associations(disease_id: str) -> dict | None:
    """Index positive direct associations by Ensembl ID and approved symbol.

    Parameters
    ----------
    disease_id : str
        Open Targets disease ID from find_seed_genes() or the corresponding
        seed reference in a merged SynLethDB observation.

    Returns
    -------
    dict or None
        Scores keyed by Ensembl gene ID and case-folded approved symbol.
        None indicates an unavailable disease.

    Examples
    --------
    A result with one scored target::

        {"ENSG00000157764": 0.8, "braf": 0.8}
    """
    scores = {}
    page_size = 100
    index = 0
    # Read beyond the seed page so lower-ranked partners can be found.
    while True:
        disease = _query(ASSOCIATED_TARGETS, {
            "diseaseId": disease_id, "limit": page_size, "index": index,
        })["disease"]
        if disease is None:
            if index:
                raise ValueError(
                    "Open Targets disease disappeared during pagination."
                )
            return None
        rows = disease["associatedTargets"]["rows"]
        for row in rows:
            if row["score"] > 0:
                target = row["target"]
                scores[target["id"]] = row["score"]
                scores[target["approvedSymbol"].casefold()] = row["score"]
        if len(rows) < page_size or rows[-1]["score"] <= 0:
            return scores
        index += 1


def _query(query: str, variables: dict) -> dict:
    """Run one read-only GraphQL query against Open Targets.

    Parameters
    ----------
    query : str
        GraphQL query document.
    variables : dict
        Parameters declared by the query document.

    Returns
    -------
    dict
        The GraphQL data object.

    Examples
    --------
    A disease search can return::

        {"search": {"hits": [{"id": "DISEASE_ID1", "name": "Cancer name"}]}}
    """
    response = requests.post(
        API, json={"query": query, "variables": variables}, timeout=(5, 15)
    )
    response.raise_for_status()
    payload = response.json()

    # GraphQL can report a failed query with an HTTP 200 response.
    if not isinstance(payload, dict):
        raise ValueError("Open Targets returned an invalid GraphQL response.")
    if payload.get("errors"):
        raise ValueError(f"Open Targets query failed: {payload['errors']}")
    if not isinstance(payload.get("data"), dict):
        raise ValueError("Open Targets returned no GraphQL data object.")
    return payload["data"]


def _find_disease(cancer: dict) -> str | None:
    """Find a unique exact Open Targets disease match.

    Parameters
    ----------
    cancer : dict
        The Cancer record returned by resolve_cancer(), with name and aliases.

    Returns
    -------
    str or None
        Open Targets disease ID, or None if the match cannot be confirmed.

    Examples
    --------
    A unique match can return ``"DISEASE_ID1"``.
    """
    canonical = cancer["name"]
    terms = {_normalize_name(canonical): canonical}
    for alias in cancer.get("aliases", []):
        normalized = _normalize_name(alias)
        if normalized:
            terms.setdefault(normalized, alias)

    # Prefer an exact canonical-name match. If that name has no exact hit,
    # check the aliases collectively so competing disease IDs stay ambiguous.
    matches = set()
    for index, (normalized, name) in enumerate(terms.items()):
        hits = _query(DISEASE_SEARCH, {"name": name})["search"]["hits"]
        exact = {
            hit["id"] for hit in hits
            if _normalize_name(hit["name"]) == normalized
            and not hit["id"].startswith("HP_")
        }
        if index == 0 and exact:
            return next(iter(exact)) if len(exact) == 1 else None
        matches.update(exact)
        if len(matches) > 1:
            return None
    return next(iter(matches)) if matches else None


def find_seed_genes(
    cancer: dict, *, limit: int = DEFAULT_LIMIT
) -> list[tuple[str, str]]:
    """Find the top directly associated genes for an unambiguous cancer.

    Parameters
    ----------
    cancer : dict
        The Cancer record from resolve_cancer(), with the name and aliases.
    limit : int, optional
        Maximum number of ranked associations to request. Defaults to five.

    Returns
    -------
    list of tuple of str
        Distinct (gene symbol, Open Targets disease ID) pairs in source rank
        order. An unmatched or ambiguous cancer yields an empty list.

    Raises
    ------
    ValueError
        If the limit is invalid or GraphQL reports an error.
    requests.RequestException
        If a request fails.

    Examples
    --------
    Example return value with placeholder identifiers::

        [("GENE_ID1", "DISEASE_ID1"), ("GENE_ID2", "DISEASE_ID1")]
    """
    if type(limit) is not int or limit < 1:
        raise ValueError("Seed limit must be a positive integer.")
    disease_id = _find_disease(cancer)
    if disease_id is None:
        return []

    # Use the first ranked page and skip rows with no positive score
    # after indirect evidence has been given zero weight.
    data = _query(ASSOCIATED_TARGETS, {
        "diseaseId": disease_id, "limit": limit,
    })
    disease = data["disease"]
    if disease is None:
        return []
    symbols = {}
    for row in disease["associatedTargets"]["rows"][:limit]:
        symbol = (row["target"]["approvedSymbol"] or "").strip()
        if symbol and row["score"] > 0:
            symbols.setdefault(symbol.casefold(), symbol)
    return [(symbol, disease["id"]) for symbol in symbols.values()]


if __name__ == "__main__":
    cancer = {"cancer_id": "MEL", "name": "Melanoma", "aliases": [],
              "ontology_version": "2026-11-20",
              "descendant_codes": ["ARCM", "DESM", "MUP", "SKCM", "SKCN",
                                   "SKLMM", "SPZM"]
              }  # Manually search oncotree
    res = find_seed_genes(cancer)
