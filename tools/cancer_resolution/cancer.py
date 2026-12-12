"""Resolve cancer names and codes against a versioned OncoTree catalog."""

from collections import defaultdict
import re
import unicodedata


def _normalize_name(value: str) -> str:
    """Normalize a cancer name or alias for exact matching.

    Parameters
    ----------
    value : str
        A query, cancer name, or alias.

    Returns
    -------
    str
        Case-folded words separated by single spaces.
    """
    value = unicodedata.normalize("NFKC", value).casefold()
    return " ".join(re.findall(r"[^\W_]+", value))


def _index_catalog(tumor_types: list[dict]) -> tuple[dict, dict]:
    """Index tumor types by code and group them under their parents.

    Parameters
    ----------
    tumor_types : list of dict
        OncoTree rows with code, name, and optional parent and aliases.

    Returns
    -------
    tuple of dict
        Rows by normalized code and child codes by normalized parent code.
    """
    rows = {}
    children = defaultdict(list)
    for row in tumor_types:
        code = row["code"].strip().upper()
        name = row["name"].strip()
        parent = (row.get("parent") or "").strip().upper()
        aliases = row.get("aliases") or []
        if (
            not code
            or not name
            or code in rows
            or not isinstance(aliases, list)
            or any(not isinstance(alias, str) for alias in aliases)
        ):
            raise ValueError("Invalid or duplicate OncoTree tumor type.")
        rows[code] = {"name": name, "aliases": aliases}
        children[parent].append(code)
    return rows, children


def _cancer_record(
    code: str, rows: dict, children: dict, version: str
) -> dict:
    """Build a cancer record with its complete descendant scope.

    Parameters
    ----------
    code : str
        Selected OncoTree code.
    rows : dict
        Tumor types indexed by code.
    children : dict
        Child codes indexed by parent code.
    version : str
        OncoTree release identifier.

    Returns
    -------
    dict
        Cancer record with sorted descendant codes.
    """
    visited = {code}
    pending = list(children[code])
    while pending:
        child = pending.pop()
        if child not in visited:
            visited.add(child)
            pending.extend(children[child])
    return {
        "cancer_id": code,
        **rows[code],
        "ontology_version": version,
        "descendant_codes": sorted(visited - {code}),
    }


def resolve_cancer(query: str, catalog: dict) -> dict:
    """Resolve a cancer code, name, or alias without guessing among matches.

    Parameters
    ----------
    query : str
        Cancer name, alias, or OncoTree code supplied by the caller.
    catalog : dict
        Catalog with a release identifier in `version` and a nonempty list
        of OncoTree records in `tumor_types`. Each row has `code`, `name`,
        and optional `parent` and `aliases`.

    Returns
    -------
    dict
        Resolution status, selected cancer or None, candidate records,
        and a message when applicable.
    """
    result = {"cancer": None, "alternatives": [], "message": None}
    if not isinstance(query, str) or not _normalize_name(query):
        return {**result, "status": "invalid",
                "message": "Enter a cancer name or OncoTree code."}

    try:
        version = catalog["version"].strip()
        tumor_types = catalog["tumor_types"]
        if not version or not isinstance(tumor_types, list) or not tumor_types:
            raise ValueError("Expected a version and tumor types.")
        rows, children = _index_catalog(tumor_types)
    except (AttributeError, KeyError, TypeError, ValueError) as exc:
        return {**result, "status": "error",
                "message": f"Could not read the OncoTree catalog: {exc}"}

    # A code such as MEL selects its catalog row. The returned cancer
    # record carries that row's name and aliases for database lookups.
    code = query.strip().upper()
    if code in rows:
        matches = [code]
    else:
        term = _normalize_name(query)
        matches = [
            code for code, row in rows.items()
            if term in map(_normalize_name, [row["name"], *row["aliases"]])
        ]
    candidates = [
        _cancer_record(code, rows, children, version)
        for code in sorted(matches)
    ]
    if len(candidates) == 1:
        return {**result, "status": "resolved", "cancer": candidates[0]}
    if candidates:
        return {**result, "status": "ambiguous", "alternatives": candidates,
                "message": "Choose an OncoTree code from the alternatives."}
    return {**result, "status": "not_found",
            "message": "No OncoTree code, name, or alias matched the query."}
