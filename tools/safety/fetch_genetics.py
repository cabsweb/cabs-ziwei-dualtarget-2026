"""Fetch genetic safety evidence. This module never judges (see judge.py).

gnomAD is called through OpenCausal's tool, never copied (decision 0001).
"""

import datetime
import pathlib
import sys
import time

import requests

ROOT = pathlib.Path(__file__).resolve().parents[2]
OPENCAUSAL = ROOT / "agents" / "OpenCausal"
if str(OPENCAUSAL) not in sys.path:
    sys.path.insert(0, str(OPENCAUSAL))

from tools.gnomad import get_gnomad_constraint  # noqa: E402

GNOMAD_VERSION = (
    "gnomAD v4.1.x（接口不返回版本号；LOEUF 跟 v4.1.1 百分位表对得上）"
)
GNOMAD_QUERY = "gene_symbol={symbol}, reference_genome=GRCh38"
GNOMAD_RETRY_SLEEP = 1.0

OT_API = "https://api.platform.opentargets.org/api/v4/graphql"
OT_VERSION = "Open Targets 26.09"
RETRY_SLEEP = 1.5
HPA_BASE = "https://www.proteinatlas.org"
HPA_VERSION = "HPA（接口不返回版本号）"

_DISEASES_QUERY = """
query($id: String!) {
  target(ensemblId: $id) {
    approvedSymbol
    associatedDiseases(
      datasources: [{id: "gene_burden", weight: 1,
                     propagate: false, required: true}]
      enableIndirect: false
      page: {index: 0, size: 50}
    ) {
      count
      rows {
        disease {
          id
          name
          therapeuticAreas { id name }
        }
      }
    }
  }
}
"""

_DISEASE_QUERY = """
query($id: String!) {
  disease(efoId: $id) {
    id
    name
    therapeuticAreas { id name }
  }
}
"""

_MOUSE_QUERY = """
query($id: String!) {
  target(ensemblId: $id) {
    approvedSymbol
    mousePhenotypes {
      modelPhenotypeId
      modelPhenotypeLabel
      modelPhenotypeClasses { id label }
      targetInModel
      biologicalModels {
        id
        allelicComposition
        geneticBackground
        literature
      }
    }
  }
}
"""

_EVIDENCE_QUERY = """
query($id: String!, $efo: [String!]!) {
  target(ensemblId: $id) {
    evidences(
      efoIds: $efo
      datasourceIds: ["gene_burden"]
      size: 100
    ) {
      count
      rows {
        disease { id name }
        projectId
        studySampleSize
        oddsRatio
        beta
        pValueMantissa
        pValueExponent
        literature
      }
    }
  }
}
"""


def _now() -> str:
    """Return the current UTC time as an ISO 8601 string ending in ``Z``.

    Returns
    -------
    str
        Timestamp with whole seconds, for example ``2026-10-23T14:00:00Z``.
    """
    now = datetime.datetime.now(datetime.timezone.utc)
    return now.replace(microsecond=0).isoformat().replace("+00:00", "Z")


def gnomad(symbol: str) -> dict:
    """Fetch gnomAD constraint metrics for one gene.

    Parameters
    ----------
    symbol : str
        HGNC gene symbol, case-insensitive. An unknown symbol yields
        ``found: False`` rather than an error.

    Returns
    -------
    dict
        On success: ``found``, ``gene_symbol``, ``pLI``, ``LOEUF``,
        ``LOEUF_percentile``, ``oe_lof``, ``obs_lof``, ``exp_lof``,
        ``mis_z``, ``lof_z``, ``version``, ``url``, ``query`` and
        ``retrieved_at``. On failure: an ``error`` key and no ``found``
        key, so callers must test ``"error"`` first.

    Notes
    -----
    The OpenCausal tool's ``interpretation`` field is deliberately
    dropped: it applies the retired v2 threshold (LOEUF < 0.35), while
    this agent bins the raw LOEUF with its own constants in judge.py.
    A failed call is retried once after ``GNOMAD_RETRY_SLEEP`` seconds,
    because rapid successive requests were observed to return non-JSON
    (appendix 2.1).
    """
    retrieved_at = _now()
    if not symbol or not str(symbol).strip():
        return {"error": "gene symbol is empty", "retrieved_at": retrieved_at}

    symbol = str(symbol).strip()
    raw = get_gnomad_constraint(symbol)
    if "error" in raw and "found" not in raw:
        time.sleep(GNOMAD_RETRY_SLEEP)
        raw = get_gnomad_constraint(symbol)

    if "error" in raw and "found" not in raw:
        return {
            "error": raw["error"],
            "gene_symbol": symbol,
            "version": GNOMAD_VERSION,
            "query": GNOMAD_QUERY.format(symbol=symbol),
            "retrieved_at": retrieved_at,
        }

    if not raw.get("found"):
        return {
            "found": False,
            "gene_symbol": symbol,
            "note": raw.get("note", "No gnomAD constraint data."),
            "version": GNOMAD_VERSION,
            "url": raw.get("url"),
            "query": GNOMAD_QUERY.format(symbol=symbol),
            "retrieved_at": retrieved_at,
        }

    return {
        "found": True,
        "gene_symbol": symbol,
        "pLI": raw.get("pLI"),
        "LOEUF": raw.get("LOEUF"),
        "LOEUF_percentile": raw.get("LOEUF_percentile"),
        "oe_lof": raw.get("oe_lof"),
        "oe_lof_lower": raw.get("oe_lof_lower"),
        "obs_lof": raw.get("obs_lof"),
        "exp_lof": raw.get("exp_lof"),
        "mis_z": raw.get("mis_z"),
        "lof_z": raw.get("lof_z"),
        "version": GNOMAD_VERSION,
        "url": raw.get("url"),
        "query": GNOMAD_QUERY.format(symbol=symbol),
        "retrieved_at": retrieved_at,
    }


def _post_json(url, payload, timeout=30):
    """POST JSON and parse the response, retrying once on transient errors.

    Parameters
    ----------
    url : str
        Absolute URL.
    payload : dict
        JSON body.
    timeout : int, optional
        Per-attempt timeout in seconds.

    Returns
    -------
    object
        Parsed JSON body.

    Raises
    ------
    RuntimeError
        On a 4xx, or after the retry on timeout, 429, 5xx or non-JSON.
    """
    last = None
    for attempt in range(2):
        try:
            response = requests.post(url, json=payload, timeout=timeout)
        except requests.RequestException as exc:
            last = f"request failed: {exc}"
            if attempt == 0:
                time.sleep(RETRY_SLEEP)
                continue
            raise RuntimeError(f"POST {url}: {last}") from exc

        status = response.status_code
        if status == 429 or status >= 500:
            last = f"HTTP {status}: {response.text[:200]}"
            if attempt == 0:
                time.sleep(RETRY_SLEEP)
                continue
            raise RuntimeError(f"POST {url}: {last}")

        if status >= 400:
            raise RuntimeError(
                f"POST {url}: HTTP {status}: {response.text[:200]}"
            )

        try:
            return response.json()
        except ValueError:
            last = f"non-JSON response: {response.text[:200]}"
            if attempt == 0:
                time.sleep(RETRY_SLEEP)
                continue
            raise RuntimeError(f"POST {url}: {last}")

    raise RuntimeError(f"POST {url}: {last}")


def _get_json(url, timeout=30):
    """GET JSON, retrying once on transient failures.

    Parameters
    ----------
    url : str
        Absolute URL.
    timeout : int, optional
        Per-attempt timeout in seconds.

    Returns
    -------
    object
        Parsed JSON body.

    Raises
    ------
    RuntimeError
        On a 4xx, or after the retry on timeout, 429, 5xx or non-JSON.
    """
    last = None
    for attempt in range(2):
        try:
            response = requests.get(url, timeout=timeout)
        except requests.RequestException as exc:
            last = f"request failed: {exc}"
            if attempt == 0:
                time.sleep(RETRY_SLEEP)
                continue
            raise RuntimeError(f"GET {url}: {last}") from exc

        status = response.status_code
        if status == 429 or status >= 500:
            last = f"HTTP {status}: {response.text[:200]}"
            if attempt == 0:
                time.sleep(RETRY_SLEEP)
                continue
            raise RuntimeError(f"GET {url}: {last}")

        if status >= 400:
            raise RuntimeError(f"GET {url}: HTTP {status}")

        try:
            return response.json()
        except ValueError:
            last = f"non-JSON response: {response.text[:200]}"
            if attempt == 0:
                time.sleep(RETRY_SLEEP)
                continue
            raise RuntimeError(f"GET {url}: {last}")

    raise RuntimeError(f"GET {url}: {last}")


def _graphql(query, variables):
    """Run one Open Targets GraphQL query.

    Parameters
    ----------
    query : str
        GraphQL document.
    variables : dict
        Query variables.

    Returns
    -------
    dict
        The ``data`` object.

    Raises
    ------
    RuntimeError
        On transport failure or a GraphQL ``errors`` response.
    """
    body = _post_json(OT_API, {"query": query, "variables": variables})
    errors = body.get("errors")
    if errors:
        raise RuntimeError(f"Open Targets GraphQL error: {errors}"[:500])
    return body.get("data") or {}


def burden_associations(ensembl):
    """Fetch Open Targets rare-variant burden associations for one gene.

    Parameters
    ----------
    ensembl : str
        Ensembl gene ID, for example ``ENSG00000169174`` for PCSK9.

    Returns
    -------
    list of dict
        One dict per burden-test evidence row, with keys ``disease_id``,
        ``disease_name``, ``therapeutic_areas`` (list of ``{id, name}``),
        ``project_id``, ``pmids``, ``n``, ``odds_ratio``, ``beta`` and
        ``p_value``. An empty list means the datasource returned no
        associated disease; it does not mean "no risk". ``odds_ratio`` may
        be ``None`` while ``beta`` carries the direction.

    Notes
    -----
    Open Targets only indexes significant associations, so a missing
    disease means "not indexed", not "tested and negative" (appendix 2.3).
    The evidence query is capped at 100 rows (appendix 2.3).
    """
    data = _graphql(_DISEASES_QUERY, {"id": ensembl})
    target = data.get("target") or {}
    associated = target.get("associatedDiseases") or {}
    disease_rows = associated.get("rows") or []
    if not disease_rows:
        return []

    areas = {}
    names = {}
    for row in disease_rows:
        disease = row.get("disease") or {}
        disease_id = disease.get("id")
        areas[disease_id] = disease.get("therapeuticAreas") or []
        names[disease_id] = disease.get("name")

    evidence_data = _graphql(
        _EVIDENCE_QUERY, {"id": ensembl, "efo": list(areas)}
    )
    target = evidence_data.get("target") or {}
    evidence = target.get("evidences") or {}

    results = []
    for row in evidence.get("rows") or []:
        disease = row.get("disease") or {}
        disease_id = disease.get("id")
        p_value = None
        mantissa = row.get("pValueMantissa")
        exponent = row.get("pValueExponent")
        if mantissa is not None and exponent is not None:
            p_value = float(mantissa) * (10 ** int(exponent))
        results.append(
            {
                "disease_id": disease_id,
                "disease_name": disease.get("name") or names.get(disease_id),
                "therapeutic_areas": areas.get(disease_id, []),
                "project_id": row.get("projectId"),
                "pmids": row.get("literature") or [],
                "n": row.get("studySampleSize"),
                "odds_ratio": row.get("oddsRatio"),
                "beta": row.get("beta"),
                "p_value": p_value,
            }
        )
    return results


def _hpa_value(value):
    """Extract one HPA classification value.

    Parameters
    ----------
    value : str or dict
        Raw value from the HPA JSON, sometimes wrapped in an object.

    Returns
    -------
    str or None
        Classification text.
    """
    if isinstance(value, dict):
        return value.get("value") or value.get("name")
    return value


def disease_therapeutic_areas(disease_ids):
    """Fetch Open Targets therapeutic areas for several disease IDs.

    Parameters
    ----------
    disease_ids : list of str
        Open Targets disease IDs (for example ``MONDO_0005148``).

    Returns
    -------
    dict
        ``{disease_id: [{"id", "name"}, ...]}``. Unknown IDs map to an empty
        list. One GraphQL call per ID; callers should cache per run.
    """
    areas = {}
    for disease_id in disease_ids:
        data = _graphql(_DISEASE_QUERY, {"id": disease_id})
        disease = data.get("disease") or {}
        if disease.get("id"):
            areas[disease_id] = disease.get("therapeuticAreas") or []
    return areas


def tissue_breadth(ensembl):
    """Fetch HPA RNA tissue distribution and specificity for one gene.

    Parameters
    ----------
    ensembl : str
        Ensembl gene ID.

    Returns
    -------
    dict
        ``distribution`` (for example ``Detected in some``),
        ``specificity``, ``version``, ``url``, ``query`` and
        ``retrieved_at``. Missing keys are ``None`` and must be treated as
        ``empty``, not as "not expressed".
    """
    url = f"{HPA_BASE}/{ensembl}.json"
    data = _get_json(url)
    distribution = None
    specificity = None
    for key, value in data.items():
        name = str(key).strip().lower()
        if name == "rna tissue distribution":
            distribution = _hpa_value(value)
        elif name == "rna tissue specificity":
            specificity = _hpa_value(value)
    return {
        "distribution": distribution,
        "specificity": specificity,
        "version": HPA_VERSION,
        "url": url,
        "query": f"Ensembl={ensembl}",
        "retrieved_at": _now(),
    }


def mouse_phenotypes(ensembl):
    """Fetch Open Targets mouse phenotypes for one gene.

    Parameters
    ----------
    ensembl : str
        Ensembl gene ID.

    Returns
    -------
    list of dict
        One row per phenotype: ``phenotype_id``, ``phenotype_label``,
        ``classes`` (list of labels), ``models`` (list with
        ``allelic_composition``, ``literature``, ``id``) and
        ``target_in_model``. An empty list can mean the mouse has no such
        gene (CETP) or that nothing is indexed; both are ``empty``.
    """
    data = _graphql(_MOUSE_QUERY, {"id": ensembl})
    target = data.get("target") or {}
    rows = []
    for phenotype in target.get("mousePhenotypes") or []:
        models = []
        for model in phenotype.get("biologicalModels") or []:
            literature = model.get("literature") or []
            if isinstance(literature, str):
                literature = [literature]
            models.append(
                {
                    "id": model.get("id"),
                    "allelic_composition": model.get("allelicComposition"),
                    "genetic_background": model.get("geneticBackground"),
                    "literature": literature,
                }
            )
        rows.append(
            {
                "phenotype_id": phenotype.get("modelPhenotypeId"),
                "phenotype_label": phenotype.get("modelPhenotypeLabel"),
                "classes": [
                    item.get("label")
                    for item in phenotype.get("modelPhenotypeClasses") or []
                    if item.get("label")
                ],
                "target_in_model": phenotype.get("targetInModel"),
                "models": models,
            }
        )
    return rows


if __name__ == "__main__":
    import json

    for gene in ("PCSK9", "HMGCR", "XYZABC123"):
        print(json.dumps(gnomad(gene), ensure_ascii=False, indent=2))
