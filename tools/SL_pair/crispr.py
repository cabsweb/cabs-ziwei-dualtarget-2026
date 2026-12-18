"""Read author-reported combinatorial CRISPR hits from Harle et al."""

from contextlib import closing
import math
from pathlib import Path
from xml.etree.ElementTree import ParseError
from zipfile import BadZipFile

from openpyxl import load_workbook
from openpyxl.utils.exceptions import InvalidFileException

from ..cancer_resolution.depmap import (
    index_cell_line_names,
    normalize_cell_line,
)


SHEET = "Table S4"
STUDY_DOI = "10.1186/s13059-025-03737-w"
GI_LIMIT = -0.5
FDR_LIMIT = 0.01
COLUMNS = {
    "targetA", "targetB", "cell_line_label", "cancer_type", "depMapID",
    "mean_norm_gi", "plow", "fdr", "is_bassik_hit",
}


def _optional_number(value) -> float | None:
    """Convert an Excel numeric cell or a numeric string.

    Parameters
    ----------
    value : object
        Workbook value, which may be empty or marked NA.

    Returns
    -------
    float or None
        Numeric measurement or None when missing.

    Examples
    --------
    >>> _optional_number("-1.5")
    -1.5
    """
    if value is None or str(value).strip().casefold() in {"", "na", "n/a"}:
        return None
    return float(value)


def _read_hits(rows, model_ids, model_names):
    """Read selected model rows and retain the workbook's positive calls.

    Parameters
    ----------
    rows : iterator of tuple
        Worksheet rows beginning with the Table S4 header.
    model_ids : set of str
        DepMap IDs selected from find_cell_models() for the cancer scope.
    model_names : dict of str to set of str
        Candidate model IDs per label from index_cell_line_names().

    Returns
    -------
    tuple
        Evidence records, unmatched labels, whether any scoped model
        appeared in the worksheet, and the number of flagged rows rejected
        by the reported GI and FDR checks.

    Examples
    --------
    A result with one qualifying interaction, shown with abbreviated
    evidence fields::

        ([{"gene_a": "SEC23A", "gene_b": "SEC23B",
           "depmap_id": "ACH-000219", "synergy_score": -1.3755}], [], True, 0)
    """
    columns = next(rows, ())
    missing = COLUMNS.difference(columns)
    if missing:
        names = ", ".join(sorted(missing))
        raise ValueError(f"Missing {SHEET} columns: {names}")

    records = []
    unmatched = set()
    covered = False
    rejected_hits = 0
    for number, values in enumerate(rows, start=6):
        row = dict(zip(columns, values))
        cell_line = row["cell_line_label"]
        if not cell_line:
            continue
        depmap_id = str(row["depMapID"] or "").strip()
        if depmap_id.startswith("ACH-"):
            if depmap_id not in model_ids:
                continue
        else:
            matches = model_names.get(normalize_cell_line(cell_line), set())
            if len(matches) != 1:
                unmatched.add(cell_line)
                continue
            depmap_id = next(iter(matches))
        covered = True
        if row["is_bassik_hit"] not in (1, "1"):
            continue
        # Require the author hit call and the published numeric thresholds.
        gi = _optional_number(row["mean_norm_gi"])
        fdr = _optional_number(row["fdr"])
        if (
            gi is None or not math.isfinite(gi) or gi >= GI_LIMIT
            or fdr is None or not 0 <= fdr < FDR_LIMIT
        ):
            rejected_hits += 1
            continue
        if not row["targetA"] or not row["targetB"]:
            raise ValueError(f"Missing target on {SHEET}, row {number}.")
        records.append({
            "gene_a": row["targetA"],
            "gene_b": row["targetB"],
            "evidence_type": "direct double perturbation",
            "cancer_match": "direct",
            "reported_cancer": row["cancer_type"] or None,
            "cell_line": cell_line,
            "depmap_id": depmap_id,
            "synergy_score": gi,
            "score_method": "mean normalized genetic interaction",
            "confidence_score": None,
            "p_value": _optional_number(row["plow"]),
            "fdr": fdr,
            "references": [{
                "source_database": "Harle et al. combinatorial CRISPR",
                "source_version": "2025 supplementary workbook",
                "source_record_id": f"{SHEET}:{number}",
                "pmid_doi": STUDY_DOI,
                "seed_gene": None,
                "seed_disease_id": None,
            }],
        })
    return records, sorted(unmatched), covered, rejected_hits


def search_combinatorial_crispr(
    cancer: dict, cell_models: list[dict], workbook: str | Path
) -> dict:
    """Return the workbook's synthetic-lethal hits for selected cell models.

    Parameters
    ----------
    cancer : dict
        Cancer record from resolve_cancer() with its OncoTree scope.
    cell_models : list of dict
        DepMap models from find_cell_models().
    workbook : str or pathlib.Path
        Path to the published supplemental workbook.

    Returns
    -------
    dict
        Normalized evidence under `records` and source metadata under
        `report`. A retained row needs the author hit flag and qualifying
        GI and FDR values. The report notes rejected flagged rows.

    Examples
    --------
    A result containing one author-reported hit (record fields abbreviated)::

        {
            "records": [{
                "gene_a": "SEC23A", "gene_b": "SEC23B",
                "cell_line": "A-375", "depmap_id": "ACH-000219",
                "cancer_match": "direct", "synergy_score": -1.3755
            }],
            "report": {
                "status": "ok", "record_count": 1, "message": None,
                "unmatched_cell_lines": []
            }
        }
    """
    codes = {cancer["cancer_id"], *cancer["descendant_codes"]}
    models = [
        model for model in cell_models if model["oncotree_code"] in codes
    ]
    result = {
        "records": [],
        "report": {
            "status": "no_coverage",
            "record_count": 0,
            "message": "No cell models from the cancer scope were screened.",
            "unmatched_cell_lines": [],
        },
    }
    if not models:
        return result

    model_ids = {model["depmap_id"] for model in models}
    try:
        with closing(load_workbook(
            workbook, read_only=True, data_only=True
        )) as source:
            rows = source[SHEET].iter_rows(min_row=5, values_only=True)
            records, unmatched, covered, rejected_hits = _read_hits(
                rows, model_ids, index_cell_line_names(models)
            )
    except (
        BadZipFile, InvalidFileException, KeyError, OSError, ParseError,
        TypeError, ValueError,
    ) as exc:
        result["report"].update(
            status="error", message=f"Could not read CRISPR workbook: {exc}"
        )
        return result

    result["records"] = records
    result["report"]["unmatched_cell_lines"] = unmatched
    if covered:
        result["report"].update(
            status="ok" if records else "empty",
            record_count=len(records),
            message=None,
        )
        if rejected_hits:
            result["report"]["message"] = (
                f"Excluded {rejected_hits} author-flagged rows with missing "
                "or non-qualifying GI or FDR."
            )
    return result
