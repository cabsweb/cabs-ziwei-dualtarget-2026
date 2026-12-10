"""Select DepMap cell models for a resolved cancer scope."""

import csv
from pathlib import Path


REQUIRED_COLUMNS = {"ModelID", "OncotreeCode", "CellLineName"}
ALIAS_COLUMNS = ("StrippedCellLineName", "CCLEName", "ModelIDAlias")


def find_cell_models(
    cancer: dict, model_csv: str | Path
) -> tuple[list[dict], dict]:
    """Select models whose OncoTree codes are in the resolved cancer scope.

    Parameters
    ----------
    cancer : dict
        Resolved cancer with `cancer_id` and `descendant_codes`.
    model_csv : str or pathlib.Path
        Path to the DepMap Model.csv metadata.

    Returns
    -------
    tuple of list of dict and dict
        Models sorted by DepMap ID and a source report indicating success,
        no coverage, or an input error.
    """
    codes = {cancer["cancer_id"], *cancer["descendant_codes"]}
    models = {}
    report = {"record_count": 0, "message": None, "unmatched_cell_lines": []}
    try:
        path = Path(model_csv)
        with path.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, strict=True)
            missing = REQUIRED_COLUMNS.difference(reader.fieldnames or [])
            if missing:
                column_names = ", ".join(sorted(missing))
                raise ValueError(f"Missing columns: {column_names}")
            for row in reader:
                code = (row["OncotreeCode"] or "").strip().upper()
                if code not in codes:
                    continue
                model_id = (row["ModelID"] or "").strip()
                name = (row["CellLineName"] or "").strip()
                if not model_id or not name:
                    raise ValueError(
                        f"Missing model ID or name at line {reader.line_num}."
                    )
                aliases = dict.fromkeys(
                    (row.get(column) or "").strip() for column in ALIAS_COLUMNS
                )
                model = {
                    "depmap_id": model_id,
                    "name": name,
                    "aliases": [
                        alias for alias in aliases if alias and alias != name
                    ],
                    "oncotree_code": code,
                }
                if model_id in models and models[model_id] != model:
                    raise ValueError(
                        f"Conflicting rows for DepMap ID {model_id}."
                    )
                models[model_id] = model
    except (OSError, UnicodeError, csv.Error, ValueError) as exc:
        return [], {**report, "status": "error",
                    "message": f"Could not read DepMap model metadata: {exc}"}

    if not models:
        return [], {**report, "status": "no_coverage",
                    "message": "No DepMap models matched the cancer scope."}
    return [models[key] for key in sorted(models)], {
        **report, "status": "ok", "record_count": len(models)
    }
