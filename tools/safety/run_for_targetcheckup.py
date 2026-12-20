"""Collect and assess protein target safety evidence."""

import argparse
import csv
import datetime
import json
import pathlib
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[1]
if __package__:
    from . import fetch_genetics, judge
else:
    import fetch_genetics
    import judge


def _now():
    """Return the current UTC time as an ISO 8601 string ending in ``Z``.

    Returns
    -------
    str
        Timestamp with whole seconds.
    """
    now = datetime.datetime.now(datetime.timezone.utc)
    return now.replace(microsecond=0).isoformat().replace("+00:00", "Z")


def _as_float(value):
    """Convert a manual-table value to ``float`` or ``None``.

    Parameters
    ----------
    value : object
        Raw CSV value, possibly an empty string or scientific notation.

    Returns
    -------
    float or None
        Parsed number; ``None`` when empty or invalid. Invalid values never
        take part in a red-flag comparison.
    """
    text = str(value or "").strip()
    if not text:
        return None
    try:
        return float(text)
    except ValueError:
        return None


def _split_disease_ids(value):
    """Split a manual-table disease ID field into individual IDs.

    Parameters
    ----------
    value : object
        One ID, several IDs separated by ``；`` / ``;`` / ``,``, or empty.

    Returns
    -------
    list of str
        Stripped, non-empty IDs in the original order.
    """
    text = str(value or "")
    for separator in ("；", ";", ","):
        text = text.replace(separator, "；")
    return [part.strip() for part in text.split("；") if part.strip()]


def _agent_version():
    """Return the repository's short commit hash.

    Returns
    -------
    str
        Seven-character git hash, or ``"unknown"`` outside a git checkout.
    """
    try:
        output = subprocess.run(
            ["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
            capture_output=True,
            text=True,
            timeout=10,
            check=True,
        )
        return output.stdout.strip() or "unknown"
    except (OSError, subprocess.SubprocessError):
        return "unknown"


def load_table(name):
    """Load one of the manual CSV tables, keeping only verified rows.

    Parameters
    ----------
    name : str
        File name inside ``data/raw/``.

    Returns
    -------
    list of dict
        Rows whose ``verified`` value is ``yes`` (case-insensitive).
    """
    path = REPO / "data" / "raw" / name
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    return [
        row for row in rows
        if str(row.get("verified", "")).strip().lower() == "yes"
    ]


def _add_evidence(evidence, **fields):
    """Append one evidence entry and return its ``SAF-`` id.

    Parameters
    ----------
    evidence : list of dict
        Evidence accumulator for this run.
    **fields
        ``claim``, ``value``, ``unit``, ``direction``, ``counts_toward``,
        ``database``, ``version``, ``url``, ``query``, ``retrieved_at``.

    Returns
    -------
    str
        The new evidence id.
    """
    evidence_id = f"SAF-{len(evidence) + 1:04d}"
    evidence.append(
        {
            "id": evidence_id,
            "claim": fields["claim"],
            "value": fields.get("value"),
            "unit": fields.get("unit"),
            "direction": fields.get("direction", "neutral"),
            "counts_toward": fields.get("counts_toward", "none"),
            "source": {
                "database": fields["database"],
                "version": fields.get("version") or "not reported",
                "url": fields.get("url") or "",
                "query": fields.get("query") or "",
                "retrieved_at": fields.get("retrieved_at") or _now(),
            },
        }
    )
    return evidence_id


def _base_output(query):
    """Build the fixed part of a contract v0.3 output.

    Parameters
    ----------
    query : dict
        Shared query (legacy query format).

    Returns
    -------
    dict
        Output with empty evidence and caveats.
    """
    target = (query or {}).get("target") or {}
    disease = (query or {}).get("disease") or {}
    return {
        "contract_version": "0.3",
        "agent": "safety",
        "agent_version": _agent_version(),
        "query_id": (query or {}).get("query_id"),
        "status": "ok",
        "target": {
            "symbol": target.get("symbol"),
            "uniprot": target.get("uniprot"),
        },
        "disease": {
            "name": disease.get("label") or disease.get("name"),
            "efo": disease.get("id"),
        },
        "run_at": _now(),
        "evidence": [],
        "caveats": [],
        **judge.target_score_details({}),
    }


def _error_output(query, message):
    """Build an ``status: "error"`` output.

    Parameters
    ----------
    query : dict
        Shared query, possibly incomplete.
    message : str
        Failure description for ``caveats``.

    Returns
    -------
    dict
        Output with the failure reason in caveats.
    """
    output = _base_output(query)
    output["status"] = "error"
    output["caveats"] = [message]
    return output


def _run(query):
    """Assemble source findings and component scores for a target.

    Parameters
    ----------
    query : dict
        Query containing the target identifiers and optional disease context.

    Returns
    -------
    dict
        Safety findings, scores, red flags, evidence, and caveats.
    """
    output = _base_output(query)
    caveats = output["caveats"]
    caveats.append("Loss of function serves as a proxy for protein degradation.")
    caveats.append(
        "Evidence reflects retrieval time. The as_of cutoff was not applied."
    )
    if (query or {}).get("status") != "ok":
        output["status"] = "error"
        caveats.append(
            f"query.status = {(query or {}).get('status')!r}. "
            "The assessment was skipped."
        )
        return output

    target = query.get("target") or {}
    disease = query.get("disease") or {}
    symbol = target.get("symbol")
    ensembl = target.get("ensembl")
    if not symbol:
        return _error_output(query, "A resolved gene symbol is required.")
    if not ensembl:
        caveats.append(
            "Ensembl ID unavailable. Burden, expression and knockout queries "
            "were skipped."
        )
    evidence = output["evidence"]
    errors = []
    gnomad_id = None

    constraint = fetch_genetics.gnomad(symbol)
    if constraint.get("error"):
        errors.append(f"gnomAD query failed: {constraint['error']}")
        caveats.append("Loss-of-function tolerance could not be assessed.")
    elif constraint.get("found"):
        gnomad_id = _add_evidence(
            evidence,
            claim=(
                f"{symbol} has a gnomAD LOEUF of "
                f"{constraint['LOEUF']:.3f}"
            ),
            value=constraint.get("LOEUF"),
            unit="LOEUF",
            direction="neutral",
            counts_toward="safety",
            database="gnomAD",
            version=constraint.get("version"),
            url=constraint.get("url"),
            query=constraint.get("query"),
            retrieved_at=constraint.get("retrieved_at"),
        )
    else:
        gnomad_id = None
        caveats.append(
            f"No gnomAD constraint data found for {symbol} as of {_now()[:10]}."
        )

    associations = []
    burden_failed = False
    if ensembl:
        try:
            associations = fetch_genetics.burden_associations(ensembl)
        except Exception as exc:
            burden_failed = True
            errors.append(f"Open Targets burden query failed: {exc}")
    if burden_failed:
        associations = []
        burden_id = None
        caveats.append(
            "The burden query failed, leaving the phenome-wide scan incomplete."
        )
    elif associations:
        p_values = [
            row["p_value"] for row in associations
            if row.get("p_value") is not None
        ]
        diseases = {row.get("disease_id") for row in associations}
        claim = (
            f"Open Targets reported {len(associations)} rare-variant burden "
            f"records across {len(diseases)} diseases"
        )
        if p_values:
            claim += f" (highest p = {max(p_values):.1e})"
        burden_id = _add_evidence(
            evidence,
            claim=claim,
            value=len(associations),
            unit="evidence rows",
            direction="neutral",
            counts_toward="safety",
            database="Open Targets",
            version="26.09",
            url="https://api.platform.opentargets.org/api/v4/graphql",
            query=(
                f"target(ensemblId:{ensembl}) associatedDiseases"
                "(gene_burden) + evidences(gene_burden)"
            ),
            retrieved_at=_now(),
        )
    elif ensembl:
        burden_id = _add_evidence(
            evidence,
            claim=(
                f"Open Targets returned no rare-variant burden associations "
                f"for {symbol} as of {_now()[:10]}."
            ),
            value=0,
            unit="evidence rows",
            direction="none",
            counts_toward="none",
            database="Open Targets",
            version="26.09",
            url="https://api.platform.opentargets.org/api/v4/graphql",
            query=(
                f"target(ensemblId:{ensembl}) "
                "associatedDiseases(gene_burden)"
            ),
            retrieved_at=_now(),
        )
        caveats.append(
            "Open Targets lists significant burden associations. "
            "An empty result leaves risk unresolved."
        )
    else:
        burden_id = None
    for row in associations:
        row["evidence_ids"] = [burden_id]

    hpa = {}
    mouse_rows = []
    hpa_failed = False
    mouse_failed = False
    if ensembl:
        try:
            hpa = fetch_genetics.tissue_breadth(ensembl)
        except Exception as exc:
            hpa_failed = True
            errors.append(f"HPA tissue expression query failed: {exc}")
        try:
            mouse_rows = fetch_genetics.mouse_phenotypes(ensembl)
        except Exception as exc:
            mouse_failed = True
            errors.append(f"Open Targets mouse phenotype query failed: {exc}")

    hpa_id = None
    if hpa_failed:
        caveats.append("Tissue expression could not be assessed.")
    elif hpa.get("distribution"):
        hpa_id = _add_evidence(
            evidence,
            claim=(
                f"HPA RNA tissue distribution is "
                f"{hpa['distribution']} ({hpa.get('specificity')})"
            ),
            value=hpa["distribution"],
            unit="RNA tissue distribution",
            direction="neutral",
            counts_toward="safety",
            database="Human Protein Atlas",
            version=hpa.get("version"),
            url=hpa.get("url"),
            query=hpa.get("query"),
            retrieved_at=hpa.get("retrieved_at"),
        )
        caveats.append(
            "The HPA response omits the release. Classification definitions "
            "are unverified."
        )
    else:
        caveats.append(
            f"No HPA tissue expression classification as of {_now()[:10]}."
        )

    mouse_id = None
    if mouse_failed:
        caveats.append("Knockout phenotypes could not be assessed.")
    elif mouse_rows:
        kept = judge.kept_knockout_rows(mouse_rows)
        severe = any(
            label in (row.get("classes") or [])
            for row in kept
            for label in judge.KO_SEVERE_CLASSES
        )
        mouse_id = _add_evidence(
            evidence,
            claim=(
                f"Open Targets returned {len(mouse_rows)} mouse phenotypes. "
                f"{len(kept)} passed the loss-of-function model filter."
            ),
            value=len(mouse_rows),
            unit="phenotypes",
            direction="neg" if severe else "neutral",
            counts_toward="safety",
            database="Open Targets",
            version="26.09",
            url="https://api.platform.opentargets.org/api/v4/graphql",
            query=f"target(ensemblId:{ensembl}) mousePhenotypes",
            retrieved_at=_now(),
        )
        excluded = judge.excluded_alleles(mouse_rows)
        if excluded:
            shown = ", ".join(excluded[:10])
            if len(excluded) > 10:
                shown += f" ({len(excluded)} total)"
            caveats.append(
                f"Excluded knockout alleles (outside tm/IMPC or multigene): "
                f"{shown}"
            )
    else:
        caveats.append(
            f"No Open Targets mouse phenotypes found as of {_now()[:10]}. "
            "Some genes, such as CETP, are naturally absent in mice."
        )

    manual_genetic = []
    try:
        manual_genetic = load_table("genetic_safety_manual.csv")
    except OSError as exc:
        errors.append(f"Could not read manual genetic safety evidence: {exc}")
    manual_genetic = [
        row for row in manual_genetic
        if str(row.get("gene") or "").casefold()
        == str(symbol or "").casefold()
    ]
    for row in manual_genetic:
        row["p_value"] = _as_float(row.get("p_value"))
    manual_disease_ids = sorted({
        disease_id
        for row in manual_genetic
        for disease_id in _split_disease_ids(row.get("disease_id"))
    })
    if manual_disease_ids:
        try:
            area_map = fetch_genetics.disease_therapeutic_areas(
                manual_disease_ids
            )
        except Exception as exc:
            area_map = {}
            errors.append(
                f"Therapeutic area lookup for manual evidence failed: {exc}"
            )
        for row in manual_genetic:
            merged = []
            seen = set()
            for disease_id in _split_disease_ids(row.get("disease_id")):
                for area in area_map.get(disease_id) or []:
                    if area.get("id") not in seen:
                        seen.add(area.get("id"))
                        merged.append(area)
            row["therapeutic_areas"] = merged
    mi_stroke = []
    for row in list(associations) + list(manual_genetic):
        text = " ".join(
            str(row.get(key) or "")
            for key in ("disease_name", "phenotype", "disease_id")
        ).upper()
        if (
            "MYOCARDIAL INFARCTION" in text
            or "STROKE" in text
            or "CEREBROVASCULAR" in text
        ):
            mi_stroke.append(row)
    if mi_stroke:
        caveats.append(
            "The evidence includes myocardial infarction or stroke signals. "
            "These signals are outside the current genetic red-flag criteria."
        )
    manual_ids = []
    for row in manual_genetic:
        pmid = str(row.get("pmid") or "").strip()
        contradicted = str(row.get("contradicted_by") or "").strip()
        evidence_id = _add_evidence(
            evidence,
            claim=(
                f"Curated genetic evidence for {symbol} and "
                f"{row.get('phenotype')} (PMID {pmid})."
            ),
            value=row.get("effect"),
            unit="effect",
            direction=(
                "neg"
                if row.get("direction") == "loss_increases_risk"
                else "pos"
            ),
            counts_toward="none" if contradicted else "safety",
            database="Published literature",
            version=f"PMID {pmid}",
            url=f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
            query=f"{symbol} {row.get('phenotype')}",
            retrieved_at=_now(),
        )
        strength = "conflicting" if contradicted else "moderate"
        evidence[-1]["strength"] = strength
        row["evidence_ids"] = [evidence_id]
        manual_ids.append(evidence_id)
    missing_p = [
        row for row in manual_genetic
        if not str(row.get("p_value") or "").strip()
    ]
    if missing_p:
        caveats.append(
            f"{len(missing_p)} curated genetic records lack p-values. "
            "The phenome-wide scan uses their effect direction. "
            "Red flags require p-values."
        )

    additional, phewas_reports = [], {}
    extra_ids = []
    phewas_config = query.get("phewas")
    # Make large or network-dependent supplemental lookups opt-in.
    if phewas_config is not None:
        if __package__:
            from .phewas import collect_associations
        else:
            # The legacy script entry point has no package context.
            sys.path.insert(0, str(REPO))
            from tools.safety.phewas import collect_associations

        additional, phewas_reports = collect_associations(
            target, phewas_config
        )
        for source, report in phewas_reports.items():
            if report["status"] in {"error", "partial"}:
                errors.append(
                    f"{source} PheWAS lookup failed: {report['message']}"
                )
        for row in additional:
            scoring = row["scoring"] or {}
            adverse = scoring.get("score", 0) > 0
            if not adverse and not judge.reassuring_phewas(row):
                continue
            if adverse:
                claim = f"Adverse burden association for {row['phenotype']}."
                value = scoring["score"]
            else:
                claim = f"Upper 95% odds ratio bound for {row['phenotype']}."
                value = row["odds_ratio_ci_upper"]
            evidence_id = _add_evidence(
                evidence,
                claim=claim,
                value=value,
                direction="neg" if adverse else "neutral",
                counts_toward="safety" if adverse else "none",
                database=row["source"],
                version=row["cohort"]["release"],
                url=row["source_url"],
                query=f"{symbol}/{row['source_phenotype_id']}/{row['model']}",
                retrieved_at=row["retrieved_at"],
            )
            row["evidence_ids"] = [evidence_id]
            extra_ids.append(evidence_id)

    items = {
        "phewas": judge.item_phewas(
            associations, manual_genetic, disease, additional=additional,
            organ_penalties=(phewas_config or {}).get(
                "organ_penalties", judge.ORGAN_PENALTIES
            ),
        ),
        "lof": judge.item_lof(constraint),
        "expression": judge.item_expression(hpa),
        "knockout": judge.item_knockout(mouse_rows),
    }
    if constraint.get("error"):
        items["lof"] = {
            "status": "error",
            "points": None,
            "evidence_ids": [],
        }
    if burden_failed:
        items["phewas"]["status"] = "error"
    if hpa_failed:
        items["expression"] = {
            "status": "error",
            "points": None,
            "evidence_ids": [],
        }
    if mouse_failed:
        items["knockout"] = {
            "status": "error",
            "points": None,
            "evidence_ids": [],
        }

    if items["phewas"]["status"] == "error":
        items["phewas"]["evidence_ids"] = manual_ids + extra_ids
    else:
        items["phewas"]["evidence_ids"] = (
            [burden_id] if burden_id else []
        ) + manual_ids + extra_ids
    items["lof"]["evidence_ids"] = [gnomad_id] if gnomad_id else []
    items["expression"]["evidence_ids"] = [hpa_id] if hpa_id else []
    items["knockout"]["evidence_ids"] = [mouse_id] if mouse_id else []
    flags = judge.red_flags(associations, manual_genetic)
    # External sources need directional, scored pLoF/PTV evidence to flag.
    external_flags = [
        {
            "disease_id": row["phenotype_id"],
            "p_value": row["p_value"],
            "direction": "loss_increases_risk",
            "evidence_ids": row["evidence_ids"],
        }
        for row in additional
        if row["variant_class"] == "plof" and row["severity"] == "lethal"
        and (row["scoring"] or {}).get("score", 0) > 0
    ]
    if not flags:
        flags = judge.red_flags(external_flags, [])
    output["a3_items"] = items
    output.update(judge.target_score_details(items))
    output["red_flags"] = flags
    output["rule_basis"] = judge.RULE_BASIS
    output["findings"] = {
        "burden_associations": associations,
        "manual_genetic": manual_genetic,
        "constraint": constraint,
        "expression": hpa,
        "mouse_phenotypes": mouse_rows,
    }
    if query.get("phewas") is not None:
        output["findings"]["supplemental_phewas"] = additional
        output["phewas_sources"] = phewas_reports
    if errors:
        output["status"] = "error"
        caveats.extend(errors)
    elif all(item["status"] == "empty" for item in items.values()):
        output["status"] = "empty"
    output["caveats"] = list(dict.fromkeys(caveats))
    return output


def run(query):
    """Run the protein-only assessment from a query dictionary.

    Parameters
    ----------
    query : dict
        Target identifiers and optional disease context.

    Returns
    -------
    dict
        Assessment output, including a failure status when assembly fails.
    """
    try:
        return _run(query)
    except Exception as exc:
        return _error_output(query, f"run failed: {exc}")


def main(argv=None):
    """Command-line entry point.

    Parameters
    ----------
    argv : list of str, optional
        Arguments; defaults to ``sys.argv[1:]``.

    Returns
    -------
    int
        Process exit code.
    """
    parser = argparse.ArgumentParser(
        description="Protein target safety assessment"
    )
    parser.add_argument("--query", required=True, help="shared query JSON")
    parser.add_argument("--out", required=True, help="output JSON")
    args = parser.parse_args(argv)

    query = json.loads(pathlib.Path(args.query).read_text(encoding="utf-8"))
    output = run(query)
    out_path = pathlib.Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(
        json.dumps(output, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(f"wrote {out_path} status={output.get('status')}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
