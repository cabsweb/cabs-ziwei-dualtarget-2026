"""Search local MolGlueDB and TPDdb degradation records."""

import csv
import json
import re
from collections import defaultdict
from pathlib import Path

from ..idmap import _UNIPROT_ACCESSION


MOLGLUE = "MolGlueDB_full.csv"
CURATED = "dual_target_degraders.csv"
CURATED_FIELDS = {
    "compound", "modality", "recruited_machinery", "target_1_evidence",
    "target_2_evidence", "smiles", "structure_source", "availability",
}
GLUE = "MG_main_table.txt"
PROTAC = "PROTAC_main_table.txt"
GLUE_ACTIVITY = "MG_activity.txt"
PROTAC_ACTIVITY = "PROTAC_activity.txt"
LYSOSOME_ACTIVITY = "Lysosome-based_TPD_activity.txt"
TPD_MODALITIES = {
    GLUE: "molecular glue",
    PROTAC: "PROTAC",
    "LYTAC_main_table.txt": "LYTAC",
    "AUTOTAC_main_table.txt": "AUTOTAC",
    "ATTEC_main_table.txt": "ATTEC",
    "AUTAC_main_table.txt": "AUTAC",
}
ACTIVITY_BY_MODALITY = {
    "molecular glue": GLUE_ACTIVITY,
    "PROTAC": PROTAC_ACTIVITY,
    "LYTAC": LYSOSOME_ACTIVITY,
    "AUTOTAC": LYSOSOME_ACTIVITY,
    "ATTEC": LYSOSOME_ACTIVITY,
    "AUTAC": LYSOSOME_ACTIVITY,
}
MAIN_FIELDS = {"TPD ID", "TPD NAME", "SMILES", "Target ID", "Source"}
ACTIVITY_FIELDS = {
    "TPD ID", "Target IDs", "Activity Type", "Cell Line", "Activity",
}
MOLGLUE_FIELDS = {
    "id", "Name", "SMILES", "StdInChIKey", "PrimaryTarget",
    "PrimaryTargetDegInfo", "SecondaryTarget", "SecondaryTargetDegInfo",
    "RecruitingProtein", "SourceAddress_Website",
}
INCHIKEY = re.compile(r"[A-Z]{14}-[A-Z]{10}-[A-Z]")
DEGRADATION_METRIC = re.compile(
    r"(?:(?:DC50|DMAX)(?:\s|_|\(|$)|\d+(?:\.\d+)?\s*"
    r"(?:pM|nM|[μµu]M|mM)\s+degradation\b)", re.I
)
MEASURED_ACTIVITY = re.compile(r"^\s*(?:[=~≈]\s*)?(\d+(?:\.\d+)?)(?=\D|$)")
MOLGLUE_METRIC = re.compile(
    r"\b(DC50|Dmax)\s*(?:=|of)\s*(\d+(?:\.\d+)?\s*(?:pM|nM|[μµu]M|mM|%))",
    re.I,
)


def _read_table(path, required):
    """Read a source export and describe any file-level failure.

    Parameters
    ----------
    path : pathlib.Path
        Local CSV or tab-delimited export.
    required : set of str
        Required header columns for this adapter.

    Returns
    -------
    tuple
        Rows and a source status. Example: ([], {"status": "missing",
        "record_count": 0}).
    """
    rows = []
    status = "ok"
    message = None
    try:
        with path.open(encoding="utf-8-sig", newline="") as stream:
            delimiter = "," if path.suffix == ".csv" else "\t"
            reader = csv.DictReader(stream, delimiter=delimiter, strict=True)
            missing = required.difference(reader.fieldnames or [])
            if missing:
                raise ValueError("Missing columns: " + ", ".join(sorted(missing)))
            for row in reader:
                if None in row or any(value is None for value in row.values()):
                    raise ValueError(f"Malformed record near line {reader.line_num}")
                rows.append(row)
    except FileNotFoundError:
        status = "missing"
    except (OSError, UnicodeError, csv.Error, ValueError) as error:
        status = "partial" if rows else "error"
        message = str(error)
    report = {"status": status, "record_count": len(rows)}
    if message is not None:
        report["message"] = message
    return rows, report


def _protein_ids(value):
    """Extract exact UniProt accessions and isoforms from a source field.

    Parameters
    ----------
    value : str
        Target ID or Target IDs from a TPDdb export.

    Returns
    -------
    list of str
        Example for P10275/P10275-3: ["P10275", "P10275-3"].
    """
    accessions = []
    for token in re.split(r"[/;,|\s]+", value.upper()):
        canonical, separator, isoform = token.partition("-")
        if _UNIPROT_ACCESSION.fullmatch(canonical) and (
            not separator or isoform.isdecimal()
        ):
            accessions.append(token)
    return list(dict.fromkeys(accessions))


def _symbol_index(path):
    """Use the existing annotated gene crosswalk for local symbol lookup.

    Parameters
    ----------
    path : pathlib.Path
        Annotated JSONL emitted by preprocess_identifiers().

    Returns
    -------
    tuple
        Symbol-to-UniProt mapping and source report, for example
        ({"btk": "Q06187"}, {"status": "ok", "record_count": 1}).
    """
    approved = defaultdict(set)
    aliases = defaultdict(set)
    count = 0
    try:
        with path.open(encoding="utf-8") as stream:
            for line in stream:
                gene = json.loads(line)
                symbol = gene.get("approved_gene_symbol")
                if not symbol:
                    continue
                accession = gene.get("uniprot_accession")
                candidates = set(gene.get("uniprot_accession_candidates") or [])
                if accession:
                    candidates.add(accession)
                approved[symbol.casefold()].update(candidates)
                for alias in gene.get("aliases") or []:
                    aliases[alias.casefold()].update(candidates or {None})
                count += 1
    except FileNotFoundError:
        return {}, {"status": "missing", "record_count": 0}
    except (ValueError, OSError) as error:
        return {}, {"status": "error", "record_count": 0, "message": str(error)}

    # Approved symbols take precedence over aliases. Require one accession.
    index = {
        symbol: next(iter(accessions))
        for symbol, accessions in {**aliases, **approved}.items()
        if len(accessions) == 1 and None not in accessions
    }
    return index, {"status": "ok", "record_count": count}


def _activity_index(rows, source):
    """Index typed activity observations by compound and exact protein ID.

    Parameters
    ----------
    rows : list of dict
        Activity records from _read_table().
    source : str
        Activity export filename.

    Returns
    -------
    dict
        Example: {("TPD-1", "P12345"): [{"activity_type": "DC50",
        "value": "5 nM", "cell_line": "A549", "is_degradation": True}]}.
    """
    activities = defaultdict(list)
    for row in rows:
        metric = row["Activity Type"].strip()
        value = row["Activity"].strip()
        accessions = _protein_ids(row["Target IDs"])
        number = MEASURED_ACTIVITY.match(value)
        activity = {
            "activity_type": metric,
            "value": value or None,
            "cell_line": row["Cell Line"].strip() or None,
            "source_file": source,
            "is_degradation": bool(
                len(accessions) == 1 and DEGRADATION_METRIC.match(metric)
                and number and float(number[1]) > 0
            ),
        }
        for accession in accessions:
            activities[(row["TPD ID"].strip(), accession)].append(activity)
    return activities


def _molglue_targets(row, symbols):
    """Resolve MolGlueDB substrate labels while preserving source evidence.

    Parameters
    ----------
    row : dict
        MolGlueDB record from _read_table().
    symbols : dict
        Symbol mapping from _symbol_index().

    Returns
    -------
    list of tuple
        Example: [("P12345", "GENE", "DC50 = 5 nM",
        [{"activity_type": "DC50", "value": "5 nM", "cell_line": None,
        "source_file": "MolGlueDB_full.csv", "is_degradation": True}])].
    """
    targets = []
    for field in ("PrimaryTarget", "SecondaryTarget"):
        info = row[field + "DegInfo"].strip() or None
        label = row[field].strip()
        labels = re.split(r"[,;/|]", label)
        # A measurement for a group of labels cannot be assigned to each one.
        metrics = []
        if info and len(labels) == 1:
            metrics = [
                {"activity_type": metric, "value": value, "cell_line": None,
                 "source_file": MOLGLUE, "is_degradation": True}
                for metric, value in MOLGLUE_METRIC.findall(info)
                if float(MEASURED_ACTIVITY.match(value)[1]) > 0
            ]
        for value in labels:
            token = value.strip()
            accession = symbols.get(token.casefold())
            if accession is None and _UNIPROT_ACCESSION.fullmatch(token.upper()):
                accession = token.upper()
            if accession:
                targets.append((accession, token, info, metrics))
    return targets


def _identity(smiles, key, source, source_id, keys_by_smiles):
    """Assign a chemical identity from an InChIKey or exact source SMILES.

    Parameters
    ----------
    smiles, key : str
        Structure and InChIKey as supplied by the source, or empty strings.
    source : str
        Source export filename.
    source_id : str
        Compound identifier from the source export.
    keys_by_smiles : dict
        InChIKeys linked to exact SMILES strings in MolGlueDB.

    Returns
    -------
    tuple
        Internal ID and optional structure fields.
        Example: ("smiles:CCO", "CCO", None).
    """
    smiles = smiles.strip()
    if smiles.casefold() in {"", ".", "-", "na", "n/a", "not available"}:
        smiles = None
    key = key.strip().upper()
    matching_keys = keys_by_smiles.get(smiles, set())
    if not INCHIKEY.fullmatch(key):
        key = next(iter(matching_keys)) if len(matching_keys) == 1 else None
    if key:
        compound_id = f"inchikey:{key}"
    elif smiles and len(matching_keys) < 2:
        compound_id = f"smiles:{smiles}"
    else:
        compound_id = f"{source}:{source_id}"
    return compound_id, smiles, key


def _index_curated_degraders(path, symbols, keys_by_smiles, compounds, by_target):
    """Add curated records and their individually attributed target evidence.

    Parameters
    ----------
    path : pathlib.Path
        Curated CSV beside the raw export directory.
    symbols : dict
        Approved symbols and unambiguous aliases from _symbol_index().
    keys_by_smiles : dict
        Exact SMILES to known InChIKeys from load_degrader_catalog().
    compounds, by_target : dict
        Compound and target indexes populated by load_degrader_catalog().

    Returns
    -------
    dict
        Example: {"status": "ok", "record_count": 18, "indexed_count": 18}.
    """
    rows, report = _read_table(path, CURATED_FIELDS)
    report["indexed_count"] = 0
    unresolved = set()
    invalid_rows = []
    for number, row in enumerate(rows, start=1):
        name = row["compound"].strip()
        modality = row["modality"].strip()
        try:
            evidence_lists = [
                json.loads(row[field])
                for field in ("target_1_evidence", "target_2_evidence")
            ]
            if not name or not modality or any(
                not isinstance(items, list) or not items or any(
                    not isinstance(item, dict)
                    or not isinstance(item.get("target_gene"), str)
                    or not item["target_gene"].strip()
                    for item in items
                )
                for items in evidence_lists
            ):
                raise ValueError("Missing compound details or target evidence")
        except ValueError:
            invalid_rows.append(number)
            continue

        # Use the gene annotation for identity and keep the original protein
        # labels, including source-specific variants and assay context.
        resolved = []
        for item in evidence_lists[0] + evidence_lists[1]:
            gene = item["target_gene"].strip()
            accession = symbols.get(gene.casefold())
            if accession:
                resolved.append((accession, item))
            else:
                unresolved.add(gene)
        if not resolved:
            continue

        source_id = str(number)
        compound_id, smiles, key = _identity(
            row["smiles"], "", CURATED, name, keys_by_smiles
        )
        compound = compounds.setdefault(compound_id, {
            "compound_id": compound_id, "compound_name": name,
            "SMILES": smiles, "InChIKey": key, "modalities": [], "names": [],
        })
        if name not in compound["names"]:
            compound["names"].append(name)
        normalized = {
            "molecular glue": "molecular glue", "e-lytac": "LYTAC",
        }
        for label in modality.split("+"):
            label = label.strip()
            category = normalized.get(label.casefold(), label)
            if category not in compound["modalities"]:
                compound["modalities"].append(category)
        machinery = row["recruited_machinery"].strip() or None
        compound.setdefault("curated_references", []).append({
            "source_file": CURATED, "source_record_id": source_id,
            "modality": modality, "recruited_machinery": machinery,
            "structure_source": row["structure_source"].strip() or None,
            "availability": row["availability"].strip() or None,
        })
        for accession, item in resolved:
            evidence = {
                "compound_id": compound_id, "target_id": accession,
                "source_target_id": accession,
                "source_target_label": item.get("target_protein"),
                "modality": modality, "recruited_machinery": machinery,
                "E3_ligase": machinery if machinery in {"CRBN", "VHL"} else None,
                "lysosome_targeting_receptor": None,
                "reference": item.get("activity_source"),
                "source_database": "curated dual-target degraders",
                "source_file": CURATED, "source_record_id": source_id,
                "degradation_description": item.get("notes"),
                "activities": [], "curated_evidence": item,
            }
            by_target[accession].setdefault(compound_id, []).append(evidence)
        report["indexed_count"] += 1

    if invalid_rows:
        report["invalid_records"] = invalid_rows
    if unresolved:
        report["unresolved_target_genes"] = sorted(unresolved)
    if (invalid_rows or unresolved) and report["status"] == "ok":
        report["status"] = "partial"
    return report


def load_degrader_catalog(raw_dir, *, crosswalk=None):
    """Load local exports into an accession-indexed degrader catalog.

    Parameters
    ----------
    raw_dir : str or pathlib.Path
        Directory containing MolGlueDB and TPDdb exports. The optional
        dual_target_degraders.csv is read from its parent directory.
    crosswalk : str or pathlib.Path or None, optional
        Annotated JSONL from preprocess_identifiers(). Defaults to
        gene_crosswalk_hgnc.jsonl alongside the raw directory.

    Returns
    -------
    dict
        Example for one source with an empty export:
        {"compounds": {}, "by_target": {}, "sources":
        {"MG_main_table.txt": {"status": "ok", "record_count": 0}}}.
    """
    raw = Path(raw_dir)
    crosswalk = (
        raw.parent / "gene_crosswalk_hgnc.jsonl" if crosswalk is None
        else Path(crosswalk)
    )
    sources = {}
    rows_by_source = {}
    fields_by_source = {
        MOLGLUE: MOLGLUE_FIELDS,
        **{filename: MAIN_FIELDS for filename in TPD_MODALITIES},
        **dict.fromkeys(ACTIVITY_BY_MODALITY.values(), ACTIVITY_FIELDS),
        GLUE: MAIN_FIELDS | {"Subtype", "Ligase"},
        PROTAC: MAIN_FIELDS | {"Ligase"},
    }
    for filename, fields in fields_by_source.items():
        rows_by_source[filename], sources[filename] = _read_table(
            raw / filename, fields
        )

    symbols, sources["gene_crosswalk"] = _symbol_index(crosswalk)
    if (
        sources["gene_crosswalk"]["status"] != "ok"
        and sources[MOLGLUE]["status"] == "ok"
        and rows_by_source[MOLGLUE]
    ):
        sources[MOLGLUE]["status"] = "partial"
        sources[MOLGLUE]["message"] = "Symbol crosswalk unavailable."

    # Use exact structures only where the available keys agree.
    keys_by_smiles = defaultdict(set)
    for row in rows_by_source[MOLGLUE]:
        smiles = row["SMILES"].strip()
        key = row["StdInChIKey"].strip().upper()
        if smiles and INCHIKEY.fullmatch(key):
            keys_by_smiles[smiles].add(key)

    activities = {
        filename: _activity_index(rows_by_source[filename], filename)
        for filename in dict.fromkeys(ACTIVITY_BY_MODALITY.values())
    }
    compounds = {}
    by_target = defaultdict(dict)
    for source, modality in {MOLGLUE: "molecular glue", **TPD_MODALITIES}.items():
        for row in rows_by_source[source]:
            if source == GLUE and row["Subtype"].strip().casefold() != "degrader":
                continue
            if source == MOLGLUE:
                source_id = row["id"].strip()
                targets = _molglue_targets(row, symbols)
                name = row["Name"].strip()
                ligase = row["RecruitingProtein"].strip()
                reference = row["SourceAddress_Website"].strip()
                database = "MolGlueDB"
            else:
                source_id = row["TPD ID"].strip()
                source_activities = activities[ACTIVITY_BY_MODALITY[modality]]
                targets = [
                    (accession, None, None,
                     source_activities.get((source_id, accession), []))
                    for accession in _protein_ids(row["Target ID"])
                ]
                name = row["TPD NAME"].strip()
                ligase = row.get("Ligase", "").strip()
                reference = row["Source"].strip()
                database = "TPDdb"
            if not targets:
                continue

            compound_id, smiles, key = _identity(
                row["SMILES"], row.get("StdInChIKey", ""),
                source, source_id, keys_by_smiles
            )
            compound = compounds.setdefault(compound_id, {
                "compound_id": compound_id,
                "compound_name": name or source_id,
                "SMILES": smiles,
                "InChIKey": key,
                "modalities": [],
                "names": [],
            })
            if name and name not in compound["names"]:
                compound["names"].append(name)
            if modality not in compound["modalities"]:
                compound["modalities"].append(modality)

            # Keep isoform observations visible under their parent accession.
            for accession, label, description, measurements in targets:
                canonical = accession.partition("-")[0]
                evidence = {
                    "compound_id": compound_id,
                    "target_id": canonical,
                    "source_target_id": accession,
                    "source_target_label": label,
                    "modality": modality,
                    "E3_ligase": ligase or None,
                    "lysosome_targeting_receptor": (
                        row.get("Lysosome-targeting receptors", "").strip() or None
                    ),
                    "reference": reference or None,
                    "source_database": database,
                    "source_file": source,
                    "source_record_id": source_id,
                    "degradation_description": description,
                    "activities": measurements,
                }
                observations = by_target[canonical].setdefault(compound_id, [])
                if evidence not in observations:
                    observations.append(evidence)
    sources[CURATED] = _index_curated_degraders(
        raw.parent / CURATED, symbols, keys_by_smiles, compounds, by_target
    )
    return {"compounds": compounds, "by_target": dict(by_target), "sources": sources}


def find_degraders(target, catalog):
    """Retrieve compound records indexed to one screened target.

    Parameters
    ----------
    target : dict
        Resolved target from merge_candidate_pairs().
    catalog : dict
        Indexed exports returned by load_degrader_catalog().

    Returns
    -------
    dict
        Example: {"target_id": "P12345", "status": "no_match", "matches": {}}.
        Matches map compound IDs to lists of degradation evidence.
    """
    accession = target["uniprot_id"].strip().upper()
    accession = accession.partition("-")[0]
    matches = catalog["by_target"].get(accession, {})
    curated_status = catalog["sources"].get(CURATED, {}).get("status", "missing")
    complete = curated_status in {"ok", "missing"} and all(
        catalog["sources"][source]["status"] == "ok"
        for source in (MOLGLUE, *TPD_MODALITIES)
    )
    status = "matched" if matches else ("no_match" if complete else "unknown")
    return {"target_id": accession, "status": status, "matches": matches}


def classify_coverage(result_a, result_b):
    """Classify coverage from the two individual lookups.

    Parameters
    ----------
    result_a, result_b : dict
        Results returned by find_degraders().

    Returns
    -------
    str
        Example: "one" when one result is matched and the other is no_match.
    """
    statuses = (result_a["status"], result_b["status"])
    if "unknown" in statuses:
        return "unknown"
    return ("neither", "one", "both")[statuses.count("matched")]


def find_dual_degraders(result_a, result_b):
    """Find shared compounds with measurements or curated target evidence.

    Parameters
    ----------
    result_a, result_b : dict
        Results returned by find_degraders() for two different proteins.

    Returns
    -------
    list of dict
        Example: [{"compound_id": "smiles:CCO", "target_ids":
        ["P12345", "Q67890"], "evidence": {"P12345": [{"activities":
        [{"activity_type": "DC50", "value": "5 nM", "is_degradation": True}]}],
        "Q67890": [{"activities": [{"activity_type": "Dmax", "value": "80%",
        "is_degradation": True}]}]}}]. These are leads for literature review.
    """
    targets = [result_a["target_id"], result_b["target_id"]]
    if len(set(targets)) != 2:
        return []

    dual = []
    common = result_a["matches"].keys() & result_b["matches"].keys()
    for compound_id in sorted(common):
        records_a = result_a["matches"][compound_id]
        records_b = result_b["matches"][compound_id]
        shared_curated_ids = {
            row["source_record_id"] for row in records_a if "curated_evidence" in row
        } & {
            row["source_record_id"] for row in records_b if "curated_evidence" in row
        }
        observations = {
            result["target_id"]: [
                row for row in records
                if ("curated_evidence" in row
                    and row["source_record_id"] in shared_curated_ids)
                or any(activity["is_degradation"] for activity in row["activities"])
            ]
            for result, records in ((result_a, records_a), (result_b, records_b))
        }
        if all(observations.values()):
            dual.append({
                "compound_id": compound_id,
                "target_ids": targets,
                "evidence": observations,
                "evidence_basis": (
                    "curated_reference" if shared_curated_ids
                    else "target_specific_measurements"
                ),
            })
    return dual
