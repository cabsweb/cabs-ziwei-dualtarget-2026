"""Build local cancer specificity, dependency, and protein evidence tables."""

import argparse
import csv
import gzip
import json
import re
import warnings
from collections import Counter, defaultdict
from contextlib import ExitStack
from io import TextIOWrapper
from pathlib import Path
from tempfile import NamedTemporaryFile
from zipfile import ZipFile

import numpy as np
import pandas as pd

from tools.cancer_resolution.cancer import resolve_cancer
from tools.cancer_resolution.depmap import find_cell_models
from tools.specificity.xena import (
    BRAIN_TISSUES,
    SPINAL_CORD,
    SYSTEMIC_FOLD_EXCL_BRAIN,
    classify_bbb_candidates,
    classify_specificity,
)


TPM = "TcgaTargetGtex_rsem_gene_tpm.gz"
COUNTS = "TCGA-GTEx-TARGET-gene-exp-counts.deseq2-normalized.log2.gz"
XENA_FILES = (TPM, COUNTS)
RNA = "OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv"
VERSION = "oncotree_2026_11_20"


def write_parquet(frame, destination):
    """Publish a Parquet table after pandas has finished writing it.

    Parameters
    ----------
    frame : pandas.DataFrame
        A complete table assembled by a preprocessing stage.
    destination : pathlib.Path
        Final path in the output directory.

    Returns
    -------
    pathlib.Path
        Published file path, for example, Path("data/cancer_specificity.parquet").
    """
    # Keep an earlier successful output readable if a rebuild is interrupted.
    with NamedTemporaryFile(dir=destination.parent, suffix=".parquet",
                            delete=False) as stream:
        staging = Path(stream.name)
    try:
        frame.to_parquet(staging, index=False,
                         engine="pyarrow", compression="zstd")
        staging.replace(destination)
    finally:
        staging.unlink(missing_ok=True)
    return destination


INPUTS = {
    "TcgaTargetGtex_rsem_gene_tpm.gz": ("RSEM log2(TPM + 0.001)", 1),
    "TCGA-GTEx-TARGET-gene-exp-counts.deseq2-normalized.log2.gz": (
        "DESeq2-standardized log2(expected count + 1)", 1
    ),
    "TcgaTargetGTEX_phenotype.txt.gz": ("sample classifications", 0),
    "Model.csv": ("model metadata", 0),
    "CRISPRGeneEffect.csv": ("CRISPR gene effect score", 1),
    "OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv": ("log2(TPM + 1)", 6),
    "normal_ihc_data.tsv.zip": ("ordinal IHC staining", 0),
    "cancer_data.tsv.zip": ("sample counts by staining level", 0),
    "subcellular_location.tsv.zip": ("compartment and evidence categories", 0),
    "cancer_cptac.tsv.zip": ("optional protein logFC and adjusted p-value", 0),
    "rna_tissue_consensus.tsv.zip": ("supplementary normal tissue nTPM", 0),
    "CRISPRInferredLibraryEffect.csv": ("library effects by gene; supplementary", 1),
}


def inventory_inputs(raw_dir):
    """Inspect source schemas without reading complete expression matrices.

    Parameters
    ----------
    raw_dir : pathlib.Path
        Directory containing the local source files.

    Returns
    -------
    dict
        Inventory indexed by filename. Missing inputs have a status only.
        Example for an empty directory (one entry shown):
        {"Model.csv": {"status": "missing"}}
    """
    inventory = {}
    for filename, (measurement, leading) in INPUTS.items():
        path = raw_dir / filename
        if not path.is_file():
            inventory[filename] = {"status": "missing"}
            continue

        # Inspect one header and one record directly from the source container.
        with ExitStack() as stack:
            if path.suffix == ".zip":
                archive = stack.enter_context(ZipFile(path))
                member = path.stem
                stream = stack.enter_context(archive.open(member))
            elif path.suffix == ".gz":
                stream = stack.enter_context(gzip.open(path, "rb"))
            else:
                stream = stack.enter_context(path.open("rb"))
            lines = stack.enter_context(
                TextIOWrapper(stream, encoding="utf-8-sig"))
            separator = "," if path.suffix == ".csv" else "\t"
            reader = csv.reader(lines, delimiter=separator)
            header = next(reader)
            row = next(reader)
            if len(header) != len(row):
                raise ValueError(
                    f"Header and first record widths differ in {filename}")

        # Keep compact examples for repeated gene and sample columns.
        preview = leading + 3 if leading else len(header)
        inventory[filename] = {
            "status": "present",
            "file_bytes": path.stat().st_size,
            "measurement": measurement,
            "source_release": {TPM: "2016-09-03", COUNTS: "2018-05-08"}.get(filename),
            "column_count": len(header),
            "header_preview": header[:preview],
            "first_record_preview": row[:preview],
        }
    return inventory


HPA = (
    "normal_ihc_data.tsv.zip",
    "cancer_data.tsv.zip",
    "subcellular_location.tsv.zip",
    "cancer_cptac.tsv.zip",
    "rna_tissue_consensus.tsv.zip",
)
DEPMAP = {
    "CRISPRGeneEffect.csv": 1,
    RNA: 6,
}
ENSEMBL = re.compile(r"(ENSG[0-9]+)(?:\.[0-9]+)?")
DEPMAP_GENE = re.compile(r"(.+) \(([0-9]+)\)")


def collect_identifiers(raw_dir):
    """Read source identifiers while retaining only unique identifier records.

    Parameters
    ----------
    raw_dir : pathlib.Path
        Directory containing the Xena, HPA and DepMap inputs.

    Returns
    -------
    tuple
        Ensembl evidence, DepMap headers and unparsed identifiers.
        Example with abbreviated source names::

            (
                {"ENSG00000000003": {"hpa": {"ENSG00000000003"}}},
                {"depmap": {"TSPAN6 (7105)"}},
                {"xena": {"unexpected_identifier"}},
            )
    """
    ensembl = defaultdict(lambda: defaultdict(set))
    depmap = {}
    unparsed = defaultdict(set)

    # Xena is gene-major. Read one decompressed line at a time and keep its key.
    for filename in XENA_FILES:
        with gzip.open(raw_dir / filename, "rb") as stream:
            next(stream)
            for line in stream:
                source_id = line.split(b"\t", 1)[0].decode("utf-8")
                match = ENSEMBL.fullmatch(source_id)
                if match:
                    ensembl[match[1]][filename].add(source_id)
                else:
                    unparsed[filename].add(source_id)

    # HPA provides an Ensembl ID and a source gene symbol on each evidence row.
    for filename in HPA:
        with ZipFile(raw_dir / filename) as archive:
            with archive.open(Path(filename).stem) as member:
                rows = csv.DictReader(TextIOWrapper(member, encoding="utf-8-sig"),
                                      delimiter="\t")
                for row in rows:
                    source_id = row["Gene"]
                    match = ENSEMBL.fullmatch(source_id)
                    if match:
                        ensembl[match[1]][filename].add(
                            (source_id, row["Gene name"]))
                    else:
                        unparsed[filename].add(source_id)

    # DepMap is model-major. All source gene identifiers are in its header.
    for filename, first_gene in DEPMAP.items():
        with (raw_dir / filename).open(encoding="utf-8-sig", newline="") as stream:
            headers = next(csv.reader(stream))[first_gene:]
        depmap[filename] = {header for header in headers
                            if DEPMAP_GENE.fullmatch(header)}
        unparsed[filename].update(set(headers) - depmap[filename])
    return ensembl, depmap, unparsed


def build_crosswalk(ensembl, depmap, unparsed):
    """Make conservative exact-symbol joins and report unresolved records.

    Parameters
    ----------
    ensembl, depmap, unparsed : dict
        Source evidence returned by collect_identifiers().

    Returns
    -------
    tuple
        Crosswalk rows and an audit report. Example with abbreviated fields::

            ([{"ensembl_id": "ENSG00000000003", "entrez_id": "7105",
               "depmap_mapping": "exact_symbol_match"}],
             {"counts": {"exact_symbol_match": 1}})
    """
    hpa_symbols = defaultdict(set)
    symbols_by_gene = {}
    entrez_by_symbol = defaultdict(set)
    sources_by_entrez = defaultdict(lambda: defaultdict(set))
    symbols_by_entrez = defaultdict(set)

    # Index both directions so a reused symbol or conflicting ID stays unresolved.
    for gene_id, sources in ensembl.items():
        symbols = {symbol for source in HPA for _, symbol in sources.get(source, ())
                   if symbol}
        symbols_by_gene[gene_id] = symbols
        for symbol in symbols:
            hpa_symbols[symbol].add(gene_id)

    for source, headers in depmap.items():
        for header in headers:
            symbol, entrez = DEPMAP_GENE.fullmatch(header).groups()
            entrez_by_symbol[symbol].add(entrez)
            sources_by_entrez[entrez][source].add(header)
            symbols_by_entrez[entrez].add(symbol)

    rows = []
    matched = set()
    counts = Counter()
    for gene_id, sources in sorted(ensembl.items()):
        symbols = symbols_by_gene[gene_id]
        symbol = next(iter(symbols)) if len(symbols) == 1 else None
        candidates = {
            entrez for name in symbols for entrez in entrez_by_symbol[name]}
        entrez = next(iter(candidates)) if len(candidates) == 1 else None
        collision = any(len(sources.get(source, ()))
                        > 1 for source in XENA_FILES)
        # A shared key is provisional gene evidence. It does not prove biotype.
        if (collision or len(symbols) > 1 or len(candidates) > 1
                or (symbol and len(hpa_symbols[symbol]) > 1)
                or (entrez and len(symbols_by_entrez[entrez]) > 1)):
            status = "ambiguous"
            entrez = None
        elif entrez:
            status = "exact_symbol_match"
            matched.add(entrez)
        else:
            status = "unresolved"
        counts[status] += 1
        counts["xena_version_collisions"] += int(collision)

        depmap_sources = sources_by_entrez[entrez] if entrez else {}
        rows.append({
            "ensembl_id": gene_id,
            "source_gene_symbol": symbol,
            "approved_gene_symbol": None,
            "entrez_id": entrez,
            "hgnc_id": None,
            "uniprot_accession": None,
            "gene_biotype": None,
            "aliases": [],
            "depmap_mapping": status,
            "candidate_entrez_ids": sorted(candidates),
            "xena_version_collision": collision,
            "protein_coding_evidence": (
                "DepMap protein-coding expression header"
                if RNA in depmap_sources else None
            ),
            "source_identifiers": {
                source: sorted(values)
                for source, values in sorted({**sources, **depmap_sources}.items())
            },
        })

    # Retain unmatched DepMap headers and keys that did not fit the source formats.
    audit = {
        "counts": dict(counts),
        "unparsed": {source: sorted(values) for source, values in unparsed.items()
                     if values},
        "unmatched_depmap": {
            entrez: {
                source: sorted(values) for source, values in sorted(sources.items())
            }
            for entrez, sources in sorted(sources_by_entrez.items())
            if entrez not in matched
        },
    }
    return rows, audit


def enrich_crosswalk(draft_path, annotation_path, audit_path, output_path):
    """Join by stable Ensembl ID and check DepMap links by exact Entrez ID.

    Parameters
    ----------
    draft_path, audit_path : pathlib.Path
        Crosswalk JSONL and audit from preprocess_identifiers().
    annotation_path : pathlib.Path
        Official HGNC complete-set tab-separated file.
    output_path : pathlib.Path
        Destination for the enriched JSONL.

    Returns
    -------
    dict
        Example with abbreviated counters::

            {"hgnc_matched": 1, "new_depmap_links": 1}
    """
    by_ensembl = defaultdict(list)
    entrez_owners = defaultdict(set)

    # Index approved reports and retain all owners to detect conflicting IDs.
    with annotation_path.open(encoding="utf-8-sig", newline="") as stream:
        for report in csv.DictReader(stream, delimiter="\t"):
            gene_id = report["ensembl_gene_id"]
            if report["status"] != "Approved" or not gene_id:
                continue
            by_ensembl[gene_id].append(report)
            if report["entrez_id"]:
                entrez_owners[report["entrez_id"]].add(gene_id)

    # Reuse source headers from both matched and unmatched draft records.
    depmap_sources = json.loads(audit_path.read_text())["unmatched_depmap"]
    with draft_path.open(encoding="utf-8") as stream:
        for line in stream:
            record = json.loads(line)
            entrez = record["entrez_id"]
            if entrez:
                depmap_sources[entrez] = {
                    source: values
                    for source, values in record["source_identifiers"].items()
                    if source.endswith(".csv")
                }

    counts = Counter()
    with draft_path.open(encoding="utf-8") as stream:
        with output_path.open("w", encoding="utf-8") as output:
            for line in stream:
                record = json.loads(line)
                reports = by_ensembl.get(record["ensembl_id"], [])
                record["hgnc_candidate_ids"] = [r["hgnc_id"] for r in reports]
                record["hgnc_annotation_status"] = (
                    "missing" if not reports else "ambiguous"
                )
                if len(reports) == 1:
                    report = reports[0]
                    old_entrez = record["entrez_id"]
                    entrez = report["entrez_id"]
                    accessions = report["uniprot_ids"].split("|")
                    accessions = sorted({item for item in accessions if item})
                    record.update({
                        "hgnc_annotation_status": "matched",
                        "hgnc_id": report["hgnc_id"],
                        "approved_gene_symbol": report["symbol"],
                        "hgnc_locus_group": report["locus_group"],
                        "hgnc_locus_type": report["locus_type"],
                        "hgnc_entrez_id": entrez or None,
                        "uniprot_accession_candidates": accessions,
                        "uniprot_accession": (
                            accessions[0] if len(accessions) == 1 else None
                        ),
                        "aliases": sorted({
                            alias for field in ("alias_symbol", "prev_symbol")
                            for alias in report[field].split("|") if alias
                        }),
                    })

                    # Keep contradictions visible. Link only a unique Entrez owner.
                    conflict = bool(
                        entrez and (
                            len(entrez_owners[entrez]) != 1
                            or (old_entrez and old_entrez != entrez)
                        )
                    )
                    if conflict:
                        record["depmap_mapping_hgnc"] = "conflict"
                    elif record["xena_version_collision"]:
                        record["depmap_mapping_hgnc"] = "xena_version_collision"
                    elif entrez in depmap_sources:
                        record["entrez_id"] = entrez
                        record["depmap_mapping_hgnc"] = "exact_entrez_match"
                        record["source_identifiers"].update(
                            depmap_sources[entrez])
                        if not old_entrez:
                            counts["new_depmap_links"] += 1
                    else:
                        record["depmap_mapping_hgnc"] = "no_exact_entrez_match"

                    if record["depmap_mapping"] != "exact_symbol_match":
                        counts["previously_unresolved_or_ambiguous_annotated"] += 1
                        counts[f'annotated_{record["depmap_mapping"]}'] += 1

                counts[f'hgnc_{record["hgnc_annotation_status"]}'] += 1
                if "depmap_mapping_hgnc" in record:
                    counts[f'depmap_{record["depmap_mapping_hgnc"]}'] += 1
                output.write(json.dumps(record) + "\n")
    return dict(counts)


def annotate_crosswalk(gtf_path, crosswalk_path, output_path):
    """Match Xena gene versions to GENCODE and annotate other stable IDs.

    Parameters
    ----------
    gtf_path : pathlib.Path
        Official GENCODE v23 GTF gzip file.
    crosswalk_path : pathlib.Path
        JSONL produced by enrich_crosswalk().
    output_path : pathlib.Path
        Destination for the annotated JSONL.

    Returns
    -------
    dict
        Example with abbreviated counters::

            {"exact_version": 1, "exact_version_protein_coding": 1}
    """
    by_version = defaultdict(set)
    loci_by_version = defaultdict(set)
    versions_by_stable_id = defaultdict(set)

    # Read only gene features and retain release-specific annotations.
    with gzip.open(gtf_path, "rt", encoding="utf-8") as gtf:
        header = next(gtf)
        if "GRCh38" not in header or "version 23 (Ensembl 81)" not in header:
            raise ValueError("Expected the GENCODE v23 GRCh38 annotation")
        for line in gtf:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 8)
            if fields[2] != "gene":
                continue
            attrs = dict(re.findall(r'(\w+) "([^"]*)";', fields[8]))
            versioned_id = attrs["gene_id"]
            by_version[versioned_id].add(
                (attrs["gene_name"], attrs["gene_type"]))
            loci_by_version[versioned_id].add(
                (fields[0], int(fields[3]), int(fields[4]), fields[6])
            )
            versions_by_stable_id[versioned_id.split(
                ".", 1)[0]].add(versioned_id)

    counts = Counter()
    with crosswalk_path.open(encoding="utf-8") as source:
        with output_path.open("w", encoding="utf-8") as output:
            for line in source:
                record = json.loads(line)
                xena_ids = {
                    source_id for dataset in XENA_FILES
                    for source_id in record["source_identifiers"].get(dataset, ())
                }
                candidate_ids = xena_ids or versions_by_stable_id[record["ensembl_id"]]
                annotations = {annotation for key in candidate_ids
                               for annotation in by_version.get(key, ())}
                # Preserve every locus independently of the symbol join outcome.
                record["gencode_v23_loci"] = [
                    {
                        "gene_id": key,
                        "assembly": "GRCh38.p3",
                        "chromosome": chromosome,
                        "start_1_based": start,
                        "end_1_based_inclusive": end,
                        "strand": strand,
                    }
                    for key in sorted(candidate_ids)
                    for chromosome, start, end, strand in sorted(loci_by_version[key])
                ]
                # Require all Xena versions to exist and agree before assigning biotype.
                if not candidate_ids or any(key not in by_version for key in candidate_ids):
                    status = "missing"
                elif len(annotations) != 1 or record["xena_version_collision"]:
                    status = "ambiguous"
                else:
                    status = "exact_version" if xena_ids else "stable_id"
                    name, biotype = next(iter(annotations))
                    record["gencode_v23_gene_name"] = name
                    record["gene_biotype"] = biotype
                    record["gencode_v23_gene_ids"] = sorted(candidate_ids)
                    if biotype == "protein_coding":
                        counts[f"{status}_protein_coding"] += 1
                counts[status] += 1
                if xena_ids:
                    counts[f"xena_{status}"] += 1
                record["gencode_v23_match"] = status
                # Keep the original symbol decision and record the stable-ID outcome.
                if (record["depmap_mapping"] == "ambiguous"
                        or record["hgnc_annotation_status"] == "ambiguous"):
                    depmap_match = record.get("depmap_mapping_hgnc")
                    record["ambiguity_review"] = {
                        "xena_identity": status,
                        "hgnc_identity": record["hgnc_annotation_status"],
                        "depmap_identity": (
                            "resolved_by_hgnc_entrez"
                            if depmap_match == "exact_entrez_match" else "unresolved"
                        ),
                        "locus_evidence": "available" if record["gencode_v23_loci"]
                        else "missing",
                    }
                output.write(json.dumps(record) + "\n")
    return dict(counts)


def update_audit(crosswalk_path, audit_path, annotation_counts):
    """Record stable-ID outcomes and loci alongside the original audit.

    Parameters
    ----------
    crosswalk_path : pathlib.Path
        Annotated JSONL written by annotate_crosswalk().
    audit_path : pathlib.Path
        Original audit JSON produced by preprocess_identifiers().
    annotation_counts : dict
        Release-specific counts returned by annotate_crosswalk().

    Returns
    -------
    dict
        Example summary with abbreviated counts::

            {"records_reviewed": 1, "depmap_resolved_by_hgnc_entrez": 1}
    """
    audit = json.loads(audit_path.read_text(encoding="utf-8"))
    reviews = {}
    shared_symbols = defaultdict(set)
    confirmed_entrez = set()
    summary = Counter()

    # Retain all evidence for reviewed keys and count exact DepMap links.
    with crosswalk_path.open(encoding="utf-8") as stream:
        for line in stream:
            record = json.loads(line)
            if record.get("depmap_mapping_hgnc") == "exact_entrez_match":
                confirmed_entrez.add(record["entrez_id"])
            if "ambiguity_review" not in record:
                continue

            gene_id = record["ensembl_id"]
            fields = (
                "source_gene_symbol", "approved_gene_symbol", "hgnc_candidate_ids",
                "hgnc_entrez_id", "candidate_entrez_ids", "source_identifiers",
                "gencode_v23_gene_name", "gene_biotype", "gencode_v23_loci",
                "depmap_mapping", "depmap_mapping_hgnc",
            )
            review = {field: record.get(field) for field in fields}
            review.update(record["ambiguity_review"])
            reviews[gene_id] = review
            summary["records_reviewed"] += 1
            summary["depmap_" + review["depmap_identity"]] += 1
            summary["gencode_locus_" + review["locus_evidence"]] += 1
            summary["hgnc_" + review["hgnc_identity"]] += 1

            # HPA can list more than one symbol for a single Ensembl key.
            symbols = {
                value[1] for source, values in record["source_identifiers"].items()
                if source.endswith(".zip") for value in values if value[1]
            }
            for symbol in symbols:
                shared_symbols[symbol].add(gene_id)

    # Preserve the original unmatched set for reproducibility and report the remainder.
    remaining = {
        entrez: sources for entrez, sources in audit["unmatched_depmap"].items()
        if entrez not in confirmed_entrez
    }
    audit["stable_id_and_locus_review"] = {
        "assembly": "GRCh38.p3",
        "annotation_counts": annotation_counts,
        "summary": dict(summary),
        "records": reviews,
        "shared_hpa_symbols": {
            symbol: sorted(genes) for symbol, genes in sorted(shared_symbols.items())
            if len(genes) > 1
        },
        "remaining_unmatched_depmap": remaining,
        "locus_policy": (
            "GENCODE intervals support locus review. A source record without "
            "a comparable interval cannot be resolved by coordinates alone."
        ),
    }
    audit_path.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    return dict(summary)


def read_source_groups(raw):
    """Index Xena samples by study, phenotype and disease, and read HPA labels.

    Parameters
    ----------
    raw : pathlib.Path
        Directory containing the local Xena and HPA data.

    Returns
    -------
    tuple
        For example, ({("GTEX", "Normal Tissue", "Lung"): {"GTEX-EXAMPLE"}},
        {"lung cancer"}).
    """
    groups = defaultdict(set)
    sample_groups = {}
    # Preserve legacy bytes in unused phenotype fields such as TARGET primary site.
    with gzip.open(raw / "TcgaTargetGTEX_phenotype.txt.gz", "rt",
                   encoding="utf-8", errors="surrogateescape") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["_study"] not in {"TCGA", "GTEX"}:
                continue
            key = (row["_study"], row["_sample_type"],
                   row["primary disease or tissue"])
            sample_id = row["sample"]
            for value in (*key, sample_id):
                value.encode("utf-8")
            if sample_id in sample_groups and sample_groups[sample_id] != key:
                raise ValueError(
                    f"Conflicting Xena phenotype rows for {sample_id}")
            sample_groups[sample_id] = key
            groups[key].add(sample_id)

    # Read HPA category labels directly from the ZIP.
    with ZipFile(raw / "cancer_data.tsv.zip") as archive:
        with archive.open("cancer_data.tsv") as member:
            rows = csv.DictReader(TextIOWrapper(member, encoding="utf-8-sig"),
                                  delimiter="\t")
            categories = {row["Cancer"] for row in rows}
    return groups, categories


def build_mapping(catalog, raw, rule_file):
    """Build eligible and review-only mappings with explicit cohort boundaries.

    Parameters
    ----------
    catalog : dict
        Versioned catalog accepted by tools.cancer_resolution.cancer.resolve_cancer.
    raw : pathlib.Path
        Input directory passed to read_source_groups() and find_cell_models().
    rule_file : pathlib.Path
        Curated TSV connecting OncoTree codes to source labels.

    Returns
    -------
    dict
        Example with abbreviated output::

            {"oncotree_version": "oncotree_2026_11_20",
             "cancers": {"LUAD": {"tcga_status": "explicit"}},
             "tcga_diseases_pending_review": ["Brain Lower Grade Glioma"]}
    """
    groups, hpa_categories = read_source_groups(raw)
    primary_types = {"Primary Tumor",
                     "Primary Blood Derived Cancer - Peripheral Blood"}
    primary = defaultdict(set)
    adjacent = defaultdict(set)
    gtex = {}
    # Keep TCGA adjacent normals and GTEx healthy samples in distinct groups.
    for (study, sample_type, label), samples in groups.items():
        if study == "TCGA" and sample_type in primary_types:
            primary[label].update(samples)
        elif study == "TCGA" and sample_type == "Solid Tissue Normal":
            adjacent[label].update(samples)
        elif study == "GTEX" and sample_type == "Normal Tissue":
            gtex[label] = sorted(samples)

    with rule_file.open(encoding="utf-8", newline="") as stream:
        rules = {}
        assigned_labels = set()
        for row in csv.DictReader(stream, delimiter="\t"):
            code = row["oncotree_code"]
            tcga = row["tcga_disease"]
            tissues = row["gtex_tissues"].split(
                "|") if row["gtex_tissues"] else []
            category = row["hpa_category"]
            if (code in rules or tcga in assigned_labels or tcga not in primary
                    or any(label not in gtex for label in tissues)
                    or (category and category not in hpa_categories)):
                raise ValueError(
                    f"Invalid or duplicate cohort rule for {code}")
            rules[code] = {**row, "gtex_tissues": tissues}
            assigned_labels.add(tcga)

    catalog_codes = {row["code"] for row in catalog["tumor_types"]}
    if missing := rules.keys() - catalog_codes:
        raise ValueError(
            f"Cohort rules contain unknown OncoTree codes: {sorted(missing)}")

    # Add curated TCGA names as aliases only when they resolve unambiguously.
    catalog = {**catalog,
               "tumor_types": [dict(row) for row in catalog["tumor_types"]]}
    for row in catalog["tumor_types"]:
        if row["code"] in rules:
            alias = rules[row["code"]]["tcga_disease"]
            row["aliases"] = sorted({*(row.get("aliases") or []), alias})
    for code, rule in rules.items():
        resolved = resolve_cancer(rule["tcga_disease"], catalog)
        if resolved["status"] != "resolved" or resolved["cancer"]["cancer_id"] != code:
            raise ValueError(f"TCGA alias does not resolve uniquely to {code}")

    # Use the resolver for descendants and the existing model selector for IDs.
    cancers = {}
    for code in sorted(catalog_codes):
        resolution = resolve_cancer(code, catalog)
        if resolution["status"] != "resolved":
            raise ValueError(
                f"OncoTree resolution failed for {code}: {resolution}")
        cancer = resolution["cancer"]
        models, source = find_cell_models(cancer, raw / "Model.csv")
        if source["status"] == "error":
            raise ValueError(source["message"])
        rule = rules.get(code)
        tcga = rule["tcga_disease"] if rule else None
        tissues = rule["gtex_tissues"] if rule else []
        category = rule["hpa_category"] if rule else None
        descendants = set(cancer["descendant_codes"])
        related = [
            mapped for mapped in sorted(rules)
            if mapped in descendants
        ]
        cancers[code] = {
            **cancer,
            "tcga_status": "explicit" if rule else "no_explicit_mapping",
            "tcga_disease": tcga,
            "tcga_primary_sample_ids": sorted(primary.get(tcga, ())),
            "tcga_adjacent_normal_sample_ids": sorted(adjacent.get(tcga, ())),
            "gtex_healthy_tissues": tissues,
            "hpa_category": category or None,
            "hpa_category_scope": "category_context" if category else None,
            "related_oncotree_codes_with_rules": related,
            "review_note": (rule["review_note"] or None) if rule else None,
            "depmap_status": source["status"],
            "depmap_model_count": source["record_count"],
            "depmap_models": {model["depmap_id"]: model["oncotree_code"]
                              for model in models},
        }

    # Add mapped ancestor codes after all rows exist. Related codes are review context.
    for mapped in rules:
        for code in cancers[mapped]["descendant_codes"]:
            related = cancers[code]["related_oncotree_codes_with_rules"]
            if mapped not in related:
                related.append(mapped)
                related.sort()

    return {
        "oncotree_version": catalog["version"],
        "sample_membership_source": "Xena phenotype; intersect each matrix separately",
        "gtex_normal_sample_ids_by_tissue": dict(sorted(gtex.items())),
        "tcga_diseases_pending_review": sorted(primary.keys() - assigned_labels),
        "cancers": cancers,
    }


BATCH_SIZE = 500


def matrix_statistics(path, cohort_map, genes, codes, coverage_tpm, limit):
    """Read each selected gene once and summarize it across sample groups.

    Parameters
    ----------
    path : pathlib.Path
        Raw Xena matrix, either TPM or standardized counts.
    cohort_map : dict
        Output of build_mapping().
    genes : dict
        Exact versioned gene IDs from the annotated GENCODE crosswalk.
    codes : list of str
        Explicit cohort codes in cohort_map.
    coverage_tpm : float
        Per-sample abundance threshold for the TPM pass.
    limit : int or None
        Limit on matched genes for a pilot.

    Yields
    ------
    tuple
        Batch statistics with compact NumPy arrays. Example with one group::

            (
                ["ENSG000001"],
                {("normal", "Lung"): np.array([[1.5, 2.4, 12]])},
                {"normal:Lung": 12},
            )
    """
    is_tpm = path.name == TPM
    cancer_map = cohort_map["cancers"]
    normals = cohort_map["gtex_normal_sample_ids_by_tissue"]
    groups = {("normal", label): ids for label, ids in normals.items()}
    for code in codes:
        cancer = cancer_map[code]
        groups["tumor", code] = cancer["tcga_primary_sample_ids"]
        groups["adjacent", code] = cancer["tcga_adjacent_normal_sample_ids"]
        groups["healthy", code] = sorted({
            sample for tissue in cancer["gtex_healthy_tissues"]
            for sample in normals[tissue]
        })

    with gzip.open(path, "rt", encoding="utf-8") as stream:
        # Each matrix has a different sample universe and order.
        header = next(stream).rstrip("\r\n").split("\t")[1:]
        positions = {sample: index for index, sample in enumerate(header)}
        if len(positions) != len(header):
            raise ValueError(f"Duplicate sample IDs in {path.name}")
        indices = {
            key: np.array([positions[s]
                          for s in samples if s in positions], dtype=int)
            for key, samples in groups.items()
        }
        sample_counts = {":".join(key): len(columns)
                         for key, columns in indices.items()}
        matched = set()
        batch_ids = []
        batch_values = []
        for line in stream:
            gene, values = line.split("\t", 1)
            if gene not in genes:
                continue
            if gene in matched:
                raise ValueError(f"Duplicate gene {gene} in {path.name}")
            matched.add(gene)

            # Parse the numeric fast path, preserving missing tokens as NaN.
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", DeprecationWarning)
                numbers = np.fromstring(values, dtype=np.float64, sep="\t")
            if len(numbers) != len(header):
                tokens = values.rstrip("\r\n").split("\t")
                if len(tokens) != len(header):
                    raise ValueError(
                        f"Incorrect row width for {gene} in {path.name}")
                numbers = np.array([
                    float(token) if token not in {
                        "NA", "N/A", "", "null"} else np.nan
                    for token in tokens
                ])
            numbers[~np.isfinite(numbers)] = np.nan
            np.exp2(numbers, out=numbers)
            numbers -= 0.001 if is_tpm else 1.0
            np.maximum(numbers, 0, out=numbers)
            batch_ids.append(genes[gene])
            batch_values.append(numbers)

            # Calculate medians on the linear scale, including even-sized groups.
            final_pilot_batch = limit is not None and len(matched) == limit
            if len(batch_ids) == BATCH_SIZE or final_pilot_batch:
                yield batch_ids, summarize_batch(batch_values, indices, is_tpm,
                                                 coverage_tpm), sample_counts
                batch_ids, batch_values = [], []
                if final_pilot_batch:
                    break
        if batch_ids:
            yield batch_ids, summarize_batch(batch_values, indices, is_tpm,
                                             coverage_tpm), sample_counts


def summarize_batch(rows, indices, is_tpm, coverage_tpm):
    """Summarize a gene block across the sample indices from matrix_statistics().

    Parameters
    ----------
    rows : list of numpy.ndarray
        Linear expression rows decoded by matrix_statistics().
    indices : dict
        Sample column indices built by matrix_statistics().
    is_tpm : bool
        Calculate p90 for normal tissues and coverage for tumors when true.
    coverage_tpm : float
        TPM threshold for tumor coverage supplied by matrix_statistics().

    Returns
    -------
    dict
        Group to median, p90 or coverage, and nonmissing count. Example::

            {("tumor", "LUAD"): np.array([[12.0, 0.75, 4.0]])}
    """
    values = np.stack(rows)
    stats = {}
    for key, columns in indices.items():
        result = np.full((len(rows), 3), np.nan)
        result[:, 2] = 0
        if len(columns):
            subset = values[:, columns]
            counts = np.isfinite(subset).sum(axis=1)
            result[:, 2] = counts
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", "All-NaN slice encountered")
                result[:, 0] = np.nanmedian(subset, axis=1)
                if is_tpm and key[0] == "normal":
                    result[:, 1] = np.nanpercentile(subset, 90, axis=1)
            if is_tpm and key[0] == "tumor":
                np.divide((subset >= coverage_tpm).sum(axis=1), counts,
                          out=result[:, 1], where=counts > 0)
        stats[key] = result
    return stats


def summarize_matrix(path, cohort_map, genes, codes, options):
    """Build compact pandas summaries from one expression matrix.

    Parameters
    ----------
    path, cohort_map, genes, codes : object
        Inputs passed to matrix_statistics().
    options : argparse.Namespace
        Coverage threshold and optional pilot limits from the CLI.

    Returns
    -------
    tuple
        Normal tissue rows, cohort rows, and sample counts. Example::

            (DataFrame({"tissue_name": ["Lung"]}),
             DataFrame({"cancer_type": ["LUAD"]}), {"tumor:LUAD": 513})
    """
    normal_frames = []
    cancer_frames = []
    tpm = path.name == TPM
    sample_counts = {}
    tissues = sorted(cohort_map["gtex_normal_sample_ids_by_tissue"])
    excluded = BRAIN_TISSUES
    if getattr(options, "exclude_spinal_cord", False):
        excluded = excluded | {SPINAL_CORD}
    retained = np.array([tissue not in excluded for tissue in tissues])
    for ids, stats, sample_counts in matrix_statistics(
        path, cohort_map, genes, codes, options.coverage_tpm, options.limit
    ):
        normal = np.stack([stats["normal", tissue]
                          for tissue in tissues], axis=1)
        finite = np.isfinite(normal[:, :, 0])
        maxima = np.where(finite, normal[:, :, 0], -np.inf)
        maximum_index = maxima.argmax(axis=1)
        maximum = maxima[np.arange(len(ids)), maximum_index]
        maximum[~np.isfinite(maximum)] = np.nan
        maximum_name = np.where(np.isfinite(maximum), np.array(tissues)[maximum_index],
                                None)
        if not tpm:
            # Use DESeq2 tissue medians, retaining spinal cord by default.
            retained_tissues = np.array(tissues)[retained]
            retained_maxima = maxima[:, retained]
            alt_index = retained_maxima.argmax(axis=1)
            alt_max = retained_maxima[np.arange(len(ids)), alt_index]
            alt_max[~np.isfinite(alt_max)] = np.nan
            alt_tissue = np.where(np.isfinite(alt_max),
                                  retained_tissues[alt_index], None)
            alt_tissue_count = finite[:, retained].sum(axis=1)
        if tpm:
            normal_frames.append(pd.DataFrame({
                "ensembl_id": np.repeat(ids, len(tissues)),
                "tissue_id": np.tile(tissues, len(ids)),
                "tissue_name": np.tile(tissues, len(ids)),
                "median_tpm": normal[:, :, 0].ravel(),
                "p90_tpm": normal[:, :, 1].ravel(),
                "sample_count": normal[:, :, 2].ravel().astype(int),
                "source": f"UCSC Xena Toil / {TPM} / 2016-09-03",
            }))
        for code in codes:
            tumor = stats["tumor", code]
            adjacent = stats["adjacent", code]
            healthy = stats["healthy", code]
            scaling = "tpm" if tpm else "normalized_count"
            frame = pd.DataFrame({
                "ensembl_id": ids,
                "cancer_type": code,
                f"tumor_median_{scaling}": tumor[:, 0],
                f"adjacent_normal_median_{scaling}": adjacent[:, 0],
                f"healthy_normal_median_{scaling}": healthy[:, 0],
                f"max_normal_tissue_{scaling}": maximum,
                "max_normal_tissue_name" if tpm else "max_count_normal_tissue_name":
                    maximum_name,
            })
            count_suffix = "" if tpm else "_deseq2"
            for role, group in (("tumor", tumor), ("adjacent_normal", adjacent),
                                ("healthy_normal", healthy)):
                frame[f"{role}_sample_count{count_suffix}"] = group[:,
                                                                    2].astype(int)
            if tpm:
                frame["tumor_coverage"] = tumor[:, 1]
            else:
                epsilon = options.fold_pseudocount
                for role, denominator in (("adjacent", adjacent[:, 0]),
                                          ("healthy", healthy[:, 0]),
                                          ("systemic", maximum)):
                    frame[f"{role}_fold_change"] = (tumor[:, 0] + epsilon) / (
                        denominator + epsilon
                    )
                frame["deseq2_normal_tissues_with_data"] = finite.sum(axis=1)
                frame["max_normal_tissue_normalized_count_excl_brain"] = alt_max
                frame["max_count_normal_tissue_name_excl_brain"] = alt_tissue
                frame["deseq2_excl_brain_tissues_with_data"] = alt_tissue_count
                frame["systemic_fc_excl_brain"] = (
                    (tumor[:, 0] + epsilon) / (alt_max + epsilon)
                )
            cancer_frames.append(frame)
    normal_table = pd.concat(normal_frames, ignore_index=True) if tpm else None
    return normal_table, pd.concat(cancer_frames, ignore_index=True), sample_counts


def preprocess_expression(raw, directory, options):
    """Join derived TPM and DESeq2 summaries and write the Xena tables.

    Parameters
    ----------
    raw : pathlib.Path
        Directory containing the raw Xena matrices.
    directory : pathlib.Path
        Output directory with the cohort mapping and GENCODE crosswalk.
    options : argparse.Namespace
        Expression thresholds and optional pilot cohort and gene limit.

    Returns
    -------
    dict
        Output counts and cohort diagnostics, for example::

            {"normal_tissue_expression_rows": 51, "cancer_specificity_rows": 1}
    """
    cohort_map = json.loads(
        (directory / "cancer_cohort_mapping.json").read_text())
    codes = options.cohort or [
        code for code, row in cohort_map["cancers"].items() if row["tcga_disease"]
    ]
    codes = sorted(set(codes))
    if any(not cohort_map["cancers"].get(code, {}).get("tcga_disease")
           for code in codes):
        raise ValueError("Use cohort codes with explicit TCGA mappings")

    # GENCODE annotations are matched to the original versioned matrix IDs.
    genes = {}
    symbols = {}
    with (directory / "gene_crosswalk_gencode_v23.jsonl").open() as stream:
        for line in stream:
            record = json.loads(line)
            if (record["gene_biotype"] != "protein_coding"
                    or record["gencode_v23_match"] != "exact_version"):
                continue
            stable_id = record["ensembl_id"]
            symbols[stable_id] = (
                record["approved_gene_symbol"] or record["gencode_v23_gene_name"]
            )
            for version in record["gencode_v23_gene_ids"]:
                genes[version] = stable_id

    normal, tpm, tpm_samples = summarize_matrix(
        raw / TPM, cohort_map, genes, codes, options
    )
    _, counts, deseq_samples = summarize_matrix(
        raw / COUNTS, cohort_map, genes, codes, options
    )
    features = tpm.merge(counts, on=["ensembl_id", "cancer_type"], how="outer",
                         validate="one_to_one")
    features["gene_symbol"] = features["ensembl_id"].map(symbols)
    classified = classify_specificity(
        features, vars(options), len(
            cohort_map["gtex_normal_sample_ids_by_tissue"])
    )
    features[["is_specific", "specificity_tier"]] = classified[
        ["is_specific", "specificity_tier"]
    ]
    excluded = BRAIN_TISSUES
    if getattr(options, "exclude_spinal_cord", False):
        excluded = excluded | {SPINAL_CORD}
    excluded_tissues = sorted(
        excluded.intersection(cohort_map["gtex_normal_sample_ids_by_tissue"])
    )
    features["is_bbb_dependent_candidate"] = classify_bbb_candidates(
        features, vars(options), cohort_map, excluded_tissues
    )
    for column in features.filter(regex="sample_count|tissues_with_data").columns:
        features[column] = features[column].astype("Int64")

    suffix = "_pilot" if options.cohort or options.limit is not None else ""
    for name, frame in (("normal_tissue_expression", normal),
                        ("cancer_specificity", features)):
        write_parquet(frame, directory / f"{name}{suffix}.parquet")
    return {
        "normal_tissue_expression_rows": len(normal),
        "cancer_specificity_rows": len(features),
        "specificity_tiers": features["specificity_tier"].value_counts().to_dict(),
        "bbb_dependent_candidate_rows": int(
            features["is_bbb_dependent_candidate"].sum()
        ),
        "brain_excluded_tissues": excluded_tissues,
        "cohorts": codes,
        "tpm_sample_counts": tpm_samples,
        "deseq2_sample_counts": deseq_samples,
        "thresholds": {
            **{key: getattr(options, key) for key in (
                "coverage_tpm", "median_tpm", "min_coverage", "healthy_fold",
                "systemic_fold", "min_samples", "fold_pseudocount",
            )},
            "systemic_fold_excl_brain": getattr(
                options, "systemic_fold_excl_brain", SYSTEMIC_FOLD_EXCL_BRAIN
            ),
        },
        "xena_units": {
            "tpm": "log2(tpm+0.001); 2016-09-03",
            "deseq2": "log2(expected_count-deseq2+1); 2018-05-08",
        },
    }


EFFECT = "CRISPRGeneEffect.csv"


def read_model_matrix(raw_path, models, crosswalk):
    """Read mapped gene columns and select one primary record per model.

    Parameters
    ----------
    raw_path : pathlib.Path
        DepMap RNA or CRISPR gene-effect CSV from data/raw.
    models : pandas.DataFrame
        Model.csv metadata indexed by ModelID.
    crosswalk : dict
        Source-header to Ensembl ID mapping derived from the final crosswalk.

    Returns
    -------
    tuple
        Model-by-gene matrix and coverage diagnostics. Example::

            (DataFrame({"ENSG000001": [1.5]}, index=["ACH-000001"]),
             {"model_rows": 1, "mapped_genes": 1})
    """
    expression = raw_path.name == RNA
    with raw_path.open(encoding="utf-8-sig", newline="") as stream:
        columns = next(csv.reader(stream))
    gene_columns = [name for name in columns if name in crosswalk]
    if not gene_columns or len(set(gene_columns)) != len(gene_columns):
        raise ValueError(
            f"Missing or duplicate mapped gene headers in {raw_path.name}")
    id_column = "ModelID" if expression else "Unnamed: 0"
    metadata = [id_column, "IsDefaultEntryForModel"] if expression else [
        id_column]
    dtype = {column: "float32" for column in gene_columns}
    dtype.update({column: "string" for column in metadata})

    frames = []
    unknown_ids = set()
    default_flags = set()
    for chunk in pd.read_csv(raw_path, usecols=gene_columns + metadata, dtype=dtype,
                             chunksize=32):
        # Only model-level defaults contribute to expression and co-expression.
        if expression:
            flag = chunk.pop("IsDefaultEntryForModel")
            default_flags.update(flag.dropna().unique())
            chunk = chunk.loc[flag.eq("Yes").fillna(False)]
        if chunk[id_column].isna().any():
            raise ValueError(f"Missing model ID in {raw_path.name}")
        known = chunk[id_column].isin(models.index)
        unknown_ids.update(chunk.loc[~known, id_column])
        genes = chunk.loc[known].set_index(id_column).rename(columns=crosswalk)
        frames.append(genes)

    matrix = pd.concat(frames)
    matrix.index.name = "model_id"
    if not matrix.index.is_unique or not matrix.columns.is_unique:
        raise ValueError(f"Duplicate model or Ensembl ID in {raw_path.name}")
    if expression and (not len(matrix) or default_flags - {"Yes", "No"}):
        raise ValueError(
            f"Unrecognized expression default flags: {sorted(default_flags)}")
    # Change only RNA units. CRISPR effects retain their original scale.
    if expression:
        matrix = (np.exp2(matrix) - 1).clip(lower=0)
    return matrix.replace([np.inf, -np.inf], np.nan), {
        "model_rows": len(matrix),
        "mapped_genes": len(matrix.columns),
        "unmapped_gene_columns": len(columns) - (6 if expression else 1)
        - len(matrix.columns),
        "model_ids_missing_metadata": sorted(unknown_ids),
        "default_flags": sorted(default_flags),
        "source_release": None,
    }


def summarize_dependency(matrix, codes, threshold, min_models, min_coverage):
    """Aggregate CRISPR evidence across the selected and other cancer models.

    Parameters
    ----------
    matrix : pandas.DataFrame
        Gene effects returned by read_model_matrix().
    codes : dict
        Per-cancer DepMap model IDs from the step 3 cohort mapping.
    threshold, min_coverage : float
        Gene-effect cutoff and required dependent-model fraction.
    min_models : int
        Required number of measured cancer models.

    Returns
    -------
    pandas.DataFrame
        Example row with abbreviated fields::

            DataFrame({"cancer_type": ["LUAD"], "ensembl_id": ["ENSG000001"],
                       "median_gene_effect": [-0.8], "measured_model_count": [7]})
    """
    frames = []
    for code, selected in sorted(codes.items()):
        if not selected:
            continue
        in_cohort = matrix.index.isin(selected)
        focal = matrix.loc[in_cohort].to_numpy()
        other = matrix.loc[~in_cohort].to_numpy()
        n_measured = np.isfinite(focal).sum(axis=0)
        coverage = np.full(len(matrix.columns), np.nan)
        np.divide((focal <= threshold).sum(axis=0), n_measured, out=coverage,
                  where=n_measured > 0)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", "All-NaN slice encountered")
            median = np.nanmedian(focal, axis=0) if len(
                focal) else coverage.copy()
            other_median = (np.nanmedian(other, axis=0) if len(other)
                            else np.full_like(coverage, np.nan))
        frame = pd.DataFrame({
            "ensembl_id": matrix.columns,
            "cancer_type": code,
            "median_gene_effect": median.astype(np.float64, copy=False),
            "dependency_coverage": coverage,
            "selected_model_count": len(selected),
            "models_with_gene_effect_rows": int(in_cohort.sum()),
            "measured_model_count": n_measured,
            "other_cancer_median_gene_effect": other_median.astype(np.float64, copy=False),
            "dependency_specificity": other_median - median,
            "common_essential": pd.array([pd.NA] * len(matrix.columns), dtype="boolean"),
            "source_release": pd.array([pd.NA] * len(matrix.columns), dtype="string"),
        })
        sufficient = n_measured >= min_models
        frame["is_dependent"] = pd.array(
            (median <= threshold) & (coverage >= min_coverage), dtype="boolean"
        )
        frame["is_dependent"] = frame["is_dependent"].where(sufficient)
        frames.append(frame)
    return pd.concat(frames, ignore_index=True)


def preprocess_dependency(raw, directory, threshold=-0.5, min_models=3,
                          min_coverage=0.5):
    """Write mapped DepMap matrices and provisional dependency metrics.

    Parameters
    ----------
    directory : pathlib.Path
        Output directory with the cohort and annotated crosswalk outputs.
    raw : pathlib.Path
        Directory containing the raw input files.
    threshold, min_coverage : float
        Provisional dependency settings for summarize_dependency().
    min_models : int
        Minimum measured models for summarize_dependency().

    Returns
    -------
    dict
        Example output coverage::

            {"cancer_model_expression": {"model_rows": 100, "mapped_genes": 20}}
    """
    models = pd.read_csv(raw / "Model.csv", dtype="string", usecols=[
        "ModelID", "OncotreeCode"
    ]).set_index("ModelID", verify_integrity=True)
    cohort_map = json.loads(
        (directory / "cancer_cohort_mapping.json").read_text())
    cohorts = {code: row["depmap_models"] for code, row in cohort_map["cancers"].items()
               if row["depmap_model_count"] and row["tcga_status"] == "explicit"}
    # Require exact Entrez mapping and clear v23 protein-coding annotation.
    headers = {RNA: {}, EFFECT: {}}
    with (directory / "gene_crosswalk_gencode_v23.jsonl").open() as stream:
        for line in stream:
            row = json.loads(line)
            if (row.get("depmap_mapping_hgnc") != "exact_entrez_match"
                    or row["gene_biotype"] != "protein_coding"):
                continue
            for filename, mapping in headers.items():
                for header in row["source_identifiers"].get(filename, ()):
                    if header in mapping and mapping[header] != row["ensembl_id"]:
                        raise ValueError(f"Ambiguous DepMap header {header}")
                    mapping[header] = row["ensembl_id"]

    diagnostics = {}
    for filename, table in ((RNA, "cancer_model_expression"),
                            (EFFECT, "cancer_model_gene_effect")):
        matrix, report = read_model_matrix(
            raw / filename, models, headers[filename])
        diagnostics[table] = report
        # Store an equivalent wide matrix with local model-level OncoTree codes.
        output = matrix.reset_index()
        output.insert(1, "cancer_type", output["model_id"].map(
            models["OncotreeCode"]))
        output.insert(2, "source_release", pd.array(
            [pd.NA] * len(output), dtype="string"))
        write_parquet(output, directory / f"{table}.parquet")
        if filename == EFFECT:
            summary = summarize_dependency(matrix, cohorts, threshold, min_models,
                                           min_coverage)
            diagnostics["cancer_dependency_rows"] = len(summary)
            diagnostics["dependency_thresholds"] = {
                "gene_effect": threshold, "measured_models": min_models,
                "dependency_coverage": min_coverage,
            }
            write_parquet(summary, directory / "cancer_dependency.parquet")
    return diagnostics


SOURCES = {
    "normal_ihc_data.tsv.zip": "normal_ihc",
    "cancer_data.tsv.zip": "cancer_ihc",
    "cancer_cptac.tsv.zip": "cptac_log2_fold_change",
    "subcellular_location.tsv.zip": "subcellular_localization",
}


def normalize_hpa(raw, approved_symbols):
    """Normalize HPA evidence and retain source identifiers and labels.

    Parameters
    ----------
    raw : pathlib.Path
        Directory containing HPA source archives.
    approved_symbols : pandas.Series
        HGNC symbols indexed by Ensembl ID from preprocess_protein_evidence().

    Returns
    -------
    pandas.DataFrame
        Example with abbreviated fields::

            DataFrame({"ensembl_id": ["ENSG000001"], "source_gene_symbol": ["GENE"],
                       "measurement_type": ["normal_ihc"], "sample_count": [None]})
    """
    frames = []
    for source, measurement in SOURCES.items():
        if source == "cancer_cptac.tsv.zip" and not (raw / source).exists():
            continue
        original = pd.read_csv(raw / source, sep="\t", dtype="string")
        frame = original.rename(columns={
            "Gene": "ensembl_id", "Gene name": "source_gene_symbol",
            "Cancer": "tissue_or_cancer_type", "Tissue": "tissue_or_cancer_type",
            "IHC tissue name": "ihc_tissue_name", "Cell type": "cell_type",
            "Level": "expression_level", "Reliability": "reliability",
            "logFC": "protein_log2_fc", "pval_adj": "adjusted_pvalue",
            "High": "staining_high_count", "Medium": "staining_medium_count",
            "Low": "staining_low_count", "Not detected": "staining_not_detected_count",
            "Main location": "main_location", "Additional location": "additional_location",
            "Extracellular location": "extracellular_location", "GO id": "go_cellular_component",
            "Enhanced": "enhanced_location", "Supported": "supported_location",
            "Approved": "approved_location", "Uncertain": "uncertain_location",
            "Single-cell variation intensity": "single_cell_variation_intensity",
            "Single-cell variation spatial": "single_cell_variation_spatial",
            "Cell cycle dependency": "cell_cycle_dependency",
        })
        # Keep ordinal counts separate from quantitative proteomics.
        if measurement == "cancer_ihc":
            count_columns = [
                "staining_high_count", "staining_medium_count", "staining_low_count",
                "staining_not_detected_count",
            ]
            frame[count_columns] = frame[count_columns].apply(
                lambda column: pd.to_numeric(
                    column, errors="raise").astype("Int64")
            )
            frame["sample_count"] = frame[count_columns].sum(
                axis=1, min_count=4)
        if measurement == "subcellular_localization":
            frame["tissue_or_cancer_type"] = "subcellular"
        frame["measurement_type"] = measurement
        frame["source"] = f"Human Protein Atlas / {source}"
        frames.append(frame)

    evidence = pd.concat(frames, ignore_index=True)
    for column in ("protein_log2_fc", "adjusted_pvalue"):
        evidence[column] = pd.to_numeric(evidence.get(column), errors="raise")
    evidence["sample_count"] = evidence["sample_count"].astype("Int64")
    valid = evidence["ensembl_id"].str.fullmatch(r"ENSG[0-9]+", na=False)
    evidence["gene_identity"] = pd.array(
        ["unresolved"] * len(evidence), dtype="string")
    evidence.loc[valid, "gene_identity"] = "source_ensembl_id"
    approved = evidence["ensembl_id"].map(approved_symbols)
    conflict = approved.notna() & evidence["source_gene_symbol"].ne(approved)
    evidence.loc[conflict.fillna(
        False), "gene_identity"] = "symbol_discrepancy"
    return evidence


def assemble_features(directory, evidence):
    """Add DepMap and HPA evidence references to the Xena specificity features.

    Parameters
    ----------
    directory : pathlib.Path
        Output directory containing Xena, DepMap, and cohort artifacts.
    evidence : pandas.DataFrame
        Protein evidence returned by normalize_hpa().

    Returns
    -------
    pandas.DataFrame
        Example with abbreviated fields::

            DataFrame({"ensembl_id": ["ENSG000001"], "cancer_type": ["LUAD"],
                       "hpa_cancer_ihc_sample_count": [12]})
    """
    specificity = pd.read_parquet(directory / "cancer_specificity.parquet")
    dependency = pd.read_parquet(directory / "cancer_dependency.parquet")
    features = specificity.merge(dependency, how="left",
                                 on=["ensembl_id", "cancer_type"],
                                 validate="one_to_one")
    cohort_map = json.loads(
        (directory / "cancer_cohort_mapping.json").read_text())
    categories = {code: row["hpa_category"] for code, row in cohort_map["cancers"].items()
                  if row["hpa_category"]}
    features["hpa_category"] = features["cancer_type"].map(categories)
    # Keep HPA categories as contextual evidence and flag discrepant source labels.
    ihc = evidence.loc[evidence["measurement_type"].eq("cancer_ihc")].copy()
    keys = ["ensembl_id", "tissue_or_cancer_type"]
    ihc["hpa_cancer_ihc_detected_count"] = ihc[
        ["staining_high_count", "staining_medium_count", "staining_low_count"]
    ].sum(axis=1, min_count=3)
    ihc = ihc[keys + ["sample_count",
                      "hpa_cancer_ihc_detected_count", "gene_identity"]]
    ihc = ihc.rename(columns={
        "tissue_or_cancer_type": "hpa_category",
        "sample_count": "hpa_cancer_ihc_sample_count",
        "gene_identity": "hpa_cancer_ihc_identity",
    }).drop_duplicates()
    features = features.merge(ihc, how="left", on=["ensembl_id", "hpa_category"],
                              validate="many_to_one")
    loc = evidence.loc[evidence["measurement_type"].eq("subcellular_localization"),
                       ["ensembl_id", "main_location", "additional_location",
                        "reliability", "gene_identity"]].drop_duplicates()
    loc = loc.rename(columns={
        "main_location": "hpa_main_location",
        "additional_location": "hpa_additional_location",
        "reliability": "hpa_localization_reliability",
        "gene_identity": "hpa_localization_identity",
    })
    return features.merge(loc, how="left", on="ensembl_id", validate="many_to_one")


def preprocess_protein_evidence(raw, directory, features=False):
    """Write protein evidence and optionally assemble joined cancer features.

    Parameters
    ----------
    directory : pathlib.Path
        Output directory containing the annotated crosswalk.
    raw : pathlib.Path
        Directory containing the raw input files.
    features : bool
        Assemble cancer-specific features from the previous steps.

    Returns
    -------
    dict
        Example counts with abbreviated fields::

            {"normal_ihc": 100, "subcellular_localization": 20}
    """
    symbols = {}
    with (directory / "gene_crosswalk_gencode_v23.jsonl").open() as stream:
        for line in stream:
            row = json.loads(line)
            if row["approved_gene_symbol"]:
                symbols[row["ensembl_id"]] = row["approved_gene_symbol"]
    evidence = normalize_hpa(raw,
                             pd.Series(symbols, dtype="string"))
    tables = {"protein_expression_evidence": evidence}
    report = evidence["measurement_type"].value_counts().to_dict()
    report["hpa_symbol_discrepancy_rows"] = int(
        evidence["gene_identity"].eq("symbol_discrepancy").sum()
    )
    if features:
        tables["cancer_gene_features"] = assemble_features(directory, evidence)
        report["cancer_gene_features_rows"] = len(
            tables["cancer_gene_features"])
    for table, frame in tables.items():
        write_parquet(frame, directory / f"{table}.parquet")
    return report


def preprocess_identifiers(raw, directory):
    """Build the gene crosswalk and stable-ID audit from source files.

    Parameters
    ----------
    raw : pathlib.Path
        Directory containing raw expression and annotation files.
    directory : pathlib.Path
        Output directory for the crosswalk and its supporting records.

    Returns
    -------
    dict
        Example audit counts: {"records_reviewed": 25, "depmap_unresolved": 13}.
    """
    rows, audit = build_crosswalk(*collect_identifiers(raw))
    draft = directory / "gene_crosswalk.jsonl"
    audit_path = directory / "gene_crosswalk_audit.json"
    annotated_hgnc = directory / "gene_crosswalk_hgnc.jsonl"
    final = directory / "gene_crosswalk_gencode_v23.jsonl"

    # Preserve provisional evidence and both release-specific annotations.
    with draft.open("w", encoding="utf-8") as output:
        for record in rows:
            output.write(json.dumps(record) + "\n")
    audit_path.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    enrich_crosswalk(draft, raw / "hgnc_complete_set.tsv",
                     audit_path, annotated_hgnc)
    counts = annotate_crosswalk(raw / "gencode.v23.annotation.gtf.gz", annotated_hgnc,
                                final)
    return update_audit(final, audit_path, counts)


def main():
    """Run selected preprocessing stages against local source files.

    Returns
    -------
    None
        Example terminal output: expression: wrote xena_preprocessing_audit.json
    """
    project_data = Path(__file__).resolve().parents[1] / "data"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--stage", default="all",
        choices=("all", "inventory", "identifiers", "cohorts", "expression",
                 "dependency", "protein", "features"),
    )
    parser.add_argument("--raw-dir", type=Path, default=project_data / "raw")
    parser.add_argument("--output-dir", type=Path, default=project_data)
    parser.add_argument("--cohort-rules", type=Path,
                        default=project_data / "cancer_cohort_rules.tsv")
    parser.add_argument("--catalog", type=Path,
                        default=project_data / "raw" / f"{VERSION}.json")
    parser.add_argument("--cohort", action="append")
    parser.add_argument("--limit", type=int)
    parser.add_argument("--coverage-tpm", type=float, default=10.0)
    parser.add_argument("--median-tpm", type=float, default=10.0)
    parser.add_argument("--min-coverage", type=float, default=0.5)
    parser.add_argument("--healthy-fold", type=float, default=4.0)
    parser.add_argument("--systemic-fold", type=float, default=2.0)
    parser.add_argument("--systemic-fold-excl-brain", type=float,
                        default=SYSTEMIC_FOLD_EXCL_BRAIN)
    parser.add_argument("--exclude-spinal-cord", action="store_true")
    parser.add_argument("--min-samples", type=int, default=10)
    parser.add_argument("--fold-pseudocount", type=float, default=1.0)
    parser.add_argument("--effect-threshold", type=float, default=-0.5)
    parser.add_argument("--min-models", type=int, default=3)
    parser.add_argument("--min-dependency-coverage", type=float, default=0.5)
    args = parser.parse_args()

    # Guard full output paths from pilot runs and reject invalid thresholds.
    pilot = bool(args.cohort or args.limit is not None)
    if pilot and args.stage != "expression":
        parser.error("Use --stage expression for a pilot cohort or gene limit")
    if (args.min_samples < 1 or args.min_models < 1 or args.fold_pseudocount <= 0
            or (args.limit is not None and args.limit <= 0)
            or not 0 <= args.min_coverage <= 1
            or not 0 <= args.min_dependency_coverage <= 1):
        parser.error(
            "Use positive sample limits and pseudocounts and coverage in [0, 1]")

    raw, output = args.raw_dir, args.output_dir
    if not output.is_dir():
        parser.error(f"Output directory does not exist: {output}")

    # Resolve stages in input order, with reports next to their output tables.
    reports = {}
    if args.stage in {"all", "inventory"}:
        reports["input_inventory.json"] = inventory_inputs(raw)
    if args.stage in {"all", "identifiers"}:
        print(json.dumps(preprocess_identifiers(raw, output)), flush=True)
    if args.stage in {"all", "cohorts"}:
        catalog = {"version": VERSION, "tumor_types": json.loads(
            args.catalog.read_text(encoding="utf-8")
        )}
        cohort_mapping = build_mapping(catalog, raw, args.cohort_rules)
        # Expression needs the mapping before the remaining reports are written.
        (output / "cancer_cohort_mapping.json").write_text(
            json.dumps(cohort_mapping, indent=2) + "\n", encoding="utf-8"
        )
        print("Wrote cancer_cohort_mapping.json", flush=True)
    if args.stage in {"all", "expression"}:
        suffix = "_pilot" if pilot else ""
        reports[f"xena_preprocessing_audit{suffix}.json"] = preprocess_expression(
            raw, output, args
        )
    if args.stage in {"all", "dependency"}:
        reports["depmap_preprocessing_audit.json"] = preprocess_dependency(
            raw, output, args.effect_threshold, args.min_models,
            args.min_dependency_coverage,
        )
    if args.stage in {"all", "protein", "features"}:
        reports["hpa_preprocessing_audit.json"] = preprocess_protein_evidence(
            raw, output, features=args.stage in {"all", "features"}
        )
    for filename, report in reports.items():
        (output / filename).write_text(json.dumps(report, indent=2) + "\n",
                                       encoding="utf-8")
        print(f"Wrote {filename}", flush=True)


if __name__ == "__main__":
    main()
