"""Resolve source genes and assemble protein pairs with supporting evidence."""

from ..cancer_resolution.depmap import normalize_cell_line
from ..identifiers import resolve_targets


EVIDENCE_FIELDS = (
    "evidence_type",
    "cancer_match",
    "reported_cancer",
    "synergy_score",
    "score_method",
    "confidence_score",
    "p_value",
    "fdr",
)


def resolve_evidence_targets(
    evidence_records: list[dict], *, target_lookup=None,
) -> dict[str, dict]:
    """Resolve each distinct source gene once and retain its original keys.

    Parameters
    ----------
    evidence_records : list of dict
        Records from the pair-search adapters search_combinatorial_crispr &
        search_synlethdb with gene_a and gene_b fields
    target_lookup : callable or None, optional
        Resolver for the distinct symbols. Returns one target record per symbol
        in input order. Uses resolve_targets() when omitted.

    Returns
    -------
    dict of str to dict
        Resolver records keyed by the original source symbols, including
        missing and ambiguous results.

    Examples
    --------
    Example return value with placeholder identifiers. The keys are the
    original symbols from the evidence, and a successful lookup carries
    the canonical symbol and protein accession::

        {
            "GENE_ALIAS1": {
                "query": "GENE_ALIAS1",
                "found": True,
                "gene_symbol": "GENE_ID1",
                "uniprot_id": "UNIPROT_ID1",
            },
            "GENE_ID2": {
                "query": "GENE_ID2",
                "found": False,
                "note": "No reviewed human UniProt record matched.",
            },
            "GENE_ID3": {
                "query": "GENE_ID3",
                "found": False,
                "ambiguous": True,
                "alternatives": ["UNIPROT_ID3", "UNIPROT_ID4"],
            },
        }
    """
    original_symbols = dict.fromkeys(
        record[field]
        for record in evidence_records
        for field in ("gene_a", "gene_b")
    )
    # Keep the first trimmed spelling for lookup and all original spellings
    # as keys for the evidence records.
    lookup_symbols = {}
    for symbol in original_symbols:
        trimmed = symbol.strip()
        if trimmed:
            lookup_symbols.setdefault(trimmed.casefold(), trimmed)

    # Both known and unresolved records use the same mapping.
    resolved = {}
    if lookup_symbols:
        lookup = resolve_targets if target_lookup is None else target_lookup
        resolved = dict(zip(
            lookup_symbols,
            lookup(lookup_symbols.values()),
            strict=True,
        ))
    return {
        symbol: resolved.get(symbol.strip().casefold(), {
            "query": symbol, "found": False,
            "error": "Expected a nonempty source gene symbol.",
        })
        for symbol in original_symbols
    }


def _observation_key(record: dict) -> tuple:
    """Return the context and measurements that must agree before merging.

    Parameters
    ----------
    record : dict
        One normalized adapter evidence record.

    Returns
    -------
    tuple
        Model context followed by the evidence category and measurements.

    Examples
    --------
    >>> _observation_key({"cell_line": "A-375"})[0]
    ('cell_line', ('a375',))
    """
    # Prefer the stable model ID. For labels alone, keep distinct sets of
    # cell lines separate even if a database reports them in another order.
    depmap_id = record.get("depmap_id")
    if depmap_id:
        model = ("depmap_id", depmap_id)
    else:
        names = {
            normalize_cell_line(name)
            for name in (record.get("cell_line") or "").split(";")
        }
        model = ("cell_line", tuple(sorted(names - {""})))
    return (model, *(record.get(field) for field in EVIDENCE_FIELDS))


def _evidence_ids(record: dict) -> set[tuple]:
    """Collect identifiers strong enough to link duplicate evidence.

    Parameters
    ----------
    record : dict
        Evidence with source references and an optional experiment ID.

    Returns
    -------
    set of tuple
        Verified experiment and versioned source-record identifiers.

    Examples
    --------
    >>> _evidence_ids({"experiment_id": "screen:run-1"})
    {('experiment', 'screen:run-1')}
    """
    # Publication IDs can describe many experiments. Match on a verified
    # experiment ID or a record ID scoped to its database and release.
    identifiers = set()
    if record.get("experiment_id"):
        identifiers.add(("experiment", record["experiment_id"]))
    for reference in record.get("references", []):
        source = reference.get("source_database")
        version = reference.get("source_version")
        record_id = reference.get("source_record_id")
        if source and version and record_id:
            identifiers.add(("source", source, version, record_id))
    return identifiers


def _add_observation(evidence: list[dict], record: dict) -> None:
    """Append an observation or combine context and provenance on duplicates.

    Parameters
    ----------
    evidence : list of dict
        Accumulated evidence for one pair, updated in place.
    record : dict
        Incoming source observation.

    Returns
    -------
    None

    Examples
    --------
    >>> evidence = []
    >>> _add_observation(evidence, {"gene_a": "A", "gene_b": "B"})
    >>> len(evidence)
    1
    """
    key = _observation_key(record)
    identifiers = _evidence_ids(record)
    experiment_id = record.get("experiment_id")
    matching = []

    # One incoming record can link previously separate entries by citing
    # both. Keep their earliest position and combine their references.
    for index, existing in enumerate(evidence):
        previous_id = existing.get("experiment_id")
        if experiment_id and previous_id and experiment_id != previous_id:
            continue
        if (
            _observation_key(existing) == key
            and identifiers.intersection(_evidence_ids(existing))
        ):
            matching.append(index)
            experiment_id = experiment_id or previous_id

    duplicate_records = []
    if matching:
        first, *duplicates = matching
        existing = evidence[first]
        duplicate_records = [evidence[index] for index in duplicates]
        for index in reversed(duplicates):
            del evidence[index]
    else:
        existing = {**record, "references": []}
        existing.pop("cell_lines", None)
        evidence.append(existing)

    if experiment_id:
        existing["experiment_id"] = experiment_id

    # Preserve per-line mappings even when the first observation used the
    # legacy cell_line and depmap_id fields alone.
    for duplicate in (*duplicate_records, record):
        if "evidence_sources" in duplicate:
            sources = existing.setdefault("evidence_sources", [])
            existing["evidence_sources"] = list(dict.fromkeys(
                [*sources, *duplicate["evidence_sources"]]
            ))
        if "cell_lines" in duplicate:
            lines = existing.setdefault("cell_lines", [])
            for line in duplicate["cell_lines"]:
                if line not in lines:
                    lines.append(dict(line))
        for reference in duplicate.get("references", []):
            if reference not in existing["references"]:
                existing["references"].append(dict(reference))


def merge_synergy(
    cancer_id: str, evidence_records: list[dict], resolved_targets: dict
) -> tuple[list[dict], list[dict]]:
    """Group evidence into canonical protein pairs and unresolved cases.

    Parameters
    ----------
    cancer_id : str
        Selected OncoTree code.
    evidence_records : list of dict
        Combined evidence from the source adapters.
    resolved_targets : dict
        Original gene symbols mapped to protein resolver records from
        resolve_evidence_targets().

    Returns
    -------
    tuple of list of dict
        Resolved pairs sorted by pair ID and unresolved pairs sorted by
        source gene pair. Evidence preserves first-seen order.

    Examples
    --------
    Example return value with placeholder identifiers and abbreviated
    evidence records. The first list contains resolved pairs. The second
    contains unresolved pairs::

        (
            [{
                "pair_id": "UNIPROT_ID1:UNIPROT_ID2",
                "cancer_id": "ONCOTREE_CODE",
                "target_a": {"found": True, "uniprot_id": "UNIPROT_ID1"},
                "target_b": {"found": True, "uniprot_id": "UNIPROT_ID2"},
                "evidence": [{
                    "gene_a": "GENE_ID1",
                    "gene_b": "GENE_ID2",
                    "references": [{
                        "source_database": "SynLethDB",
                        "source_record_id": "RECORD_ID1",
                        "seed_gene": "GENE_ID1",
                        "seed_disease_id": "CANCER_ID1",
                    }],
                }],
            }],
            [{
                "gene_a": "GENE_ID1",
                "gene_b": "GENE_ID3",
                "reason": "unresolved_target",
                "target_resolutions": {
                    "GENE_ID1": {"found": True, "uniprot_id": "UNIPROT_ID1"},
                    "GENE_ID3": {"query": "GENE_ID3", "found": False},
                },
                "evidence": [{
                    "gene_a": "GENE_ID1",
                    "gene_b": "GENE_ID3",
                    "references": [{
                        "source_database": "SynLethDB",
                        "source_record_id": "RECORD_ID2",
                        "seed_gene": "GENE_ID1",
                        "seed_disease_id": "CANCER_ID1",
                    }],
                }],
            }],
        )
    """
    pairs = {}
    unresolved = {}
    for record in evidence_records:
        genes = tuple(sorted((record["gene_a"], record["gene_b"])))
        resolutions = {
            gene: resolved_targets.get(gene, {
                "query": gene, "found": False,
                "error": "No resolution record was supplied.",
            })
            for gene in genes
        }
        proteins = {
            target["uniprot_id"]: target
            for target in resolutions.values()
            if target.get("found") and not target.get("ambiguous")
            and target.get("uniprot_id")
        }

        # Canonicalize by protein accession so aliases and reversed pairs
        # share one key. Keep unresolved source pairs and their diagnostics.
        if len(proteins) == 2:
            accession_a, accession_b = sorted(proteins)
            pair_id = f"{accession_a}:{accession_b}"
            pair = pairs.setdefault(pair_id, {
                "pair_id": pair_id, "cancer_id": cancer_id,
                "target_a": proteins[accession_a],
                "target_b": proteins[accession_b], "evidence": [],
            })
        else:
            reason = "unresolved_target"
            if len(proteins) == 1 and all(
                target.get("found") and not target.get("ambiguous")
                and target.get("uniprot_id")
                for target in resolutions.values()
            ):
                reason = "same_protein"
            pair = unresolved.setdefault(genes, {
                "gene_a": genes[0], "gene_b": genes[1],
                "target_resolutions": resolutions, "reason": reason,
                "evidence": [],
            })
        _add_observation(pair["evidence"], record)

    return (
        [pairs[key] for key in sorted(pairs)],
        [unresolved[key] for key in sorted(unresolved)],
    )
