"""Identifier resolution for the screening workflow."""

from collections import Counter, defaultdict
import json

from .idmap import resolve_gene


def resolve_targets(identifiers):
    """Resolve protein identifiers in input order, including unresolved results."""
    return [resolve_gene(identifier) for identifier in identifiers]


def resolve_crosswalk_targets(identifiers, *, crosswalk):
    """Resolve SL symbols in the preprocessed HGNC and GENCODE crosswalk.

    Parameters
    ----------
    identifiers : iterable of str
        Distinct symbols supplied by resolve_evidence_targets().
    crosswalk : pathlib.Path
        gene_crosswalk_gencode_v23.jsonl from preprocess_identifiers().

    Returns
    -------
    list of dict
        In input order, for example [{"query": "BRAF", "found": True,
        "gene_symbol": "BRAF", "uniprot_id": "P15056", ...}].
    """
    symbols = list(identifiers)
    wanted = {symbol.casefold() for symbol in symbols}
    approved = defaultdict(dict)
    aliases = defaultdict(dict)
    accession_owners = Counter()

    # Index requested symbols, but count accession ownership across the file.
    with crosswalk.open(encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            accession = row.get("uniprot_accession")
            if accession:
                accession_owners[accession] += 1
            gene_id = row["ensembl_id"]
            name = row.get("approved_gene_symbol")
            if not name:
                continue
            if name.casefold() in wanted:
                approved[name.casefold()][gene_id] = row
            for alias in row.get("aliases") or ():
                if alias.casefold() in wanted:
                    aliases[alias.casefold()][gene_id] = row

    # Prefer approved symbols and keep contested or missing matches explicit.
    results = []
    for symbol in symbols:
        key = symbol.casefold()
        hits = approved.get(key) or aliases.get(key, {})
        target = {"query": symbol, "found": False}
        if len(hits) == 1:
            gene_id, row = next(iter(hits.items()))
            accession = row.get("uniprot_accession")
            if accession and accession_owners[accession] == 1:
                target.update(
                    found=True, uniprot_id=accession, accession=accession,
                    gene_symbol=row["approved_gene_symbol"],
                    gene_primary=row["approved_gene_symbol"],
                    ensembl_id=gene_id, hgnc_id=row.get("hgnc_id"),
                    aliases=row.get("aliases") or [],
                )
            else:
                target["note"] = "No unique UniProt accession in the crosswalk."
        elif hits:
            target.update(ambiguous=True, alternatives=sorted(hits))
        else:
            target["note"] = "No approved symbol or alias in the crosswalk."
        results.append(target)
    return results
