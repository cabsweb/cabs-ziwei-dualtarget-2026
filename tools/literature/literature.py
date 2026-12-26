"""Retrieve published degrader conjugation and structure-based precedents."""

import argparse
from datetime import date
from html import unescape
from html.parser import HTMLParser
import json
from pathlib import Path
import re
from urllib.parse import quote, unquote
from xml.etree import ElementTree

import requests


EUROPE_PMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"
PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"
ORD = "https://open-reaction-database.org"
USPTO = "USPTO via ORD"
SURECHEMBL = "https://www.surechembl.org/api/search"
DOI = re.compile(r"10\.\d{4,9}/[^\s\"<>?#]+", re.I)
PATENT_NUMBER = re.compile(
    r"\b(?:WO|US|EP|CN|JP|KR|GB|CA|AU|DE)[ -]?\d{6,13}[ -]?[A-Z]\d?"
    r"(?=$|[^A-Z0-9])", re.I,
)
CONJUGATION_TERMS = (
    '("conjugation" OR "conjugate" OR "conjugated" OR "linker" OR '
    '"bifunctional" OR "dual degrader" OR "dual-target degrader" OR "couple")'
)
CONJUGATION = re.compile(
    r"\b(?:conjugat\w*|linker\w*|bifunctional|dual[- ](?:target[- ])?degrad\w*)\b",
    re.I,
)
REACTION_ACTION = re.compile(
    r"\b(?:conjugat(?:ed|ing)|coupl(?:ed|ing)|link(?:ed|ing)|"
    r"(?:synthesi[sz]ed|prepared|obtained|afforded)\b|"
    r"reacted with|click reaction)\b", re.I,
)
CHEMICAL_CONTEXT = re.compile(
    r"\b(?:linkers?|conjugates?|bifunctional|moiet(?:y|ies)|reaction|"
    r"reactant|amide|ester|click chemistry|cycloaddition|covalent)\b", re.I,
)
SPECULATIVE = re.compile(
    r"\b(?:could|might|may|can|would|will|should)\s+(?:be\s+)?"
    r"(?:conjugat|coupl|link|synthesi[sz]|prepar|react)", re.I,
)
PASSAGE_CUES = {
    "attachment_site": re.compile(
        r"exit vector|attachment (?:site|point)|linked (?:at|through)", re.I
    ),
    "linker": re.compile(r"\blinkers?\b|\bspacer\b", re.I),
    "degradation_activity": re.compile(
        r"\b(?:DC50|Dmax|co-deplet\w*|degrad\w*|deplet\w*)\b", re.I
    ),
}
PASSAGE_RANK = {
    "two_named_degraders": 0, "named_degrader": 1,
    "target_pair": 2, "single_target_mention": 3,
}


def _terms(values, limit=5):
    """Build an exact-phrase query from bounded, distinct names.

    Parameters
    ----------
    values : iterable of str or None
        Names and aliases from a target or compound record.
    limit : int, optional
        Maximum number of distinct terms.

    Returns
    -------
    str
        Example: '("BTK" OR "Bruton tyrosine kinase")'.
    """
    cleaned = {}
    for value in values:
        if value:
            phrase = " ".join(value.replace('"', " ").replace("\\", " ").split())
            if len(phrase) >= 3:
                cleaned.setdefault(phrase.casefold(), phrase)
    quoted = [f'"{value}"' for value in list(cleaned.values())[:limit]]
    return f"({' OR '.join(quoted)})" if quoted else ""


def _ordered_compounds(pair, compounds, limit):
    """Select a bounded list for each target, favoring pair-specific evidence.

    Parameters
    ----------
    pair : dict
        Fully covered pair from search_candidate_degraders().
    compounds : dict
        Compound records in the degrader search report keyed by compound ID.
    limit : int
        Maximum selected compounds per target.

    Returns
    -------
    tuple of list
        Example: (["inchikey:ABC"], ["smiles:CCO"]).
    """
    shared = {item["compound_id"] for item in pair["dual_degraders"]}
    selections = []
    for slot in ("a", "b"):
        # Python's stable sort retains source order for indistinguishable hits.
        available = pair[f"compound_ids_{slot}"]
        selections.append(sorted(available, key=lambda key: (
            key not in shared,
            not compounds[key].get("curated_references"),
            not compounds[key].get("SMILES"),
        ))[:limit])
    return tuple(selections)


def _reference_identifier(reference):
    """Extract a DOI, PMID, or PMCID from a source reference.

    Parameters
    ----------
    reference : str or None
        Source URL or DOI associated with a degrader evidence observation.

    Returns
    -------
    str or None
        Example: "PMCID:PMC4077049".
    """
    if not reference:
        return None
    reference = unquote(reference).strip()
    doi = DOI.search(reference)
    if doi:
        return f'DOI:"{doi[0].rstrip(".;,").lower()}"'
    pmcid = re.search(r"\bPMC\d+\b", reference, re.I)
    if pmcid:
        return f"PMCID:{pmcid[0].upper()}"
    pmid = re.search(r"pubmed\.ncbi\.nlm\.nih\.gov/(\d+)(?:/|$|\?)", reference)
    if pmid:
        return f"(EXT_ID:{pmid[1]} AND SRC:MED)"
    return None


def _patent_number(value):
    """Extract a publication number from a reference or compound label.

    Parameters
    ----------
    value : str or None
        Reference or compound name from the degrader report or citation source.

    Returns
    -------
    str or None
        Example: "WO2022093742A1".
    """
    match = PATENT_NUMBER.search(value or "")
    return re.sub(r"[ -]", "", match[0]).upper() if match else None


def _publication_kind(article):
    """Identify reviews, patents, and indexed primary article types.

    Parameters
    ----------
    article : dict
        Core Europe PMC publication metadata.

    Returns
    -------
    str
        Example: "review" for a record indexed as a systematic review.
    """
    values = (article.get("pubTypeList") or {}).get("pubType") or []
    types = [values] if isinstance(values, str) else list(values)
    types.append(article.get("pubType") or "")
    types = {item.casefold().strip() for item in types}
    if article.get("source") == "PAT" or "patent" in types:
        return "patent"
    if any("review" in item or "meta-analysis" in item for item in types):
        return "review"
    if types & {"editorial", "comment", "retraction of publication", "retracted publication"}:
        return "other"
    if types & {"journal article", "research article", "research-article", "preprint",
                "clinical trial"}:
        return "primary_article"
    return "other"


class _PatentDescription(HTMLParser):
    """Collect linked description paragraphs from a patent publication page."""

    def __init__(self):
        """Initialize paragraph collection.

        Returns
        -------
        None
            Example initial output state is self.paragraphs == [].
        """
        super().__init__()
        self.paragraphs = []
        self.active = None
        self.title = None

    def handle_starttag(self, tag, attrs):
        """Start collecting a numbered description paragraph.

        Parameters
        ----------
        tag : str
            Tag name emitted by HTMLParser.
        attrs : list of tuple
            Tag attributes emitted by HTMLParser.

        Returns
        -------
        None
            Example active state for paragraph p-12 is ("p-12", []).
        """
        attributes = dict(attrs)
        if tag == "meta" and attributes.get("name") == "DC.title":
            self.title = attributes.get("content")
        if tag == "div" and "description-paragraph" in attributes.get("class", "").split():
            self.active = (attributes.get("id"), [])

    def handle_data(self, data):
        """Collect patent text inside an active paragraph.

        Parameters
        ----------
        data : str
            Text emitted by HTMLParser.

        Returns
        -------
        None
            Example active state is ("p-12", ["Compound was prepared."]).
        """
        if self.active is not None:
            self.active[1].append(data)

    def handle_endtag(self, tag):
        """Finish a description paragraph.

        Parameters
        ----------
        tag : str
            Tag name emitted by HTMLParser.

        Returns
        -------
        None
            Example output is [("p-12", "Compound was prepared.")].
        """
        if tag == "div" and self.active is not None:
            identifier, parts = self.active
            self.paragraphs.append((identifier, " ".join(parts)))
            self.active = None


def _candidate_queries(pair, selected, names, targets):
    """Build pair, compound, and source-reference searches.

    Parameters
    ----------
    pair : dict
        Fully covered record from search_candidate_degraders().
    selected : tuple of list
        Compound IDs selected by _ordered_compounds().
    names : dict
        Compound name lists keyed by selected compound ID.
    targets : dict
        Accession-keyed target lookups from the degrader report.

    Returns
    -------
    dict
        Example: {'("BTK") AND ("GSPT1") AND ("linker")': ["target_pair"]}.
    """
    queries = {}
    target_terms = []
    for field in ("target_a", "target_b"):
        target = pair[field]
        target_terms.append(_terms([
            target.get("gene_symbol"), target.get("gene_primary"),
            target.get("protein_name"), target["uniprot_id"],
            *(target.get("aliases") or []),
        ]))
    queries[f"{target_terms[0]} AND {target_terms[1]} AND {CONJUGATION_TERMS}"] = ["target_pair"]

    for side, (slot, keys) in enumerate(zip(("target_a", "target_b"), selected)):
        accession = pair[slot]["uniprot_id"]
        for key in keys:
            # A compound-only query recovers attachment precedents for one
            # scaffold even when the partner was absent from the study.
            phrase = _terms(names[key])
            if phrase:
                queries.setdefault(f"{phrase} AND {CONJUGATION_TERMS}", []).append(key)
                partner = target_terms[1 - side]
                query = f"{phrase} AND {partner} AND {CONJUGATION_TERMS}"
                queries.setdefault(query, []).append("target_pair")
            observations = sorted(
                targets[accession]["matches"][key],
                key=lambda observation: "curated_evidence" not in observation,
            )
            identifiers = dict.fromkeys(
                _reference_identifier(item.get("reference")) for item in observations
            )
            identifiers.pop(None, None)
            for identifier in list(identifiers)[:3]:
                queries.setdefault(identifier, []).append("degrader_reference")
    plan = {
        query if "degrader_reference" in origins else f"({query}) NOT PUB_TYPE:review":
        list(dict.fromkeys(origins))
        for query, origins in queries.items()
    }
    pair_query = next(iter(queries))
    plan[f"({pair_query}) AND PUB_TYPE:review"] = ["review_seed_search"]
    return plan


def _reaction_clause(reactants, patterns):
    """Build an ORD query requiring structural motifs in the same product.

    Parameters
    ----------
    reactants : list of str
        Exact precursor SMILES for a single-scaffold search, or empty.
    patterns : list of str
        Product patterns as SMARTS or compatible SMILES.

    Returns
    -------
    dict
        Example: {"op": "exists", "path": "outcomes.products",
        "where": {"op": "substructure", "path": "smiles", "smarts": "CC"}}.
    """
    # Two product motifs must occur in one product, never in separate products.
    product = [{"op": "substructure", "path": "smiles", "smarts": pattern}
               for pattern in patterns]
    product_clause = {
        "op": "exists", "path": "outcomes.products",
        "where": product[0] if len(product) == 1 else {"op": "and", "clauses": product},
    }
    if not reactants:
        return product_clause
    exact = {"op": "same_compound", "path": "smiles", "smiles": reactants[0]}
    precursor = {
        "op": "exists", "path": "inputs.components",
        "where": {"op": "and", "clauses": [
            {"op": "eq", "path": "reaction_role", "value": {"literal": "REACTANT"}},
            exact,
        ]},
    }
    untouched = {"op": "exists", "path": "outcomes.products", "where": exact}
    return {"op": "and", "clauses": [
        precursor, product_clause, {"op": "not", "clause": untouched},
    ]}


class _Sources:
    """Use the current HTTP session and reuse successful queries across pairs."""

    def __init__(self, session, limit):
        """Store the HTTP session and query limit for one search run.

        Parameters
        ----------
        session : requests.Session
            HTTP client supplied by search_literature().
        limit : int
            Maximum returned records per query.

        Returns
        -------
        None
            Example state includes self.cache == {}.
        """
        self.session = session
        self.limit = limit
        self.cache = {}

    def request(self, source, method, url, **options):
        """Return a structured response and retain source failures as data.

        Parameters
        ----------
        source, method, url : str
            Source label, HTTP method, and API URL.
        **options
            Query parameters or JSON request body for requests.Session.

        Returns
        -------
        tuple
            Example: ({"source": "Europe PMC", "status": "ok"}, {"hitCount": 0}).
        """
        key = (method, url, json.dumps(options, sort_keys=True))
        if key in self.cache:
            return self.cache[key]
        report = {"source": source, "status": "ok"}
        try:
            response = self.session.request(method, url, timeout=25, **options)
            response.raise_for_status()
            is_document = url.endswith("/fullTextXML") or source == "Google Patents"
            payload = response.text if is_document else response.json()
        except requests.HTTPError as error:
            if source == "PubChem" and error.response.status_code == 404:
                report["status"] = "empty"
            else:
                report.update(status="error", message=str(error))
            payload = None
        except (requests.RequestException, ValueError) as error:
            report.update(status="error", message=str(error))
            payload = None
        if report["status"] != "error":
            self.cache[key] = report, payload
        return report, payload

    def publications(self, query):
        """Retrieve relevance-ranked articles and report the result cap.

        Parameters
        ----------
        query : str
            Query from _candidate_queries().

        Returns
        -------
        tuple
            Example: ({"source": "Europe PMC", "status": "empty",
            "query": "DOI:example", "hit_count": 0}, []).
        """
        report, payload = self.request(
            "Europe PMC", "GET", f"{EUROPE_PMC}/search",
            params={"query": query, "format": "json", "resultType": "core",
                    "pageSize": self.limit},
        )
        report = {**report, "query": query}
        if payload is None:
            return report, []
        try:
            rows = payload["resultList"]["result"]
            count = int(payload["hitCount"])
            if not isinstance(rows, list) or any(not isinstance(row, dict) for row in rows):
                raise ValueError("Invalid publication records")
        except (KeyError, ValueError, TypeError) as error:
            return {**report, "status": "error", "message": str(error)}, []
        report["status"] = "partial" if count > len(rows) else ("ok" if rows else "empty")
        return {**report, "hit_count": count, "returned_count": len(rows)}, rows

    def references(self, article):
        """Retrieve indexed citations from a review for one expansion pass.

        Parameters
        ----------
        article : dict
            Review metadata from _Sources.publications().

        Returns
        -------
        tuple
            Example: ({"source": "Europe PMC references", "status": "ok"},
            [{"source": "MED", "id": "123"}]).
        """
        source = article.get("source") or "MED"
        identifier = article.get("id") or article.get("pmid")
        label = {"source": "Europe PMC references", "seed_publication_id": identifier}
        if not identifier:
            return {**label, "status": "unavailable"}, []
        url = f"{EUROPE_PMC}/{quote(source, safe='')}/{quote(identifier, safe='')}/references"
        report, payload = self.request(
            label["source"], "GET", url, params={"format": "json", "pageSize": 100}
        )
        report = {**report, **label}
        if payload is None:
            return report, []
        try:
            count = int(payload["hitCount"])
            rows = payload.get("referenceList", {}).get("reference", [])
            if not isinstance(rows, list) or any(not isinstance(row, dict) for row in rows):
                raise ValueError("Invalid reference records")
        except (AttributeError, KeyError, TypeError, ValueError) as error:
            return {**report, "status": "error", "message": str(error)}, []
        status = "partial" if count > len(rows) else ("ok" if rows else "empty")
        return {**report, "status": status, "hit_count": count}, rows

    def structure_identity(self, compound):
        """Resolve a known structure to PubChem identity records.

        Parameters
        ----------
        compound : dict
            Selected compound from the degrader report.

        Returns
        -------
        tuple
            Example: ({"source": "PubChem", "status": "ok"},
            [{"CID": 216326, "Title": "Lenalidomide"}]).
        """
        key = compound.get("InChIKey")
        smiles = compound.get("SMILES")
        properties = "property/Title,SMILES,InChIKey/JSON"
        if key:
            url = f"{PUBCHEM}/inchikey/{quote(key, safe='')}/{properties}"
            report, payload = self.request("PubChem", "GET", url)
        elif smiles:
            url = f"{PUBCHEM}/smiles/{properties}"
            report, payload = self.request("PubChem", "POST", url, data={"smiles": smiles})
        else:
            return {"source": "PubChem", "status": "unavailable"}, []
        if payload is None:
            return report, []
        try:
            records = payload["PropertyTable"]["Properties"]
            if not isinstance(records, list) or any(not isinstance(row, dict) for row in records):
                raise ValueError("Invalid PubChem identity records")
            return report, records
        except (KeyError, TypeError, ValueError) as error:
            return {**report, "status": "error", "message": str(error)}, []

    def international_patents(self, smiles):
        """Find European and international patent leads for a structure.

        Parameters
        ----------
        smiles : str
            Compound SMILES selected by _review_pair(), including PubChem fallback.

        Returns
        -------
        tuple
            Example: ({"source": "SureChEMBL", "status": "ok"},
            ["WO2022093742A1"]).
        """
        report, structures = self.request(
            "SureChEMBL", "POST", f"{SURECHEMBL}/structure",
            json={"struct": smiles, "struct_search_type": "substructure",
                  "page": 1, "items_per_page": self.limit},
        )
        report = {**report, "query": smiles, "authorities": ["EP", "WO"]}
        if structures is None:
            return report, []
        # Validate the response shape before treating it as a negative search.
        if not isinstance(structures, dict) or not isinstance(
            structures.get("chemical_ids"), list
        ) or type(structures.get("total")) is not int:
            return {**report, "status": "error", "message": "Invalid structure result"}, []
        ids = structures["chemical_ids"]
        if not ids:
            status = "partial" if structures["total"] else "empty"
            return {**report, "status": status, "returned_count": 0}, []

        # Overfetch one bounded document page because this endpoint mixes
        # publication authorities. Track the window even if no EP/WO hit survives.
        documents_report, documents = self.request(
            "SureChEMBL", "GET", f"{SURECHEMBL}/documents_for_structures",
            params={"chemicalIds": ids, "page": 1,
                    "itemsPerPage": min(100, max(20, 2 * self.limit))},
        )
        report = {**report, **documents_report}
        if documents is None:
            return report, []
        if not isinstance(documents, dict) or not isinstance(
            documents.get("docs"), list
        ) or type(documents.get("numFound")) is not int:
            return {**report, "status": "error", "message": "Invalid document result"}, []
        numbers = {}
        for document in documents["docs"]:
            if not isinstance(document, dict) or not isinstance(document.get("ucid"), str):
                return {**report, "status": "error", "message": "Missing publication ID"}, []
            number = _patent_number(document["ucid"])
            if number and number.startswith(("EP", "WO")):
                numbers[number] = None
        capped = (structures["total"] > len(ids)
                  or documents["numFound"] > len(documents["docs"])
                  or len(numbers) > self.limit)
        hits = list(numbers)[:self.limit]
        status = "partial" if capped else ("ok" if hits else "empty")
        return {**report, "status": status, "returned_count": len(hits),
                "patent_numbers": hits}, hits

    def reactions(self, precursor, patterns, compound_ids, *, uspto=False):
        """Search documented reaction products and retain identifiers for review.

        Parameters
        ----------
        precursor : list of str
            Exact reactant structure for a single-degrader search.
        patterns : list of str
            Product motifs supported by a selected compound or explicit SMARTS.
        compound_ids : list of str
            Degrader report compound IDs represented by the motifs.
        uspto : bool, optional
            Restrict to US patent provenance and retrieve the patent number.

        Returns
        -------
        tuple
            Example: ({"source": "ORD", "status": "ok"},
            [{"reaction_id": "ord-example", "compound_ids": ["smiles:CC"]}]).
        """
        where = _reaction_clause(precursor, patterns)
        query = {"where": where, "limit": self.limit + 1}
        source = "ORD"
        if uspto:
            # Search the patent subset before applying the limit. A broad ORD
            # search could otherwise fill the result window with other records.
            source = USPTO
            query["where"] = {"op": "and", "clauses": [
                {"op": "starts_with", "path": "provenance.patent",
                 "value": {"literal": "US"}},
                where,
            ]}
            query["aggregate"] = {
                "group_by": ["reaction_id", "provenance.patent"],
                "measures": [{"fn": "count", "name": "count"}],
            }
        report, payload = self.request(
            source, "POST", f"{ORD}/api/search", json={"query": query},
        )
        basis = "exact_reactant_retained_motif" if precursor else "two_product_motifs"
        report = {**report, "compound_ids": compound_ids,
                  "match_basis": basis, "query": query["where"]}
        if payload is None:
            return report, []

        # Preserve the ORD record link and attach a primary patent link for
        # patent matches. ORD pads some older grant numbers with leading zeros.
        try:
            if uspto:
                if payload["columns"] != ["reaction_id", "provenance.patent", "count"]:
                    raise ValueError("Unexpected patent search columns")
                entries = [(identifier, patent) for identifier, patent, _ in payload["rows"]]
            else:
                identifiers = payload["reaction_ids"]
                if not isinstance(identifiers, list):
                    raise ValueError("Expected a list of reaction IDs")
                entries = [(identifier, None) for identifier in identifiers]
            rows = []
            for identifier, patent in entries:
                row = {
                    "reaction_id": identifier, "match_basis": basis,
                    "compound_ids": compound_ids, "source": source,
                    "source_url": f"{ORD}/client/id/{quote(identifier, safe='')}",
                }
                if uspto:
                    number = re.fullmatch(r"US0*(\d+)([A-Z]\d?)?", patent)
                    if not number:
                        raise ValueError("Invalid US patent number")
                    row["patent_number"] = f"US{number[1]}{number[2] or ''}"
                    row["patent_url"] = (
                        f"https://patents.google.com/patent/{row['patent_number']}/en"
                    )
                rows.append(row)
        except (KeyError, TypeError, ValueError) as error:
            return {**report, "status": "error", "message": str(error)}, []
        status = "ok" if rows else "empty"
        if payload.get("truncated") or len(rows) > self.limit:
            status = "partial"
        rows = rows[:self.limit]
        return {**report, "status": status, "returned_count": len(rows)}, rows


def _passages(article, target_terms, selected, compound_names, sources, *, read_full_text):
    """Find short, reviewable conjugation passages in available article text.

    Parameters
    ----------
    article : dict
        Core result from _Sources.publications().
    target_terms : list of list of str
        Named target identifiers and aliases for each side of the pair.
    selected : tuple of list
        Compound IDs chosen for each target by _ordered_compounds().
    compound_names : dict
        Names and aliases keyed by selected compound ID.
    sources : _Sources
        Shared HTTP client for accessible full-text XML.
    read_full_text : bool
        Whether this article is within the full-text request budget.

    Returns
    -------
    tuple
        Example: ([{"section": "abstract", "text": "An ABC linker ...",
        "topics": ["linker"]}], {"source": "Europe PMC", "status": "ok"}).
    """
    names = {
        name.casefold() for group in target_terms + list(compound_names.values())
        for name in group if name and len(name) >= 3
    }
    name_patterns = {
        name: re.compile(r"(?<!\w)" + re.escape(name) + r"(?!\w)")
        for name in names
    }
    doi, pmid, pmcid = (article.get(field) for field in ("doi", "pmid", "pmcid"))
    publication_url = f"https://doi.org/{doi}" if doi else None
    if pmid:
        publication_url = f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"
    if article.get("source") and article.get("id") and publication_url is None:
        publication_url = f"https://europepmc.org/article/{article['source']}/{article['id']}"
    abstract = unescape(re.sub(r"<[^>]*>", " ", article.get("abstractText") or ""))
    parts = [("abstract", publication_url, abstract)]
    report = {"source": "Europe PMC full text", "status": "unavailable"}
    patent = article.get("patent_number")
    if patent:
        url = f"https://patents.google.com/patent/{patent}/en"
        report, document = sources.request("Google Patents", "GET", url)
        if document is not None:
            parser = _PatentDescription()
            parser.feed(document)
            report = {**report, "title": parser.title}
            parts.extend(
                ("patent_description", f"{url}#{quote(identifier, safe='')}" if identifier else url,
                 value)
                for identifier, value in parser.paragraphs
            )
            if not parser.paragraphs:
                report = {**report, "status": "unavailable"}
    elif not read_full_text:
        report["status"] = "not_run"
    elif article.get("pmcid") and article.get("isOpenAccess") == "Y":
        url = f"{EUROPE_PMC}/{quote(article['pmcid'], safe='')}/fullTextXML"
        report, payload = sources.request("Europe PMC full text", "GET", url)
        if payload is not None:
            try:
                root = ElementTree.fromstring(payload)
                parts.extend(
                    ("full_text", f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/"
                     + (f"#{quote(paragraph.attrib['id'], safe='')}" if "id" in paragraph.attrib else ""),
                     " ".join(paragraph.itertext()))
                    for paragraph in root.findall(".//body//p")
                )
            except ElementTree.ParseError as error:
                report = {**report, "status": "error", "message": str(error)}

    evidence = []
    seen = set()
    for section, source_url, value in parts:
        for sentence in re.split(r"(?<=[.!?])\s+", " ".join(value.split())):
            action = REACTION_ACTION.search(sentence)
            if (not source_url or sentence in seen or not action
                    or not CHEMICAL_CONTEXT.search(sentence) or SPECULATIVE.search(sentence)):
                continue
            text = sentence.casefold()
            matched = {name for name, pattern in name_patterns.items() if pattern.search(text)}
            if matched:
                matched_compounds = {
                    key: matched.intersection(name.casefold() for name in labels if name)
                    for key, labels in compound_names.items()
                }
                two_degraders = any(
                    first_name != second_name
                    for first in selected[0] for second in selected[1] if first != second
                    for first_name in matched_compounds[first]
                    for second_name in matched_compounds[second]
                )
                both_targets = all(
                    matched.intersection(name.casefold() for name in labels if name)
                    for labels in target_terms
                )
                if not any(matched_compounds.values()) and not both_targets:
                    continue
                relevance = (
                    "two_named_degraders" if two_degraders else
                    "named_degrader" if any(matched_compounds.values()) else
                    "target_pair" if both_targets else "single_target_mention"
                )
                # Keep a short excerpt around the conjugation term for review.
                start = max(0, action.start() - 65)
                topics = [
                    topic for topic, pattern in PASSAGE_CUES.items()
                    if pattern.search(sentence)
                ]
                evidence.append({"section": section, "text": sentence[start:start + 140],
                                 "source_url": source_url,
                                 "topics": topics, "matched_terms": sorted(matched),
                                 "relevance_basis": relevance})
                seen.add(sentence)
    evidence.sort(key=lambda row: (
        PASSAGE_RANK[row["relevance_basis"]],
        "attachment_site" not in row["topics"],
        row["section"] != "full_text",
    ))
    return evidence[:5], report


def _collect_publication(index, records, article, query):
    """Merge article aliases and retain every query that retrieved the article.

    Parameters
    ----------
    index, records : dict
        Identifier-to-record and representative-record indexes for one pair.
    article : dict
        Core article from _Sources.publications().
    query : str
        Query that retrieved the article.

    Returns
    -------
    None
        Example resulting record: {"article": {"pmid": "123"}, "queries": ["query"]}.
    """
    identifiers = [
        (field, str(article[field]).casefold()) for field in ("pmid", "pmcid", "doi")
        if article.get(field)
    ] or [("source", f"{article.get('source')}:{article.get('id')}")]
    representatives = list(dict.fromkeys(index[item] for item in identifiers if item in index))
    key = representatives[0] if representatives else identifiers[0]
    record = records.setdefault(key, {"article": {}, "queries": [], "identifiers": []})
    # A later record can bridge two identifiers already seen on different rows.
    for duplicate_key in representatives[1:]:
        duplicate = records.pop(duplicate_key)
        record["queries"].extend(duplicate["queries"])
        identifiers.extend(duplicate["identifiers"])
        article = {**duplicate["article"], **article}
    record["queries"].append(query)
    record["identifiers"] = list(dict.fromkeys(record["identifiers"] + identifiers))
    record["article"].update({field: value for field, value in article.items() if value})
    index.update(dict.fromkeys(record["identifiers"], key))


def _review_pair(pair, compounds, targets, sources, compound_limit, scaffold_smarts, announce):
    """Search one fully covered pair and report leads with traceable evidence.

    Parameters
    ----------
    pair, compounds, targets : dict
        An eligible pair and the indexes returned by search_candidate_degraders().
    sources : _Sources
        Search client shared by every pair in this run.
    compound_limit : int
        Maximum selected compound records per target.
    scaffold_smarts : dict
        Optional product motifs keyed by degrader report compound ID.
    announce : callable
        Pair-specific status callback supplied by search_literature().

    Returns
    -------
    dict
        Example: {"pair_id": "P12345:Q67890", "search_status": "complete",
        "literature_status": "no_relevant_work_identified", "publications": [],
        "reactions": []}.
    """
    announce("Checking compound identities and structures")
    selected = _ordered_compounds(pair, compounds, compound_limit)
    selected_ids = list(dict.fromkeys(selected[0] + selected[1]))
    names = {}
    identities = {}
    reports = []
    structures = {}

    # Use exact identity to enrich the queries and recover missing SMILES.
    for key in selected_ids:
        compound = compounds[key]
        report, matches = sources.structure_identity(compound)
        reports.append({**report, "compound_id": key})
        identities[key] = matches
        unique = matches[0] if len(matches) == 1 else {}
        structures[key] = compound.get("SMILES") or unique.get("SMILES")
        names[key] = [compound.get("compound_name"), unique.get("Title"),
                      *(compound.get("names") or [])]

    announce("Searching publications and following citations")
    query_plan = _candidate_queries(pair, selected, names, targets)
    index = {}
    records = {}
    current_date = date.today().isoformat()
    for query, origins in query_plan.items():
        report, publications = sources.publications(query)
        reports.append({**report, "origins": origins})
        for article in publications:
            _collect_publication(index, records, article, query)

    # Follow one citation hop and narrow bibliographies to chemical titles.
    reviews = [record["article"] for record in records.values()
               if _publication_kind(record["article"]) == "review"]
    citation_queries = {}
    for review in reviews[:2]:
        report, references = sources.references(review)
        reports.append(report)
        identifiers = []
        for reference in references:
            title = reference.get("title") or ""
            identifier = reference.get("id")
            source = reference.get("source")
            if identifier and source and CONJUGATION.search(title):
                identifiers.append(f'(EXT_ID:"{identifier}" AND SRC:{source})')
        if identifiers:
            query = " OR ".join(dict.fromkeys(identifiers[:5]))
            seed_id = review.get("pmid") or review.get("id")
            citation_queries.setdefault(query, []).append(f"review_seed:{seed_id}")
    for query, origins in citation_queries.items():
        query_plan.setdefault(query, []).extend(origins)
        report, articles = sources.publications(query)
        reports.append({**report, "origins": origins})
        for article in articles:
            _collect_publication(index, records, article, query)

    # Search original patent descriptions by public numbers attached to a hit.
    announce("Looking up patent records")
    patents = {}
    for field, keys in zip(("target_a", "target_b"), selected):
        accession = pair[field]["uniprot_id"]
        for key in keys:
            items = targets[accession]["matches"][key]
            for value in names[key] + [item.get("reference") for item in items]:
                number = _patent_number(value)
                if number:
                    patents.setdefault(number, None)
                    if value and "_" in value:
                        names[key].append(value.rsplit("_", 1)[-1])
    for record in records.values():
        article = record["article"]
        if _publication_kind(article) == "patent":
            number = _patent_number(article.get("id"))
            if number:
                patents[number] = article
    # Route open structure-derived leads through the same passage review.
    patent_origins = {number: ["original_patent"] for number in patents}
    for key in selected_ids:
        if not structures[key]:
            reports.append({"source": "SureChEMBL", "status": "unavailable",
                            "compound_id": key})
            continue
        report, numbers = sources.international_patents(structures[key])
        reports.append({**report, "compound_id": key})
        for number in numbers:
            patents.setdefault(number, None)
            origins = patent_origins.setdefault(number, [])
            if "SureChEMBL" not in origins:
                origins.append("SureChEMBL")
    for number, article in patents.items():
        query = f"patent:{number}"
        query_plan[query] = patent_origins[number]
        patent_record = {**(article or {}), "source": "PAT", "id": number,
                         "patent_number": number}
        _collect_publication(index, records, patent_record, query)

    target_names = [
        [pair[field].get("gene_symbol"), pair[field].get("gene_primary"),
         pair[field].get("protein_name"), *(pair[field].get("aliases") or [])]
        for field in ("target_a", "target_b")
    ]
    announce("Checking publications and patents for relevant passages")
    publications = []
    full_text_count = 0
    exclusions = {"reviews": 0, "other_publication_types": 0, "no_reaction_passage": 0}
    incomplete_text = False
    # Prioritize direct degrader citations for the bounded full-text stage.
    ordered = sorted(records.values(), key=lambda record: not any(
        "degrader_reference" in query_plan[query] for query in record["queries"]
    ))
    for record in ordered:
        article = record["article"]
        queries = list(dict.fromkeys(record["queries"]))
        kind = _publication_kind(article)
        if kind == "review":
            exclusions["reviews"] += 1
            continue
        if kind == "other":
            exclusions["other_publication_types"] += 1
            continue
        open_access = bool(article.get("pmcid") and article.get("isOpenAccess") == "Y")
        read_full_text = not open_access or full_text_count < 5
        evidence, full_text = _passages(
            article, target_names, selected, names, sources, read_full_text=read_full_text
        )
        full_text_count += open_access and read_full_text
        incomplete_text |= full_text["status"] in {"error", "not_run"} or (
            not evidence and full_text["status"] == "unavailable"
        )
        if kind == "patent":
            reports.append({**full_text, "patent_number": article.get("patent_number")})
        if not evidence:
            exclusions["no_reaction_passage"] += 1
            continue
        pmid, pmcid, doi = (article.get(field) for field in ("pmid", "pmcid", "doi"))
        source = article.get("source")
        identifier = article.get("id")
        source_url = f"https://doi.org/{doi}" if doi else None
        if article.get("patent_number"):
            source_url = f"https://patents.google.com/patent/{article['patent_number']}/en"
        if source_url is None and source and identifier:
            source_url = f"https://europepmc.org/article/{source}/{identifier}"
        publications.append({
            "pair_id": pair["pair_id"], "publication_id": pmid or pmcid or doi or identifier,
            "pmid": pmid, "pmcid": pmcid, "doi": doi,
            "title": article.get("title") or full_text.get("title"),
            "source_url": source_url, "queries": queries, "search_date": current_date,
            "publication_kind": kind, "evidence_category": "conjugation_passage",
            "passages": evidence,
            "full_text_status": full_text["status"],
        })
    publications.sort(key=lambda row: min(
        (PASSAGE_RANK[passage["relevance_basis"]] for passage in row["passages"]),
        default=4,
    ))

    # Search both motifs first, then scaffold-level chemistry independently.
    # A co-match is a structural lead. The reaction record supplies the context
    # needed to verify attachment details and experimental relevance.
    announce("Searching reaction records for structural leads")
    motifs = {key: scaffold_smarts.get(key) or structures[key]
              for key in selected_ids}
    reaction_queries = []
    for first in selected[0]:
        for second in selected[1]:
            if not motifs[first] or not motifs[second] or motifs[first] == motifs[second]:
                continue
            reaction_queries.append(([], [motifs[first], motifs[second]], [first, second]))
    for key in selected_ids:
        if structures[key] and motifs[key]:
            reaction_queries.append(([structures[key]], [motifs[key]], [key]))
        else:
            for source in ("ORD", USPTO):
                reports.append({"source": source, "status": "unavailable", "compound_ids": [key]})

    reactions = []
    for query in reaction_queries:
        for uspto in (False, True):
            report, rows = sources.reactions(*query, uspto=uspto)
            reports.append(report)
            reactions.extend(rows)

    # Share one reaction record across matching queries and keep each basis.
    announce("Combining evidence and removing duplicate reaction records")
    reactions_by_id = {}
    for reaction in reactions:
        identifier = reaction["reaction_id"]
        item = reactions_by_id.setdefault(identifier, {
            "reaction_id": identifier, "source_url": reaction["source_url"],
            "sources": [], "matches": [],
        })
        if reaction["source"] not in item["sources"]:
            item["sources"].append(reaction["source"])
        if "patent_number" in reaction:
            item["patent_number"] = reaction["patent_number"]
            item["patent_url"] = reaction["patent_url"]
        match = {"compound_ids": reaction["compound_ids"], "match_basis": reaction["match_basis"]}
        if match not in item["matches"]:
            item["matches"].append(match)

    incomplete = any(report["status"] in {"error", "partial", "unavailable"} for report in reports)
    incomplete |= incomplete_text
    literature_status = (
        "conjugation_evidence_for_review" if publications else
        "insufficient_search" if incomplete else "no_relevant_work_identified"
    )
    return {
        "cancer_id": pair["cancer_id"], "pair_id": pair["pair_id"],
        "search_date": current_date,
        "selected_compound_ids": {"target_a": selected[0], "target_b": selected[1]},
        "available_compound_counts": {"target_a": len(pair["compound_ids_a"]),
                                      "target_b": len(pair["compound_ids_b"])},
        "pubchem_identities": identities, "queries": reports,
        "search_status": "partial" if incomplete else "complete",
        "literature_status": literature_status, "publications": publications,
        "publication_exclusions": exclusions,
        "reactions": list(reactions_by_id.values()),
    }


def search_literature(
    degrader_report, *, compound_limit=2, result_limit=10, pair_limit=None,
    pair_ids=None, scaffold_smarts=None, session=None, progress=None,
):
    """Review published conjugation precedents for fully covered pairs.

    Parameters
    ----------
    degrader_report : dict
        Result from tools.pipeline.search_candidate_degraders().
    compound_limit, result_limit : int, optional
        Maximum compounds per target and records per external query.
    pair_limit : int or None, optional
        Limit on fully covered pairs, in degrader report order.
    pair_ids : iterable of str or None, optional
        Explicit pair IDs from the degrader report, in any order.
        Each must identify one fully covered pair. Mutually exclusive with pair_limit.
    scaffold_smarts : dict or None, optional
        Optional product-side queries keyed by the selected compound ID.
        Supply a scaffold or attachment-sensitive SMARTS when available.
    session : requests.Session or None, optional
        Caller-provided HTTP session, including for offline verification.
        A null value creates a session owned by this function.
    progress : callable or None, optional
        Receives status messages such as
        "Pair 1 of 2 (P12345:Q67890) · Looking up patent records".

    Returns
    -------
    dict
        Example: {"fully_covered_count": 0, "searched_count": 0,
        "remaining_fully_covered_count": 0, "pairs": []}.
    """
    for name, value in (("compound_limit", compound_limit), ("result_limit", result_limit)):
        if isinstance(value, bool) or not isinstance(value, int) or not 1 <= value <= 100:
            raise ValueError(f"{name} must be an integer from 1 to 100")
    if pair_limit is not None and (
        isinstance(pair_limit, bool) or not isinstance(pair_limit, int) or pair_limit < 1
    ):
        raise ValueError("pair_limit must be a positive integer")
    pairs = [pair for pair in degrader_report["pairs"] if pair["coverage"] == "both"]
    selected = pairs[:pair_limit]
    if pair_ids is not None:
        # Validate the whole selection before sending any external requests.
        if pair_limit is not None:
            raise ValueError("pair_ids and pair_limit are mutually exclusive")
        if isinstance(pair_ids, str):
            raise ValueError("pair_ids must be a collection of pair IDs")
        requested = list(pair_ids)
        if not requested or any(not isinstance(key, str) or not key for key in requested):
            raise ValueError("pair_ids must contain nonempty pair IDs")
        requested_set = set(requested)
        selected = [pair for pair in pairs if pair["pair_id"] in requested_set]
        found = {pair["pair_id"] for pair in selected}
        missing = requested_set - found
        if missing:
            missing_ids = ", ".join(sorted(missing))
            raise ValueError(f"Pair IDs missing from fully covered pairs: {missing_ids}")
        if len(selected) != len(found):
            raise ValueError("Pair IDs match multiple fully covered records. Use a single-cancer report.")

    results = []
    if selected:
        own_session = session is None
        if own_session:
            session = requests.Session()
        try:
            sources = _Sources(session, result_limit)
            for number, pair in enumerate(selected, 1):
                prefix = f'Pair {number} of {len(selected)} ({pair["pair_id"]})'

                def announce(stage, prefix=prefix):
                    """Forward an active pair's stage to the progress callback.

                    Parameters
                    ----------
                    stage : str
                        Status emitted by _review_pair().
                    prefix : str
                        Pair position and ID from this search_literature() run.

                    Returns
                    -------
                    None
                        Example message: "Pair 1 of 2 (P1:P2) · Looking up patent records".
                    """
                    if progress is not None:
                        progress(f"{prefix} · {stage}")

                results.append(_review_pair(
                    pair, degrader_report["compounds"], degrader_report["targets"],
                    sources, compound_limit, scaffold_smarts or {}, announce,
                ))
            if progress is not None:
                progress("Preparing the conjugation review report")
        finally:
            if own_session:
                session.close()
    return {"fully_covered_count": len(pairs), "searched_count": len(results),
            "remaining_fully_covered_count": len(pairs) - len(results), "pairs": results}


def main():
    """Read a degrader JSON report and write conjugation search results.

    Returns
    -------
    None
        Example output: a JSON object with {"searched_count": 1, "pairs": [...]}.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Degrader search report JSON")
    parser.add_argument("output", type=Path, help="Destination JSON")
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument(
        "--pair-id", action="append",
        help="Fully covered pair ID. Repeat to select more pairs.",
    )
    selection.add_argument("--pair-limit", type=int, help="Search the first N fully covered pairs")
    selection.add_argument("--all-covered", action="store_true", help="Search all fully covered pairs")
    parser.add_argument("--compound-limit", type=int, default=2)
    parser.add_argument("--result-limit", type=int, default=10)
    parser.add_argument(
        "--scaffold-smarts", type=Path, help="Optional JSON compound-to-SMARTS map"
    )
    args = parser.parse_args()

    with args.input.open(encoding="utf-8") as stream:
        report = json.load(stream)
    scaffolds = {}
    if args.scaffold_smarts:
        with args.scaffold_smarts.open(encoding="utf-8") as stream:
            scaffolds = json.load(stream)
        if not isinstance(scaffolds, dict) or any(
            not isinstance(value, str) or not value.strip() for value in scaffolds.values()
        ):
            parser.error("--scaffold-smarts must contain an object of nonempty SMARTS strings")
    try:
        result = search_literature(
            report, pair_ids=args.pair_id, pair_limit=args.pair_limit,
            compound_limit=args.compound_limit, result_limit=args.result_limit,
            scaffold_smarts=scaffolds,
        )
    except ValueError as error:
        parser.error(str(error))
    pending = args.output.with_name(args.output.name + ".part")
    with pending.open("w", encoding="utf-8") as stream:
        json.dump(result, stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write("\n")
    pending.replace(args.output)


if __name__ == "__main__":
    main()
