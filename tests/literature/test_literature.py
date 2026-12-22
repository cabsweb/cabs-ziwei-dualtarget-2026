"""Verify the coverage gate and traceable conjugation evidence offline."""

from unittest import TestCase
from unittest.mock import Mock

import requests

from tools.pipeline import search_candidate_literature


class LiteratureSearchTest(TestCase):
    """Exercise the same three source contracts used by the pipeline."""

    def setUp(self):
        """Create a fully covered pair and a second pair outside the gate."""
        pair = {
            "cancer_id": "MEL", "pair_id": "P12345:Q67890", "coverage": "both",
            "target_a": {"uniprot_id": "P12345", "gene_symbol": "GENEA"},
            "target_b": {"uniprot_id": "Q67890", "gene_symbol": "GENEB"},
            "compound_ids_a": ["c1"], "compound_ids_b": ["c2"], "dual_degraders": [],
        }
        self.report = {
            "pairs": [pair, {**pair, "pair_id": "other", "coverage": "one"}],
            "compounds": {
                "c1": {"compound_name": "CompoundOne", "SMILES": "CCO"},
                "c2": {"compound_name": "CompoundTwo", "SMILES": "CCN"},
            },
            "targets": {
                "P12345": {"matches": {
                    "c1": [{"reference": "https://doi.org/10.1234/paper"}],
                }},
                "Q67890": {"matches": {"c2": []}},
            },
        }
        self.calls = []

    def request(self, method, url, **options):
        """Return local API-shaped fixtures and record the request options."""
        self.calls.append((method, url, options))
        response = Mock()
        if "pubchem" in url:
            response.json.return_value = {"PropertyTable": {"Properties": [
                {"CID": 12, "Title": "Public synonym"},
            ]}}
        elif "reaction-database" in url:
            response.json.return_value = {
                "kind": "reactions", "reaction_ids": ["ord-reaction"], "truncated": False,
            }
        elif url.endswith("fullTextXML"):
            response.text = (
                "<article><body><p>CompoundOne was conjugated through a linker "
                "at the reported attachment site.</p></body></article>"
            )
        else:
            query = options["params"]["query"]
            # The DOI-only and PMID-only hits are later joined by an article
            # carrying both IDs. All contributing queries must survive.
            shared = {"pmcid": "PMC12", "isOpenAccess": "Y", "title": "Test article",
                      "pubTypeList": {"pubType": ["Journal Article"]}}
            if "AND PUB_TYPE:review" in query:
                response.json.return_value = {"hitCount": 0, "resultList": {"result": []}}
                return response
            if query.startswith("DOI:"):
                article = {"pmid": "12", "doi": "10.1234/paper", **shared}
            elif query.startswith('(("GENEA"'):
                article = {"pmid": "12", "title": "Test article"}
            else:
                article = {"doi": "10.1234/paper", "title": "Test article"}
            response.json.return_value = {
                "hitCount": 1, "resultList": {"result": [article]},
            }
        return response

    def test_gate_and_conjugation_evidence(self):
        """Keep identifiers, provenance, motifs, and full-text evidence."""
        session = Mock()
        session.request.side_effect = self.request
        result = search_candidate_literature(
            self.report, session=session, scaffold_smarts={"c1": "[#6][#8]"}
        )
        self.assertEqual(result["searched_count"], 1)
        pair, = result["pairs"]
        self.assertEqual(pair["pair_id"], "P12345:Q67890")
        article, = pair["publications"]
        self.assertEqual(article["pmid"], "12")
        self.assertEqual(article["publication_kind"], "primary_article")
        self.assertIn('DOI:"10.1234/paper"', article["queries"])
        self.assertIn("attachment_site", article["passages"][0]["topics"])
        self.assertIn("linker", article["passages"][0]["topics"])
        self.assertEqual(article["full_text_status"], "ok")
        self.assertIn("PMC12", article["passages"][0]["source_url"])
        reaction, = pair["reactions"]
        self.assertEqual(reaction["reaction_id"], "ord-reaction")
        self.assertEqual(len(reaction["matches"]), 3)
        product_query = next(
            call[2]["json"]["query"]["where"]
            for call in self.calls if "reaction-database" in call[1]
        )
        self.assertEqual(product_query["path"], "outcomes.products")
        self.assertEqual(
            [clause["smarts"] for clause in product_query["where"]["clauses"]],
            ["[#6][#8]", "CCN"],
        )
        self.assertEqual(pair["search_status"], "complete")

    def test_missing_coverage_performs_no_requests(self):
        """Return empty results for reports outside the coverage gate."""
        session = Mock()
        result = search_candidate_literature(
            {**self.report, "pairs": self.report["pairs"][1:]}, session=session,
        )
        self.assertEqual(result["fully_covered_count"], 0)
        self.assertEqual(result["pairs"], [])
        session.request.assert_not_called()

    def test_search_failure_stays_visible(self):
        """An upstream failure cannot be treated as a negative search result."""
        session = Mock()
        session.request.side_effect = requests.Timeout("offline")
        pair, = search_candidate_literature(self.report, session=session)["pairs"]
        self.assertEqual(pair["search_status"], "partial")
        self.assertEqual(pair["literature_status"], "insufficient_search")
        self.assertTrue(any(report["status"] == "error" for report in pair["queries"]))

    def test_empty_search_and_pair_limit(self):
        """Distinguish completed empty searches from an unsearched pair."""
        session = Mock()

        def empty_request(method, url, **options):
            """Return an empty response in the appropriate source shape."""
            response = self.request(method, url, **options)
            if "europepmc" in url:
                response.json.return_value = {"hitCount": 0, "resultList": {"result": []}}
            return response

        session.request.side_effect = empty_request
        pair = self.report["pairs"][0]
        self.report["pairs"].append({**pair, "cancer_id": "SKCM"})
        result = search_candidate_literature(self.report, session=session, pair_limit=1)
        self.assertEqual(result["remaining_fully_covered_count"], 1)
        self.assertEqual(result["pairs"][0]["literature_status"], "no_relevant_work_identified")

    def test_reviews_seed_original_articles_and_weak_hits_are_dropped(self):
        """A cited primary article needs a passage describing an actual reaction."""
        session = Mock()

        def review_request(method, url, **options):
            """Serve a review, a primary reaction report, and a speculative hit."""
            if "europepmc" not in url:
                return self.request(method, url, **options)
            response = Mock()
            if url.endswith("/references"):
                response.json.return_value = {"hitCount": 1, "referenceList": {"reference": [
                    {"source": "MED", "id": "456", "title": "A bifunctional conjugate"}
                ]}}
                return response
            query = options["params"]["query"]
            if "AND PUB_TYPE:review" in query:
                article = {"id": "123", "source": "MED", "pubType": "review",
                           "abstractText": "CompoundOne was conjugated with a linker."}
            elif "456" in query:
                article = {"pmid": "456", "pubType": "journal article",
                           "abstractText": "CompoundOne was conjugated with a linker."}
            else:
                article = {"pmid": "789", "pubType": "journal article",
                           "abstractText": "CompoundOne could be conjugated with a linker."}
            response.json.return_value = {"hitCount": 1, "resultList": {"result": [article]}}
            return response

        session.request.side_effect = review_request
        pair, = search_candidate_literature(self.report, session=session)["pairs"]
        result, = pair["publications"]
        self.assertEqual(result["pmid"], "456")
        self.assertEqual(pair["publication_exclusions"]["reviews"], 1)
        self.assertEqual(pair["publication_exclusions"]["no_reaction_passage"], 1)
        self.assertTrue(any(query.get("origins") == ["review_seed:123"]
                            for query in pair["queries"]))

    def test_patent_reference_returns_linked_description(self):
        """A patent example can qualify with a linked description paragraph."""
        session = Mock()
        self.report["targets"]["P12345"]["matches"]["c1"].append(
            {"reference": "WO-2022093742-A1"}
        )

        def patent_request(method, url, **options):
            """Serve a direct patent description with a numbered paragraph."""
            if "patents.google.com" in url:
                response = Mock()
                response.text = (
                    '<div class="description-paragraph" id="p-0012">'
                    'CompoundOne was coupled through a covalent linker.</div>'
                )
                return response
            return self.request(method, url, **options)

        session.request.side_effect = patent_request
        pair, = search_candidate_literature(self.report, session=session)["pairs"]
        patent, = [row for row in pair["publications"] if row["publication_kind"] == "patent"]
        self.assertEqual(patent["publication_id"], "WO2022093742A1")
        self.assertTrue(patent["passages"][0]["source_url"].endswith("#p-0012"))
