"""Exercise the SynLethDB adapter without remote requests."""

import unittest
from unittest.mock import Mock, patch

import requests

from tools.pair_evidence.synlethdb import API, _graph_seeds, search_synlethdb


CANCER = {
    "cancer_id": "MEL", "name": "melanoma",
    "aliases": [], "descendant_codes": [],
}
MODEL = {"depmap_id": "ACH-000219", "name": "A-375", "aliases": ["A375"]}
DISEASE_ID = "DOID:1909"
EDGE = {
    "x_name": "BRAF", "y_name": "PARTNER", "score": "0.68",
    "edge_index": "123", "relation": "SL", "cancers": "",
    "cell_lines": "A 375", "pubmed_ids": "12345678",
    "rel_source": "CRISPR/CRISPRi",
}


def response(payload):
    """Return a mock HTTP response with decoded JSON.

    Parameters
    ----------
    payload : object
        JSON-compatible response body.

    Returns
    -------
    unittest.mock.Mock
        Response with a successful status check.
    """
    result = Mock()
    result.json.return_value = payload
    return result


class SynLethDBTests(unittest.TestCase):
    """Verify the live wire format and source failure behavior."""

    @patch("tools.pair_evidence.synlethdb.requests.Session")
    def test_reads_graph_seeds_then_queries_pairs(self, session):
        """Pass graph seed symbols to the public partner GET endpoint.

        Parameters
        ----------
        session : unittest.mock.Mock
            Mock HTTP session factory.
        """
        get = session.return_value.__enter__.return_value.get
        get.side_effect = [
            response({
                "nodes": [
                    {"id": 1, "labels": ["Cancer"], "properties": {
                        "name": "melanoma", "id": DISEASE_ID,
                    }},
                    {
                        "id": 2, "labels": ["Gene"],
                        "properties": {"name": "BRAF"},
                    },
                ],
                "edges": [{
                    "type": "Gene_associatedWith_Disease",
                    "start": 2,
                    "end": 1,
                }],
            }),
            response([EDGE, {**EDGE, "relation": "NONSL"}]),
        ]
        result = search_synlethdb(CANCER, [MODEL])
        self.assertEqual(result["report"]["record_count"], 1)
        evidence, = result["records"]
        self.assertEqual(evidence["cancer_match"], "direct")
        self.assertEqual(evidence["depmap_id"], MODEL["depmap_id"])
        self.assertEqual(evidence["confidence_score"], 0.68)
        self.assertIsNone(evidence["synergy_score"])
        reference, = evidence["references"]
        self.assertEqual(reference["seed_disease_id"], DISEASE_ID)
        self.assertEqual(get.call_args_list[0].args[0], f"{API}/find/")
        self.assertEqual(get.call_args.args[0], f"{API}/search_sl")
        self.assertEqual(get.call_args.kwargs["params"], {"gene": "BRAF"})

    @patch("tools.pair_evidence.synlethdb.requests.Session")
    def test_no_seeds_means_no_coverage(self, session):
        """Distinguish an uncovered seed lookup from an empty partner array.

        Parameters
        ----------
        session : unittest.mock.Mock
            Mock HTTP session factory.
        """
        get = session.return_value.__enter__.return_value.get
        get.return_value = response({"nodes": [], "edges": []})
        result = search_synlethdb(CANCER, [])
        self.assertEqual(result["report"]["status"], "no_coverage")
        self.assertEqual(result["records"], [])
        get.return_value = response([])
        result = search_synlethdb(
            CANCER, [], seed_lookup=Mock(return_value=[("BRAF", DISEASE_ID)])
        )
        self.assertEqual(result["report"]["status"], "empty")

    @patch("tools.pair_evidence.synlethdb.requests.Session")
    def test_preserves_results_when_one_gene_request_fails(self, session):
        """Keep evidence from successful GETs and mark the result incomplete.

        Parameters
        ----------
        session : unittest.mock.Mock
            Mock HTTP session factory.
        """
        get = session.return_value.__enter__.return_value.get
        get.side_effect = [
            response([{**EDGE, "relation": "Computed_SL", "cancers": "MEL"}]),
            requests.Timeout("partner lookup timed out"),
        ]
        seeds = Mock(return_value=[
            ("BRAF", DISEASE_ID), ("BRAF", DISEASE_ID), ("NRAS", DISEASE_ID),
        ])
        result = search_synlethdb(CANCER, [MODEL], seed_lookup=seeds)
        self.assertEqual(get.call_count, 2)
        self.assertEqual(result["report"]["status"], "error")
        self.assertIn("NRAS", result["report"]["message"])
        evidence, = result["records"]
        self.assertEqual(evidence["evidence_type"], "prediction")
        self.assertEqual(evidence["cancer_match"], "indirect")
    
    def test_graph_seed(self):
        """Try both spellings and return no seeds for a node without edges."""
        session = Mock(spec=requests.Session)
        session.get.side_effect = [
            response({"nodes": [], "edges": []}),
            response({
                "nodes": [{
                    "id": 121378,
                    "labels": ["Disease"],
                    "properties": {
                        "name": "lung adenocarcinoma",
                        "id": "MONDO:0005061",
                    },
                }],
                "edges": [],
            }),
        ]

        cancer = {"name": "Lung Adenocarcinoma", "aliases": []}
        self.assertEqual(_graph_seeds(session, cancer), [])
        queried_names = [
            call.kwargs["params"]["name"] for call in session.get.call_args_list
        ]
        self.assertEqual(
            queried_names, ["Lung Adenocarcinoma", "lung adenocarcinoma"]
        )


if __name__ == "__main__":
    unittest.main()
