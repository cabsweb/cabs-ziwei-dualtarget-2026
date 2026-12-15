"""Exercise the SynLethDB adapter without remote requests."""

import unittest
from unittest.mock import Mock, patch

import requests

from tools.pair_evidence.synlethdb import API, search_synlethdb


CANCER = {
    "cancer_id": "MEL", "name": "melanoma",
    "aliases": [], "descendant_codes": [],
}
MODEL = {
    "depmap_id": "ACH-000219", "name": "A-375", "aliases": ["A375"],
    "oncotree_code": "MEL",
}
DISEASE_ID = "MONDO_0005105"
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
    @patch("tools.pair_evidence.synlethdb.find_seed_genes")
    def test_reads_default_seeds_then_queries_pairs(
        self, seed_lookup, session
    ):
        """Pass Open Targets seed symbols to the public partner GET endpoint.

        Parameters
        ----------
        seed_lookup : unittest.mock.Mock
            Mock default cancer-to-gene lookup.
        session : unittest.mock.Mock
            Mock HTTP session factory.
        """
        get = session.return_value.__enter__.return_value.get
        seed_lookup.return_value = [("BRAF", DISEASE_ID)]
        get.return_value = response([EDGE, {**EDGE, "relation": "NONSL"}])
        result = search_synlethdb(CANCER, [MODEL])
        seed_lookup.assert_called_once_with(CANCER)
        self.assertEqual(result["report"]["record_count"], 1)
        evidence, = result["records"]
        self.assertEqual(evidence["cancer_match"], "direct")
        self.assertEqual(evidence["depmap_id"], MODEL["depmap_id"])
        self.assertEqual(evidence["cell_lines"], [{
            "name": "A 375", "depmap_id": MODEL["depmap_id"],
            "oncotree_code": "MEL",
        }])
        self.assertEqual(evidence["confidence_score"], 0.68)
        self.assertIsNone(evidence["synergy_score"])
        reference, = evidence["references"]
        self.assertEqual(reference["seed_disease_id"], DISEASE_ID)
        get.assert_called_once_with(
            f"{API}/search_sl", params={"gene": "BRAF"}, timeout=(5, 15)
        )

    def test_preserves_all_cell_lines_and_respects_cancer_scope(self):
        """Keep uniquely mapped and unresolved labels for specificity."""
        lung = {
            "name": "A-549", "aliases": [], "depmap_id": "ACH-000681",
            "oncotree_code": "LUAD",
        }
        duplicate_alias = {
            "name": "OTHER", "aliases": ["SHARED"], "depmap_id": "ACH-000999",
            "oncotree_code": "LUAD",
        }
        models = [{**MODEL, "aliases": ["A375", "SHARED"]}, lung,
                  duplicate_alias]
        reported = "A 375; A549; SHARED; UNKNOWN; A549"
        with patch("tools.pair_evidence.synlethdb._get_json") as get:
            get.return_value = [
                {**EDGE, "cell_lines": reported},
                {**EDGE, "cell_lines": "A549"},
                {**EDGE, "cell_lines": ""},
            ]
            result = search_synlethdb(
                CANCER, models, seed_lookup=Mock(return_value=[
                    ("BRAF", DISEASE_ID),
                ]),
            )
        mixed, lung_only, unspecified = result["records"]
        self.assertEqual(mixed["cell_line"], reported)
        self.assertIsNone(mixed["depmap_id"])
        self.assertEqual(mixed["cancer_match"], "direct")
        self.assertEqual(mixed["cell_lines"], [
            {"name": "A 375", "depmap_id": "ACH-000219",
             "oncotree_code": "MEL"},
            {"name": "A549", "depmap_id": "ACH-000681",
             "oncotree_code": "LUAD"},
            {"name": "SHARED", "depmap_id": None, "oncotree_code": None},
            {"name": "UNKNOWN", "depmap_id": None, "oncotree_code": None},
        ])
        self.assertEqual(lung_only["cancer_match"], "indirect")
        self.assertEqual(lung_only["cell_lines"], [mixed["cell_lines"][1]])
        self.assertEqual(unspecified["cell_lines"], [])
        self.assertEqual(
            result["report"]["unmatched_cell_lines"], ["SHARED", "UNKNOWN"]
        )

    @patch("tools.pair_evidence.synlethdb.requests.Session")
    @patch("tools.pair_evidence.synlethdb.find_seed_genes")
    def test_no_seeds_means_no_coverage(self, seed_lookup, session):
        """Distinguish an uncovered seed lookup from an empty partner array.

        Parameters
        ----------
        seed_lookup : unittest.mock.Mock
            Mock default cancer-to-gene lookup.
        session : unittest.mock.Mock
            Mock HTTP session factory.
        """
        get = session.return_value.__enter__.return_value.get
        seed_lookup.return_value = []
        result = search_synlethdb(CANCER, [])
        self.assertEqual(result["report"]["status"], "no_coverage")
        self.assertEqual(result["records"], [])
        get.assert_not_called()
        get.return_value = response([])
        result = search_synlethdb(
            CANCER, [], seed_lookup=Mock(return_value=[("BRAF", DISEASE_ID)])
        )
        self.assertEqual(result["report"]["status"], "empty")
        seed_lookup.assert_called_once_with(CANCER)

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
    
    def test_seed_failure_is_reported_before_partner_requests(self):
        """Keep a seed API failure distinct from a successful empty lookup."""
        lookup = Mock(side_effect=requests.Timeout("seed lookup timed out"))
        with patch(
            "tools.pair_evidence.synlethdb.requests.Session"
        ) as session:
            result = search_synlethdb(CANCER, [], seed_lookup=lookup)
        session.return_value.__enter__.return_value.get.assert_not_called()
        self.assertEqual(result["report"]["status"], "error")
        self.assertIn("seed lookup timed out", result["report"]["message"])


if __name__ == "__main__":
    unittest.main()
