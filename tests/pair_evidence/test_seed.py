"""Test Open Targets seed selection without network access."""

import unittest
from unittest.mock import Mock, patch

import requests

from tools.pair_evidence.seed import API, find_seed_genes


CANCER = {"cancer_id": "MEL", "name": "Melanoma", "aliases": []}
DISEASE_ID = "MONDO_0005105"


class FindSeedGenesTests(unittest.TestCase):
    """Exercise disease matching, ranking limits, and API failures."""

    def test_bounded_ranked_lookup(self):
        """Select the exact disease and deduplicate the first ranked page."""
        disease = {"id": DISEASE_ID, "name": "melanoma"}
        hits = [
            {"id": "MONDO_OTHER", "name": "cutaneous melanoma"},
            {"id": "HP_0002861", "name": "melanoma"},
            disease,
        ]
        targets = [
            {"score": score, "target": {"approvedSymbol": name}}
            for name, score in (
                ("BRAF", 0.8), ("braf", 0.7), ("NRAS", 0.6), ("PTEN", 0.5),
            )
        ]
        mocked_search = Mock(json=Mock(return_value={
            "data": {"search": {"hits": hits}},
        }))
        mocked_targets = Mock(json=Mock(return_value={
            "data": {"disease": {
                "id": DISEASE_ID, "associatedTargets": {"rows": targets},
            }},
        }))
        with patch(
            "tools.pair_evidence.seed.requests.post",
            side_effect=[mocked_search, mocked_targets],
        ) as post:
            result = find_seed_genes(CANCER, limit=3)

        self.assertEqual(result, [("BRAF", DISEASE_ID), ("NRAS", DISEASE_ID)])
        self.assertEqual(post.call_args.args[0], API)
        request = post.call_args.kwargs["json"]
        self.assertEqual(request["variables"], {
            "diseaseId": DISEASE_ID, "limit": 3,
        })
        self.assertIn("indirectWeight: 0", request["query"])
        self.assertIn("direction: DESCENDING", request["query"])

    def test_uses_alias_when_canonical_name_has_no_exact_hit(self):
        """An exact alias can resolve a cancer after the name search fails."""
        cancer = {**CANCER, "name": "Other name", "aliases": ["melanoma"]}
        with patch("tools.pair_evidence.seed._query", side_effect=[
            {"search": {"hits": []}},
            {"search": {"hits": [{"id": DISEASE_ID, "name": "melanoma"}]}},
            {"disease": {
                "id": DISEASE_ID,
                "associatedTargets": {
                    "rows": [
                        {"score": 0.8, "target": {"approvedSymbol": "BRAF"}},
                        {"score": 0.0, "target": {"approvedSymbol": "NRAS"}},
                    ],
                },
            }},
        ]) as query:
            self.assertEqual(find_seed_genes(cancer), [("BRAF", DISEASE_ID)])
        self.assertEqual(query.call_args.args[1]["limit"], 5)

    def test_no_unique_exact_disease(self):
        """Skip target lookup for missing and ambiguous disease matches."""
        for hits in ([], [
            {"id": DISEASE_ID, "name": "melanoma"},
            {"id": "MONDO_OTHER", "name": "Melanoma"},
        ]):
            with self.subTest(hits=hits):
                with patch("tools.pair_evidence.seed._query") as query:
                    query.return_value = {"search": {"hits": hits}}
                    self.assertEqual(find_seed_genes(CANCER), [])
                query.assert_called_once()

    def test_propagates_graphql_and_transport_errors(self):
        """Surface service failures for the adapter's source report."""
        response = Mock(json=Mock(return_value={
            "errors": [{"message": "unavailable"}],
        }))
        with patch("tools.pair_evidence.seed.requests.post") as post:
            post.return_value = response
            with self.assertRaisesRegex(ValueError, "unavailable"):
                find_seed_genes(CANCER)
            post.side_effect = requests.Timeout("Open Targets timed out")
            with self.assertRaises(requests.Timeout):
                find_seed_genes(CANCER)

    def test_rejects_invalid_limit_before_accessing_api(self):
        """Require a positive integer cap for the ranked page."""
        with patch("tools.pair_evidence.seed.requests.post") as post:
            for limit in (0, -1, True, 1.5):
                with self.subTest(limit=limit):
                    with self.assertRaisesRegex(
                        ValueError, "positive integer"
                    ):
                        find_seed_genes(CANCER, limit=limit)
        post.assert_not_called()
