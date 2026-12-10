"""Unit tests for pair-search cancer input resolution."""

import unittest

from tools.pair_search.cancer import (resolve_cancer, _index_catalog,
                                      _cancer_record)


CATALOG = {
    "version": "test-release",
    "tumor_types": [
        {"code": "LUNG", "name": "Lung Cancer", "parent": "TISSUE"},
        {
            "code": "NSCLC",
            "name": "Non-Small Cell Lung Cancer",
            "parent": "LUNG",
            "aliases": ["shared alias"],
        },
        {
            "code": "LUAD",
            "name": "Lung Adenocarcinoma",
            "parent": "NSCLC",
            "aliases": ["shared alias", "lung adeno"],
        },
        {"code": "MEL", "name": "Melanoma", "parent": "TISSUE"},
    ],
}


class ResolveCancerTests(unittest.TestCase):
    """Exercise the public cancer resolution contract."""

    def test_resolves_code_name_and_alias(self):
        """Resolve equivalent inputs to the same versioned cancer record."""
        for query in (" luad ", "lung AdEnoCarCinoMa", "Lung-Adeno"):
            with self.subTest(query=query):
                self.assertEqual(
                    resolve_cancer(query, CATALOG),
                    {
                        "status": "resolved",
                        "cancer": {
                            "cancer_id": "LUAD",
                            "name": "Lung Adenocarcinoma",
                            "aliases": ["shared alias", "lung adeno"],
                            "ontology_version": "test-release",
                            "descendant_codes": [],
                        },
                        "alternatives": [],
                        "message": None,
                    },
                )

    def test_limits_descendants_to_the_selected_branch(self):
        """Follow multiple levels while excluding sibling branches."""
        for query, expected in (
            ("LUNG", ["LUAD", "NSCLC"]),
            ("non small cell lung cancer", ["LUAD"]),
        ):
            with self.subTest(query=query):
                result = resolve_cancer(query, CATALOG)
                self.assertEqual(result["status"], "resolved")
                descendants = result["cancer"]["descendant_codes"]
                self.assertEqual(descendants, expected)

    def test_returns_alternatives_for_ambiguous_alias(self):
        """Return both matches without selecting either cancer."""
        result = resolve_cancer("shared alias", CATALOG)
        self.assertEqual(result["status"], "ambiguous")
        self.assertIsNone(result["cancer"])
        self.assertEqual(
            [record["cancer_id"] for record in result["alternatives"]],
            ["LUAD", "NSCLC"],
        )

    def test_distinguishes_invalid_and_unknown_queries(self):
        """Distinguish blank input from a term absent from the catalog."""
        for query, status in ((" - ", "invalid"), ("unlisted", "not_found")):
            with self.subTest(query=query):
                result = resolve_cancer(query, CATALOG)
                self.assertEqual(result["status"], status)
                self.assertIsNone(result["cancer"])
                self.assertEqual(result["alternatives"], [])
                self.assertTrue(result["message"])

    def test_rejects_invalid_catalogs(self):
        """Report missing metadata and duplicate normalized codes."""
        duplicate = {
            **CATALOG,
            "tumor_types": [
                *CATALOG["tumor_types"],
                {"code": "luad", "name": "Duplicate"},
            ],
        }
        for catalog in ({}, duplicate):
            with self.subTest(catalog=catalog):
                result = resolve_cancer("LUAD", catalog)
                self.assertEqual(result["status"], "error")
                self.assertIsNone(result["cancer"])
                self.assertTrue(result["message"])
    
    def test_index_cat(self):
        '''user: test cancer catalog indexing'''
        rows, child = _index_catalog(CATALOG["tumor_types"])
        self.assertEqual(rows, {"LUNG": {"name": "Lung Cancer", "aliases": []},
                                "NSCLC": {"name": "Non-Small Cell Lung Cancer",
                                          "aliases": ['shared alias']},
                                "LUAD": {"name": "Lung Adenocarcinoma", 
                                         "aliases": ["shared alias",
                                                     "lung adeno"]},
                                "MEL": {"name": "Melanoma", "aliases": []}})
        self.assertEqual(child, {"TISSUE": ["LUNG", "MEL"], "LUNG": ["NSCLC"],
                                 "NSCLC": ["LUAD"]})

    def test_cancer_record(self):
        '''user: test cancer record normalizing'''
        r, c = _index_catalog(CATALOG["tumor_types"])
        result = _cancer_record("LUNG", r, c, CATALOG["version"])
        self.assertEqual(result, {"cancer_id": "LUNG", "name": "Lung Cancer",
                                  "aliases": [], 
                                  "ontology_version": "test-release",
                                  "descendant_codes": ["LUAD", "NSCLC"]})


if __name__ == "__main__":
    unittest.main()