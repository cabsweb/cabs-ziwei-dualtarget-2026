"""Test protein resolution handoff and conservative evidence merging."""

from copy import deepcopy
from functools import partial
import json
import unittest
from unittest.mock import Mock, mock_open, patch

from tools.SL_pair.synergy import merge_synergy, resolve_evidence_targets
from tools.identifiers import resolve_crosswalk_targets


TARGETS = {
    "BRAF": {"found": True, "uniprot_id": "P15056"},
    "BRAF_ALIAS": {"found": True, "uniprot_id": "P15056"},
    "EGFR": {"found": True, "uniprot_id": "P00533"},
}
REFERENCE = {
    "source_database": "CRISPR workbook", "source_version": "2025",
    "source_record_id": "Table S4:6", "pmid_doi": "10.0000/example",
}
EVIDENCE = {
    "gene_a": "BRAF", "gene_b": "EGFR",
    "cell_line": "A-375", "depmap_id": "ACH-000219",
    "evidence_type": "direct double perturbation", "cancer_match": "direct",
    "synergy_score": -1.2, "fdr": 0.001, "references": [REFERENCE],
}


class ResolveEvidenceTargetsTests(unittest.TestCase):
    """Check that the resolver receives distinct source identifiers."""

    def test_reuses_results_across_source_spellings(self):
        """Resolve equivalent spellings once and retain failed diagnostics."""
        evidence = [
            EVIDENCE,
            {**EVIDENCE, "gene_a": " braf ", "gene_b": "MISSING"},
            {**EVIDENCE, "gene_b": ""},
        ]
        missing = {"found": False, "ambiguous": True, "alternatives": ["X"]}
        with patch(
            "tools.SL_pair.synergy.resolve_targets",
            return_value=[TARGETS["BRAF"], TARGETS["EGFR"], missing],
        ) as resolve:
            result = resolve_evidence_targets(evidence)

        resolve.assert_called_once()
        self.assertEqual(list(resolve.call_args.args[0]), [
            "BRAF", "EGFR", "MISSING",
        ])
        self.assertEqual(result["BRAF"], result[" braf "])
        self.assertEqual(result["MISSING"], missing)
        self.assertFalse(result[""]["found"])

    def test_empty_input_avoids_resolver_calls(self):
        """Return an empty mapping for an empty evidence list."""
        with patch("tools.SL_pair.synergy.resolve_targets") as resolve:
            self.assertEqual(resolve_evidence_targets([]), {})
        resolve.assert_not_called()

    def test_local_crosswalk_preserves_symbol_priority_and_ambiguity(self):
        """Resolve approved symbols and unique aliases without online lookups."""
        rows = [
            {"ensembl_id": "ENSG1", "approved_gene_symbol": "BRAF",
             "uniprot_accession": "P15056", "aliases": ["BRAF1", "SHARED"]},
            {"ensembl_id": "ENSG2", "approved_gene_symbol": "EGFR",
             "uniprot_accession": "P00533", "aliases": ["BRAF", "SHARED"]},
        ]
        crosswalk = Mock()
        crosswalk.open = mock_open(read_data="\n".join(map(json.dumps, rows)))
        lookup = partial(resolve_crosswalk_targets, crosswalk=crosswalk)
        records = [
            {"gene_a": "BRAF", "gene_b": "BRAF1"},
            {"gene_a": "SHARED", "gene_b": "MISSING"},
        ]
        with patch("tools.SL_pair.synergy.resolve_targets") as internet:
            result = resolve_evidence_targets(records, target_lookup=lookup)
        internet.assert_not_called()
        self.assertEqual(result["BRAF"]["uniprot_id"], "P15056")
        self.assertEqual(result["BRAF1"]["gene_symbol"], "BRAF")
        self.assertEqual(result["SHARED"]["alternatives"], ["ENSG1", "ENSG2"])
        self.assertFalse(result["MISSING"]["found"])

    def test_uniprot_accession_filter_only_for_accessions(self):
        """Pass UniProt a valid filter for each source identifier."""
        evidence = [{"gene_a": "BRAF", "gene_b": "p00533"}]
        with patch("tools.idmap.requests.get") as get:
            response = get.return_value
            response.json.return_value = {"results": [{
                "primaryAccession": "P15056",
                "genes": [{"geneName": {"value": "BRAF"}}],
            }]}
            response.headers = {}
            response.links = {}
            targets = resolve_evidence_targets(evidence)

        query_a, query_b = [
            call.kwargs["params"]["query"] for call in get.call_args_list
        ]
        self.assertEqual(
            query_a, "gene_exact:BRAF AND organism_id:9606 AND reviewed:true"
        )
        self.assertIn("accession:P00533", query_b)
        self.assertTrue(targets["BRAF"]["found"])


class MergeSynergyTests(unittest.TestCase):
    """Check canonical pair formation and evidence preservation."""

    def test_reversed_alias_pairs_merge_with_unique_provenance(self):
        """Merge a reversed observation while keeping separate seed refs."""
        seeded_reference = {**REFERENCE, "seed_gene": "EGFR"}
        reversed_record = {
            **EVIDENCE, "gene_a": "EGFR", "gene_b": "BRAF_ALIAS",
            "references": [seeded_reference, seeded_reference],
        }
        records = [EVIDENCE, reversed_record]
        original = deepcopy(records)
        pairs, unresolved = merge_synergy("MEL", records, TARGETS)

        self.assertEqual(unresolved, [])
        pair, = pairs
        self.assertEqual(pair["pair_id"], "P00533:P15056")
        self.assertEqual(pair["cancer_id"], "MEL")
        self.assertEqual(pair["target_a"], TARGETS["EGFR"])
        self.assertEqual(pair["target_b"], TARGETS["BRAF"])
        observation, = pair["evidence"]
        self.assertEqual(
            observation["references"], [REFERENCE, seeded_reference]
        )
        self.assertEqual(records, original)

    def test_explicit_experiment_id_links_across_sources(self):
        """Use a shared experiment ID to join two matching observations."""
        linked = {**EVIDENCE, "experiment_id": "study:screen-1"}
        database_reference = {
            **REFERENCE, "source_database": "SynLethDB",
            "source_version": "3.0", "source_record_id": "99",
        }
        indexed = {**linked, "references": [database_reference]}

        pairs, _ = merge_synergy("MEL", [linked, indexed], TARGETS)
        observation, = pairs[0]["evidence"]
        self.assertEqual(
            observation["references"], [REFERENCE, database_reference]
        )

    def test_distinct_context_and_measurements_remain_separate(self):
        """Keep same-paper experiments, different models, and conflicts."""
        distinct = {
            **EVIDENCE, "references": [
                {**REFERENCE, "source_record_id": "Table S4:7"},
            ],
        }
        different_model = {
            **EVIDENCE, "cell_line": "CHL-1", "depmap_id": "ACH-001024",
        }
        conflicting = {**EVIDENCE, "synergy_score": -0.7}
        records = [EVIDENCE, distinct, different_model, conflicting]
        pairs, _ = merge_synergy("MEL", records, TARGETS)
        self.assertEqual(pairs[0]["evidence"], records)

    def test_merge_retains_cell_line_details_from_later_record(self):
        """Keep structured model context when an observation is merged."""
        lines = [{
            "name": "A-375", "depmap_id": "ACH-000219", "oncotree_code": "MEL",
        }]
        detailed = {**EVIDENCE, "cell_lines": lines}
        pairs, _ = merge_synergy(
            "MEL", [EVIDENCE, detailed, detailed], TARGETS
        )
        observation, = pairs[0]["evidence"]
        self.assertEqual(observation["cell_lines"], lines)
        self.assertNotIn("cell_lines", EVIDENCE)

    def test_shared_references_link_existing_observations(self):
        """Combine earlier records when a third record links their IDs."""
        second_reference = {**REFERENCE, "source_record_id": "Table S4:7"}
        second = {**EVIDENCE, "references": [second_reference]}
        linked = {**EVIDENCE, "references": [REFERENCE, second_reference]}

        pairs, _ = merge_synergy("MEL", [EVIDENCE, second, linked], TARGETS)
        observation, = pairs[0]["evidence"]
        self.assertEqual(
            observation["references"], [REFERENCE, second_reference]
        )

    def test_keeps_unresolved_and_same_protein_pairs(self):
        """Retain lookup diagnostics for pairs that cannot enter screening."""
        ambiguous = {"found": False, "ambiguous": True, "alternatives": ["X"]}
        targets = {**TARGETS, "AMBIGUOUS": ambiguous}
        records = [
            {**EVIDENCE, "gene_b": "AMBIGUOUS"},
            {**EVIDENCE, "gene_b": "MISSING"},
            {**EVIDENCE, "gene_b": "BRAF_ALIAS"},
        ]
        pairs, unresolved = merge_synergy("MEL", records, targets)
        self.assertEqual(pairs, [])
        ambiguous_pair, same_protein, missing = unresolved
        self.assertEqual(ambiguous_pair["reason"], "unresolved_target")
        self.assertEqual(
            ambiguous_pair["target_resolutions"]["AMBIGUOUS"], ambiguous
        )
        self.assertEqual(ambiguous_pair["evidence"], [records[0]])
        self.assertEqual(same_protein["reason"], "same_protein")
        self.assertEqual(missing["reason"], "unresolved_target")
        self.assertFalse(missing["target_resolutions"]["MISSING"]["found"])

    def test_empty_input_has_no_pairs(self):
        """Return two empty lists when no evidence is supplied."""
        self.assertEqual(merge_synergy("MEL", [], {}), ([], []))
