"""Live unittest smoke test for the MEL pair-evidence pipeline.

Run from the repository root with the project interpreter and
`-m unittest discover -s tests -p smoke_mel_pipeline.py -v`.
The default `test*.py` discovery pattern leaves this live test out.
"""

from pathlib import Path
import unittest

import requests

from tools.cancer_resolution.cancer import resolve_cancer
from tools.cancer_resolution.depmap import find_cell_models
from tools.pair_evidence.crispr import search_combinatorial_crispr
from tools.pair_evidence.seed import DEFAULT_LIMIT, find_seed_genes
from tools.pair_evidence.synlethdb import search_synlethdb
from tools.pair_evidence.synergy import merge_synergy, resolve_evidence_targets


REPO_ROOT = Path(__file__).resolve().parents[2]
ONCOTREE_VERSION = "oncotree_2026_11_20"
MEL_DISEASE_ID = "MONDO_0005105"


class MelPipelineSmokeTest(unittest.TestCase):
    """Exercise cancer resolution and both pair-evidence sources live."""

    @classmethod
    def setUpClass(cls):
        """Resolve MEL against the pinned OncoTree catalog for both tests."""
        response = requests.get(
            "https://oncotree.mskcc.org/api/tumorTypes",
            params={"version": ONCOTREE_VERSION},
            timeout=(5, 20),
        )
        response.raise_for_status()
        cls.resolution = resolve_cancer("MEL", {
            "version": ONCOTREE_VERSION,
            "tumor_types": response.json(),
        })

    def test_find_seed_genes_for_mel(self):
        """Verify the five expected MEL seeds from pinned Open Targets."""
        self.assertEqual(
            self.resolution["status"], "resolved", self.resolution
        )
        seeds = find_seed_genes(self.resolution["cancer"])
        self.assertCountEqual(seeds, [
            (symbol, MEL_DISEASE_ID)
            for symbol in ("BRAF", "CDKN2A", "MAP2K1", "PTEN", "MAP2K2")
        ])

    def test_mel_resolves_and_merges_evidence_from_both_sources(self):
        """Verify MEL model selection, evidence retrieval, and pair merging."""
        self.assertEqual(
            self.resolution["status"], "resolved", self.resolution
        )
        cancer = self.resolution["cancer"]
        self.assertEqual(cancer["cancer_id"], "MEL")

        models, model_report = find_cell_models(
            cancer, REPO_ROOT / "data/raw/Model.csv"
        )
        self.assertEqual(model_report["status"], "ok", model_report)
        self.assertTrue(models, "No DepMap models returned for MEL.")

        # Check a known workbook observation in the local CRISPR branch.
        crispr = search_combinatorial_crispr(
            cancer, models, REPO_ROOT / "data/raw/CRISPR_scan.xlsx"
        )
        self.assertEqual(crispr["report"]["status"], "ok", crispr["report"])
        known = next((
            row for row in crispr["records"]
            if {row["gene_a"], row["gene_b"]} == {"SEC23A", "SEC23B"}
            and row["depmap_id"] == "ACH-000219"
        ), None)
        self.assertIsNotNone(known, "Missing SEC23A–SEC23B in A-375.")

        # Exercise the adapter's default Open Targets seed lookup.
        synleth = search_synlethdb(cancer, models)
        self.assertEqual(synleth["report"]["status"], "ok", synleth["report"])
        seed_refs = {
            (ref["seed_gene"], ref["seed_disease_id"])
            for row in synleth["records"]
            for ref in row["references"]
        }
        self.assertTrue(seed_refs, "SynLethDB evidence lacks seed provenance.")
        self.assertLessEqual(len(seed_refs), DEFAULT_LIMIT)
        for symbol, disease_id in seed_refs:
            with self.subTest(seed_symbol=symbol, disease_id=disease_id):
                self.assertTrue(symbol)
                self.assertEqual(disease_id, MEL_DISEASE_ID)

        # Bound live UniProt traffic to the known CRISPR row and up to five
        # SynLethDB observations, prioritizing direct evidence.
        syn_sample = sorted(
            (row for row in synleth["records"]
             if row["evidence_type"] != "prediction"),
            key=lambda row: (
                row["cancer_match"] != "direct", row["gene_a"], row["gene_b"]
            ),
        )[:5]
        self.assertTrue(syn_sample, "No non-prediction SynLethDB evidence.")
        sample = [known, *syn_sample]
        targets = resolve_evidence_targets(sample)
        pairs, unresolved = merge_synergy("MEL", sample, targets)
        sources = {
            ref["source_database"]
            for pair in pairs for row in pair["evidence"]
            for ref in row["references"]
        }
        lookup_errors = {
            symbol: (
                target.get("error") or target.get("note")
                or target.get("alternatives")
            )
            for symbol, target in targets.items() if not target.get("found")
        }
        missing = {"Harle et al. combinatorial CRISPR", "SynLethDB"} - sources
        self.assertFalse(
            missing,
            f"No resolved pairs from {sorted(missing)}. "
            f"Unresolved identifier lookups: {lookup_errors}",
        )
        print(
            f"Resolved MEL with {len(models)} models, "
            f"{len(crispr['records'])} CRISPR records, and "
            f"{len(synleth['records'])} SynLethDB records. "
            f"Merge sample: {len(pairs)} resolved, "
            f"{len(unresolved)} unresolved."
        )


if __name__ == "__main__":
    unittest.main()
