"""Exercise local search with source-shaped exports and safety outputs."""

import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from tools.degrader_search.degraders import (
    classify_coverage,
    find_degraders,
    load_degrader_catalog,
)
from tools.pipeline import merge_candidate_pairs, search_candidate_degraders
from tools.safety.screen import screen_riptac_safety, screen_sl_safety


class DegraderSearchTest(unittest.TestCase):
    """Check pair handoff, source normalization and missing coverage."""

    def setUp(self):
        """Create local exports and an eligible SL pair for each test."""
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.raw = Path(temp.name) / "raw"
        self.raw.mkdir()
        self.crosswalk = Path(temp.name) / "gene_crosswalk_hgnc.jsonl"
        self.crosswalk.write_text(
            '{"approved_gene_symbol":"FIRST","aliases":["OLD"],'
            '"uniprot_accession":"P12345"}\n'
            '{"approved_gene_symbol":"SECOND","aliases":["OLD"],'
            '"uniprot_accession":"Q67890"}\n',
            encoding="utf-8",
        )
        (self.raw / "MolGlueDB_full.csv").write_text(
            "id,Name,SMILES,StdInChIKey,PrimaryTarget,PrimaryTargetDegInfo,"
            "SecondaryTarget,SecondaryTargetDegInfo,RecruitingProtein,"
            "SourceAddress_Website\n"
            "1,Glue,CCO,AAAAAAAAAAAAAA-BBBBBBBBBB-C,FIRST,DC50 = 5 nM,"
            ",,CRBN,doi:example\n"
            "2,Unresolved,CCC,,OLD,DC50 = 1 nM,,,CRBN,doi:example\n",
            encoding="utf-8",
        )
        (self.raw / "MG_main_table.txt").write_text(
            "TPD ID\tTPD NAME\tSMILES\tTarget ID\tLigase\tSource\tSubtype\n"
            "glue\tShared\tCCO\tP12345/Q67890\tCRBN\tdoi:example\tDegrader\n"
            "stab\tStabilizer\tCO\tP12345\tCRBN\tdoi:other\tStabilizer\n"
            "weak\tUnassigned assay\tCCCC\tP12345/Q67890\tCRBN\t\tDegrader\n",
            encoding="utf-8",
        )
        (self.raw / "MG_activity.txt").write_text(
            "TPD ID\tTarget IDs\tActivity Type\tCell Line\tActivity\n"
            "glue\tP12345\tIC50\tA549\t2 nM\n"
            "glue\tQ67890\tDmax\tA549\t80%\n"
            "weak\tP12345/Q67890\tDC50\tA549\t2 nM\n",
            encoding="utf-8",
        )
        (self.raw / "PROTAC_main_table.txt").write_text(
            "TPD ID\tTPD NAME\tSMILES\tTarget ID\tLigase\tSource\n"
            "protac\tIsoform\tCCN\tQ67890-2\tVHL\tdoi:another\n",
            encoding="utf-8",
        )
        for modality in ("LYTAC", "AUTOTAC", "ATTEC", "AUTAC"):
            (self.raw / f"{modality}_main_table.txt").write_text(
                "TPD ID\tTPD NAME\tSMILES\tTarget ID\tSource\t"
                "Lysosome-targeting receptors\n"
                f"{modality}-1\tExample {modality}\t.\tP12345\tdoi:new\t"
                f"{'Q11111' if modality == 'LYTAC' else ''}\n",
                encoding="utf-8",
            )
        (self.raw / "Lysosome-based_TPD_activity.txt").write_text(
            "TPD ID\tTarget IDs\tActivity Type\tCell Line\tActivity\n"
            "LYTAC-1\tP12345\t100nM Degradation\tA549\t70%\n"
            "LYTAC-1\tQ11111\tDC50\tA549\t8 nM\n"
            "AUTOTAC-1\t.\tDmax\tA549\t70%\n",
            encoding="utf-8",
        )
        self.first = {"uniprot_id": "P12345"}
        self.second = {"uniprot_id": "Q67890"}
        self.safety = {"exclusion_reason": None}
        self.sl = {
            "pair_id": "P12345:Q67890", "cancer_id": "LUAD",
            "target_a": self.first, "target_b": self.second,
            "safety": self.safety,
        }

    def test_merges_orientations_without_losing_safety_records(self):
        """Keep directions and evidence and scope pair identity to a cancer."""
        orientations = [
            {
                "cancer_id": "LUAD", "anchor": anchor, "effector": effector,
                "orientation_id": (
                    f"LUAD:{anchor['uniprot_id']}>{effector['uniprot_id']}"
                ),
                "safety": {"exclusion_reason": None, "safety_score": score},
            }
            for anchor, effector, score in (
                (self.first, self.second, 5), (self.second, self.first, 8)
            )
        ]
        merged = merge_candidate_pairs(
            [self.sl, {**self.sl, "cancer_id": "BRCA"}], orientations
        )
        self.assertEqual([row["discovery_pathway"] for row in merged], ["both", "SL"])
        self.assertEqual(merged[0]["riptac_orientations"], orientations)
        self.assertEqual(merged[0]["sl_pairs"], [self.sl])

    def test_rejects_excluded_and_unscreened_records(self):
        """Require a completed safety decision before any lookup."""
        excluded = {**self.sl, "safety": {"exclusion_reason": "target_red_flag"}}
        unscreened = {key: value for key, value in self.sl.items() if key != "safety"}
        for pair in (excluded, unscreened):
            with self.assertRaises(ValueError):
                search_candidate_degraders([pair], [], raw_dir=self.raw)

    def test_uses_existing_screen_outputs(self):
        """Search the reverse orientation when the other anchor is excluded."""
        first_id, second_id = "P12345", "Q67890"
        orientations = [
            {
                "orientation_id": f"LUAD:{anchor_id}>{effector_id}",
                "cancer_id": "LUAD",
                "anchor_id": anchor_id,
                "anchor": {"uniprot_id": anchor_id},
                "effector": {"uniprot_id": effector_id},
            }
            for anchor_id, effector_id in (
                (first_id, second_id), (second_id, first_id)
            )
        ]
        safe = {"red_flags": [], "safety_score": 8, "evidence_status": "sufficient",
                "safety_status": "No concern identified"}
        flagged = {**safe, "red_flags": [{"reason": "Test red flag"}]}
        with patch("tools.safety.screen.assess_target_safety",
                   side_effect=[flagged, safe, flagged, safe]):
            sl = screen_sl_safety([self.sl])
            riptac = screen_riptac_safety(orientations)

        report = search_candidate_degraders(
            sl["eligible_pairs"], riptac["eligible_orientations"], raw_dir=self.raw
        )
        self.assertEqual(len(sl["excluded_pairs"]), 1)
        self.assertEqual(len(riptac["excluded_orientations"]), 1)
        pair, = report["pairs"]
        self.assertEqual(pair["discovery_pathway"], "RIPTAC-like")
        self.assertEqual(pair["riptac_orientations"], riptac["eligible_orientations"])
        self.assertEqual(pair["coverage"], "both")

    def test_normalizes_compounds_roles_and_target_measurements(self):
        """Deduplicate exact structures and preserve the underlying observations."""
        report = search_candidate_degraders([self.sl], [], raw_dir=self.raw)
        pair = report["pairs"][0]
        self.assertEqual(pair["coverage"], "both")
        self.assertEqual(len(pair["dual_degraders"]), 1)
        compound_id = pair["dual_degraders"][0]["compound_id"]
        self.assertTrue(compound_id.startswith("inchikey:"))
        self.assertEqual(report["compounds"][compound_id]["names"], ["Glue", "Shared"])
        self.assertEqual(len(report["targets"]["P12345"]["matches"][compound_id]), 2)
        evidence = report["targets"]["Q67890"]["matches"]["smiles:CCN"][0]
        self.assertEqual(evidence["source_target_id"], "Q67890-2")
        self.assertEqual(evidence["activities"], [])
        self.assertNotIn("smiles:CO", report["compounds"])
        self.assertNotIn("smiles:CCC", report["compounds"])

    def test_distinguishes_absence_from_unavailable_sources(self):
        """Report one and neither only after a complete identity search."""
        unknown_target = {"uniprot_id": "Q99999"}
        catalog = load_degrader_catalog(self.raw)
        match = find_degraders(self.first, catalog)
        no_match = find_degraders(unknown_target, catalog)
        self.assertEqual(classify_coverage(match, no_match), "one")
        self.assertEqual(classify_coverage(no_match, no_match), "neither")

        (self.raw / "PROTAC_main_table.txt").write_text("bad header\n", encoding="utf-8")
        catalog = load_degrader_catalog(self.raw)
        self.assertEqual(catalog["sources"]["PROTAC_main_table.txt"]["status"], "error")
        partial = find_degraders(unknown_target, catalog)
        self.assertEqual(classify_coverage(match, partial), "unknown")

    def test_lysosome_and_autophagy_modalities(self):
        """Search all four exports and link substrate-specific assays."""
        catalog = load_degrader_catalog(self.raw)
        matches = find_degraders(self.first, catalog)["matches"]
        for modality in ("LYTAC", "AUTOTAC", "ATTEC", "AUTAC"):
            compound_id = f"{modality}_main_table.txt:{modality}-1"
            compound = catalog["compounds"][compound_id]
            self.assertEqual(compound["modalities"], [modality])
            self.assertIsNone(compound["SMILES"])
            evidence, = matches[compound_id]
            self.assertIsNone(evidence["E3_ligase"])
            if modality == "LYTAC":
                self.assertEqual(evidence["lysosome_targeting_receptor"], "Q11111")
                activity, = evidence["activities"]
                self.assertTrue(activity["is_degradation"])
                self.assertEqual(activity["value"], "70%")
            else:
                self.assertEqual(evidence["activities"], [])
        receptor = find_degraders({"uniprot_id": "Q11111"}, catalog)
        self.assertEqual(receptor["status"], "no_match")

    def test_curated_dual_degrader_preserves_protein_and_assay_scope(self):
        """Use curated evidence for both targets even without potency values."""
        first = {"target_gene": "FIRST", "target_protein": "First variant",
                 "activity_assay": "Immunoblot", "activity_source": "doi:first"}
        second = {"target_gene": "SECOND", "target_protein": "Second variant",
                  "evidence_scope": "Multiple cargos tested in separate models"}
        path = self.raw.parent / "dual_target_degraders.csv"
        with path.open("w", encoding="utf-8-sig", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow([
                "compound", "modality", "recruited_machinery", "target_1",
                "target_2", "target_1_evidence", "target_2_evidence", "smiles",
                "structure_source", "availability",
            ])
            writer.writerow([
                "Curated compound", "PROTAC + molecular glue", "CRBN",
                "First variant", "Second variant", json.dumps([first]),
                json.dumps([second]), "", "https://example.com/structure",
                "Research catalog listing",
            ])
        report = search_candidate_degraders([self.sl], [], raw_dir=self.raw)
        self.assertEqual(report["sources"][path.name]["indexed_count"], 1)
        results = report["pairs"][0]["dual_degraders"]
        curated, = [hit for hit in results if hit["evidence_basis"] == "curated_reference"]
        self.assertEqual(curated["evidence"]["P12345"][0]["curated_evidence"], first)
        self.assertEqual(curated["evidence"]["Q67890"][0]["curated_evidence"], second)
        compound = report["compounds"][curated["compound_id"]]
        self.assertEqual(compound["modalities"], ["PROTAC", "molecular glue"])
        self.assertIsNone(compound["SMILES"])
        self.assertEqual(compound["curated_references"][0]["availability"],
                         "Research catalog listing")
