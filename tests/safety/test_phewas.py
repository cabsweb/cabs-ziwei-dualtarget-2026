"""Verify supplemental association normalization and safety integration."""

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, patch
from zipfile import ZipFile

from tools.safety import judge, phewas, run_for_targetcheckup
from tools.safety.screen import screen_sl_safety


TARGET = {"symbol": "EXAMPLE", "ensembl": "ENSG00000141510"}
AZ_ROW = {
    "Gene": "EXAMPLE", "Phenotype": "I50#Heart failure",
    "CollapsingModel": "ptv", "Type": "Binary", "pValue": "4e-8",
    "BinOddsRatio": "2", "BinOddsRatioLCI": "1.6", "BinOddsRatioUCI": "2.4",
    "nSamples": "2000", "BinNcases": "300", "BinNcontrols": "1700",
    "BinQVcases": "8", "BinQVcontrols": "12",
}


class PhewasTests(unittest.TestCase):
    """Exercise source-specific rules without making network requests."""

    def test_az_boundaries_and_variant_models(self):
        for p, odds, mask, expected in [
            ("4.99e-8", "2", "ptv", 1.0),
            ("5e-8", "1.2", "ptvraredmg", 0.125),
            ("5e-8", "1.01", "raredmg", 0.03125),
            ("1e-5", "2", "ptv", 0.0),
        ]:
            with self.subTest(p=p, odds=odds, model=mask):
                row = phewas.normalize_association(
                    "az_phewas", {
                        **AZ_ROW, "pValue": p, "BinOddsRatio": odds,
                        "CollapsingModel": mask,
                    }, TARGET, {}, {},
                )
                self.assertEqual(row["scoring"]["score"], expected)
                self.assertEqual(row["phenotype_id"], "MONDO_0005252")
                self.assertEqual(row["confidence_interval"], [1.6, 2.4])
                self.assertEqual(row["cohort"]["n_samples"], 2000)

    def test_az_secondary_qc_protective_and_excluded_rows(self):
        for overrides, reason in [
            ({"BinQVcases": "0", "BinQVcontrols": "1"}, "source_qc_not_passed"),
            ({"BinOddsRatio": "1"}, "not_adverse"),
            ({"CollapsingModel": "syn"}, "variant_model_not_supported"),
            ({"Phenotype": "001#Hair colour"}, "phenotype_not_mapped"),
        ]:
            with self.subTest(reason=reason):
                row = phewas.normalize_association(
                    "az_phewas", {**AZ_ROW, **overrides}, TARGET, {}, {}
                )
                self.assertIsNone(row["scoring"])
                self.assertEqual(row["unscored_reason"], reason)

    def test_quantitative_requires_units_and_adverse_direction(self):
        raw = {
            **AZ_ROW, "Phenotype": "100#Bone density",
            "Type": "Quantitative", "YesQV": "50", "beta": "-0.5",
            "LCI": "-0.7", "UCI": "-0.3",
        }
        raw.pop("BinOddsRatio")
        raw.pop("BinOddsRatioLCI")
        raw.pop("BinOddsRatioUCI")
        config = {"phenotypes": {"az_phewas": {"100#Bone density": {
            "id": "EFO:0003923", "organ": "skeletal", "severity": "clinical",
            "effect_scale": "standardized_beta", "adverse_direction": "decrease",
        }}}}
        row = phewas.normalize_association("az_phewas", raw, TARGET, {}, config)
        self.assertEqual(row["scoring"]["score"], 0.5)
        self.assertEqual(row["phenotype_id"], "EFO_0003923")
        protective = phewas.normalize_association(
            "az_phewas", {**raw, "beta": "0.5"}, TARGET, {}, config
        )
        self.assertEqual(protective["unscored_reason"], "not_adverse")
        unrelated = phewas.normalize_association(
            "az_phewas", {**raw, "Phenotype": "100#Other measurement"},
            TARGET, {}, config,
        )
        self.assertIsNone(unrelated["phenotype_id"])
        self.assertEqual(row["source_field_id"], unrelated["source_field_id"])

    def test_configured_levels_change_component_scores(self):
        config = {
            "levels": {"statistics": [(1e-9, 1.0), (1e-5, 0.5), (None, 0)]},
            "severity_weights": {"lethal": 0.8},
        }
        row = phewas.normalize_association(
            "az_phewas", AZ_ROW, TARGET, {}, config
        )
        self.assertEqual(row["scoring"]["score"], 0.4)
        phewas.validate_config(config)
        with self.assertRaises(ValueError):
            phewas.validate_config({"severity_weights": {"lethal": 1.5}})

    def test_genebass_uses_burden_statistic_and_phenotype_qc(self):
        raw = {
            "gene_id": TARGET["ensembl"], "trait_type": "icd10",
            "phenocode": "I50", "annotation": "pLoF", "total_variants": 8,
            "Pvalue_Burden": 1e-4, "Pvalue": 1e-20, "BETA_Burden": 1.0,
            "SE_Burden": 0.2,
        }
        config = {"phenotypes": {"genebass": {"icd10-I50---": {
            "id": "MONDO:0005252", "severity": "lethal", "organ": "heart",
            "effect_scale": "log_odds",
        }}}}
        row = phewas.normalize_association(
            "genebass", raw, TARGET, {"keep_pheno_burden": True}, config
        )
        self.assertEqual(row["scoring"]["statistics"], 0)
        self.assertGreater(row["odds_ratio"], 2.0)
        self.assertEqual(row["p_value"], 1e-4)
        self.assertLess(row["confidence_interval"][0], row["odds_ratio"])

    def test_all_by_all_direction_without_size_stays_unscored(self):
        row = phewas.normalize_association("all_by_all", {
            "analysis_id": "CV_424", "annotation": "pLoF", "mac": 25,
            "pvalue_burden": 0, "neg_log10_p_burden": 12,
            "burden_direction": "positive", "ancestry_group": "meta",
        }, TARGET, {
            "description": "Heart failure", "keep_pheno_burden": True,
            "n_cases": 800,
        }, {})
        self.assertEqual(row["p_value"], 1e-12)
        self.assertEqual(row["qc_status"], "pass")
        self.assertEqual(row["cohort"]["population"], "All of Us")
        self.assertEqual(row["unscored_reason"], "comparable_effect_size_missing")

    def test_az_indexes_few_rows_and_reads_by_gene(self):
        if phewas.lzma is None and not shutil.which("xz"):
            self.skipTest("An XZ decoder is required for the AZ fixture.")
        with tempfile.TemporaryDirectory(dir="tmp") as clean:
            directory = Path(clean)
            archive = directory / "release.zip"
            index = directory / "index.sqlite"
            with ZipFile(archive, "w") as zipped:
                for kind in ("binary", "quantitative"):
                    payload = (
                        "Gene,Phenotype,CollapsingModel,Type,pValue\n"
                        "EXAMPLE,I50#Heart failure,ptv,Binary,4e-8\n"
                        "EXAMPLE,I50#Heart failure,syn,Binary,1e-10\n"
                        "OTHER,I50#Heart failure,ptv,Binary,0.1\n"
                    ).encode()
                    compressed = phewas.lzma.compress(payload) if (
                        phewas.lzma is not None
                    ) else subprocess.run(
                        ["xz", "-zc"], input=payload, capture_output=True,
                        check=True,
                    ).stdout
                    zipped.writestr(
                        f"azphewas-com-470k-phewas-{kind}.csv.xz", compressed
                    )
            self.assertEqual(phewas.build_az_index(archive, index), 2)
            rows, _, _ = phewas.gene_rows(
                "az_phewas", TARGET, {"az_index": index}
            )
            self.assertEqual(len(rows), 2)
            self.assertTrue(all(row["CollapsingModel"] == "ptv" for row in rows))

    def test_penalty_counts_distinct_organs_and_uses_configured_tiers(self):
        """Verify deduplication, tier boundaries and disease exclusion.

        Examples
        --------
        Two qualifying organs produce `{"penalty": 5.0}` by default.
        """
        baseline = {
            "phenotype_id": "MONDO_0005252", "organ": "cardiovascular",
            "scoring": {"score": 0.5},
        }
        result = judge.item_phewas([], [], None, additional=[
            baseline, {**baseline, "scoring": {"score": 0.25}},
        ])
        self.assertEqual(result["penalty"], 2.5)
        self.assertEqual(result["affected_organs"], ["cardiovascular"])
        excluded = judge.item_phewas(
            [], [], {"id": baseline["phenotype_id"]}, additional=[baseline],
        )
        self.assertEqual(excluded["status"], "empty")
        self.assertEqual(excluded["penalty"], 0)
        liver = {**baseline, "phenotype_id": "MONDO_0100192",
                 "organ": "hepatic"}
        self.assertEqual(judge.item_phewas(
            [], [], None, additional=[baseline, liver],
        )["penalty"], 5)
        self.assertEqual(judge.item_phewas(
            [], [], None, additional=[baseline, liver],
            organ_penalties=[[1, 1], [3, 4]],
        )["penalty"], 1)

    def test_phenotype_evidence_requires_precise_odds_ratio(self):
        """Classify the bound, missing data, and overlapping adverse evidence.

        Examples
        --------
        `{"MONDO_0005252": "reassuring"}` for a QC-passing narrow interval.
        """
        for upper, expected in [
            ("1.49", "reassuring"), ("1.5", "insufficient"),
            ("", "insufficient"),
        ]:
            raw = {**AZ_ROW, "pValue": "0.8", "BinOddsRatio": "1.0",
                   "BinOddsRatioLCI": "0.8", "BinOddsRatioUCI": upper}
            row = phewas.normalize_association(
                "az_phewas", raw, TARGET, {}, {},
            )
            result = judge.item_phewas([], [], None, additional=[row])
            self.assertEqual(result["phenotype_evidence"], {
                "MONDO_0005252": expected,
            })
            self.assertEqual(result["penalty"], 0)

        raw["BinOddsRatioUCI"] = "1.3"
        narrow = phewas.normalize_association("az_phewas", raw, TARGET, {}, {})
        low_count = phewas.normalize_association(
            "az_phewas", {**raw, "BinQVcases": "0", "BinQVcontrols": "1"},
            TARGET, {}, {},
        )
        self.assertFalse(judge.reassuring_phewas(low_count))
        adverse = phewas.normalize_association(
            "az_phewas", AZ_ROW, TARGET, {}, {},
        )
        result = judge.item_phewas([], [], None, additional=[narrow, adverse])
        self.assertEqual(result["phenotype_evidence"], {
            "MONDO_0005252": "harmful",
        })
        self.assertEqual(result["penalty"], 2.5)

    def test_baseline_uses_only_available_components_and_final_floors(self):
        """Keep partial scores, clip large deductions and handle no baseline.

        Examples
        --------
        One 1-point baseline and a 5-point penalty yield `{"safety_score": 0}`.
        """
        items = {
            "lof": {"status": "ok", "points": 1},
            "expression": {"status": "error", "points": None},
            "phewas": {"status": "error", "penalty": 5.0},
        }
        self.assertEqual(judge.target_score_details(items), {
            "baseline_score": 3.33, "baseline_component_count": 1,
            "phewas_penalty": 5.0, "safety_score": 0.0,
        })
        phewas_only = {"phewas": items["phewas"]}
        self.assertIsNone(judge.target_safety_score(phewas_only))

    @patch("tools.safety.phewas.get_json")
    def test_genebass_secondary_error_preserves_primary_rows(self, get_json):
        p_lof = {
            "gene_id": TARGET["ensembl"], "trait_type": "icd10",
            "phenocode": "I50", "annotation": "pLoF",
            "Pvalue_Burden": 1e-8, "BETA_Burden": 1.0,
        }
        get_json.side_effect = [
            {"phewas": [p_lof]}, OSError("Secondary model unavailable"),
            [{"analysis_id": "icd10-I50---", "description": "Heart failure"}],
        ]
        rows, reports = phewas.collect_associations(
            TARGET, {"sources": ["genebass"]}
        )
        self.assertEqual(reports["genebass"]["status"], "partial")
        row, = rows
        self.assertEqual(row["variant_class"], "plof")
        self.assertEqual(row["unscored_reason"], "source_qc_not_passed")

    @patch("tools.safety.phewas.gene_rows")
    def test_real_screen_uses_normalized_phewas_and_keeps_ten_point_scale(
        self, retrieve
    ):
        retrieve.side_effect = [
            ([AZ_ROW], phewas.AZ_PORTAL, []), ([], phewas.AZ_PORTAL, []),
        ]
        target_a = {
            "gene_symbol": TARGET["symbol"], "ensembl_id": TARGET["ensembl"],
            "uniprot_id": "P12345",
        }
        target_b = {**target_a, "gene_symbol": "OTHER", "uniprot_id": "P22222"}
        burden = Mock(side_effect=[OSError("Burden source unavailable"), []])
        with patch.multiple(
            run_for_targetcheckup.fetch_genetics,
            gnomad=lambda _: {"found": True, "LOEUF": 0.8},
            burden_associations=burden,
            tissue_breadth=lambda _: {"distribution": "Detected in some"},
            mouse_phenotypes=lambda _: [{
                "models": [{"allelic_composition": "X<tm1>"}],
                "classes": ["normal phenotype"],
            }],
        ), patch.object(run_for_targetcheckup, "load_table", return_value=[]):
            result = screen_sl_safety([{
                "pair_id": "P12345:P22222",
                "target_a": target_a, "target_b": target_b,
            }], phewas={"sources": ["az_phewas"]})
        self.assertEqual(result["eligible_pairs"], [])
        excluded, = result["excluded_pairs"]
        safety = excluded["safety"]
        self.assertEqual(safety["target_a"]["safety_score"], 7.5)
        self.assertEqual(safety["target_a"]["phewas_penalty"], 2.5)
        phewas_item = safety["target_a"]["a3_items"]["phewas"]
        self.assertEqual(phewas_item["status"], "error")
        self.assertEqual(phewas_item["evidence_state"], "harmful")
        self.assertEqual(safety["target_b"]["safety_score"], 10)
        self.assertEqual(
            safety["target_b"]["safety_status"], "Insufficient evidence",
        )
        self.assertEqual(safety["safety_score"], 7.5)
        self.assertIn("heart failure", safety["red_flags"][0]["reason"])
        self.assertEqual(safety["red_flags"][0]["target"], "target_a")
        json.dumps(result, allow_nan=False)
