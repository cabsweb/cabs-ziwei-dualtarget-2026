"""Test CRISPR hit parsing with a small Table S4 workbook."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from openpyxl import Workbook, load_workbook
from contextlib import closing
from tools.pair_evidence.crispr import _read_hits, search_combinatorial_crispr


CANCER = {"cancer_id": "MEL", "descendant_codes": []}
MODEL = {
    "depmap_id": "ACH-000219",
    "name": "A375",
    "aliases": ["A-375"],
    "oncotree_code": "MEL",
}
HEADER = (
    "targetA", "targetB", "cell_line_label", "cancer_type", "depMapID",
    "mean_norm_gi", "plow", "fdr", "is_bassik_hit",
)


class CrisprTests(unittest.TestCase):
    """Verify hits, model selection, and source reports."""

    def setUp(self):
        """Allocate a workbook fixture path inside the project."""
        directory = TemporaryDirectory(
            dir=Path(__file__).resolve().parents[2] / "tmp"
        )
        self.addCleanup(directory.cleanup)
        self.path = Path(directory.name) / "screen.xlsx"

    def write_workbook(self, rows, header=HEADER):
        """Write a minimal Table S4 fixture.

        Parameters
        ----------
        rows : iterable of tuple
            Processed screen records to write below the header.
        header : tuple of str
            Worksheet column names.
        """
        workbook = Workbook()
        sheet = workbook.active
        sheet.title = "Table S4"
        for _ in range(4):
            sheet.append([None])
        sheet.append(header)
        for row in rows:
            sheet.append(row)
        workbook.save(self.path)
        workbook.close()

    def test_author_calls_control_inclusion(self):
        """Preserve original score, raw p-value, and FDR on author hits."""
        self.write_workbook([
            ("A", "B", "A-375", "Melanoma", "ACH-000219",
             -1.2, "1e-6", 0.002, 1),
            ("C", "D", "A-375", "Melanoma", "ACH-000219",
             -2.0, "1e-9", 0.001, 0),
            ("E", "F", "A-375", "Other", "ACH-999999",
             -1.0, "1e-5", 0.005, 1),
        ])
        result = search_combinatorial_crispr(CANCER, [MODEL], self.path)
        self.assertEqual(result["report"]["status"], "ok")
        evidence, = result["records"]
        self.assertEqual((evidence["gene_a"], evidence["gene_b"]), ("A", "B"))
        self.assertEqual(evidence["synergy_score"], -1.2)
        self.assertEqual(evidence["p_value"], 1e-6)
        self.assertEqual(evidence["fdr"], 0.002)
        reference, = evidence["references"]
        self.assertEqual(reference["source_record_id"], "Table S4:6")

    def test_falls_back_to_unambiguous_normalized_alias(self):
        """Use a normalized alias when the workbook omits the model ID."""
        self.write_workbook([
            ("A", "B", "a 375", "Melanoma", None, -0.8, None, 0.001, 1),
        ])
        result = search_combinatorial_crispr(CANCER, [MODEL], self.path)
        self.assertEqual(result["records"][0]["depmap_id"], "ACH-000219")
        other = {**MODEL, "depmap_id": "ACH-000999"}
        result = search_combinatorial_crispr(CANCER, [MODEL, other], self.path)
        self.assertEqual(result["report"]["status"], "no_coverage")
        self.assertEqual(result["report"]["unmatched_cell_lines"], ["a 375"])

    def test_rejects_flagged_rows_outside_numeric_criteria(self):
        """Reject flagged rows at the thresholds or with missing metrics."""
        measurements = [
            ("valid", -0.6, 0.002),
            ("gi_boundary", -0.5, 0.002),
            ("fdr_boundary", -0.6, 0.01),
            ("missing_gi", None, 0.002),
            ("missing_fdr", -0.6, None),
        ]
        self.write_workbook(
            (gene, "B", "A-375", "Melanoma", "ACH-000219", gi, None, fdr, 1)
            for gene, gi, fdr in measurements
        )
        result = search_combinatorial_crispr(CANCER, [MODEL], self.path)
        self.assertEqual(result["report"]["record_count"], 1)
        self.assertEqual(result["records"][0]["gene_a"], "valid")
        self.assertIn(
            "Excluded 4 author-flagged rows", result["report"]["message"]
        )

    def test_distinguishes_empty_coverage_and_error(self):
        """Distinguish zero hits, an uncovered cancer, and a malformed file."""
        self.write_workbook([
            ("A", "B", "A-375", "Melanoma", "ACH-000219", None, None, None, 0),
        ])
        for models, status in (([MODEL], "empty"), ([], "no_coverage")):
            with self.subTest(status=status):
                result = search_combinatorial_crispr(CANCER, models, self.path)
                self.assertEqual(result["records"], [])
                self.assertEqual(result["report"]["status"], status)
        self.write_workbook([], header=("bad header",))
        result = search_combinatorial_crispr(CANCER, [MODEL], self.path)
        self.assertEqual(result["report"]["status"], "error")
        self.assertIn("Missing Table S4 columns", result["report"]["message"])

    def test_read_hit(self):
        '''User: test multi records with real entries'''
        wb = Path(__file__).resolve().parents[2] / "data" / "test-crispr.xlsx"
        mdl_ids = {'ACH-000219', 'ACH-001024'}  # Melanoma
        mdl_names = {"A-375": 'ACH-000219', "A375": 'ACH-000219', 
                     "A375-SKIN": 'ACH-000219', "ACH-002874": 'ACH-000219',
                     "ACH-003606": 'ACH-000219', "CHL-1": "ACH-001024"}
        # Manually scan the Model.csv for aliases
        with closing(load_workbook(wb, read_only=True, data_only=True)) as sce:
            rows = sce['Table S4'].iter_rows(min_row=5, values_only=True)
            rc, unmatch, _, reject = _read_hits(rows, mdl_ids, mdl_names)
        pair = [(item["gene_a"], item["gene_b"], item["cell_line"])
                for item in rc]
        self.assertEqual(pair, [("SEC23A", "SEC23B", "A-375"),
                                ("SMARCC2", "SMARCC1", "CHL-1")])
        self.assertEqual(reject, 1)


if __name__ == "__main__":
    unittest.main()
