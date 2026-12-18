"""Unit tests for DepMap model selection. Unless mentioned otherwise, tests are
 added by Chatgpt"""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from tools.cancer_resolution.depmap import (
    find_cell_models,
    index_cell_line_names,
)


HEADER = (
    "ModelID,OncotreeCode,CellLineName,"
    "StrippedCellLineName,CCLEName,ModelIDAlias\n"
)
LUNG = {"cancer_id": "LUNG", "descendant_codes": ["LUAD"]}


class FindCellModelsTests(unittest.TestCase):
    """Exercise model selection with small local CSV fixtures."""

    def setUp(self):
        """Create a temporary fixture directory inside the project."""
        project_tmp = Path(__file__).resolve().parents[2] / "tmp"
        project_tmp.mkdir(exist_ok=True)
        directory = TemporaryDirectory(dir=project_tmp)
        self.addCleanup(directory.cleanup)
        self.model_csv = Path(directory.name) / "Model.csv"

    def test_selects_models_and_normalizes_aliases(self):
        """Select direct and descendant models in stable DepMap ID order."""
        self.model_csv.write_text(
            HEADER
            + 'ACH-002,luad,"Line, B",LINEB, LINEB ,"Line, B"\n'
            + "ACH-003,MEL,Unrelated,,,\n"
            + "ACH-001,LUNG,Line A,,LINEA_LUNG,\n"
            + "ACH-001,LUNG,Line A,,LINEA_LUNG,\n",
            encoding="utf-8-sig",
        )
        models, report = find_cell_models(LUNG, self.model_csv)
        self.assertEqual(
            models,
            [
                {
                    "depmap_id": "ACH-001",
                    "name": "Line A",
                    "aliases": ["LINEA_LUNG"],
                    "oncotree_code": "LUNG",
                },
                {
                    "depmap_id": "ACH-002",
                    "name": "Line, B",
                    "aliases": ["LINEB"],
                    "oncotree_code": "LUAD",
                },
            ],
        )
        self.assertEqual(
            report,
            {
                "status": "ok",
                "record_count": 2,
                "message": None,
                "unmatched_cell_lines": [],
            },
        )

    def test_reports_no_coverage(self):
        """Report a valid file with no rows in the selected cancer scope."""
        self.model_csv.write_text(
            HEADER + "ACH-003,MEL,Unrelated,,,\n", encoding="utf-8"
        )
        models, report = find_cell_models(LUNG, self.model_csv)
        self.assertEqual(models, [])
        self.assertEqual(report["status"], "no_coverage")
        self.assertEqual(report["record_count"], 0)

    def test_reports_missing_file(self):
        """Return a source error when the CSV is absent."""
        models, report = find_cell_models(LUNG, self.model_csv)
        self.assertEqual(models, [])
        self.assertEqual(report["status"], "error")
        self.assertEqual(report["record_count"], 0)

    def test_rejects_bad_metadata(self):
        """Report missing columns, incomplete rows, and conflicting IDs."""
        cases = {
            "missing columns": ("ModelID\n", "Missing columns"),
            "missing name": (HEADER + "ACH-1,LUAD,,,,\n", "Missing model ID"),
            "conflicting ID": (
                HEADER + "ACH-1,LUAD,Line A,,,\nACH-1,LUAD,Line B,,,\n",
                "Conflicting rows",
            ),
        }
        for label, (contents, message) in cases.items():
            with self.subTest(label=label):
                self.model_csv.write_text(contents, encoding="utf-8")
                models, report = find_cell_models(LUNG, self.model_csv)
                self.assertEqual(models, [])
                self.assertEqual(report["status"], "error")
                self.assertEqual(report["record_count"], 0)
                self.assertIn(message, report["message"])
    
    def test_text_code_mismtach(self):
        '''user: what if csv text code is not utf-8?'''
        self.model_csv.write_text(
            HEADER
            + 'ACH-002,COAD,CACO2,CACO2,CACO2_LARGE_INTESTINE,,\n',
            encoding="utf-16",
        )
        models, report = find_cell_models(LUNG, self.model_csv)
        self.assertEqual(models, [])
        self.assertEqual(report["status"], "error")
    
    def test_success(self):
        '''user: Test with real Model.csv entries'''
        self.model_csv.write_text(
            HEADER
            + 'ACH-1456,COADREAD,C125PM,C125PM,C125PM_LARGE_INTESTINE,,\n'
            + 'ACH-001,AMLMRC,HL-60,HL-60,'
            'HL60_HAEMATOPOIETIC_AND_LYMPHOID_TISSUE,,\n'
            + 'ACH-007,COAD,LS513,LS513,LS513_LARGE_INTESTINE,,\n',
            encoding="utf-8",)
        cancer = {"cancer_id": "COADREAD", "name": "Colon Adenocarcinoma",
                  "aliases": ["Colorectal adenocarcinoma"],
                  "ontology_version": "2021", "descendant_codes": ["COAD"]}
        models, report = find_cell_models(cancer, self.model_csv)
        self.assertEqual(
            models,
            [
                {
                    "depmap_id": "ACH-007",
                    "name": "LS513",
                    "aliases": ["LS513_LARGE_INTESTINE"],
                    "oncotree_code": "COAD",
                },
                {
                    "depmap_id": "ACH-1456",
                    "name": "C125PM",
                    "aliases": ["C125PM_LARGE_INTESTINE"],
                    "oncotree_code": "COADREAD",
                },
            ],
        )
        self.assertEqual(
            report,
            {
                "status": "ok",
                "record_count": 2,
                "message": None,
                "unmatched_cell_lines": [],
            },
        )
    
    def test_index_cell_line_names(self):
        '''User: test cell line indexing'''
        cell_mdls = [{"depmap_id": "ACH-000219", "name": "A-375",
                      "aliases": ["A375", "ACH-002874", "ACH-003606",
                                  "A375-SKIN"],
                      "oncotree_code": "MEL"},
                     {"depmap_id": "ACH-001024", "name": "CHL-1",
                      "aliases": ["CHL1"],
                      "oncotree_code": "MEL"}]
        self.assertDictEqual(index_cell_line_names(cell_mdls),
                             {"a375": {'ACH-000219'},
                              "a375skin": {'ACH-000219'}, 
                              "ach002874": {'ACH-000219'},
                              "ach003606": {'ACH-000219'},
                              "chl1": {"ACH-001024"}})


if __name__ == "__main__":
    unittest.main()
