# Cancer and cell-model resolution

This stage resolves a user-entered cancer name or OncoTree code and selects its DepMap cell models. Its output supplies the disease scope and cell-line context for [pair evidence retrieval](pair_evidence.md).

## Inputs and handoff

| Step | Function | Inputs | Output |
| --- | --- | --- | --- |
| 1 | `tools/cancer_resolution/cancer.py` · `resolve_cancer(query, catalog)` | User query string and a versioned OncoTree catalog. The catalog has a `version` string and a `tumor_types` list with code, name, parent code, and aliases where available. | `CancerResolution`. An ambiguous name gives alternative codes the user can submit. |
| 2 | `tools/cancer_resolution/depmap.py` · `find_cell_models(cancer, model_csv)` | Resolved `Cancer` and a path to DepMap `Model.csv` with `ModelID`, `OncotreeCode`, `CellLineName`, and optional aliases. | Tuple containing a list of `CellModel` records and a source report. |

| Record                    | Fields                                                                                                                                  |
| ------------------------- | --------------------------------------------------------------------------------------------------------------------------------------- |
| `CancerResolution`        | `status` (`resolved`, `ambiguous`, `not_found`, `invalid`, or `error`), nullable `cancer`, `alternatives` list, and nullable `message`. |
| <a id="cancer"><`Cancer`> | `cancer_id` (OncoTree code), `name`, `aliases` list, `ontology_version`, and `descendant_codes` list.                                   |
| `CellModel`               | `depmap_id`, `name`, `aliases` list, and `oncotree_code`.                                                                               |

The planned pipeline continues to model selection and pair evidence retrieval when the cancer resolves. The selected code and its descendants define the model scope. The CRISPR and SynLethDB adapters use the model IDs and normalized cell-line aliases to match experimental context. Ambiguous cell-line matches stay unresolved. The DepMap metadata supplies cell models and aliases. SynLethDB seed discovery belongs to the pair evidence stage.

The tests in `tests/cancer_resolution/` cover code and name matching, ambiguous aliases, descendant scope, and model metadata selection and failure reporting.
