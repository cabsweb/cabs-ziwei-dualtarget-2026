# Cancer input resolution and target pair search

## External input and final output

The caller supplies one field, `cancer_query: str`, containing a cancer name or an OncoTree code such as `melanoma` or `LUAD`. An ambiguous name returns candidate codes. The caller can submit one of those codes to select the search scope.

`tools.pipeline.search_target_pairs(cancer_query)` returns a JSON-serializable dictionary.

| Field | Format |
| --- | --- |
| `query` | Original string. |
| `resolution` | `CancerResolution` with the selected cancer or the reason the query could not be resolved. |
| `cell_models` | List of matched `CellModel` records. |
| `pairs` | List of `TargetPair` records with two resolved proteins and supporting evidence. This is the handoff to target safety. |
| `unresolved_pairs` | List of `UnresolvedPair` records with source gene identifiers and mapping diagnostics. |
| `sources` | Object keyed by `depmap`, `crispr`, and `synlethdb`, each containing a `SourceReport`. |

## Search data and reference inputs

The application supplies these inputs to the adapters through configuration or injected readers. The caller supplies only the cancer query.

| Input | Type and required content | Use |
| --- | --- | --- |
| OncoTree | Versioned tumor catalog with codes, names, parent codes, and aliases where supplied | Resolve the user's term and expand the selected cancer to its descendants. Record the release used. |
| DepMap `data/raw/Model.csv` | CSV with `ModelID`, `OncotreeCode`, `CellLineName`, and available aliases such as `StrippedCellLineName` and `CCLEName` | Map cancer codes to cell models and candidate aliases for matching screened lines. |
| `data/raw/CRISPR_scan.xlsx` | Published study workbook with cell-line labels, reported pair hits, and interaction measurements | Retrieve hits for matched cell lines. Read the study's processed results and hit calls. |
| SynLethDB | Versioned HTTP responses for disease lookup, disease-associated genes, and synthetic-lethal partners | Find candidate pairs through cancer-associated seed genes and retrieve reported experimental context and citations. Verify the versioned GET endpoints and pagination before wiring the adapter. |
| UniProt | Reviewed human protein identifiers, canonical symbols, and cross-references through the existing resolver | Convert source gene identifiers into the target records needed by downstream stages. |

## Data flow and module boundaries

Pair search code will live in `tools/pair_search/`. `tools/pipeline.py` will orchestrate the stages, `tools/schemas.py` will define shared records, and `tools/identifiers.py` will keep the existing protein resolver entry point.

| Order | Module and function | Input | Output and next consumer |
| --- | --- | --- | --- |
| 1 | `tools/pair_search/cancer.py` · `resolve_cancer(query, catalog)` | External query string and OncoTree records | `CancerResolution`. The pipeline stops the search unless its status is `resolved`. The resolved cancer goes to model selection and both evidence adapters. |
| 2 | `tools/pair_search/depmap.py` · `find_cell_models(cancer, model_csv)` | Resolved `Cancer` and configured CSV path | List of `CellModel` records plus a `SourceReport`. The CRISPR adapter uses the models to select observations. SynLethDB uses them to check reported cell-line context. |
| 3a | `tools/pair_search/crispr.py` · `search_combinatorial_crispr(cancer, cell_models, workbook)` | Resolved `Cancer`, `CellModel` list, and configured workbook path | `SourceResult` with one `EvidenceRecord` per qualifying pair and screened cell line. |
| 3b | `tools/pair_search/synlethdb.py` · `search_synlethdb(cancer, cell_models)` | Resolved `Cancer` and available `CellModel` records | `SourceResult` with partner evidence, seed provenance, and any source or mapping error. This path can run without local cell models. |
| 4 | `tools/identifiers.py` · `resolve_targets(identifiers)` | Distinct source gene symbols collected from both adapters | Existing resolver records in input order. The pipeline indexes those by the original symbols for merging. |
| 5 | `tools/pair_search/synergy.py` · `merge_synergy(cancer_id, evidence_records, resolved_targets)` | Selected cancer code, combined `EvidenceRecord` list, and mapping from original gene symbols to resolver records | `TargetPair` and `UnresolvedPair` lists. The pipeline adds these to the final result alongside source reports. |

### Record formats

In the shapes below, `?` marks a field whose value may be null. Array fields are always present and can be empty.

| Record             | Fields                                                                                                                                                                                                                                                                                                                         |
| ------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `CancerResolution` | `status: str` with values `resolved`, `ambiguous`, `not_found`, `invalid`, or `error`; `cancer: Cancer?`; `alternatives: list[Cancer]`; `message: str?`.                                                                                                                                                                       |
| `Cancer`           | `cancer_id: str` (OncoTree code), `name: str`, `aliases: list[str]`, `ontology_version: str`, `descendant_codes: list[str]`.                                                                                                                                                                                                   |
| `CellModel`        | `depmap_id: str`, `name: str`, `aliases: list[str]`, `oncotree_code: str`.                                                                                                                                                                                                                                                     |
| `SourceReport`     | `status: str` with values `ok`, `empty`, `no_coverage`, `error`, or `not_run`; `record_count: int`; `message: str?`; `unmatched_cell_lines: list[str]`.                                                                                                                                                                        |
| `SourceResult`     | `records: list[EvidenceRecord]` and `report: SourceReport`.                                                                                                                                                                                                                                                                    |
| `SourceReference`  | `source_database: str`, `source_version: str?`, `source_record_id: str?`, `pmid_doi: str?`, `seed_gene: str?`, `seed_disease_id: str?`.                                                                                                                                                                                        |
| `EvidenceRecord`   | `gene_a: str`, `gene_b: str`, `evidence_type: str`, `cancer_match: str` (`direct`, `indirect`, or `unknown`), `reported_cancer: str?`, `cell_line: str?`, `depmap_id: str?`, `synergy_score: float?`, `score_method: str?`, `confidence_score: float?`, `p_value: float?`, `fdr: float?`, `references: list[SourceReference]`. |
| `TargetPair`       | `pair_id: str` (the two sorted UniProt accessions joined by `:`), `cancer_id: str`, `target_a: dict`, `target_b: dict`, `evidence: list[EvidenceRecord]`. The target dictionaries use the existing resolver format.                                                                                                            |
| `UnresolvedPair`   | `gene_a: str`, `gene_b: str`, `evidence: list[EvidenceRecord]`, `target_resolutions: dict[str, dict]` keyed by original gene symbol.                                                                                                                                                                                           |

### Matching and evidence rules

- Match OncoTree codes, normalized names, and aliases. Return alternatives for a name with more than one match. A specific subtype query covers that subtype and its descendants. Join models by OncoTree code and match study cell-line names using exact normalized names or aliases. Report ambiguous cell-line mappings without guessing.
- Use the CRISPR workbook's author-reported cell-line hits. The study applies a mean normalized interaction score below −0.5 and FDR below 0.01, with single-gene essentiality exclusions. Preserve the original interaction measurements. [Study methods](https://doi.org/10.1186/s13059-025-03737-w) · [Supplementary workbook](https://doi.org/10.6084/m9.figshare.30162350)
- For SynLethDB, map the cancer to the database disease, fetch associated genes, and search for partners using each seed gene symbol or ID. For example, the published interface finds BRCA1 through breast cancer and then PARP2 through BRCA1. `Model.csv` supports cell-line matching and plays no role in selecting seed genes. [SynLethDB 2.0 case study](https://doi.org/10.1093/database/baac030)
- Mark evidence `direct` when its experimental cancer or cell line matches the selected scope, `indirect` when the link comes through a disease-associated seed or other indirect context, and `unknown` when the context cannot be established. Store database confidence separately from measured synergy and keep FDR separate from raw p-values.
- Resolve each distinct source gene once per run. Collapse A–B and B–A at the pair level. Merge evidence only when the records demonstrably refer to the same experiment, preserving all source references. Keep independent experiments and distinct cell lines separate. Send pairs with unresolved or ambiguous protein mappings to `unresolved_pairs`.
- Use `empty` for a completed search with no qualifying records and `no_coverage` when a source has no applicable screens or disease mapping. If one source fails, keep results from any source that succeeded and report the failure independently. Use `not_run` for sources skipped because cancer resolution did not succeed.

## Verification

- Test exact codes, normalized cancer aliases, ambiguity, subtype scope, and unmatched cell-line labels.
- Check one cancer with workbook coverage and one outside the local study. Verify that author-reported hits and original score fields survive normalization.
- Test the SynLethDB disease-to-gene and gene-to-partner calls, missing disease mapping, and source failure. The 3.0 REST partner endpoint returns an array without a pagination parameter.
- Test reverse-order pairs, one experiment indexed by both sources, independent experiments in the same cell line, and a pair with ambiguous protein mapping.

### Adapter status

The local CRISPR adapter reads Table S4. It requires `is_bassik_hit = 1`, `mean_norm_gi < -0.5`, and `0 <= fdr < 0.01`. The source report counts any flagged rows excluded by those numeric checks. The adapter preserves `mean_norm_gi`, the lower-tail p-value `plow`, and `fdr`.

SynLethDB 3.0 serves gene partners at `GET /api/search_sl?gene=...`. The public `GET /api/find/` graph endpoint follows outgoing edges, while `Gene_associatedWith_Disease` points from a gene to a disease. Live cancer-node checks returned no seed genes. The adapter reports `no_coverage` when the graph returns no seeds and accepts an injected `seed_lookup(cancer)` that supplies (gene symbol, disease ID) pairs. The partner endpoint can be used without any local cell models. [SynLethDB REST guide](https://www.synlethdb.com/help/guide/rest-api)
