# Pair evidence retrieval and merging

## External input and final output

The pair evidence adapters receive a resolved cancer and its cell models from the [cancer resolution stage](cancer_resolution.md). The caller supplies the cancer query through the planned pipeline.

The planned `tools.pipeline.search_target_pairs(cancer_query)` returns a JSON-serializable dictionary.

| Field | Format |
| --- | --- |
| `query` | Original string. |
| `resolution` | `CancerResolution` with the selected cancer or the reason the query could not be resolved. |
| `cell_models` | List of matched `CellModel` records. |
| `pairs` | List of `TargetPair` records with two resolved proteins and supporting evidence. This is the handoff to target safety. |
| `unresolved_pairs` | List of `UnresolvedPair` records with source gene identifiers and mapping diagnostics. |
| `sources` | Object keyed by `depmap`, `crispr`, and `synlethdb`, each containing a `SourceReport`. |

## Search data and reference inputs

The application supplies these inputs to the pair evidence adapters through configuration or injected readers.

| Input | Type and required content | Use |
| --- | --- | --- |
| `data/raw/CRISPR_scan.xlsx` | Published study workbook with cell-line labels, reported pair hits, and interaction measurements | Retrieve hits for matched cell lines. Read the study's processed results and hit calls. |
| SynLethDB | Versioned HTTP responses for disease lookup, disease-associated genes, and synthetic-lethal partners | Find candidate pairs through cancer-associated seed genes and retrieve reported experimental context and citations. See the adapter status below for the current seed lookup limitation. |
| UniProt | Reviewed human protein identifiers, canonical symbols, and cross-references through the existing resolver | Convert source gene identifiers into the target records needed by downstream stages. |

## Data flow and module boundaries

`tools/pair_evidence/` contains steps 3a through 5. The planned `tools/pipeline.py` will orchestrate the stages. Step 4 uses the [shared protein identifier resolver](technical_spec.md#shared-protein-identifier-resolution), which returns a list that `resolve_evidence_targets()` indexes by source symbol.

| Order | Module and function                                                                               | Input                                                                                                            | Output and next consumer                                                                                                                                     |
| ----- | ------------------------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| 3a    | `tools/pair_evidence/crispr.py` · `search_combinatorial_crispr(cancer, cell_models, workbook)`    | Resolved `Cancer`, `CellModel` list, and configured workbook path                                                | `SourceResult` with one `EvidenceRecord` per qualifying pair and screened cell line.                                                                         |
| 3b    | `tools/pair_evidence/synlethdb.py` · `search_synlethdb(cancer, cell_models)`                      | Resolved `Cancer` and available `CellModel` records                                                              | `SourceResult` with partner evidence, seed provenance, and any source or mapping error. This path can run without local cell models.                         |
| 4     | `tools/pair_evidence/synergy.py` · `resolve_evidence_targets(evidence_records)`                   | Combined evidence from both adapters                                                                             | Calls the existing `tools/identifiers.resolve_targets()` once per distinct source symbol per run. Returns resolver records keyed by original source symbols. |
| 5     | `tools/pair_evidence/synergy.py` · `merge_synergy(cancer_id, evidence_records, resolved_targets)` | Selected cancer code, combined `EvidenceRecord` list, and mapping from original gene symbols to resolver records | `TargetPair` and `UnresolvedPair` lists. The pipeline adds these to the final result alongside source reports.                                               |

### Record formats

In the shapes below, `?` marks a field whose value may be null. Array fields are always present and can be empty.

| Record             | Fields                                                                                                                                                                                                                                                                                                                         |
| ------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `SourceReport`     | `status: str` with values `ok`, `empty`, `no_coverage`, `error`, or `not_run`; `record_count: int`; `message: str?`; `unmatched_cell_lines: list[str]`.                                                                                                                                                                        |
| `SourceResult`     | `records: list[EvidenceRecord]` and `report: SourceReport`.                                                                                                                                                                                                                                                                    |
| `SourceReference`  | `source_database: str`, `source_version: str?`, `source_record_id: str?`, `pmid_doi: str?`, `seed_gene: str?`, `seed_disease_id: str?`.                                                                                                                                                                                        |
| `EvidenceRecord`   | `gene_a: str`, `gene_b: str`, `evidence_type: str`, `cancer_match: str` (`direct`, `indirect`, or `unknown`), `reported_cancer: str?`, `cell_line: str?`, `depmap_id: str?`, `synergy_score: float?`, `score_method: str?`, `confidence_score: float?`, `p_value: float?`, `fdr: float?`, `references: list[SourceReference]`. |
| `TargetPair`       | `pair_id: str` (the two sorted UniProt accessions joined by `:`), `cancer_id: str`, `target_a: dict`, `target_b: dict`, `evidence: list[EvidenceRecord]`. The target dictionaries use the existing resolver format.                                                                                                            |
| `UnresolvedPair`   | `gene_a: str`, `gene_b: str`, `evidence: list[EvidenceRecord]`, `target_resolutions: dict[str, dict]` keyed by original gene symbol, and `reason` (`unresolved_target` or `same_protein`). |

### Matching and evidence rules

- Use the CRISPR workbook's author-reported cell-line hits. The study applies a mean normalized interaction score below −0.5 and FDR below 0.01, with single-gene essentiality exclusions. Preserve the original interaction measurements. [Study methods](https://doi.org/10.1186/s13059-025-03737-w) · [Supplementary workbook](https://doi.org/10.6084/m9.figshare.30162350)
- For SynLethDB, map the cancer to the database disease, fetch associated genes, and search for partners using each seed gene symbol or ID. For example, the published interface finds BRCA1 through breast cancer and then PARP2 through BRCA1. `Model.csv` supports cell-line matching and plays no role in selecting seed genes. [SynLethDB 2.0 case study](https://doi.org/10.1093/database/baac030)
- Mark evidence `direct` when its experimental cancer or cell line matches the selected scope, `indirect` when the link comes through a disease-associated seed or other indirect context, and `unknown` when the context cannot be established. Store database confidence separately from measured synergy and keep FDR separate from raw p-values.
- Resolve each distinct source gene once per run, comparing trimmed symbols case-insensitively. Collapse A–B and B–A at the protein-pair level. Send missing or ambiguous mappings and same-protein pairs to `unresolved_pairs`.
- Merge observations with matching context and measurements when they share a record ID within a database release or an explicit `experiment_id` (optional string). An adapter may supply the latter when it can verify the same experiment across sources. A shared publication ID alone is insufficient. Preserve distinct source references and keep separate experiments, cell lines, and conflicting measurements.
- Use `empty` for a completed search with no qualifying records and `no_coverage` when a source has no applicable screens or disease mapping. If one source fails, keep results from any source that succeeded and report the failure independently. Use `not_run` for sources skipped because cancer resolution did not succeed.

## Verification

- Check one cancer with workbook coverage and one outside the local study. Verify that author-reported hits and original score fields survive normalization.
- Test the SynLethDB disease-to-gene and gene-to-partner calls, missing disease mapping, and source failure. The 3.0 REST partner endpoint returns an array without a pagination parameter.
- Test reverse-order pairs, one experiment indexed by both sources, independent experiments in the same cell line, and a pair with ambiguous protein mapping.

### Adapter status

The local CRISPR adapter reads Table S4. It requires `is_bassik_hit = 1`, `mean_norm_gi < -0.5`, and `0 <= fdr < 0.01`. The source report counts any flagged rows excluded by those numeric checks. The adapter preserves `mean_norm_gi`, the lower-tail p-value `plow`, and `fdr`.

SynLethDB 3.0 serves gene partners at `GET /api/search_sl?gene=...`. The public `GET /api/find/` graph endpoint follows outgoing edges, while `Gene_associatedWith_Disease` points from a gene to a disease. Live cancer-node checks returned no seed genes. The adapter reports `no_coverage` when the graph returns no seeds and accepts an injected `seed_lookup(cancer)` that supplies (gene symbol, disease ID) pairs. The partner endpoint can be used without any local cell models. [SynLethDB REST guide](https://www.synlethdb.com/help/guide/rest-api)
