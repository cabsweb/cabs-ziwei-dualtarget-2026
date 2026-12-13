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
| Open Targets | GraphQL disease search and ranked disease–target associations | Resolve the cancer to an Open Targets disease ID and supply seed genes. |
| SynLethDB | Versioned HTTP responses for gene-to-partner lookup | Retrieve pair records and their reported context and citations for each seed. |
| UniProt | Reviewed human protein identifiers, canonical symbols, and cross-references through the existing resolver | Convert source gene identifiers into the target records needed by downstream stages. |

## Data flow and module boundaries

`tools/pair_evidence/` contains steps 3a through 5. The planned `tools/pipeline.py` will orchestrate the stages. Step 4 uses the [shared protein identifier resolver](technical_spec.md#shared-protein-identifier-resolution), which returns a list that `resolve_evidence_targets()` indexes by source symbol.

| Order | Module and function                                                                               | Input                                                                                                                   | Output and next consumer                                                                                                                                     |
| ----- | ------------------------------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| 3a    | `tools/pair_evidence/crispr.py` · `search_combinatorial_crispr(cancer, cell_models, workbook)`    | Resolved `Cancer`, `CellModel` list, and configured workbook path                                                       | `SourceResult` with one `EvidenceRecord` per qualifying pair and screened cell line.                                                                         |
| 3b    | `tools/pair_evidence/seed.py` · `find_seed_genes(cancer, limit=5)`                                | `Cancer` from `resolve_cancer()`                                                                                        | Ranked list of `(gene_symbol, disease_id)` tuples. Example with placeholders: `[("GENE_ID1", "DISEASE_ID1")]`.                                               |
| 3c    | `tools/pair_evidence/synlethdb.py` · `search_synlethdb(cancer, cell_models)`                      | Resolved `Cancer`, available `CellModel` records, and seeds supplied by the default lookup or a `seed_lookup` override. | `SourceResult` with pair evidence, seed provenance, and any source or mapping error. This path can run without local cell models.                            |
| 4     | `tools/pair_evidence/synergy.py` · `resolve_evidence_targets(evidence_records)`                   | Combined evidence from both adapters                                                                                    | Calls the existing `tools/identifiers.resolve_targets()` once per distinct source symbol per run. Returns resolver records keyed by original source symbols. |
| 5     | `tools/pair_evidence/synergy.py` · `merge_synergy(cancer_id, evidence_records, resolved_targets)` | Selected cancer code, combined `EvidenceRecord` list, and mapping from original gene symbols to resolver records        | `TargetPair` and `UnresolvedPair` lists. The pipeline adds these to the final result alongside source reports.                                               |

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
- For SynLethDB, first match the cancer's canonical name or aliases to a unique Open Targets disease. Use the first page of up to five associations, ranked by score with indirect evidence given zero weight. Use the returned gene symbols to search SynLethDB. `Model.csv` provides cell-line context for evaluating pair evidence. [Open Targets association API](https://community.opentargets.org/t/platform-graphql-api-changes/2143)
- Mark evidence `direct` when its experimental cancer or cell line matches the selected scope, `indirect` when the link comes through a disease-associated seed or other indirect context, and `unknown` when the context cannot be established. Store database confidence separately from measured synergy and keep FDR separate from raw p-values.
- Resolve each distinct source gene once per run, comparing trimmed symbols case-insensitively. Collapse A–B and B–A at the protein-pair level. Send missing or ambiguous mappings and same-protein pairs to `unresolved_pairs`.
- Merge observations with matching context and measurements when they share a record ID within a database release or an explicit `experiment_id` (optional string). An adapter may supply the latter when it can verify the same experiment across sources. A shared publication ID alone is insufficient. Preserve distinct source references and keep separate experiments, cell lines, and conflicting measurements.
- Use `empty` for a completed search with no qualifying records and `no_coverage` when a source has no applicable screens or disease mapping. If one source fails, keep results from any source that succeeded and report the failure independently. Use `not_run` for sources skipped because cancer resolution did not succeed.

## Verification

- Check one cancer with workbook coverage and one outside the local study. Verify that author-reported hits and original score fields survive normalization.
- Test Open Targets disease matching and seed limits, SynLethDB gene-to-partner calls, missing disease mapping, and source failure. The 3.0 REST partner endpoint returns an array without a pagination parameter.
- Test reverse-order pairs, one experiment indexed by both sources, independent experiments in the same cell line, and a pair with ambiguous protein mapping.

### Live MEL smoke tests

Run the commands below from the repository root. The default suite runs the offline tests. The second command explicitly selects [the live MEL suite](../tests/pair_evidence/smoke_mel_pipeline.py).

```bash
project_python="/path/to/your/python/interpreter"
"$project_python" -B -m unittest discover -s tests
"$project_python" -B -m unittest discover -s tests -p smoke_mel_pipeline.py -v
```

The live suite runs two checks:

- Directly call `find_seed_genes()` for MEL and verify the five seed genes from the pinned Open Targets release: `BRAF`, `CDKN2A`, `MAP2K1`, `PTEN`, and `MAP2K2`, each linked to `MONDO_0005105`.
- Resolve MEL through OncoTree, select models from the local DepMap data, and read the CRISPR workbook. Run SynLethDB through its default Open Targets seed lookup and check the returned provenance. A bounded sample of evidence from both sources goes through live UniProt resolution and pair merging.

The live suite requires access to OncoTree, Open Targets, SynLethDB, and UniProt, plus `data/raw/Model.csv` and `data/raw/CRISPR_scan.xlsx`.

### Adapter status

The local CRISPR adapter reads Table S4. It requires `is_bassik_hit = 1`, `mean_norm_gi < -0.5`, and `0 <= fdr < 0.01`. The source report counts any flagged rows excluded by those numeric checks. The adapter preserves `mean_norm_gi`, the lower-tail p-value `plow`, and `fdr`.

The default seed provider uses the pinned Open Targets 26.12 GraphQL endpoint. It prefers an exact canonical-name match, then checks aliases if the canonical name has no exact match. It skips ambiguous mappings. SynLethDB 3.0 serves partners at `GET /api/search_sl?gene=...`. Its adapter reports `no_coverage` for an empty seed list and `error` when seed lookup fails. It accepts an injected `seed_lookup(cancer)` to supply seeds from another source. The partner endpoint works without local cell models. [SynLethDB REST guide](https://www.synlethdb.com/help/guide/rest-api)
