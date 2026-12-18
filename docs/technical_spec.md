# Technical specification

This specification records the current cancer-resolution and pair-evidence interfaces. It also tracks proposed downstream records, functions, and ranking measures.

The [command-line reference](cli.md) documents the runnable entry points under `tools/`.

## Data structures

### Implemented cancer-resolution and pair-evidence contracts

These records are Python dictionaries unless the table specifies another type. Nullable fields are present with a value of `None`. The optional `experiment_id` may be absent.

| Record | Fields and types |
| --- | --- |
| OncoTree catalog | `version: str`, `tumor_types: list[dict]`. Each tumor type has `code: str`, `name: str`, and optional `parent` and `aliases` fields. |
| `CancerResolution` | `status` is `resolved`, `ambiguous`, `not_found`, `invalid`, or `error`. Also contains nullable `cancer: Cancer`, `alternatives: list[Cancer]`, and nullable `message: str`. |
| `Cancer` | `cancer_id: str` (OncoTree code), `name: str`, `aliases: list[str]`, `ontology_version: str`, and `descendant_codes: list[str]`. |
| `CellModel` | `depmap_id: str`, `name: str`, `aliases: list[str]`, and `oncotree_code: str`. |
| Seed | A `tuple[str, str]` containing `(gene_symbol, disease_id)`. The default seed provider uses the Open Targets disease ID. |
| `SourceReport` | `status` is `ok`, `empty`, `no_coverage`, or `error`. Also contains `record_count: int`, nullable `message: str`, and `unmatched_cell_lines: list[str]`. An error may accompany partial SynLethDB results. |
| `SourceResult` | `records: list[EvidenceRecord]` and `report: SourceReport`. |
| `SourceReference` | `source_database: str` and nullable string fields `source_version`, `source_record_id`, `pmid_doi`, `seed_gene`, and `seed_disease_id`. |
| `EvidenceRecord` | `gene_a`, `gene_b`, `evidence_type`, and `cancer_match` are strings. Nullable strings are `reported_cancer`, `cell_line`, `depmap_id`, and `score_method`. Nullable floats are `synergy_score`, `confidence_score`, `p_value`, and `fdr`. Also contains `references: list[SourceReference]` and may include an explicit `experiment_id: str` for merging. |
| Target resolution | The [shared protein resolver record](#shared-protein-identifier-resolution). Resolved records use `uniprot_id` and nullable `hgnc_id` and `ensembl_id`. |
| `TargetPair` | `pair_id: str` joins the two sorted UniProt accessions with `:`. Also contains `cancer_id: str`, resolved target dictionaries `target_a` and `target_b`, and `evidence: list[EvidenceRecord]`. |
| `UnresolvedPair` | `gene_a: str`, `gene_b: str`, `evidence: list[EvidenceRecord]`, `target_resolutions: dict[str, dict]` keyed by original source symbol, and `reason` (`unresolved_target` or `same_protein`). |

The OncoTree `cancer_id` scopes the search. The Open Targets `seed_disease_id` records where a seed came from. The evidence field `reported_cancer` preserves the source's own cancer annotation. The current adapters emit `direct` or `indirect` for `cancer_match`. The broader evidence contract also allows `unknown`.

A–B and B–A represent the same unordered pair. Merge observations with matching context and measurements only when a versioned source record or explicit experiment ID links them. Preserve separate experiments and their references.

### Downstream records

| Record                | Fields                                                                                                                                                                                                                                                 |
| --------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| Target safety         | target_id, safety_score, red_flags, safety_status, findings, severity, evidence_source, reference, exclusion_reason                                                                                                                                    |
| Compound              | compound_id, compound_name, SMILES, InChIKey, modality, availability, supplier, catalogue_id, synthesis_reference                                                                                                                                      |
| Degradation evidence  | compound_id, target_id, E3_ligase, DC50, DC50_unit, Dmax, cell_line, reference, source_database                                                                                                                                                        |
| Literature evidence   | pair_id, query, search_date, publication_id, title, evidence_category, finding, source_url                                                                                                                                                             |
| Pair assessment       | pair_id, safety_status, coverage, compound_ids_a, compound_ids_b, research_maturity, novelty_status, category, flags, score, evidence_references                                                                                                       |
| Specificity           | target_id, cancer_id, tumour_median_tpm, tumour_coverage, healthy_normal_expression, adjacent_normal_expression, max_normal_expression, max_normal_tissue, healthy_fold_change, adjacent_fold_change, systemic_fold_change, specificity_status, source |
| Dependency            | target_id, cancer_id, median_dependency_selected, median_dependency_other, dependency_delta, dependency_coverage, common_essential, dependency_status, source                                                                                          |
| Protein expression    | target_id, tissue_or_cancer, cell_type, expression_level, measurement_type, reliability, source                                                                                                                                                        |
| Cell model expression | target_id, depmap_id, expression_tpm, source                                                                                                                                                                                                           |
| Spatial evidence      | target_id, cell_line, compartment, GO_id, reliability, source_database, reference                                                                                                                                                                      |
| Pair proximity        | pair_id, shared_compartments, spatial_match, proximity_evidence, induced_complex_evidence, reference                                                                                                                                                   |
| Pair co-expression    | pair_id, cancer_id, coexpression_coverage, compatible_models, evaluated_model_count                                                                                                                                                                    |
| RIPTAC orientation    | pair_id, cancer_id, anchor_id, effector_id, biological_tier, anchor_safety_status                                                                                                                                                                      |

A compound may have multiple targets and activity measurements. Distinguish E3 recruiters from degraded substrates.  Use UniProt accessions as target identifiers and Ensembl IDs for expression dataset lookups.

Preserve the existing unordered pair_id convention. RIPTAC-like anchor–effector orientations are represented by separate downstream records without modifying TargetPair.

## Functions

### Implemented cancer-resolution and pair-evidence functions

| Function | Input | Output |
| --- | --- | --- |
| `resolve_cancer(query, catalog)` | Cancer name or OncoTree code, plus the versioned OncoTree catalog | `CancerResolution`. Resolve the cancer before selecting models or searching for evidence. |
| `find_cell_models(cancer, model_csv)` | Resolved `Cancer` and a CSV path. DepMap metadata requires `ModelID`, `OncotreeCode`, and `CellLineName`. | Tuple of `list[CellModel]` and `SourceReport`. |
| `search_combinatorial_crispr(cancer, cell_models, workbook)` | Resolved `Cancer`, selected models, and a path to the CRISPR workbook | `SourceResult` with one evidence observation per qualifying pair and screened cell line. |
| `find_seed_genes(cancer, *, limit=5)` | Resolved `Cancer` and optional positive limit | Ranked list of seed tuples. An unmatched or ambiguous disease yields an empty list. |
| `search_synlethdb(cancer, cell_models, *, seed_lookup=None)` | Resolved `Cancer`, a model list that may be empty, and an optional callable accepting the cancer and yielding seed tuples | `SourceResult` with partner evidence and seed provenance. By default it calls `find_seed_genes()`. |
| `resolve_targets(identifiers)` | Iterable of gene symbols, aliases, or UniProt accessions | List of resolver dictionaries in the original input order. |
| `resolve_evidence_targets(evidence_records)` | Combined `list[EvidenceRecord]` from both adapters | `dict[str, dict]` mapping original source symbols to resolver records, including failures. |
| `merge_synergy(cancer_id, evidence_records, resolved_targets)` | OncoTree code, combined evidence, and the symbol-keyed resolver mapping | Tuple of `list[TargetPair]` and `list[UnresolvedPair]`. |

The planned `search_target_pairs(cancer_query)` orchestration function will assemble `query`, `resolution`, `cell_models`, `pairs`, `unresolved_pairs`, and `sources`. The `sources` mapping will use `depmap`, `crispr`, and `synlethdb` keys. Its reports may also use `not_run` for sources that were skipped. See the [cancer-resolution guide](cancer_resolution.md) and [pair-evidence guide](pair_evidence.md).

### Downstream and planned functions

| Function                      | Input                                       | Output                                                                          |
| ----------------------------- | ------------------------------------------- | ------------------------------------------------------------------------------- |
| search_sl_benchmark           | Cancer                                      | Supplementary labelled pairs                                                    |
| search_paralog_benchmarks     | Cancer                                      | Supplementary genetic interaction records                                       |
| assess_target_safety          | Target, optional disease                    | Component scores, screening status, genetic red flags and supporting evidence   |
| filter_unsafe_pairs           | Pairs and safety results                    | Remaining pairs, excluded pairs and reasons; exclusion rule pending user review |
| find_degraders                | Safety-screened target                      | Existing glue and PROTAC records                                                |
| find_dual_degraders           | Safety-screened pair                        | Existing single compounds targeting both proteins                               |
| classify_coverage             | Individual degrader results                 | Both, one, neither or unknown                                                   |
| search_literature             | Pair, compounds and aliases                 | Combination, conjugation and degradation literature                             |
| classify_maturity             | Literature evidence                         | Prior research status                                                           |
| assess_compound_availability  | Compound                                    | Known structure, supplier or reported synthesis                                 |
| classify_candidates           | Pair evidence                               | Categories A–G (see workflow.md)                                                |
| rank_pairs                    | Eligible candidates and evidence            | Ranked research opportunities                                                   |
| run_screen                    | Cancer query                                | Final report with source references                                             |
| [preprocess_expression](preprocess.md) | Xena TPM and DESeq2 matrices, cancer cohort mapping, annotated gene crosswalk | Normal tissue expression and cancer specificity Parquet tables |
| preprocess_dependency         | DepMap gene effect, RNA and model metadata, cancer cohort mapping, annotated gene crosswalk | Cancer dependency Parquet table and model-level expression and gene-effect matrices |
| assess_specificity            | Resolved target, cancer, processed Xena tables | RNA specificity metrics, classification, and evidence status                    |
| build_specificity_features    | Resolved cancer and processed Xena and HPA tables | Cohort specificity classifications and contextual HPA evidence for anchor selection |
| assess_dependency             | Resolved target, cancer                     | Cancer dependency metrics and classification                                    |
| assess_protein_expression     | Resolved target, cancer                     | HPA protein expression evidence                                                 |
| build_protein_features        | Cancer, processed datasets                  | Target-level specificity and dependency properties                              |
| assess_pair_cancer_relevance  | TargetPair, cancer, cell models             | Supplementary cancer relevance assessment                                       |
| classify_sl_specificity       | TargetPair, specificity results             | SL pair specificity tier                                                        |
| identify_anchors              | Cancer, protein features                    | Cancer-specific anchor candidates                                               |
| identify_effectors            | Cancer, protein features                    | Cancer-dependent effector candidates                                            |
| generate_riptac_pairs         | Anchor and effector candidates              | Candidate anchor–effector orientations                                          |
| classify_riptac_tier          | RIPTAC orientation, protein features        | Biological priority tier                                                        |
| assess_spatial_codistribution | Pair, localization evidence                 | Shared compartments and spatial compatibility                                   |
| assess_coexpression           | Pair, cancer, DepMap expression             | Co-expression coverage and compatible cancer models                             |
| screen_sl_safety              | Pair, target safety and biological evidence | Pair safety decision, flags and exclusion reasons                               |
| screen_riptac_safety          | RIPTAC orientation, anchor safety evidence  | Orientation-specific safety decision                                            |
| merge_candidate_pairs         | Eligible SL pairs and RIPTAC orientations   | Unified downstream candidates                                                   |

Execution order:

- SL pathway: existing cancer resolution and pair evidence pipeline → supplementary cancer relevance assessment → specificity assessment → target safety assessment → pair safety decision → spatial co-distribution.
- RIPTAC-like pathway: cancer resolution → specificity and dependency assessment → anchor and effector selection → pair generation → biological tier classification → spatial co-distribution → anchor safety assessment.
- Shared downstream pathway: merge eligible candidates → degrader lookup → induced proximity, novelty and conjugation literature → classification, ranking and reporting.

Both pathways complete their respective safety assessments before degrader lookup.


## Variables and evidence definitions

| Variable               | Meaning                                                                                                                                                  |
| ---------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------- |
| synergy_score          | Source-specific measured genetic or pharmacological interaction                                                                                          |
| confidence_score       | Credibility of evidence; not necessarily synergy strength                                                                                                |
| evidence_type          | Direct double perturbation, inferred dependency, pharmacological synergy, prediction                                                                     |
| cancer_match           | Direct, indirect, unknown                                                                                                                                |
| safety_score           | Aggregate target safety score reserved for future validation and currently null                                                                          |
| red_flags              | Harmful genetic associations meeting the lethal-phenotype and significance criteria                                                                      |
| safety_status          | Concern identified, no concern identified, insufficient evidence                                                                                         |
| coverage               | Both, one, neither, unknown                                                                                                                              |
| modality               | Molecular glue, PROTAC, hybrid                                                                                                                           |
| availability           | Commercially available, reported synthesis, unknown                                                                                                      |
| research_maturity      | Individual degraders only; simultaneous targeting proposed; combination tested; conjugation investigated; dual degrader validated; extensive development |
| novelty_status         | Prior work found, no relevant work identified, insufficient search                                                                                       |
| specificity_status (S) | Meets cancer specificity criteria, does not meet criteria, or unknown                                                                                    |
| systemic_fc_excl_brain | Tumor median divided by the highest retained GTEx tissue median on the DESeq2 count scale, with the configured pseudocount |
| is_bbb_dependent_candidate | Separate RNA flag for a non-CNS candidate that fails only the full systemic comparison and meets the brain-excluded cutoff |
| dependency_status (L)  | Meets cancer dependency criteria, does not meet criteria, or unknown                                                                                     |
| tumour_coverage        | Fraction of tumour samples satisfying the expression threshold                                                                                           |
| healthy_fold_change    | Tumour expression relative to corresponding healthy tissue                                                                                               |
| systemic_fold_change   | Tumour expression relative to the highest-expressing normal tissue group                                                                                 |
| dependency_coverage    | Fraction of selected cancer models satisfying the dependency threshold                                                                                   |
| biological_tier        | Pathway-specific priority based on specificity and dependency                                                                                            |
| anchor_id              | Specific target assigned the RIPTAC-like anchor role                                                                                                     |
| effector_id            | Dependent target assigned the RIPTAC-like effector role                                                                                                  |
| spatial_match          | Shared compartment, no observed shared compartment, or unknown                                                                                           |
| coexpression_coverage  | Fraction of evaluated cancer models expressing both targets                                                                                              |
| discovery_pathway      | SL, RIPTAC-like, or both                                                                                                                                 |
### Quantitative measures discussed

- Genetic synergy (illustrative multiplicative model): expected viability = V_A × V_B; synergy = expected viability − V_AB. Use compatible control-normalized measurements; prefer original study scores.
- Dependency specificity: median gene effect in other cancers − median gene effect in selected cancer. Positive values indicate stronger relative dependency in selected cancer.
- Expression specificity: log2((tumour expression + epsilon)/(normal expression + epsilon)), using comparable measurement units and normalization.
- DC50: concentration required for 50% degradation under the reported assay conditions; Dmax: maximum measured degradation.
- Tumour abundance: median TPM across selected primary tumour samples.
- Tumour coverage: fraction of tumour samples exceeding the configured TPM threshold.
- Healthy fold change: median tumour expression divided by median corresponding healthy tissue expression.
- Systemic fold change: median tumour expression divided by the highest normal tissue median expression.
- Calculate abundance and coverage using Xena TPM, and fold changes using DESeq2-standardized counts on the appropriate linear scale.
- Dependency coverage: fraction of selected DepMap models satisfying the gene effect threshold.
- Pair co-expression: fraction of evaluated cancer models satisfying both target expression thresholds.

Use configurable pseudocounts for fold-change calculations and preserve missing values.

### Notes

Numerical ranking weights are not finalized. Do not interpret missing evidence as evidence of safety or novelty.

## Shared protein identifier resolution

[`tools/identifiers.py`](../tools/identifiers.py) exposes `resolve_targets(identifiers)` for any pipeline stage. It delegates individual lookups to [`tools/idmap.py`](../tools/idmap.py), which searches reviewed human UniProt records. The pair evidence stage wraps it with `resolve_evidence_targets()` to collect distinct source genes and index their results by original symbol.

`resolve_targets()` takes an iterable of gene symbols, aliases, or UniProt accessions and returns a list of dictionaries. Each input has one result in the same position, including failed lookups and repeated inputs.

| Result                          | Fields                                                                                                                                                                                                                    |
| ------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Every result                    | `query: str` preserves the submitted identifier, and `found: bool` indicates whether a UniProt record was selected.                                                                                                       |
| Resolved                        | `gene_symbol` and `gene_primary` give the resolved symbol. `uniprot_id` and `accession` give the same UniProt accession. `aliases` is a list of strings. `protein_name`, `hgnc_id`, and `ensembl_id` are strings or null. |
| No match                        | `found: false` with a `note` string.                                                                                                                                                                                      |
| Ambiguous                       | `found: false`, `ambiguous: true`, and an `alternatives` list of candidate accessions.                                                                                                                                    |
| Invalid input or lookup failure | `found: false` with an `error` string.                                                                                                                                                                                    |
| UniProt release                 | `uniprot_release` is a string or null when the response is parsed successfully.                                                                                                                                           |

Example return value with placeholder identifiers:

```json
[
  {
    "query": "GENE_ALIAS1",
    "found": true,
    "uniprot_release": "RELEASE_ID",
    "gene_symbol": "GENE_ID1",
    "gene_primary": "GENE_ID1",
    "uniprot_id": "UNIPROT_ID1",
    "accession": "UNIPROT_ID1",
    "aliases": ["GENE_ALIAS1", "GENE_ID1", "PROTEIN_NAME1"],
    "protein_name": "PROTEIN_NAME1",
    "hgnc_id": "HGNC_ID1",
    "ensembl_id": "ENSEMBL_ID1"
  },
  {
    "query": "GENE_ID2",
    "found": false,
    "uniprot_release": "RELEASE_ID",
    "ambiguous": true,
    "alternatives": ["UNIPROT_ID2", "UNIPROT_ID3"]
  }
]
```

## Project structure

Group modules by pipeline stage. Keep a source adapter in the stage that interprets its evidence, and keep shared identifier resolution and orchestration at the `tools/` level. Entries marked `Planned` describe future files or moves. Existing imports stay in service until their callers can migrate.

```
dualtarget/
  .gitignore
  app.py                  # Planned
  config.yaml             # Planned
  README.md               # Planned
  requirements.txt
  data/
    cancer_cohort_rules.tsv # Reviewed source labels used to build the cohort mapping
    *.parquet               # Locally generated preprocessing tables
    raw/
      CRISPR_scan.xlsx
      Model.csv
      genetic_safety_manual.csv
  docs/
    cancer_resolution.md
    cli.md
    pair_evidence.md
    safety_checker.md
    technical_spec.md
    workflow.md
    RIPTAC_like_pairs.md
    preprocess.md
  tools/
    identifiers.py        # Scanner-facing target resolution
    idmap.py              # Shared protein and disease resolver
    data_processors.py    # Preprocessing stages and CLI
    data_preprocess.py    # Existing inventory entry point
    adapters/
      safety.py           # Existing scanner-facing safety import
    pipeline.py           # Planned
    schemas.py            # Planned
    cancer_resolution/    # OncoTree and DepMap model selection
      cancer.py
      depmap.py
    pair_evidence/        # Evidence retrieval and protein-pair merging
      crispr.py
      seed.py             # Open Targets cancer-to-gene lookup
      synlethdb.py
      synergy.py
    specificity/
      xena.py
      depmap.py
      hpa.py
      features.py
    riptac/
      candidates.py
      classification.py
    spatial/
      localization.py
      coexpression.py
    safety/
      fetch_genetics.py   # Source queries and normalization
      judge.py            # Component scoring and genetic red flags
      run_for_targetcheckup.py
    degrader_search/      # Planned
      degraders.py
    literature/           # Planned
      literature.py
    ranking/              # Planned
      scoring.py
  tests/
    cancer_resolution/
      __init__.py
      test_cancer.py
      test_depmap.py
    pair_evidence/
      __init__.py
      smoke_mel_pipeline.py  # Opt-in live MEL integration tests
      test_crispr.py
      test_seed.py
      test_synlethdb.py
      test_synergy.py
    specificity/
      __init__.py
      test_specificity.py
      test_dependency.py
    spatial/
      __init__.py
      test_spatial.py
    riptac/
      __init__.py
      test_candidates.py
    fixtures/             # Planned
  tmp/
    AGENTS.md             # Local agent rules alongside temporary scripts
```
