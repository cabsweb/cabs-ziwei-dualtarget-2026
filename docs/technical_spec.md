# Technical specification

This specification records the current cancer-resolution, pair-evidence, and RIPTAC-like ranking interfaces. It also tracks planned downstream work.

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
| `SourceReference` | `source_database: str` and nullable string fields `source_version`, `source_record_id`, `pmid_doi`, `seed_gene`, and `seed_disease_id`. SynLethDB references can also carry `partner_gene: str` or null. |
| `EvidenceRecord` | `gene_a`, `gene_b`, `evidence_type`, and `cancer_match` are strings. Nullable strings are `reported_cancer`, `cell_line`, `depmap_id`, and `score_method`. Nullable floats are `synergy_score`, `confidence_score`, `p_value`, and `fdr`. Also contains `references: list[SourceReference]` and may include `experiment_id: str`, `evidence_sources: list[str]`, or `cell_lines: list[dict]` with the original label, nullable DepMap ID, and nullable OncoTree code for each line. |
| Target resolution | The [shared protein resolver record](#shared-protein-identifier-resolution). Resolved records use `uniprot_id` and nullable `hgnc_id` and `ensembl_id`. |
| `TargetPair` | `pair_id: str` joins the two sorted UniProt accessions with `:`. Also contains `cancer_id: str`, resolved target dictionaries `target_a` and `target_b`, and `evidence: list[EvidenceRecord]`. |
| Ranked SL pair | Extends `TargetPair` with `cancer_context` containing `tier`, `cell_line_status`, `matched_evidence`, `partner_associations`, and nullable `best_partner_association_score`. When expression assessment is enabled, `expression_specificity` contains both target assessments and nullable `both_targets_specific`. |
| `UnresolvedPair` | `gene_a: str`, `gene_b: str`, `evidence: list[EvidenceRecord]`, `target_resolutions: dict[str, dict]` keyed by original source symbol, and `reason` (`unresolved_target` or `same_protein`). |

The OncoTree `cancer_id` scopes the search. The Open Targets `seed_disease_id` records where a seed came from. The evidence field `reported_cancer` preserves the source's own cancer annotation. The current adapters emit `direct` or `indirect` for `cancer_match`. The broader evidence contract also allows `unknown`.

A–B and B–A represent the same unordered pair. Merge observations with matching context and measurements only when a versioned source record or explicit experiment ID links them. Preserve separate experiments and their references.

### Downstream records

| Record                | Fields                                                                                                                                                                                                                                                 |
| --------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| Target safety         | target_id, safety_score, red_flags, safety_status, evidence_status, findings, severity, evidence_source, reference, exclusion_reason |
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
| RIPTAC orientation    | pair_id, orientation_id, cancer_id, anchor_id, effector_id, anchor, effector, biological_tier, biological_tier_provisional, spatial, coexpression, anchor_safety_status |

A compound may have multiple targets and activity measurements. Distinguish E3 recruiters from degraded substrates.  Use UniProt accessions as target identifiers and Ensembl IDs for expression dataset lookups.

The unordered `pair_id` joins the two sorted UniProt protein accessions with `:`. The `orientation_id` records the cancer and the ordered anchor and effector, such as `LUAD:P12345>Q67890`. The two directions can share a `pair_id` and carry different evidence.

## Functions

### Implemented cancer-resolution and pair-evidence functions

| Module and function                                                                                                                                              | Input                                                                                                                                | Output                                                                                                                                |
| ---------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------ | ------------------------------------------------------------------------------------------------------------------------------------- |
| [`tools/cancer_resolution/cancer.py`](../tools/cancer_resolution/cancer.py) · `resolve_cancer(query, catalog)`                                                   | Cancer name or OncoTree code, plus the versioned OncoTree catalog                                                                    | `CancerResolution`. Resolve the cancer before selecting models or searching for evidence.                                             |
| [`tools/cancer_resolution/depmap.py`](../tools/cancer_resolution/depmap.py) · `find_cell_models(cancer, model_csv)`                                              | Resolved `Cancer` and a CSV path. DepMap metadata requires `ModelID`, `OncotreeCode`, and `CellLineName`.                            | Tuple of `list[CellModel]` and `SourceReport`.                                                                                        |
| [`tools/SL_pair/crispr.py`](../tools/SL_pair/crispr.py) · `search_combinatorial_crispr(cancer, cell_models, workbook)`                                           | Resolved `Cancer`, selected models, and a path to the CRISPR workbook                                                                | `SourceResult` with one evidence observation per qualifying pair and screened cell line.                                              |
| [`tools/SL_pair/seed.py`](../tools/SL_pair/seed.py) · `find_seed_genes(cancer, *, limit=5)`                                                                      | Resolved `Cancer` and optional positive limit                                                                                        | Ranked list of seed tuples. An unmatched or ambiguous disease yields an empty list.                                                   |
| [`tools/SL_pair/synlethdb.py`](../tools/SL_pair/synlethdb.py) · `search_synlethdb(cancer, cell_models, *, seed_lookup=None)`                                     | Resolved `Cancer`, a model list that may be empty, and an optional callable accepting the cancer and yielding seed tuples            | `SourceResult` with partner evidence and seed provenance. By default it calls `find_seed_genes()`.                                    |
| [`tools/identifiers.py`](../tools/identifiers.py) · `resolve_targets(identifiers)`                                                                               | Iterable of gene symbols, aliases, or UniProt accessions                                                                             | List of resolver dictionaries in the original input order.                                                                            |
| [`tools/SL_pair/synergy.py`](../tools/SL_pair/synergy.py) · `resolve_evidence_targets(evidence_records)`                                                         | Combined `list[EvidenceRecord]` from both adapters                                                                                   | `dict[str, dict]` mapping original source symbols to resolver records, including failures.                                            |
| [`tools/SL_pair/synergy.py`](../tools/SL_pair/synergy.py) · `merge_synergy(cancer_id, evidence_records, resolved_targets)`                                       | OncoTree code, combined evidence, and the symbol-keyed resolver mapping                                                              | Tuple of `list[TargetPair]` and `list[UnresolvedPair]`.                                                                               |
| [`tools/SL_pair/seed.py`](../tools/SL_pair/seed.py) · `load_disease_associations(disease_id)`                                                                    | Open Targets disease ID from seed provenance                                                                                         | Positive direct association scores indexed by Ensembl gene ID and case-folded approved symbol, or null if the disease is unavailable. |
| [`tools/SL_pair/cancer_context.py`](../tools/SL_pair/cancer_context.py) · `rank_sl_pairs(cancer, cell_models, pairs, *, association_lookup=None, data_dir=None)` | Resolved cancer, DepMap models, merged SL pairs, optional Open Targets lookup override, and optional Xena processor output directory | Ranked SL pairs with cancer-context assessments and, when requested, tumor-to-normal expression assessments.                          |

SynLethDB partner responses provide reported cell lines and evidence source labels. The adapter retains the source annotations and references and maps uniquely identified cells to DepMap models. The ranker checks those models against the query cancer and its OncoTree descendants. Its tiers, in priority order, are matched experimental, matched computational, other matched evidence, positive direct Open Targets partner association, and no positive partner association established. The fallback runs only for pairs without a matched model and caches each disease lookup for the ranking call. Missing or failed lookups retain the pair and preserve the available status information. [SL evidence and ranking](SL_pair.md#cancer-context-ranking)

With `data_dir`, the ranker loads the query cancer's classified Xena cohort once and assesses both targets by Ensembl ID. Within each cancer-context tier, pairs with `both_targets_specific=True` come first. A measured failure for either target yields `False`. An unresolved decision yields null. The highest partner association score and then pair ID break remaining ties. Without `data_dir`, the ranker sorts by cancer-context tier, partner score, and pair ID. [Expression handoff](SL_pair.md#tumor-to-normal-expression-within-each-tier)

The planned `search_target_pairs(cancer_query)` orchestration function will assemble `query`, `resolution`, `cell_models`, `pairs`, `unresolved_pairs`, and `sources`. The `sources` mapping will use `depmap`, `crispr`, and `synlethdb` keys. Its reports may also use `not_run` for sources that were skipped. See the [cancer-resolution guide](cancer_resolution.md) and [pair-evidence guide](SL_pair.md).

### Implemented SL safety screen

`tools.safety.screen.screen_sl_safety(pairs, disease=None)` receives ranked SL pairs and an optional disease record. It evaluates both targets with `assess_target_safety()` and reuses each UniProt accession's assessment for that call. It returns `eligible_pairs` and `excluded_pairs` in input order within each list. Each pair retains its original evidence and a `safety` record with both assessments, the nullable 0–10 pair score, target-attributed red flags, and a nullable exclusion reason. Only a returned genetic red flag on either target excludes the pair. [SL safety screen contract](safety_checker.md#sl-pair-safety-screen)

Both safety screens accept an optional `phewas` configuration. `tools/safety/phewas.py` normalizes directional burden tests from the Genebass and All by All APIs and the indexed local AZ archive. Eligible adverse associations contribute affected organ systems to the configurable PheWAS penalty. The runner subtracts that penalty from the baseline score and retains phenotype evidence states, source coverage, and unscored findings. [Supplemental PheWAS setup and contract](safety_checker.md#supplemental-gene-level-phewas)

### Implemented RIPTAC-like functions

| Stage | Entry points | Data passed to the next stage |
| --- | --- | --- |
| Preprocessing | `preprocess_expression()`, `preprocess_dependency()` | Local Parquet tables with RNA expression, dependency, and related cohort evidence. Parquet is a column-oriented file format. |
| Gene assessment | `assess_specificity()`, `assess_dependency()`, `assess_protein_expression()`, `build_specificity_features()`, `build_protein_features()` | Gene-level features with nullable decisions. A null decision means the required evidence was unavailable or insufficient. |
| Candidate generation | `identify_anchors()`, `identify_effectors()`, `generate_riptac_pairs()`, `classify_riptac_tier()` | Directed records linking a tumor-specific anchor to a distinct protein with measured cancer dependency. |
| Pair assessment and ranking | `assess_spatial_codistribution()`, `assess_coexpression()`, `rank_riptac_pairs()` | Ranked orientations with shared cell compartments and model coverage. Model coverage reports the fraction of evaluable laboratory models that meet the relevant cutoffs. The joint measure requires both RNA values and a measured effector gene effect. |
| Anchor safety screening | `tools.safety.screen.screen_riptac_safety(orientations, disease=None)` | Eligible and excluded orientations with anchor assessments, nullable 0–10 anchor-derived safety scores, and exclusion reasons. Only anchor red flags exclude an orientation. |

The ranked report includes pool sizes, the count of orientations considered, and the returned shortlist. It sets `anchor_safety_status` to `not_run`. Pass its `pairs` list to the anchor safety screen as a separate step. [Module contracts](RIPTAC_like_pairs.md#74-module-inputs-and-outputs) · [CLI](cli.md#riptac-like-pair-generation)

### Implemented eligible-pair merge and degrader search

| Module and function | Input | Output |
| --- | --- | --- |
| `tools.pipeline.merge_candidate_pairs(eligible_pairs, eligible_orientations)` | The eligible record lists from the SL and RIPTAC-like safety screens | Merged candidates keyed by `cancer_id` and unordered `pair_id` |
| `tools.pipeline.search_candidate_degraders(eligible_pairs, eligible_orientations, *, raw_dir="data/raw", crosswalk=None)` | The same eligible lists and optional paths to local exports and the annotated HGNC crosswalk | Degrader search report |
| `tools.degrader_search.degraders.load_degrader_catalog(raw_dir, *, crosswalk=None)` | Local export directory, optional annotated HGNC crosswalk path, and optional `dual_target_degraders.csv` beside the raw directory | Catalog with `compounds`, `by_target`, and `sources` mappings |
| `tools.degrader_search.degraders.find_degraders(target, catalog)` | Resolved target dictionary and loaded catalog | Target lookup result |
| `tools.degrader_search.degraders.classify_coverage(result_a, result_b)` | Two target lookup results | `both`, `one`, `neither`, or `unknown` |
| `tools.degrader_search.degraders.find_dual_degraders(result_a, result_b)` | Two target lookup results | List of records with `compound_id`, `target_ids`, `evidence` keyed by target accession, and `evidence_basis` (`curated_reference` or `target_specific_measurements`) |

| Record | Fields passed between modules |
| --- | --- |
| Merged candidate | `cancer_id`, `pair_id`, `target_a`, `target_b`, `discovery_pathway`, `sl_pairs`, `riptac_orientations` |
| Target lookup result | `target_id`, `status` (`matched`, `no_match`, or `unknown`), and `matches` keyed by compound ID |
| Degrader search report | `pairs` extends each merged candidate with `coverage`, `compound_ids_a`, `compound_ids_b`, and `dual_degraders`. `targets` maps accessions to lookup results, `compounds` maps compound IDs to compound records, and `sources` maps input names to source status records. |

[Degrader search guide](degrader_search.md) · [Workflow](workflow.md#search-existing-degraders)

### Implemented conjugation literature search

| Module and function | Input | Output |
| --- | --- | --- |
| [`tools/pipeline.py`](../tools/pipeline.py) · `search_candidate_literature(degrader_report, ...)` | Report returned by `search_candidate_degraders()` | Searches pairs with `coverage == "both"` through the literature module. |
| [`tools/literature/literature.py`](../tools/literature/literature.py) · `search_literature(degrader_report, ...)` | Degrader report, optional `pair_ids` or pair limit, result limit, compound-keyed SMARTS overrides, and optional HTTP session | Separate JSON-compatible report with the eligible and searched counts and `pairs` containing publication evidence, reaction references, and query status. |

[Literature search guide](literature_search.md)

### Downstream and planned functions

| Function                      | Input                                       | Output                                                                          |
| ----------------------------- | ------------------------------------------- | ------------------------------------------------------------------------------- |
| search_sl_benchmark           | Cancer                                      | Supplementary labelled pairs                                                    |
| search_paralog_benchmarks     | Cancer                                      | Supplementary genetic interaction records                                       |
| assess_target_safety          | Target, optional disease                    | Component scores, screening status, genetic red flags and supporting evidence   |
| classify_maturity             | Literature evidence                         | Prior research status                                                           |
| assess_compound_availability  | Compound                                    | Known structure, supplier or reported synthesis                                 |
| classify_candidates           | Pair evidence                               | Categories A–G (see workflow.md)                                                |
| `tools/ranking/scoring.py` · `rank_pairs(degrader_report)` | Report from `search_candidate_degraders()` | Candidates sorted by their best assessment. Each SL record and RIPTAC-like orientation retains its own component values, weighted score, assessed weight, and provisional status. |
| run_screen                    | Cancer query                                | Final report with source references                                             |

Execution order:

- SL pathway flow goes from cancer resolution through evidence retrieval and pair merging to cancer-context ranking, with optional tumor-to-normal expression priority within each tier. Ranked pairs feed the SL safety screen. Eligible pairs can continue to planned downstream stages.
- RIPTAC-like pathway flow goes from cancer resolution through specificity and dependency assessment, role selection, directed pair generation, and orientation ranking. The shortlist feeds the anchor safety screen.
- Shared downstream pathway: merge eligible candidates → degrader lookup → classification, ranking and pair reporting.
- Standalone conjugation review: user selects fully covered `pair_id` values from the pair report → search against the saved degrader report → write a separate reaction evidence report.

The downstream workflow places safety assessment before degrader lookup in both pathways.


## Variables and evidence definitions

| Variable               | Meaning                                                                                                                                                  |
| ---------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------- |
| synergy_score          | Source-specific measured genetic or pharmacological interaction                                                                                          |
| confidence_score       | Credibility of evidence; not necessarily synergy strength                                                                                                |
| evidence_type          | Direct double perturbation, inferred dependency, pharmacological synergy, prediction                                                                     |
| cancer_match           | Direct, indirect, unknown                                                                                                                                |
| safety_score           | Available baseline component points normalized to 0–10, less the PheWAS penalty, floored at zero. A target score is null when all baseline components are unavailable. The SL pair score is the lower target score when both scores are available. |
| evidence_status        | Sufficient when the three baseline components and conclusive PheWAS evidence are available without reported evidence gaps or assessment errors. SL pairs require sufficient evidence for both targets. RIPTAC-like orientations inherit the anchor’s status. |
| red_flags              | Harmful genetic associations meeting the lethal-phenotype and significance criteria                                                                      |
| safety_status          | Concern identified, no concern identified, insufficient evidence                                                                                         |
| coverage               | Both, one, neither, unknown                                                                                                                              |
| modality               | Molecular glue, PROTAC, LYTAC, AUTOTAC, ATTEC, or AUTAC in the current catalog. Compounds can carry multiple source modalities.                             |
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

The current beta uses the weights and normalization in [Pair scoring](workflow.md#pair-scoring). Do not interpret missing evidence as evidence of safety or novelty.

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
    dual_target_degraders.csv # Curated dual-target evidence
    *.parquet               # Locally generated preprocessing tables
    raw/
      CRISPR_scan.xlsx
      Model.csv
      genetic_safety_manual.csv
  docs/
    cancer_resolution.md
    cli.md
    degrader_search.md
    literature_search.md
    SL_pair.md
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
    pipeline.py           # Eligible candidate merge, degrader search, and literature entry
    schemas.py            # Planned
    cancer_resolution/    # OncoTree and DepMap model selection
      cancer.py
      depmap.py
    SL_pair/              # SL evidence retrieval, merging, and ranking
      crispr.py
      cancer_context.py   # Cancer-context tiers and within-tier expression rank
      seed.py             # Open Targets seeds and disease associations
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
      phewas.py           # Supplemental burden sources and association scores
      judge.py            # Component scoring and genetic red flags
      run_for_targetcheckup.py
      screen.py           # SL pair and RIPTAC-like anchor safety screens
    degrader_search/      # Local MolGlueDB and TPDdb search
      degraders.py
    literature/           # Conjugation literature and reaction precedents
      literature.py
    ranking/
      scoring.py          # Weighted assessments and final pair order
    web/
      static/             # Javascript styles and settings
      app.py
      cloud_data.py
      jobs.py
      requirements.py     # Streamlit dependencies
      streamlit_app.py    # Streamlit deployment setup
  tests/
    cancer_resolution/
      __init__.py
      test_cancer.py
      test_depmap.py
    SL_pair/
      __init__.py
      smoke_mel_pipeline.py  # Opt-in live MEL integration tests
      test_cancer_context.py
      test_crispr.py
      test_seed.py
      test_synlethdb.py
      test_synergy.py
    safety/
      __init__.py
      test_phewas.py
      test_safety.py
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
    literature/
      __init__.py
      test_literature.py
    fixtures/             # Planned
  tmp/
    AGENTS.md             # Local agent rules alongside temporary scripts
```
