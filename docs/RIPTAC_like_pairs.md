## Specificity, Dependency and Spatial Screening

### 1. Objectives

Build a unified protein feature database to support both synthetic lethality (SL) and RIPTAC-like pair discovery.

The database should enable:

- Identification of cancer-specific anchor candidates.
- Identification of cancer-dependent effector candidates.
- Specificity and dependency annotation of both proteins.
- Evaluation of protein expression and spatial compatibility.
- Identification of cancer models suitable for investigating candidate pairs.

Cancer specificity, cancer dependency and target safety are evaluated independently.

### 2. Source datasets

UCSC Xena supplies tumor and normal RNA expression and sample phenotypes. DepMap supplies cancer model metadata, CRISPR gene effects, and model RNA expression. The Human Protein Atlas supplies protein staining, quantitative CPTAC evidence, and subcellular localization. HGNC and GENCODE supply gene identifiers and biotypes, and OncoTree defines the cancer scope.


### 3. Data preprocessing

#### 3.1. Identifier harmonization

Use Ensembl gene ID as the primary gene identifier.

Maintain a centralized identifier mapping table containing:

- Ensembl gene ID.
- HGNC ID and approved gene symbol.
- Entrez gene ID.
- UniProt accession.
- Gene biotype.
- Alternative gene symbols.

Restrict the initial screening to protein-coding genes.

Retain original source identifiers and flag unresolved or ambiguous mappings. Do not automatically expand ambiguous gene-to-protein mappings into multiple candidates.


#### 3.2. Cancer type harmonization

Use the [cancer resolve tools](../tools/cancer_resolution) to create a cancer mapping table linking:

- User-input cancer names and aliases.
- Standard cancer identifiers.
- TCGA cancer types.
- TCGA adjacent normal sample groups.
- Corresponding GTEx healthy tissue groups.
- HPA cancer categories.
- DepMap cancer types and subtypes.

Manually review mappings where no appropriate normal tissue or cancer subtype counterpart exists.

The [preprocessing walkthrough](preprocess.md) lists detail information regarding the required downloads, reference checksums, commands, and the four output tables containing expression of cancer and healthy tissues, dependencies, etc.

### 4. Cancer specificity evaluation

#### 4.1. Sample grouping

For each cancer type, define the following sample groups:

1. TCGA primary tumor samples.
2. TCGA adjacent normal samples.
3. Corresponding GTEx healthy tissue samples.
4. All other available GTEx healthy tissue groups.

Exclude irrelevant sample types and unsupported tissue mappings.

TCGA adjacent normal samples and GTEx healthy tissue samples should be analyzed separately.

#### 4.2. Specificity metrics

Use TPM (transcripts per million) to calculate RNA abundance and tumor coverage.

Use DESeq2-standardized counts, converted to the appropriate linear scale, to calculate between-group expression fold changes.

Calculate the following metrics for each gene and cancer type:

| Metric | Definition |
|---|---|
| Tumor expression | Median tumor TPM |
| Tumor coverage | Fraction of tumor samples above the minimum TPM threshold |
| Healthy tissue expression | Median expression in the corresponding GTEx healthy tissue |
| Adjacent normal expression | Median expression in TCGA adjacent normal samples |
| Healthy fold change | Tumor median / corresponding healthy tissue median |
| Adjacent fold change | Tumor median / adjacent normal median |
| Maximum normal tissue expression | Highest median expression among normal tissue groups |
| Systemic fold change | Tumor median / maximum normal tissue median |
| Brain-excluded systemic fold change | Tumor median / maximum median among retained GTEx normal tissue groups |
| Highest-expressing normal tissue | Identity of the normal tissue with maximum median expression |

Apply a configurable pseudocount to stabilize fold-change calculations near zero. The pseudocount must be defined in the corresponding measurement scale.

Store TPM-based expression measurements separately from normalized-count-based measurements.

#### 4.3. Initial specificity criteria

| Parameter                            | Initial threshold |
| ------------------------------------ | ----------------: |
| Median tumor expression              |         >= 10 TPM |
| Tumor coverage                       |            >= 50% |
| Healthy tissue fold change           |              >= 4 |
| Systemic fold change                 |              >= 2 |
| Systemic fold change excluding brain |              >= 2 |

The thresholds are provisional screening parameters rather than experimentally validated RIPTAC requirements.

The median expression and coverage criteria are partially redundant when coverage is defined at the same TPM threshold. Retain both measurements but allow independent configuration.

Perform sensitivity analysis using different minimum expression and fold-change thresholds before finalizing the screening configuration.

#### 4.4. Specificity classification

Assign each gene a specificity property S:

- S = True: satisfies the configured specificity criteria.
- S = False: sufficient evidence is available, but criteria are not satisfied.
- S = Unknown: insufficient or incompatible evidence.

Missing expression values must not be interpreted as zero expression.

A positive specificity classification requires sufficient tumor samples and normal tissue reference coverage.

Additional specificity measurements are retained for ranking even when the binary specificity classification is negative.

Cancer specificity is not evidence of target safety.

For an explicitly mapped cancer originating outside the OncoTree CNS subtree, a gene can be flagged as a **BBB-dependent candidate** if it meets other criteria but fails the full systemic fold-change threshold. The ```is_bbb_dependent_candidate``` flag is separate from `is_specific` and indicates that the RNA classification depends on excluding the brain signal. The alternate assessment can be null if the required data or cancer origin are unavailable. Actual restriction by the blood–brain barrier requires independent evidence.

The alternate comparison excludes amygdala, anterior cingulate cortex, caudate, cerebellar hemisphere, cerebellum, cortex, frontal cortex, hippocampus, hypothalamus, nucleus accumbens, putamen, and substantia nigra. Spinal cord, peripheral nerve, and pituitary are retained by default. Use`--exclude-spinal-cord` when preprocessing to omit the spinal cord group too.

#### 4.5. Protein-level expression validation

Use HPA cancer IHC to assess whether the target protein is detectable in tumors.

Use HPA normal tissue IHC to identify:

- Highest normal tissue protein expression level.
- Normal tissues expressing the protein.
- Relevant expressing cell types.
- Reliability of expression evidence.

Classify protein evidence as:

| Status | Definition |
|---|---|
| Supported | Available protein expression evidence supports the RNA-based finding |
| RNA only | Protein-level evidence is missing or insufficient |
| Discordant | Protein evidence is inconsistent with the RNA-based finding |

Protein evidence is supplementary in the MVP and is not an automatic exclusion criterion.

Do not calculate quantitative fold changes from ordinal IHC measurements.

Optional CPTAC data may provide additional quantitative protein-level validation.

#### 4.6. Specificity module

##### External input and final output

The cohort API receives a resolved `Cancer` dictionary from `resolve_cancer()` and uses its `cancer_id` field, for example `{"cancer_id": "LUAD"}`. The per-target APIs also receive a target dictionary from `resolve_targets()` and use its `ensembl_id` field. All three APIs receive
`data_dir`, the directory containing the processor outputs.
[Cancer resolution](cancer_resolution.md) · [Target resolver format](technical_spec.md#shared-protein-identifier-resolution)

`build_specificity_features(cancer, data_dir)` returns a pandas DataFrame with one row per processed Ensembl gene for the selected cancer. Standard anchor selection uses `is_specific`. Candidates with `is_bbb_dependent_candidate=True` are available as a separate group for review. A cancer with no processed Xena cohort returns an empty DataFrame.

##### Data and reference inputs

| Input in `data_dir` | Type and required content | Use |
| --- | --- | --- |
| `cancer_specificity.parquet` | Rows keyed by `cancer_type` and `ensembl_id`, with TPM, coverage, normalized-count fold changes, and sample counts | Select the requested cohort and classify genes using the precomputed metrics. |
| `xena_preprocessing_audit.json` | JSON object with a `thresholds` dictionary | Supply the default RNA criteria and the TPM cutoff used to calculate coverage. |
| `cancer_cohort_mapping.json` | JSON object with `cancers` keyed by OncoTree code and `gtex_normal_sample_ids_by_tissue` keyed by tissue | Check normal tissue coverage and look up the HPA category and its scope. |
| `protein_expression_evidence.parquet` | Source rows with Ensembl IDs, measurement types, identity flags, cancer staining counts, and normal tissue IHC | Summarize protein evidence for the genes submitted by the cohort or per-target API. |

Expression preprocessing computes the fold changes from Xena DESeq2-normalized
counts. The specificity module reads those ratios and applies thresholds.
[Preprocessing walkthrough and examples](preprocess.md#4-check-the-outputs)

##### Data flow and module boundaries

| Order              | Module and function                                                                           | Input                                                                                             | Output and next consumer                                                                                                                               |
| ------------------ | --------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------ |
| 1                  | `tools/specificity/xena.py` · `load_specificity(cancer_id, data_dir, ...)`                    | OncoTree code, processed Xena metrics, cohort mapping, and audit defaults with optional overrides | Cohort DataFrame with the RNA decision, reason, and separate BBB-dependent flag. The cohort API passes Ensembl IDs from either candidate group to HPA. |
| 2                  | `tools/specificity/hpa.py` · `load_protein_expression(cancer_id, ensembl_ids, data_dir, ...)` | OncoTree code, selected Ensembl IDs, cohort mapping, and HPA evidence rows                        | Dictionary keyed by Ensembl ID. Each value contains contextual tumor staining and normal tissue evidence.                                              |
| 3                  | `tools/specificity/features.py` · `build_specificity_features(cancer, data_dir, ...)`         | Resolved [cancer](cancer_resolution.md#cancer) and processed data directory                       | Joins the HPA summaries onto the RNA rows by Ensembl ID and returns the DataFrame for anchor selection.                                                |
| Per-target RNA     | `tools/specificity/xena.py` · `assess_specificity(target, cancer, data_dir, ...)`             | Resolved target and [cancer](cancer_resolution.md#cancer), plus the same inputs as step 1         | One dictionary with RNA metrics, status, and reason. Missing identifiers or unavailable rows return an unknown assessment with a reason.               |
| Per-target protein | `tools/specificity/hpa.py` · `assess_protein_expression(target, cancer, data_dir, ...)`       | Resolved target and cancer, plus the same inputs as step 2                                        | One HPA evidence dictionary with the Ensembl ID and cancer code. This lookup can be used for any resolved target.                                      |

##### Record formats

`?` marks a field that can be null. The table names below describe the
returned shapes. The implementation uses pandas DataFrames and dictionaries.

| Record | Fields |
| --- | --- |
| RNA cohort row | `ensembl_id: str`, `cancer_type: str`, `gene_symbol: str?`, processed RNA metrics and sample counts, `coverage_tpm_threshold: float`, `is_specific: bool?`, `specificity_status: str`, `specificity_reason: str`, `is_bbb_dependent_candidate: bool?`, and `systemic_fc_excl_brain: float?`. The row also carries `specificity_tier` with the same value as `specificity_status`. |
| RNA target assessment | `ensembl_id: str?`, `cancer_id: str`, `is_specific: bool?`, `specificity_status: str`, `specificity_reason: str`. With a matching row, the dictionary includes the remaining RNA cohort fields and `source: str`. |
| HPA evidence dictionary | `protein_support: str`, `hpa_category: str?`, `hpa_category_scope: str?`, `hpa_tumor_sample_count: int?`, `hpa_tumor_detected_count: int?`, `hpa_highest_normal_level: str?`, `hpa_normal_ihc_row_count: int`, `hpa_expressing_normal_cells: list[dict]`, `hpa_symbol_discrepancy_count: int`. Each normal-cell entry includes tissue, cell type, staining level, reliability, and source. |
| Specificity feature row | The RNA cohort row plus `protein_support: str?` and `hpa_evidence: dict?`. Both HPA fields are null on rows skipped by the cohort HPA lookup. |

This mock feature row shows selected fields from the cohort DataFrame.

```json
{
  "ensembl_id": "ENSG00000000001",
  "cancer_type": "LUAD",
  "tumor_median_tpm": 28.0,
  "tumor_coverage": 0.71,
  "healthy_fold_change": 7.2,
  "systemic_fold_change": 2.8,
  "is_specific": true,
  "specificity_status": "specific",
  "specificity_reason": "criteria_met",
  "protein_support": "supported",
  "hpa_evidence": {
    "protein_support": "supported",
    "hpa_category": "lung cancer",
    "hpa_category_scope": "category_context",
    "hpa_tumor_sample_count": 12,
    "hpa_tumor_detected_count": 9
  }
}
```

##### Matching and evidence rules

- RNA status is `specific`, `not_specific`, or `unknown`. Unknown results
  retain a null flag with a reason, such as `insufficient_samples`,
  `incomplete_normal_reference`, or `no_processed_evidence`.
- Callers can override the minimum tumor median TPM, coverage fraction, fold
  changes, and sample count. Changing the per-sample TPM cutoff used for
  coverage requires rerunning expression preprocessing.
- The cohort API attaches HPA evidence to standard and BBB-dependent candidates. With the default
  minimum of three assessed tumors in the mapped HPA category, any detection
  is `supported` and zero detections is `discordant`. Missing or insufficient
  evidence is `rna_only`. HPA categories can span multiple cancer subtypes.
  Symbol discrepancies are counted for review. The RNA flag remains independent
  of the HPA status.

### 5. Cancer dependency evaluation

Use DepMap CRISPR gene effect data to evaluate cancer dependency. A **DepMap
model** is a laboratory model, typically a cancer cell line, with a unique `ModelID`. A **CRISPR gene-effect score** estimates how knocking out a gene affects growth or survival in that model.

For each gene and cancer type, calculate:

- Median CRISPR gene effect.
- Dependency coverage across relevant cancer models.
- Number of cancer models with available dependency measurements.
- Common essentiality status, where available.

**Dependency coverage** is the fraction of models with a measured gene-effect score that meet the configured cutoff.

Assign each gene a dependency property L:

- L = True: satisfies the configured dependency criteria.
- L = False: sufficient evidence is available, but criteria are not satisfied.
- L = Unknown: insufficient evidence.

Dependency thresholds must be specified in the screening configuration and reviewed using actual DepMap distributions.

Common essentiality is retained as supplementary evidence rather than an automatic exclusion criterion.

CRISPR knockout dependency is preliminary evidence of target vulnerability rather than proof that induced sequestration will produce the same biological effect.

#### 5.1. Module inputs and outputs

| Function | Input | Output and next consumer |
| --- | --- | --- |
| `tools/specificity/depmap.py` · `load_dependency(cancer_id, data_dir, ...)` | OncoTree code, `cancer_dependency.parquet`, and thresholds from `depmap_preprocessing_audit.json` or caller overrides | DataFrame keyed by `ensembl_id` and `cancer_type` with the cohort dependency evidence and nullable decision. |
| `tools/specificity/depmap.py` · `assess_dependency(target, cancer, data_dir, ...)` | Resolved target with an Ensembl ID and a resolved cancer | One dependency assessment dictionary. Missing target or cohort coverage returns an unknown decision with a reason. |
| `tools/specificity/features.py` · `build_protein_features(cancer, data_dir, ...)` | Resolved cancer and the specificity, HPA, and DepMap inputs | Cohort feature DataFrame joined by Ensembl ID and cancer code. It retains genes with evidence for either role. |

`dependency_status` is `dependent`, `not_dependent`, or `unknown`. The corresponding `is_dependent` field is a nullable Boolean. Each measured row retains `median_gene_effect`, `dependency_coverage`, `measured_model_count`, `selected_model_count`, and the comparison against other model gene effects. The recorded defaults require **at least three measured models, median effect at most −0.5, and at least half of measured models at or below −0.5**. Changing the effect cutoff recalculates coverage from the processed model matrix. Common essentiality remains null in the current source snapshot.

### 6. Spatial compatibility and co-expression

#### 6.1. Subcellular localization

Use the HPA subcellular localization dataset as the primary source.

For each protein, retain:

- Annotated subcellular compartments.
- Localization evidence reliability.
- GO cellular component identifiers.
- Relevant cell model information, where available.

Evaluate the compatibility between the annotated compartments of two proteins.

| Spatial score | Interpretation                                      |
| ------------: | --------------------------------------------------- |
|             3 | Experimental proximity or co-distribution evidence  |
|             2 | Exact shared specific compartment                   |
|             1 | Shared broad or potentially overlapping compartment |
|             0 | No observed overlap                                 |
|       Unknown | Insufficient localization evidence                  |

For the MVP, shared compartments are evaluated from HPA annotations. Higher-level experimental proximity evidence is for future development.

Spatial compatibility is a ranking criterion unless an explicit exclusion rule is defined.

#### 6.2. Cancer cell model co-expression

Use DepMap RNA expression data to examine protein pairs in relevant cancer cell models.

- **Co-expression coverage** (`coexpression_coverage`) is the fraction of models with RNA measurements for both genes in which both genes meet their expression cutoffs. A model with both measurements enters the calculation even if one gene is below its cutoff.
- **Co-expression plus effector dependency** (`joint_coverage`) is the fraction of models with all three measurements in which both genes meet their RNA cutoffs and the effector meets its CRISPR gene-effect cutoff in the same model.

In the LUAD screening example, **SOX4** meets the RNA specificity criteria for an anchor, **PCYT1A** meets the dependency criteria for an effector, and HPA lists both proteins in the nucleoplasm. Both genes met their RNA cutoffs in **66 of 87** models with both RNA measurements. Of the **51** models that also had a PCYT1A gene-effect score, **35** met all three cutoffs. A coverage field is null when no selected model has the measurements needed for that calculation.

Use these results to rank candidates and identify potential experimental models.

The default RNA cutoff is 10 TPM for each gene. The default effector cutoff comes from the DepMap preprocessing audit. All three cutoffs can be overridden.

DepMap model-level co-expression does not establish single-cell co-expression.

#### 6.3. Module inputs and outputs

| Function                                                                                             | Input                                                                                                                      | Output and next consumer                                                                                                                                 |
| ---------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `tools/spatial/localization.py` · `load_localization(ensembl_ids, data_dir)`                         | Stable Ensembl IDs and `protein_expression_evidence.parquet`                                                               | Dictionary keyed by Ensembl ID. Each evidence entry includes compartment, main/additional/extracellular role, reliability, GO ID if present, and source. |
| `tools/spatial/localization.py` · `assess_spatial_codistribution(target_a, target_b, data_dir, ...)` | Two resolved targets and local HPA evidence. A caller can also supply a batch result from `load_localization()`.           | Dictionary with `spatial_score`, `spatial_match`, `shared_compartments`, `broad_compartments`, and both proteins' localization evidence.                 |
| `tools/spatial/coexpression.py` · `assess_coexpression(anchor, effector, cancer, data_dir, ...)`     | Resolved targets in anchor–effector order, cancer, selected model IDs, and model expression and gene-effect Parquet matrices | Dictionary with coverage fractions, counts of models with the required measurements, and IDs of models meeting the cutoffs. |



### 7. RIPTAC-like pair generation

#### 7.1. Candidate pools

Construct two independent candidate pools:

- Anchor pool A: proteins satisfying S = True.
- Effector pool E: proteins satisfying L = True.

Generate candidate anchor–effector orientations:

P = {(a, e) | a in A, e in E, a != e}

No existing protein–protein interaction or synthetic lethality evidence is required.

Evaluate both S and L for every protein.

#### 7.2. Biological tier classification

| Tier        | Anchor | Effector |
| ----------- | ------ | -------- |
| 1 — Highest | S + L  | S + L    |
| 2           | S      | S + L    |
| 2           | S + L  | L        |
| 3 — Basic   | S      | L        |

Each eligible orientation must contain a specific anchor and a distinct dependent effector.

If both proteins satisfy S and L, evaluate both possible anchor–effector orientations.

Do not interpret an unknown property as a confirmed negative property. Assign provisional tiers when additional evidence is missing.

#### 7.3. Candidate ranking

Rank pairs using the following order:

1. Biological tier.
2. Spatial compatibility.
3. Anchor specificity.
4. Effector dependency strength.
5. Cancer model co-expression.
6. Tumor coverage.
7. Supporting protein expression evidence.

Avoid introducing an arbitrarily weighted composite score in the MVP.

#### 7.4. Safety screening

Apply the mechanism-specific safety rules defined in the main workflow.

- SL pathway: both targets must satisfy the configured safety rule.
- RIPTAC-like pathway: the eligible anchor must satisfy the configured safety rule.
- For pairs with two eligible anchor orientations, evaluate each orientation independently.

Cache target safety results to avoid repeated queries for the same target.

No additional effector safety flag or exclusion rule is introduced.

Complete the applicable safety assessment before searching molecular glues, PROTACs and induced-proximity literature.

Passing target-level safety screening does not establish combination or compound-level safety.

#### 7.5. Module inputs and outputs

| Order | Function | Input | Output and next consumer |
| --- | --- | --- | --- |
| 1 | `tools/riptac/candidates.py` · `identify_anchors(features)` and `identify_effectors(features)` | The gene-level DataFrame from `build_protein_features()` | Independent pools with confirmed RNA specificity for anchors and confirmed DepMap dependency for effectors. The standard anchor pool uses `is_specific`. The separate BBB flag remains available for review in the gene-level features. |
| 2 | `tools/riptac/candidates.py` · `candidate_targets(ensembl_ids, data_dir)` | Pooled Ensembl genes and the processed gene crosswalk | A dictionary mapping genes to unique UniProt accessions. The run reports how many role candidates lacked a unique accession. |
| 3 | `tools/riptac/candidates.py` · `generate_riptac_pairs(anchors, effectors, cancer_id)` | Both pools with their protein identifiers and the resolved OncoTree code | A stream of distinct anchor–effector orientations. `pair_id` is the two sorted UniProt accessions joined by `:`. `orientation_id` contains the cancer code and ordered accessions, for example `LUAD:P12345>Q67890`. |
| 4 | `tools/riptac/classification.py` · `classify_riptac_tier(anchor, effector)` | The two role records with their nullable specificity and dependency flags | `biological_tier` and `biological_tier_provisional`. The tier counts confirmed additional properties. A provisional tier preserves the possibility of promotion if an unknown property is confirmed later. |
| 5 | `tools/riptac/candidates.py` · `rank_riptac_pairs(cancer, data_dir, ...)` | Resolved cancer, processor output directory, and optional thresholds and result limit | A JSON-compatible dictionary with role pool counts, the number of orientations considered, and ranked `pairs` for anchor safety assessment. Each row carries the two target records, identifiers, tier, spatial and co-expression results, and `anchor_safety_status: "not_run"`. |

Ranking uses the order in section 7.3. Within a tier, a confirmed decision comes before a provisional one. Anchor specificity compares the full systemic fold change before the matched-healthy fold change, and effector strength uses median gene effect. The generator ranks spatial compatibility for the full orientation stream and evaluates co-expression for the shortlist, including every orientation tied at the shortlist boundary. That preserves the ranking order while avoiding a separate DepMap matrix read for every possible pair.

Run the local screening example from the project root with the processed tables available.

```sh
python -m tools.riptac.candidates LUAD --limit 10
```

The command prints a report that can be saved as JSON. Its candidate rankings are the handoff to anchor safety assessment.

### Citation
1. **Shraim et al. (2025). [ImmunoTar—integrative prioritization of cell surface targets for cancer immunotherapy](https://doi.org/10.1093/bioinformatics/btaf060).** _Bioinformatics_, 41(3), btaf060.
