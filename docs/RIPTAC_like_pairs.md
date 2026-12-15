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

### 2. Essential datasets (in data/raw)

#### 2.1. UCSC Xena — Cancer specificity

Source: TCGA TARGET GTEx cohort, UCSC Toil RNA-seq Recompute Hub.

| Dataset | Filename | Application |
|---|---|---|
| RSEM TPM | `TcgaTargetGtex_rsem_gene_tpm.gz` | Tumor RNA abundance and expression coverage |
| DESeq2-standardized expected counts | `TCGA-GTEx-TARGET-gene-exp-counts.deseq2-normalized.log2.gz` | Tumor–normal expression fold changes |
| Phenotype metadata | `TcgaTargetGTEX_phenotype.txt.gz` | Sample classification and tissue mapping |
| Gene annotation | GENCODE v23 annotation / probeMap | Gene identifier mapping and protein-coding gene selection |

References:

- [UCSC Xena Toil Hub](https://xenabrowser.net/datapages/?host=https%3A%2F%2Ftoil.xenahubs.net)
- [Tumor–normal comparison documentation](https://ucsc-xena.gitbook.io/project/how-do-i/tumor-vs-normal)

#### 2.2. Human Protein Atlas — Protein expression and localization

| Dataset | Filename | Application |
|---|---|---|
| Normal tissue protein expression | `normal_ihc_data.tsv.zip` | Normal tissue and cell-type protein expression |
| Cancer protein expression | `cancer_data.tsv.zip` | Tumor protein expression validation |
| Subcellular localization | `subcellular_location.tsv.zip` | Spatial compatibility screening |

Additional recommended datasets, not mandatory for MVP:

- `cancer_cptac.tsv.zip`: quantitative tumor–normal protein fold changes.
- `proteinatlas.tsv.zip`: supplementary gene and protein annotations.

Use local datasets for large-scale screening and the HPA API for detailed information about shortlisted candidates.

References:

- [HPA downloads](https://www.proteinatlas.org/about/download)
- [HPA programmatic access](https://www.proteinatlas.org/about/help/dataaccess)

#### 2.3. DepMap — Cancer dependency and co-expression

| Dataset                | Filename                                             | Application                                      |
| ---------------------- | ---------------------------------------------------- | ------------------------------------------------ |
| CRISPR gene effect     | `CRISPRGeneEffect.csv`                               | Cancer dependency strength and coverage          |
| Model metadata         | `Model.csv`                                          | Cancer cell model classification                 |
| RNA expression         | `OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv` | Cancer model expression and co-expression        |


The RNA expression filename may differ between DepMap releases.

Additional recommended datasets:

- `CRISPRGeneDependency.csv`
- `CRISPRInferredCommonEssentials.csv`

Use consistent versions of expression, dependency and model metadata.

Reference: [DepMap data portal](https://depmap.org/portal/data_page/).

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
#### Table 1 — `normal_tissue_expression`

One record per gene per normal tissue.

|Field|Type|
|---|---|
|`ensembl_id`|String|
|`tissue_id`|String|
|`tissue_name`|String|
|`median_tpm`|Float|
|`p90_tpm`|Float|
|`sample_count`|Integer|
|`source`|String|

This table is independent of cancer type and can be reused across all searches.

#### Table 2 — `cancer_specificity`

One record per gene per cancer type.

|Field|Type|
|---|---|
|`ensembl_id`|String|
|`gene_symbol`|String|
|`cancer_type`|String|
|`tumor_median_tpm`|Float|
|`tumor_sample_count`|Integer|
|`adjacent_normal_median_tpm`|Float / Null|
|`healthy_normal_median_tpm`|Float / Null|
|`adjacent_fold_change`|Float / Null|
|`healthy_fold_change`|Float / Null|
|`max_normal_tissue_tpm`|Float|
|`max_normal_tissue_name`|String|
|`systemic_fold_change`|Float|
|`tumor_coverage`|Float|
|`specificity_tier`|Enum|
|`is_specific`|Boolean / Null|

This is the primary table used by the screening workflow.

#### Table 3 — `protein_expression_evidence`

One record per gene, tissue or cancer type, and evidence source.

|Field|Type|
|---|---|
|`ensembl_id`|String|
|`tissue_or_cancer_type`|String|
|`cell_type`|String / Null|
|`measurement_type`|Enum|
|`expression_level`|String / Null|
|`protein_log2_fc`|Float / Null|
|`adjusted_pvalue`|Float / Null|
|`sample_count`|Integer / Null|
|`reliability`|String / Null|
|`source`|String|

#### Table 4 — `cancer_model_expression`

One record per gene per DepMap model, or an equivalent expression matrix.

|Field|Type|
|---|---|
|`ensembl_id`|String|
|`model_id`|String|
|`cancer_type`|String|
|`expression_tpm`|Float|
|`source_release`|String|

This table supports pair-level co-expression analysis.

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

#### 3.3. Memory-efficient processing

The MVP should run on a computer with 16 GB RAM and a conventional CPU.

Processing requirements:

- Read compressed expression matrices directly.
- Process approximately 500–1,000 genes per chunk.
- Process TPM and DESeq2-standardized datasets separately.
- Match samples using sample identifiers, not column positions.
- Calculate gene-level statistics before merging datasets.
- Save processed tables in Parquet format.
- Use DuckDB or Pandas to query processed data.
- Avoid loading complete Xena expression matrices simultaneously.

Verify the transformation and pseudocount used by each source before converting expression values to their linear scale.

For Xena TPM:

TPM = 2^x - 0.001

For DepMap Log2(TPM+1):

TPM = 2^x - 1

The DESeq2-standardized dataset transformation must be verified from its metadata before calculating fold changes.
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

Use TPM to calculate RNA abundance and tumor coverage.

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
| Highest-expressing normal tissue | Identity of the normal tissue with maximum median expression |

Apply a configurable pseudocount to stabilize fold-change calculations near zero. The pseudocount must be defined in the corresponding measurement scale.

Store TPM-based expression measurements separately from normalized-count-based measurements.

#### 4.3. Initial specificity criteria

| Parameter | Initial threshold |
|---|---:|
| Median tumor expression | >= 10 TPM |
| Tumor coverage | >= 50% |
| Healthy tissue fold change | >= 4 |
| Systemic fold change | >= 2 |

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

### 5. Cancer dependency evaluation

Use DepMap CRISPR gene effect data to evaluate cancer dependency.

For each gene and cancer type, calculate:

- Median CRISPR gene effect.
- Dependency coverage across relevant cancer models.
- Number of cancer models with available dependency measurements.
- Common essentiality status, where available.

Dependency coverage is the fraction of evaluated models satisfying the configured gene effect threshold.

Assign each gene a dependency property L:

- L = True: satisfies the configured dependency criteria.
- L = False: sufficient evidence is available, but criteria are not satisfied.
- L = Unknown: insufficient evidence.

Dependency thresholds must be specified in the screening configuration and reviewed using actual DepMap distributions.

Common essentiality is retained as supplementary evidence rather than an automatic exclusion criterion.

CRISPR knockout dependency is preliminary evidence of target vulnerability rather than proof that induced sequestration will produce the same biological effect.
### 6. Spatial compatibility and co-expression

#### 6.1. Subcellular localization

Use the HPA subcellular localization dataset as the primary source.

For each protein, retain:

- Annotated subcellular compartments.
- Localization evidence reliability.
- GO cellular component identifiers.
- Relevant cell model information, where available.

Evaluate the compatibility between the annotated compartments of two proteins.

| Spatial score | Interpretation |
|---:|---|
| 3 | Experimental proximity or co-distribution evidence |
| 2 | Shared specific compartment |
| 1 | Shared broad or potentially overlapping compartment |
| 0 | Evidence of spatial incompatibility |
| Unknown | Insufficient localization evidence |

For the MVP, shared compartments are evaluated from HPA annotations. Higher-level experimental proximity evidence is for future development.

Spatial compatibility is a ranking criterion unless an explicit exclusion rule is defined.

Shared localization does not establish direct interaction or induced ternary complex formation.

#### 6.2. Cancer model co-expression

Use DepMap RNA expression data to examine protein pairs in relevant cancer models.

Calculate the fraction of evaluated cancer models in which both genes satisfy their respective RNA expression thresholds.

For RIPTAC-like pairs, additionally calculate the fraction of models satisfying:

1. Anchor expression threshold.
2. Effector expression threshold.
3. Effector dependency threshold.

Use these results to rank candidates and identify potential experimental models.

Thresholds remain configurable.

DepMap model-level co-expression does not establish single-cell co-expression.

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
