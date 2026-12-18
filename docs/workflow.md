# Dual-target protein degradation opportunity screening

## Objective

Develop a functional computational demo within 20 days for researchers in research institutes and small biotechnology companies. Given a cancer type, identify target protein pairs (synthetic lethality or Regulated induced proximity targeting chimeras (RIPTAC)-like pairs) with acceptable preliminary target safety and existing individual molecular glues or proteolysis-targeting chimera (PROTACs) that could serve as starting materials for future conjugation research. Established dual-target compounds are reported for context, not prioritized as new opportunities. No novel glue design, synthesis or mandatory molecular docking is included.
Future development may include spatial proximity, whole genome scan for sythetic lethality...

## Workflow

```mermaid
flowchart TD
    A[Cancer input] --> B[Resolve cancer and identifiers]

    B --> C[SL pair retrieval]
    B --> D[RIPTAC-like pair generation]

    C --> E[Assess SL evidence]
    D --> F[Identify specific anchors and lethal effectors]

    E --> G[biological ranking]
    F --> H[Spatial co-distribution and biological ranking]

    G --> I[SL safety assessment]
    H --> J[RIPTAC-like safety assessment]

    I --> K{Both targets pass?}
    J --> L{Eligible anchor passes?}

    K -->|No| M[Exclude from SL pathway]
    L -->|No| N[Exclude from RIPTAC-like pathway]

    K -->|Yes| O[Eligible SL pairs]
    L -->|Yes| P[Assign anchor and effector]

    O --> Q[Merge eligible pairs]
    P --> Q

    Q --> R[Search existing MGs and PROTACs]
    R --> S{Both targets covered?}

    S -->|No| T[Report incomplete coverage]
    S -->|Yes| U[Search induced proximity and conjugation literature]

    U --> V{Established dual-target strategy?}
    V -->|Yes| W[Established reference cases]
    V -->|No| X[Research opportunities]

    W --> Y[Final report]
    X --> Y
    T --> Y
    M --> Y
    N --> Y
```

### Synthetic lethality (SL) Pair evidence retrieval

The local CRISPR branch uses the resolved cancer and its DepMap cell models to select workbook hits. The SynLethDB branch retrieves up to five ranked seed genes for the resolved cancer from Open Targets, then requests each gene's partners from SynLethDB. A seed association identifies which genes to search. Pair evidence and its cancer context come from the retrieved records. See [pair evidence retrieval and merging](pair_evidence.md).

### RIPTAC-like pathway pair generation

Classical RIPTAC requires an anchor protein and a pan-essential effector protein.  These protein does not need to be disease drivers. RIPTAC binds the two protein and disrupts the function of effector protein to kill the target cells. In our case, the anchor protein must be cancer-specific and pass safety screening, while the effector protein can be a cancer driver or pan-essential protein, preferrably with cancer dependency. 

Build a unified protein feature database using:
- UCSC Xena: cancer specificity, tumor expression abundance and tumor coverage.
- DepMap: cancer dependency and cancer model co-expression.
- Human Protein Atlas: protein expression validation and subcellular localization.
Use TPM for RNA abundance and expression coverage, and DESeq2-standardized counts for tumor–normal expression comparisons.

Cancer specificity is evaluated using:
1. Minimum tumor RNA expression (>=10 TPM).
2. Tumor vs. corresponding healthy tissue fold change (>= four folds).
3. Tumor vs. highest-expressing normal tissue fold change (>= two folds)
4. Tumor expression coverage (>= 50%).
Threshold are initial values and need to be adjusted after pre-processing datasets

Afterwards, we check if the proteins are located in the same or potentially overlapped cell compartment from HPA sub-cellular co-localization and if the proteins are co-expressed in the cancer cell model from DepMap RNA expression. Proteins are separated into
- Anchor pool A: proteins satisfying S = True.
- Effector pool E: proteins satisfying L = True.

Generate candidate anchor–effector orientations:

$$
P = \{(a, e) | a in A, e in E, a != e\}
$$

*Assignment rule*

| Protein A | Protein B | Anchor                   | Effector      |
| --------- | --------- | ------------------------ | ------------- |
| S         | L         | A                        | B             |
| S+L       | L         | A                        | B             |
| S         | S+L       | A                        | B             |
| S+L       | S+L       | Safety-qualified protein | Other protein |
S = cancer-specific; L = lethal or cancer-dependent
### Target safety (SL)

Call `assess_target_safety(target, disease=None)` for both resolved proteins before degrader lookup. The checker uses genetic loss of function as a proxy for protein degradation. It assesses phenome-wide associations using Open Targets human burden data and verified rows from `data/raw/genetic_safety_manual.csv`, loss-of-function tolerance from gnomAD, normal-tissue RNA expression from the Human Protein Atlas, and mouse knockout phenotypes from Open Targets.

Report each target's component scores, findings, evidence references, screening status, and genetic red flags. Missing or failed evidence yields an unscored component. The aggregate safety score and pair-exclusion rule are pending validation. Once that rule is defined, excluded pairs will skip degrader lookup. See the [safety checker guide](safety_checker.md).

### Target safety (RIPTAC-like)

We assign the cancer-specific protein passing safety screening as the anchor. If both proteins are cancer-specific and lethal, either protein can serve as the anchor. In this case, at least one protein must pass safety screening. The pair is excluded if neither eligible anchor passes safety screening.
*Exclusion rules*

| Protein A safety      | Protein B safety | Decision                             |
| --------------------- | ---------------- | ------------------------------------ |
| Acceptable            | Acceptable       | Retain; either can serve as anchor   |
| Acceptable            | Safety concern   | Conditional candidate if A is anchor |
| Safety concern        | Acceptable       | Conditional candidate if B is anchor |
| Safety concern        | Safety concern   | Exclude                              |
| Insufficient evidence | Acceptable       | Retain with uncertainty flag         |
### Specificity

## Proposed score system

| Criterion for target pair                    | Revised weight |
| -------------------------------------------- | -------------- |
| Synergy strength                             | 30%            |
| Synergy evidence quality and reproducibility | 15%            |
| Target safety                                | 15%            |
| Research novelty                             | 15%            |
| Cancer specificity                           | 15%            |
| Existing compound suitability                | 10%            |
| **Total**                                    | **100%**       |

## Candidate categories

| Category | Description                                                                                          |
| -------- | ---------------------------------------------------------------------------------------------------- |
| A        | Individual molecular glues for both targets; no established dual degrader identified                 |
| B        | Molecular glue and PROTAC for respective targets; no established dual degrader identified            |
| C        | Individual PROTACs for both targets; no established dual degrader identified                         |
| D        | Prior combination or preliminary conjugation studies; no established dual degrader (may overlap A–C) |
| E        | Existing dual-target compound; reference case                                                        |
| F        | Degrader for only one target                                                                         |
| G        | No degrader identified for either target                                                             |

For A–D, report existing compounds and relevant conjugation literature. Lack of search results does not prove novelty. Availability in a database is not proof of commercial availability.

## Databases and access requirements

Documentation checked 2026-12-06. Public access does not necessarily permit commercial reuse or redistribution. No live API requests or dataset downloads were tested. “Not confirmed” means documentation reviewed did not establish the requirement.

### Synergy and identifiers

| Resource / documentation                                                                                                                                | Search approach                                                             | Access requirements                                                                                                            | Status                    |
| ------------------------------------------------------------------------------------------------------------------------------------------------------- | --------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------ | ------------------------- |
| [SynLethDB 2.0](https://synlethdb.sist.shanghaitech.edu.cn/v2), [data access and manual description](https://pmc.ncbi.nlm.nih.gov/articles/PMC9216587/) | Disease search, REST or local CSV/JSON; verify original cancer context      | Publication explicitly states no login for data access/download; public REST described, key requirements not explicitly stated | Verified, Use GET         |
| [2025 pan-cancer combinatorial CRISPR](https://doi.org/10.6084/m9.figshare.c.8043392), [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12445041/)      | Filter processed interaction scores by cell line/cancer; use study criteria | Public Figshare supplementary collection; no API needed for manual download                                                    | Download CRISPR_scan.xlsx |
| [SL Benchmark](https://zenodo.org/records/13691648), [code](https://github.com/JieZheng-ShanghaiTech/SL_benchmark)                                      | Skip, for future ML development                                             | Zenodo marks dataset open; split archives; newer version available                                                             | Verified                  |
| [Paralog benchmarks](https://pmc.ncbi.nlm.nih.gov/articles/PMC12464814/)                                                                                | Skip, for future ML development                                             | Open paper; exact supplementary download requirements not confirmed                                                            | Verified                  |
| [OncoTree](https://oncotree.mskcc.org/)                                                                                                                 | Cancer aliases and ontology IDs                                             | Public site; see [here](https://oncotree.mskcc.org/swagger/index.html#/TreeVersions) for API                                   | Verified                  |
| [UniProt](https://www.uniprot.org/)                                                                                                                     | Protein IDs and aliases                                                     | API access requirements not confirmed in this check                                                                            |                           |
| [HGNC REST guide](https://www.genenames.org/help/rest/)                                                                                                 | Gene symbols and ID mapping                                                 | Public REST examples without credentials; public data downloads                                                                |                           |

### Safety and specificity

The protein checker uses gnomAD, HPA, Open Targets, and the local manual evidence table. The compound and clinical sources below provide broader research context.

| Resource / documentation                                                                                                                           | Function                                          | Access requirements                                                                                                                                                                                                | Status                                                                                                                                                  |
| -------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------- |
| [ChEMBL web services](https://www.ebi.ac.uk/training/online/courses/chembl-quick-tour/accessing-chembl-data/programmatic-access-via-web-services/) | Available drugs and target relationships          | Public web services documented; no key shown in guide                                                                                                                                                              | Verified                                                                                                                                                |
| [gnomAD](https://gnomad.broadinstitute.org/)                                                                                                       | Genetic constraint and loss-of-function tolerance | Browser publicly accessible; programmatic access requirements not confirmed                                                                                                                                        | Verified                                                                                                                                                |
| [openFDA authentication](https://open.fda.gov/apis/authentication/)                                                                                | Adverse event reports, proceed without key        | Free key available; documented limits without key: 1,000/day/IP; with key: 120,000/day/key; both 240/min                                                                                                           | Verified                                                                                                                                                |
| [ClinicalTrials.gov API v2](https://clinicaltrials.gov/data-api)                                                                                   | Trial findings, ignored                           | Public REST API; no key for public record retrieval                                                                                                                                                                | Verified                                                                                                                                                |
| [DepMap data guide](https://depmap.org/portal/data_page/)                                                                                          | Cancer dependency and cell model metadata         | Public releases via Figshare; file-specific licenses (generally CC BY 4.0 for DepMap-generated data; [license guidance](https://forum.depmap.org/t/license-for-data-found-in-the-depmap-portal/130)); cite release | Download CRISPRGeneEffect.csv Model.csv CRISPRInferredCommonEssentials.csv OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv                           |
| [HPA download](https://www.proteinatlas.org/about/download), [programmatic guide](https://www.proteinatlas.org/about/help/dataaccess)              | Normal/cancer expression and localization         | Public bulk downloads and Ensembl-ID XML/TSV/JSON endpoints; guide examples use no key; reuse terms not confirmed                                                                                                  | Verified. Download `normal_ihc_data.tsv.zip` `cancer_data.tsv.zip` `subcellular_location.tsv.zip` `cancer_cptac.tsv.zip` `rna_tissue_consensus.tsv.zip` |
| [Open Targets](https://platform.opentargets.org/)                                                                                                  | Supplementary target safety                       | Free platform, GraphQL and downloads; key not specified in reviewed material                                                                                                                                       | Verified                                                                                                                                                |
| [UCSC Xena](https://xenabrowser.net/), TCGA, GTEx, CPTAC                                                                                           | Supplementary tumour/normal RNA or protein data   | Specific dataset and controlled-access requirements not confirmed                                                                                                                                                  | Download `TcgaTargetGtex_rsem_gene_tpm.gz` `TcgaTargetGTEX_phenotype.txt.gz` `TCGA-GTEx-TARGET-gene-exp-counts.deseq2-normalized.log2.gz`               |


### Degraders, literature and availability

| Resource / documentation                                                                                                       | Function                                         | Access requirements                                                                                                                                                                                                              | Status                                                                                                             |
| ------------------------------------------------------------------------------------------------------------------------------ | ------------------------------------------------ | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------ |
| [MolGlueDB download](https://www.molgluedb.com/download)                                                                       | Molecular glue target/compound data              | Free open-access CSV; no key needed for documented download; reuse license not confirmed                                                                                                                                         | Download MolGlueDB_full.csv                                                                                        |
| [TPDdb download](https://tpddb.idrblab.net/download), [data statement](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807599/)     | Molecular glue and PROTAC activity/compound data | Authors explicitly state free access/download without login; reuse license not confirmed                                                                                                                                         | Download files for MG, PROTAC, LYTAC, AUTOTAC, ATTEC, AUTAC, activity data available for MG, PROTAC, lysosomal TBD |
| [PROTAC-DB help](https://cadd.zju.edu.cn/protacdb/help), [downloads and agreement](https://cadd.zju.edu.cn/protacdb/downloads) | Supplementary PROTAC/glue search                 | Free access subject to agreement. Terms restrict third-party redistribution of raw/derived data and certain reuse including vertical search without written authorization. Review permission before integration or external demo |                                                                                                                    |
| [MGDB paper](https://academic.oup.com/nar/article/54/D1/D1488/8315796)                                                         | Supplementary molecular glue information         | Four structured downloads described; registration/key and reuse terms not confirmed                                                                                                                                              |                                                                                                                    |
| [PROTACpedia](https://protacdb.weizmann.ac.il/ptcb/main)                                                                       | Supplementary PROTAC information                 | Access requirements not confirmed                                                                                                                                                                                                |                                                                                                                    |
| [PubMed E-utilities guide](https://eutilities.github.io/site/API_Key/usageandkey/)                                             | Literature search                                | No key up to 3 requests/sec; NCBI account key raises default to 10/sec; follow tool/email registration and usage guidance                                                                                                        | Start with no key                                                                                                  |
| [Europe PMC API guide](https://europepmc.org/RestfulWebService)                                                                | Literature and available full text               | Public REST examples without key; full text availability varies                                                                                                                                                                  |                                                                                                                    |
| [PubChem programmatic usage](https://pubchem.ncbi.nlm.nih.gov/docs/dynamic-request-throttling)                                 | Chemical identity and annotations                | Public web services; no API key to raise quota; maximum 5 requests/sec, dynamic throttling                                                                                                                                       |                                                                                                                    |
| [DrugComb](https://drugcomb.org/), [NCI-ALMANAC](https://wiki.nci.nih.gov/display/NCIDTPdata/NCI-ALMANAC)                      | Supplementary pharmacological synergy            | Access requirements not confirmed                                                                                                                                                                                                |                                                                                                                    |

## Evidence and output

- Synergy score and method, experimental cancer/cell line, evidence type, references and uncertainty.
- Individual target safety findings and exclusion reason; cancer specificity as supplementary evidence.
- Individual degraders, modality, structure, degradation evidence, E3 ligase, chemical availability and reported conjugation research.
- Separate research opportunities, established references, incomplete coverage and excluded/flagged pairs.
- Benchmark retrieval using known examples: BTK–GSPT1/GBD-9, AR–GSPT1/BWA-6047 and IKZF1–IKZF3 degraders.

## Validation

- Verify cancer and protein mapping, synergy retrieval, source record deduplication and safety exclusion.
- Verify no degrader lookup occurs for safety-excluded pairs.
- Verify individual and dual-target compound retrieval against known literature cases.
- Check specificity calculations and literature citations.
- Test complete cancer-query workflow, including empty results and missing evidence.
