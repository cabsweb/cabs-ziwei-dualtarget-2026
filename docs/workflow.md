# Dual-target protein degradation opportunity screening

## Objective

Develop a functional computational demo within 20 days for researchers in research institutes and small biotechnology companies. Given a cancer type, identify target protein pairs (synthetic lethality or Regulated induced proximity targeting chimeras (RIPTAC)-like pairs) with acceptable preliminary target safety and existing individual molecular glues or proteolysis-targeting chimera (PROTACs) that could serve as starting materials for future conjugation research. Established dual-target compounds are reported for context, not prioritized as new opportunities. No novel glue design, synthesis or mandatory molecular docking is included.
Future development may include spatial proximity, whole genome scan for sythetic lethality...

## Workflow

```mermaid
flowchart TD
    A[Cancer input] --> B[Resolve cancer and identifiers]

    B --> C[SL pair retrieval]
    B --> D[Select RIPTAC-like anchors and effectors]

    C --> E[Assess SL evidence]
    D --> F[Generate anchor–effector orientations]

    E --> GX[Assess tumor-to-normal expression for both SL targets]
    GX --> G[Rank SL pairs by cancer context and within-tier expression]
    F --> H[Rank by gene and paired-model evidence]

    G --> I[SL safety assessment]
    H --> J[RIPTAC-like anchor safety assessment]

    I --> K{Either target has a red flag?}
    J --> L{Anchor has a red flag?}

    K -->|Yes| M[Exclude from SL pathway]
    L -->|Yes| N[Exclude orientation from RIPTAC-like pathway]

    K -->|No| O[Eligible SL pairs]
    L -->|No| P[Keep eligible anchor–effector orientation]

    O --> Q[Merge eligible pairs]
    P --> Q

    Q --> R[Search existing degraders]
    R --> S{Both targets covered?}

    S -->|No| T[Report incomplete coverage]
    S -->|Yes| V{Established dual degrader in available evidence?}
    V -->|Yes| W[Established reference cases]
    V -->|No| X[Research opportunities]

    W --> Y[Final report]
    X --> Z[Rank research opportunities]
    Z --> Y
    T --> Y
    M --> Y
    N --> Y

    Y -.-> AA[User selects fully covered pairs]
    AA --> AB[Run standalone conjugation review]
    AB --> AC[Separate reaction evidence report]
```

### Synthetic lethality (SL) Pair evidence retrieval

The local CRISPR branch uses the resolved cancer and its DepMap cell models to select workbook hits. The SynLethDB branch retrieves up to five ranked seed genes for the resolved cancer from Open Targets, then requests each gene's partners from SynLethDB. A seed association identifies which genes to search. Pair evidence and its cancer context come from the retrieved records. The ranking uses matched DepMap models first and checks the partner’s Open Targets disease association when no model matches. Pairs with missing association evidence remain in a lower tier. See [pair evidence retrieval and ranking](SL_pair.md).

### RIPTAC-like pathway pair generation

The implemented pathway takes an OncoTree cancer code and ranks candidate pairs from local evidence. An **anchor** is a protein selected for tumor-specific expression. An **effector** is a protein whose loss impairs growth or survival in the selected cancer models, typically laboratory cell lines tested by DepMap.

1. **Select the pools.** Xena supplies tumor and normal RNA expression. DepMap supplies gene dependency measurements. The Human Protein Atlas adds protein staining evidence for context. A separate blood–brain barrier (BBB) review flag marks genes that pass the alternate comparison after specified brain tissues are excluded.
2. **Generate directed pairs.** Each pair contains two distinct proteins. An **orientation** assigns one protein as anchor and the other as effector. When both proteins qualify for both roles, the module considers both directions.
3. **Rank the orientations.** Biological tiers reflect which roles each protein can support. HPA annotations show whether the proteins have an annotated cell compartment in common. DepMap co-expression measures how often both genes meet their RNA cutoffs in the same models. The joint measure also checks effector dependency in those models.

Run `python -m tools.riptac.candidates LUAD --limit 10` to produce a ranked JSON shortlist for review. The current run ends at this shortlist, with anchor safety recorded as `not_run`. [RIPTAC-like module details](RIPTAC_like_pairs.md) · [Command-line options](cli.md#riptac-like-pair-generation)

### Tumor-to-normal expression specificity (SL)

Pass the processed Xena data directory to `rank_sl_pairs(..., data_dir=data_dir)` to assess both resolved targets for the query cancer. The ranker reports both assessments and promotes pairs that meet the expression criteria for both targets within each cancer-context tier. A measured failure for either target gives a pair decision of `False`. When at least one target is unknown and neither fails, the pair decision is `None`. Both outcomes remain eligible at their evidence tier. Target safety follows ranking. [Expression metrics and criteria](RIPTAC_like_pairs.md#4-cancer-specificity-evaluation)

### Target safety (SL)

Pass ranked SL pairs to `screen_sl_safety(pairs, disease=None)` before degrader lookup. It calls the target safety checker for both proteins. The checker uses genetic loss of function as a proxy for protein degradation. It assesses phenome-wide associations using Open Targets human burden data and verified rows from `data/raw/genetic_safety_manual.csv`, loss-of-function tolerance from gnomAD, normal-tissue RNA expression from the Human Protein Atlas, and mouse knockout phenotypes from Open Targets.

Exclude the pair if either target has a genetic red flag. Other concerns, missing evidence, and source errors remain visible in the assessments and do not trigger exclusion on their own. Pass `eligible_pairs` to degrader lookup. Keep `excluded_pairs` and their flag evidence for reporting. [Safety checker guide](safety_checker.md#sl-pair-safety-screen)

For downstream prioritization, each target with complete component evidence receives a normalized score out of 10. The pair carries the lower target score, or null if either target has insufficient scoring evidence.

### Anchor safety (RIPTAC-like)

Pass the ranked shortlist's `pairs` to `screen_riptac_safety()` before downstream lookup. The screen assesses the anchor in each supplied orientation and excludes that orientation only if its anchor has a genetic red flag. The same protein pair can advance through a reverse orientation if that direction was shortlisted and its anchor has no flag. The orientation carries its anchor's 0–10 safety score, or null when all anchor baseline components are unavailable. [RIPTAC-like safety screen](safety_checker.md#riptac-like-anchor-safety-screen)

### Merge eligible pairs

Group eligible SL pairs and RIPTAC-like orientations by cancer and unordered UniProt pair. Retain each pathway's records and safety assessments.

### Search existing degraders

Search local MolGlueDB and TPDdb exports and the [curated dual-target table](../data/dual_target_degraders.csv) for both proteins in each eligible pair. Report per-target compound matches, pair coverage, and evidence for any shared degrader. [Degrader search guide](degrader_search.md)

### Optional degrader conjugation review

After reading the pair report, users can select fully covered pairs by `pair_id` and run the standalone search against the saved degrader report. It writes a separate evidence report with linked reaction passages from original papers and patents, plus structural reaction leads. Scores and rank order are determined before this optional review. [Literature search guide](literature_search.md)

## Pair scoring

| Criterion for target pair                       | Revised weight |
| ----------------------------------------------- | -------------- |
| Biological effect strength                      | 30%            |
| Biological evidence quality and reproducibility | 15%            |
| Target safety                                   | 20%            |
| Cancer specificity                              | 20%            |
| Existing degrader suitability                   | 15%            |
| **Total**                                       | **100%**       |

After safety screening and degrader lookup, score each eligible SL assessment and RIPTAC-like orientation on the same 0–10 scale. The existing pathway ranks determine which candidates reach safety screening.

- **Biological effect strength.** For SL, take the median compatible normalized genetic interaction score within each cancer-matched model, then the median across models. Interpolate interaction scores of 0, −0.5, and −1.5 to 0, 5, and 10. For RIPTAC-like, map median effector gene effects of 0, −0.5, and −1.0 to 0, 5, and 10. Interpolate between anchors and clip at the endpoints.
- **Evidence tier.** Map SL cancer-context tiers 1–5 to 10, 7.5, 5, 2.5, and 0. Leave tier 5 unscored if the fallback association lookup was unresolved. Map RIPTAC-like biological tiers 1–3 to 10, 5, and 0 and carry forward provisional tier status.
- **Target safety.** Use the existing SL pair or RIPTAC-like anchor safety score and carry forward its evidence status.
- **Cancer specificity.** For each required target, take the lowest score across median TPM, tumor coverage, healthy fold change, and full systemic fold change. The 0-point anchors are 0 TPM, 0% coverage, 1× healthy fold change, and 1× systemic fold change. The 5-point anchors are 10 TPM, 50%, 4×, and 2×. The 10-point anchors are 20 TPM, 90%, 8×, and 4×. Interpolate between anchors and clip at the endpoints. SL uses the lower of the two target scores. RIPTAC-like uses the anchor score. A required target with unknown specificity leaves the component unscored.
- **Degrader suitability.** For each target, award the best catalog match 3 points, or 6 for a referenced curated degradation assay, or 8 for qualifying target-specific quantitative degradation evidence. Add 2 if that compound has a recorded SMILES. Average both target scores. A completed lookup without a match gives 0 for that target. An incomplete search without a match leaves the component unscored. Missing activity exports make the component provisional if they could improve the current best match.

Interpolation method: $$ Score = \begin{cases} 5\times\frac{v-low}{mid-low}, & v \leq mid \\  5+5\times\frac{v-mid}{up-mid}, & v>mid \end{cases} $$
Where v is synergy score, effector gene effects, median TPM, tumor coverage, healthy fold change, or systemic fold change value. Low, mid, up is lower, middle, upper bound of the reference value. For example, low, mid, and up is 0, 10, and 20, respectively when value is median TPM. We take the minimum score from the four criteria of cancer specificity as the final specificity score.

Rank complete assessments first, then provisional assessments. A provisional score uses the weighted mean of the numeric components and records the weight assessed and all incomplete components. The Streamlit report uses the best assessment for the selected pathway and retains the other assessments in pair details. Novelty and conjugation findings are review annotations.

## Candidate categories

| Category | Description                                                                                                     |
| -------- | --------------------------------------------------------------------------------------------------------------- |
| A        | Individual degraders (molecular glues, PROTACs, etc.) for both targets; no established dual degrader identified |
| B        | Established reference with evidence that the same compound degraded both targets in the same experimental model |
| C        | Degrader for only one target                                                                                    |
| D        | No degrader identified for either target                                                                        |

Report unknown coverage explicitly. Retain shared compound hits with separate-model evidence for review. Record prior combination and conjugation studies as research-maturity annotations. Store any evidence from a user-initiated search in its separate report.

## Databases and access requirements

Documentation checked 2026-12-06. Public access does not necessarily permit commercial reuse or redistribution. No live API requests or dataset downloads were tested. “Not confirmed” means documentation reviewed did not establish the requirement.

### Synergy and identifiers

| Resource / documentation                                                                                                                                | Search approach                                                             | Access requirements                                                                                                                                                                                                        | Status                    |
| ------------------------------------------------------------------------------------------------------------------------------------------------------- | --------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------- |
| [SynLethDB 2.0](https://synlethdb.sist.shanghaitech.edu.cn/v2), [data access and manual description](https://pmc.ncbi.nlm.nih.gov/articles/PMC9216587/) | Disease search, REST or local CSV/JSON;                                     | Publication explicitly states no login for data access/download; public REST described, key requirements not explicitly stated; [licence][https://creativecommons.org/licenses/by/4.0/legalcode]                           | Verified, Use GET         |
| [2025 pan-cancer combinatorial CRISPR](https://doi.org/10.6084/m9.figshare.c.8043392), [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12445041/)      | Filter processed interaction scores by cell line/cancer; use study criteria | Public Figshare supplementary collection; no API needed for manual download; Need citation                                                                                                                                 | Download CRISPR_scan.xlsx |
| [SL Benchmark](https://zenodo.org/records/13691648), [code](https://github.com/JieZheng-ShanghaiTech/SL_benchmark)                                      | Skip, for future ML development                                             | Zenodo marks dataset open; split archives; newer version available                                                                                                                                                         | Verified                  |
| [Paralog benchmarks](https://pmc.ncbi.nlm.nih.gov/articles/PMC12464814/)                                                                                | Skip, for future ML development                                             | Open paper; exact supplementary download requirements not confirmed                                                                                                                                                        | Verified                  |
| [OncoTree](https://oncotree.mskcc.org/)                                                                                                                 | Cancer aliases and ontology IDs                                             | Public site; see [here](https://oncotree.mskcc.org/swagger/index.html#/TreeVersions) for API; Creative Commons Attribution 4.0 International License [here][https://github.com/cBioPortal/oncotree/blob/master/LICENSE.md] | Verified                  |
| [UniProt](https://www.uniprot.org/)                                                                                                                     | Protein IDs and aliases                                                     | API access requirements not confirmed in this check                                                                                                                                                                        |                           |
| [HGNC REST guide](https://www.genenames.org/help/rest/)                                                                                                 | Gene symbols and ID mapping                                                 | Public REST examples without credentials; public data downloads                                                                                                                                                            |                           |

### Safety and specificity

The protein checker uses gnomAD, HPA, Open Targets, and the local manual evidence table. The compound and clinical sources below provide broader research context.

| Resource / documentation                                                                                                                           | Function                                          | Access requirements                                                                                                                                                                                                | Status                                                                                                                                                  |
| -------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------- |
| [ChEMBL web services](https://www.ebi.ac.uk/training/online/courses/chembl-quick-tour/accessing-chembl-data/programmatic-access-via-web-services/) | Available drugs and target relationships          | Public web services documented; no key shown in guide                                                                                                                                                              | Verified                                                                                                                                                |
| [gnomAD](https://gnomad.broadinstitute.org/)                                                                                                       | Genetic constraint and loss-of-function tolerance | Browser publicly accessible; programmatic access requirements not confirmed. Citation required                                                                                                                     | Verified                                                                                                                                                |
| [openFDA authentication](https://open.fda.gov/apis/authentication/)                                                                                | Adverse event reports, proceed without key        | Free key available; documented limits without key: 1,000/day/IP; with key: 120,000/day/key; both 240/min                                                                                                           | Verified                                                                                                                                                |
| [ClinicalTrials.gov API v2](https://clinicaltrials.gov/data-api)                                                                                   | Trial findings, ignored                           | Public REST API; no key for public record retrieval                                                                                                                                                                | Verified                                                                                                                                                |
| [DepMap data guide](https://depmap.org/portal/data_page/)                                                                                          | Cancer dependency and cell model metadata         | Public releases via Figshare; file-specific licenses (generally CC BY 4.0 for DepMap-generated data; [license guidance](https://forum.depmap.org/t/license-for-data-found-in-the-depmap-portal/130)); cite release | Download CRISPRGeneEffect.csv Model.csv CRISPRInferredCommonEssentials.csv OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv                           |
| [HPA download](https://www.proteinatlas.org/about/download), [programmatic guide](https://www.proteinatlas.org/about/help/dataaccess)              | Normal/cancer expression and localization         | Public bulk downloads and Ensembl-ID XML/TSV/JSON endpoints; guide examples use no key; [license][https://creativecommons.org/licenses/by/4.0/]                                                                    | Verified. Download `normal_ihc_data.tsv.zip` `cancer_data.tsv.zip` `subcellular_location.tsv.zip` `cancer_cptac.tsv.zip` `rna_tissue_consensus.tsv.zip` |
| [Open Targets](https://platform.opentargets.org/)                                                                                                  | Supplementary target safety                       | Free platform, GraphQL and downloads; key not specified in reviewed material                                                                                                                                       | Verified                                                                                                                                                |
| [UCSC Xena](https://xenabrowser.net/), TCGA, GTEx, CPTAC                                                                                           | Supplementary tumour/normal RNA or protein data   | Need citation (National cancer institute, [https://doi.org/10.1038/nbt.3772](https://doi.org/10.1038/nbt.3772), )                                                                                                  | Download `TcgaTargetGtex_rsem_gene_tpm.gz` `TcgaTargetGTEX_phenotype.txt.gz` `TCGA-GTEx-TARGET-gene-exp-counts.deseq2-normalized.log2.gz`               |
| AZ PheWAS                                                                                                                                          | Index building                                    | [license][https://az.app.box.com/s/0lm0p95mdppv1c271c9fge8u0ilyos6j]                                                                                                                                               |                                                                                                                                                         |


### Degraders, literature and availability

| Resource / documentation                                                                                                       | Function                                         | Access requirements                                                                                                       | Status                                                                                                             |
| ------------------------------------------------------------------------------------------------------------------------------ | ------------------------------------------------ | ------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------ |
| [MolGlueDB download](https://www.molgluedb.com/download)                                                                       | Molecular glue target/compound data              | Free open-access CSV; no key needed for documented download; No reuse license, citation needed                            | Download MolGlueDB_full.csv                                                                                        |
| [TPDdb download](https://tpddb.idrblab.net/download), [data statement](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807599/)     | Molecular glue and PROTAC activity/compound data | Authors explicitly state free access/download without login; No reuse license, citation needed                            | Download files for MG, PROTAC, LYTAC, AUTOTAC, ATTEC, AUTAC, activity data available for MG, PROTAC, lysosomal TBD |
| [PROTAC-DB help](https://cadd.zju.edu.cn/protacdb/help), [downloads and agreement](https://cadd.zju.edu.cn/protacdb/downloads) | Supplementary PROTAC/glue search                 | Free access but requires written approval for redistributing                                                              |                                                                                                                    |
| [MGDB paper](https://academic.oup.com/nar/article/54/D1/D1488/8315796)                                                         | Supplementary molecular glue information         | Four structured downloads described; registration/key and reuse terms not confirmed                                       |                                                                                                                    |
| [PROTACpedia](https://protacdb.weizmann.ac.il/ptcb/main)                                                                       | Supplementary PROTAC information                 | Access requirements not confirmed                                                                                         |                                                                                                                    |
| [PubMed E-utilities guide](https://eutilities.github.io/site/API_Key/usageandkey/)                                             | Literature search                                | No key up to 3 requests/sec; NCBI account key raises default to 10/sec; follow tool/email registration and usage guidance | Start with no key                                                                                                  |
| [Europe PMC API guide](https://europepmc.org/RestfulWebService)                                                                | Literature and available full text               | Public REST examples without key; full text availability varies                                                           |                                                                                                                    |
| [PubChem programmatic usage](https://pubchem.ncbi.nlm.nih.gov/docs/dynamic-request-throttling)                                 | Chemical identity and annotations                | Public web services; no API key to raise quota; maximum 5 requests/sec, dynamic throttling                                |                                                                                                                    |
| [DrugComb](https://drugcomb.org/), [NCI-ALMANAC](https://wiki.nci.nih.gov/display/NCIDTPdata/NCI-ALMANAC)                      | Supplementary pharmacological synergy            | Access requirements not confirmed                                                                                         |                                                                                                                    |

## Evidence and output

- Synergy score and method, experimental cancer/cell line, evidence type, references and uncertainty.
- Individual target safety findings and exclusion reason; cancer specificity as supplementary evidence.
- Individual degraders, modality, structure, degradation evidence, recruited machinery, and reported chemical availability.
- Pair IDs, pathway-specific score components and rank, and coverage. Use the pair IDs to select records for standalone conjugation review.
- Separate conjugation report for selected pairs with search status, linked reaction passages, and structural leads.
- Separate research opportunities, established references, incomplete coverage and excluded/flagged pairs.
- Benchmark retrieval using known examples: BTK–GSPT1/GBD-9, AR–GSPT1/BWA-6047 and IKZF1–IKZF3 degraders.

## Validation

- Verify cancer and protein mapping, synergy retrieval, source record deduplication and safety exclusion.
- Verify no degrader lookup occurs for safety-excluded pairs.
- Verify individual and dual-target compound retrieval against known literature cases.
- Check specificity calculations and confirm that shared catalog hits without same-model evidence stay outside Category C.
- Verify pair ID selection and literature citations in the standalone search. Confirm that ranking produces the same output whether or not the standalone search runs.
- Test complete cancer-query workflow, including empty results and missing evidence.
