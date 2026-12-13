# Technical specification

Working data structure and function inventory from the project discussion. Exact source schemas, implementation interfaces, numerical thresholds and ranking weights are not finalized.

## Data structures

| Record               | Fields                                                                                                                                                                                               |
| -------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Cancer               | cancer_id, name, ontology_id, aliases                                                                                                                                                                |
| Cell model           | model_id, name, cancer_id, DepMap_id                                                                                                                                                                 |
| Target               | gene_symbol, HGNC_id, UniProt_id, aliases                                                                                                                                                            |
| Pair                 | pair_id, target_a, target_b, cancer_id                                                                                                                                                               |
| Synergy evidence     | pair_id, cancer_type, cell_line, synergy_score, score_method, confidence_score, p_value, evidence_type, cancer_match, source_database, pmid_doi                                                      |
| Target safety        | target_id, safety_score, red_flags, safety_status, findings, severity, evidence_source, reference, exclusion_reason                                                                                  |
| Compound             | compound_id, compound_name, SMILES, InChIKey, modality, availability, supplier, catalogue_id, synthesis_reference                                                                                    |
| Degradation evidence | compound_id, target_id, E3_ligase, DC50, DC50_unit, Dmax, cell_line, reference, source_database                                                                                                      |
| Specificity          | target_id, cancer_id, median_dependency_selected, median_dependency_other, dependency_delta, common_essential, tumour_expression, normal_expression, expression_unit, expression_fold_change, source |
| Literature evidence  | pair_id, query, search_date, publication_id, title, evidence_category, finding, source_url                                                                                                           |
| Pair assessment      | pair_id, safety_status, coverage, compound_ids_a, compound_ids_b, research_maturity, novelty_status, category, flags, score, evidence_references                                                     |

A–B and B–A represent the same unordered pair. Preserve separate experiments, avoid counting duplicated records from multiple databases as independent evidence. A compound may have multiple targets and activity measurements. Distinguish E3 recruiters from degraded substrates.

## Functions

Names describe the proposed functions; no implementation exists in this specification.

| Function                     | Input                            | Output                                                                          |
| ---------------------------- | -------------------------------- | ------------------------------------------------------------------------------- |
| resolve_cancer               | Cancer name                      | Standardized cancer and relevant cell models                                    |
| find_seed_genes              | Resolved cancer, optional limit  | Up to five ranked Open Targets (gene symbol, disease ID) seeds by default       |
| search_synlethdb             | Resolved cancer and cell models  | Candidate pairs and evidence, using Open Targets seeds by default               |
| search_combinatorial_crispr  | Cancer/cell models               | Direct genetic interaction records                                              |
| search_sl_benchmark          | Cancer                           | Supplementary labelled pairs                                                    |
| search_paralog_benchmarks    | Cancer                           | Supplementary genetic interaction records                                       |
| resolve_targets              | Target identifiers               | Standard gene and protein identifiers                                           |
| merge_synergy                | Evidence records                 | Deduplicated pairs with supporting records                                      |
| assess_target_safety         | Target, optional disease        | Component scores, screening status, genetic red flags and supporting evidence   |
| filter_unsafe_pairs          | Pairs and safety results         | Remaining pairs, excluded pairs and reasons; exclusion rule pending user review |
| find_degraders               | Safety-screened target           | Existing glue and PROTAC records                                                |
| find_dual_degraders          | Safety-screened pair             | Existing single compounds targeting both proteins                               |
| classify_coverage            | Individual degrader results      | Both, one, neither or unknown                                                   |
| assess_specificity           | Target and cancer                | DepMap and HPA evidence                                                         |
| search_literature            | Pair, compounds and aliases      | Combination, conjugation and degradation literature                             |
| classify_maturity            | Literature evidence              | Prior research status                                                           |
| assess_compound_availability | Compound                         | Known structure, supplier or reported synthesis                                 |
| classify_candidates          | Pair evidence                    | Categories A–G (see workflow.md)                                                |
| rank_pairs                   | Eligible candidates and evidence | Ranked research opportunities                                                   |
| run_screen                   | Cancer query                     | Final report with source references                                             |

Execution order: synergy retrieval → identifier mapping → safety assessment → apply safety exclusion rule (pending definition) → degrader lookup → specificity → novelty/conjugation literature → classify/rank/report. No degrader lookup for pairs excluded on safety grounds.

## Variables and evidence definitions

| Variable          | Meaning                                                                                                                                                  |
| ----------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------- |
| synergy_score     | Source-specific measured genetic or pharmacological interaction                                                                                          |
| confidence_score  | Credibility of evidence; not necessarily synergy strength                                                                                                |
| evidence_type     | Direct double perturbation, inferred dependency, pharmacological synergy, prediction                                                                     |
| cancer_match      | Direct, indirect, unknown                                                                                                                                |
| safety_score      | Aggregate target safety score reserved for future validation and currently null                                                                          |
| red_flags         | Harmful genetic associations meeting the lethal-phenotype and significance criteria                                                                     |
| safety_status     | Concern identified, no concern identified, insufficient evidence                                                                                         |
| coverage          | Both, one, neither, unknown                                                                                                                              |
| modality          | Molecular glue, PROTAC, hybrid                                                                                                                           |
| availability      | Commercially available, reported synthesis, unknown                                                                                                      |
| research_maturity | Individual degraders only; simultaneous targeting proposed; combination tested; conjugation investigated; dual degrader validated; extensive development |
| novelty_status    | Prior work found, no relevant work identified, insufficient search                                                                                       |

### Quantitative measures discussed

- Genetic synergy (illustrative multiplicative model): expected viability = V_A × V_B; synergy = expected viability − V_AB. Use compatible control-normalized measurements; prefer original study scores.
- Dependency specificity: median gene effect in other cancers − median gene effect in selected cancer. Positive values indicate stronger relative dependency in selected cancer.
- Expression specificity: log2((tumour expression + epsilon)/(normal expression + epsilon)), using comparable measurement units and normalization.
- DC50: concentration required for 50% degradation under the reported assay conditions; Dmax: maximum measured degradation.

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

```text
dualtarget/
  .gitignore
  app.py                  # Planned
  config.yaml             # Planned
  README.md               # Planned
  requirements.txt
  data/
    raw/
      CRISPR_scan.xlsx
      Model.csv
      genetic_safety_manual.csv
  docs/
    cancer_resolution.md
    pair_evidence.md
    safety_checker.md
    technical_spec.md
    workflow.md
  tools/
    identifiers.py        # Scanner-facing target resolution
    idmap.py              # Shared protein and disease resolver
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
    safety/
      fetch_genetics.py   # Source queries and normalization
      judge.py            # Component scoring and genetic red flags
      run_for_targetcheckup.py
    degrader_search/      # Planned
      degraders.py
    specificity/          # Planned
      depmap.py
      hpa.py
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
    fixtures/             # Planned
  tmp/
    AGENTS.md             # Local agent rules alongside temporary scripts
```
