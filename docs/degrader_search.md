# Degrader search

The search finds existing compounds for protein pairs that pass the synthetic-lethality (SL) or RIPTAC-like safety screen. It reports per-target coverage and evidence for shared compounds so the literature stage can assess established dual-target strategies. The lookup uses local exports and the curated dual-target table. [Workflow](workflow.md#search-existing-degraders)

## External input and final output

Call `search_candidate_degraders()` with `eligible_pairs` from `screen_sl_safety()` and `eligible_orientations` from `screen_riptac_safety()`. Pass an empty list for an unused pathway. The caller retains the safety screens' excluded records for reporting. [SL pair safety screen](safety_checker.md#sl-pair-safety-screen) · [RIPTAC-like anchor safety screen](safety_checker.md#riptac-like-anchor-safety-screen)

Run the following from the repository root after collecting the two safety reports.

```python
from tools.pipeline import search_candidate_degraders

report = search_candidate_degraders(
    sl_screen["eligible_pairs"],
    riptac_screen["eligible_orientations"],
    raw_dir="data/raw",
)
```

The result is a JSON-compatible dictionary.

| Field | Contents |
| --- | --- |
| `pairs` | One record per cancer and unordered pair. Each retains `sl_pairs` and `riptac_orientations` with their source evidence and safety assessments. `discovery_pathway` is `SL`, `RIPTAC-like`, or `both`. |
| `targets` | Target lookups keyed by accession. Each lookup contains `target_id`, `status`, and `matches`, a mapping from compound ID to the evidence observations for that target. |
| `compounds` | Matched compound records keyed by compound ID. Each contains a display name, source names, modalities, and nullable SMILES and InChIKey. Curated entries also carry `curated_references`. |
| `sources` | Status and record count for each export and the gene crosswalk. Errors and partial results can carry diagnostics. |

Each pair includes `coverage`, `compound_ids_a`, `compound_ids_b`, and `dual_degraders`. `target_a` and `target_b` follow accession order, and the two compound lists correspond to those fields. The directional role of each RIPTAC-like record remains in `riptac_orientations`. For a shared compound, `dual_degraders` gives the compound ID, the two accessions, evidence keyed by accession, and the evidence basis.

## Source datasets

| Input | Role |
| --- | --- |
| `data/raw/MolGlueDB_full.csv` | Compound structures, primary and secondary target annotations, recruiting proteins, and degradation descriptions. |
| `data/raw/MG_main_table.txt` and `data/raw/MG_activity.txt` | TPDdb molecular glue compound and activity records. The compound search selects rows with subtype `Degrader`. |
| `data/raw/PROTAC_main_table.txt` and optional `data/raw/PROTAC_activity.txt` | TPDdb PROTAC compound and activity records. The main export supplies target matches even when the activity export is missing. |
| `data/raw/LYTAC_main_table.txt`, `data/raw/AUTOTAC_main_table.txt`, `data/raw/ATTEC_main_table.txt`, and `data/raw/AUTAC_main_table.txt` | TPDdb compound and target records for the four additional modalities. |
| `data/raw/Lysosome-based_TPD_activity.txt` | Shared activity export for LYTAC, AUTOTAC, ATTEC, and AUTAC. |
| `data/gene_crosswalk_hgnc.jsonl` | Annotated HGNC crosswalk used for MolGlueDB and curated target labels. By default the loader finds it beside the raw directory. Pass `crosswalk` to use a different path. |
| [`data/dual_target_degraders.csv`](../data/dual_target_degraders.csv) | Optional curated compound records with target-specific assay evidence, recruited machinery, structure references, and reported availability. The loader reads it from the parent of `raw_dir`. |

## Data flow and module boundaries

| Order | Module and function | Input | Output and next consumer |
| --- | --- | --- | --- |
| 1 | [`tools/pipeline.py`](../tools/pipeline.py) · `merge_candidate_pairs(eligible_pairs, eligible_orientations)` | Eligible outputs of the two safety screens | List of candidates grouped by `cancer_id` and unordered `pair_id`. Each retains the original pathway records. |
| 2 | [`tools/degrader_search/degraders.py`](../tools/degrader_search/degraders.py) · `load_degrader_catalog(raw_dir, *, crosswalk=None)` | Local exports and gene crosswalk | `compounds`, `by_target`, and `sources` mappings. The catalog is loaded once for a nonempty search. |
| 3 | [`tools/degrader_search/degraders.py`](../tools/degrader_search/degraders.py) · `find_degraders(target, catalog)` | A resolved target and the catalog | `matched`, `no_match`, or `unknown`, with evidence grouped by compound ID. The pipeline reuses the lookup for each distinct accession. |
| 4 | [`tools/degrader_search/degraders.py`](../tools/degrader_search/degraders.py) · `classify_coverage(result_a, result_b)` and `find_dual_degraders(result_a, result_b)` | The two target lookups | Pair coverage and evidence for compounds shared by both targets. |
| 5 | [`tools/pipeline.py`](../tools/pipeline.py) · `search_candidate_degraders(...)` | Eligible safety-screen outputs and local source paths | Search report for downstream literature review and reporting. |

`pair_id` joins the two sorted UniProt accessions with `:`. The cancer code is part of the merge key. The merge requires a safety decision with a null `exclusion_reason` on each input record. With two empty inputs, the pipeline returns empty results and skips source loading.

## Matching and evidence rules

### Target and compound identity

- TPDdb target IDs are parsed as UniProt accessions. An isoform contributes to its parent accession and keeps the original ID in `source_target_id`. The LYTAC receptor is stored separately from the listed substrate. Ligase and other recruiting machinery remain in their source roles.
- For symbol-based lookup, approved HGNC symbols take precedence over aliases and a match requires a unique accession. MolGlueDB supplies target labels and degradation descriptions. The curated CSV supplies the gene in each evidence object and retains its original protein label, including variants and isoforms.
- The catalog uses a full InChIKey when available. It can associate an exact SMILES string with a uniquely linked key, or group identical SMILES where the known keys agree. Source-scoped identifiers retain records whose structural identity is unavailable or ambiguous. Compound names are preserved as annotations. Multiple source observations can share a compound record.

### Activity and curated dual-target evidence

TPDdb activities join by compound ID and exact target accession. The report preserves the original activity label, value, cell line, and activity filename. An unambiguous positive `DC50`, `Dmax`, or concentration-specific degradation value can support a dual hit. A measurement with several target IDs remains visible without qualifying as target-specific degradation. Rows with no usable target accession cannot be attached to a target. MolGlueDB contributes recognized measurements from a single target's degradation description and keeps the original text.

The curated CSV stores JSON arrays in `target_1_evidence` and `target_2_evidence`. Each evidence object supplies a `target_gene` for matching and can describe the protein, assay, model, source, potency, and scope. A row can contain more than two cargos. The search matches distinct accessions within the same row, including cargos listed in the same evidence array. Multiple evidence objects for the same gene stay under one accession.

| `evidence_basis` | Qualification |
| --- | --- |
| `curated_reference` | The same curated source record has evidence for both accessions. Numerical potency values are optional. The source retains whether the cargos were tested in the same model or in separate models, along with assay details. |
| `target_specific_measurements` | The same compound has a qualifying degradation measurement for each accession in the source observations. |

Reported availability is copied from the curated CSV as a source annotation. Shared-compound results carry the context needed to review whether a study demonstrated co-depletion, tested separate models, or measured a particular variant.

### Coverage and source status

| Pair coverage | Meaning |
| --- | --- |
| `both` | Each target has at least one compound match. The two targets can have different compounds. |
| `one` | One target has a match and the completed search returned no match for the other. |
| `neither` | The completed search returned no match for either target. |
| `unknown` | A target without matches has an incomplete compound search. |

The loader reports `ok`, `missing`, `partial`, or `error` by source. It uses available compound matches even if another source is incomplete. An absent optional curated file or activity export does not make compound coverage unknown. A present curated source with invalid records or unresolved genes reports those gaps, along with `indexed_count`. Missing activity evidence limits assay-level interpretation.

## Verification

Run the offline degrader tests from the repository root.

```bash
python -m unittest tests.degrader_search.test_degraders
```

The tests exercise the safety handoff, reverse RIPTAC-like orientations, compound identity, isoform attribution, missing sources, and curated evidence without potency values. A local benchmark run indexed all 18 curated records and recovered GBD-9 for BTK–GSPT1, BWA-6047 for AR–GSPT1, and curated molecular glues for IKZF1–IKZF3.

The saved MEL SL run screened all 11,629 input pairs and searched 11,604 eligible pairs. With the curated table included, 228 had matches for both targets. The broad MEL RIPTAC-like run yielded no eligible anchor pool. A separate SKCM subtype run searched the 20 shortlisted orientations that passed anchor safety. Three had a match for one target.
