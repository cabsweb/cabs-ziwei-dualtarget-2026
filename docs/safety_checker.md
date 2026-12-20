# Protein target safety checker

The checker screens each resolved protein target after identifier mapping and before degrader lookup. It uses genetic loss of function as a proxy for protein degradation. The scoring rules come from the October 2026 TargetCheckup handoff and are preliminary.

## Structure

The [standalone safety command options](cli.md#standalone-target-safety-runner) describe the JSON query and output paths.

| File | Responsibility |
| --- | --- |
| [`tools/identifiers.py`](../tools/identifiers.py) | Resolves candidate protein identifiers through the shared UniProt resolver. |
| [`tools/adapters/safety.py`](../tools/adapters/safety.py) | Exposes `assess_target_safety(target, disease=None)` and assigns the screening status. |
| [`tools/safety/screen.py`](../tools/safety/screen.py) | Uses genetic red flags to screen both SL targets or the anchor of each RIPTAC-like orientation. |
| [`tools/safety/run_for_targetcheckup.py`](../tools/safety/run_for_targetcheckup.py) | Retrieves evidence, loads verified manual records, calls the scoring rules, and assembles the result. Also exposes a JSON CLI via `--query` and `--out`. |
| [`tools/safety/fetch_genetics.py`](../tools/safety/fetch_genetics.py) | Retrieves human constraint from gnomAD, tissue expression from the Human Protein Atlas (HPA), and genetic burden associations, therapeutic areas, and mouse phenotypes from Open Targets. |
| [`tools/safety/phewas.py`](../tools/safety/phewas.py) | Reads Genebass and All by All gene results and the local AZ PheWAS index, normalizes the evidence, and scores directional burden results. |
| [`tools/safety/judge.py`](../tools/safety/judge.py) | Applies the scoring and red-flag rules without network access. |
| [`data/raw/genetic_safety_manual.csv`](../data/raw/genetic_safety_manual.csv) | Supplements database coverage with curated literature. The runner uses rows marked `verified=yes` for the resolved gene and retains their provenance. |

The adapter accepts the resolver's target record. The gene symbol identifies the manual records and gnomAD query. The Ensembl ID supports the burden, expression, and knockout lookups. Pass the selected disease's ontology `id` to exempt that disease from the phenome-wide penalty.

## Scoring

| Component                     | Rule                                                                                                                                                                                                                                                                                                                                      |
| ----------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Phenome-wide association scan | Deducts 0 for zero affected organ systems, 2.5 for one, or 5 for two or more. The rule looks for increased risk with reduced gene function, excludes the selected disease and curated signals marked as contradicted, and uses the first eligible therapeutic area. A row without an eligible area remains visible as evidence and contributes zero organs. |
| Loss-of-function tolerance    | LOEUF below 0.45 earns 1 point, 0.45 to below 0.60 earns 2, and 0.60 or above earns 3. LOEUF is the upper confidence bound on the observed-to-expected loss-of-function variant ratio.                                                                                                                                                    |
| Tissue expression             | HPA RNA detected in a single tissue or in some tissues earns 3 points, detection in many earns 2, and detection in all earns 1.                                                                                                                                                                                                           |
| Mouse knockout phenotypes     | The draft filter retains single-gene `tm` or IMPC models. Mortality, aging, or reproductive phenotype classes earn 1 point, other abnormalities earn 2, and exclusively normal phenotypes earn 3.                                                                                                                                         |

A genetic red flag requires a harmful loss-of-function association, a p-value below `5e-8`, and an ontology ID in the configured lethal phenotype list. The list includes sudden death, malignant neoplasm, heart failure, liver failure, ventricular fibrillation, and cardiac arrest. Myocardial infarction and stroke signals appear in caveats. Constraint, expression, and knockout findings contribute to their component scores.

The baseline score is `10 × sum(available baseline points) / (3 × number of available baseline components)`. The final `safety_score` is `max(0, baseline_score − phewas_penalty)`, rounded to two decimals after subtraction. Both scores are null when all three baseline components are unavailable. Higher scores indicate fewer concerns under the available scoring rules. For example, with 3 LoF points, 2 expression points, missing knockout data, and one affected organ, the baseline is 8.33 and the final score is 5.83.

### Phenome-wide evidence states

| State | Interpretation |
| --- | --- |
| `harmful` | An eligible adverse association was detected. Its organ contributes to the penalty if an eligible mapping is available. |
| `reassuring` | For this phenotype, a QC-passing pLoF or PTV association has an upper 95% odds ratio bound strictly below 1.5 and no eligible harmful association was detected. The penalty is zero for this phenotype. |
| `insufficient` | Available data cannot establish either state. Examples include missing associations, an unavailable odds ratio bound, and a bound at or above 1.5 in the absence of an eligible harmful signal. The penalty is zero for this phenotype. |

Harmful findings take precedence for a phenotype. The scan summary reports the strongest state present, in the order harmful, reassuring, insufficient. Inspect `phenotype_evidence` for individual states. Reassuring evidence applies to the assessed phenotype and contributes zero bonus points. Missing associations remain a coverage gap.

## Results and evidence

- Each component returns `status`, `points`, and `evidence_ids`. Missing or failed baseline components have null points. PheWAS uses a penalty and always has null points.
- `findings` contains source records. `evidence` contains claims and references with source, query, retrieval time, and release where available. Curated literature cites its PMID and marks records with contradictory evidence as `conflicting`.
- The adapter reports `Concern identified` for a red flag, harmful PheWAS evidence, or a below-maximum baseline component. It reports `Insufficient evidence` when coverage is incomplete and no concern was identified. A numerical score can accompany either status.
- `evidence_status` is `sufficient` when all three baseline components are available, PheWAS has a harmful or reassuring state with no reported insufficient phenotype, and the assessment completed without errors. Otherwise it is `insufficient`. This field describes coverage independently of the numerical score.
- An empty database result may reflect limited coverage. Source failures appear in caveats, and the result can retain findings and flags from other sources. Source records preserve the language and values supplied by the underlying dataset.

## Supplemental gene-level PheWAS

Pass a `phewas` configuration to the target adapter or either pair screen. The JSON runner accepts the same object in the query’s `phewas` field. The supplemental queries run only when this configuration is supplied.

The AZ 470k archive contains XZ-compressed binary and quantitative CSVs. Build the SQLite index once before enabling AZ. The builder streams both members and retains the supported models through the configured p-value limit. An interpreter without `lzma` uses the system `unzip` and `xz`.

```bash
python -B -m tools.safety.phewas \
  'data/raw/Release 470k + Proteomics-selected.zip' \
  data/az_phewas_470k.sqlite
```

```python
from tools.adapters.safety import assess_target_safety

options = {
    "sources": ["genebass", "az_phewas", "all_by_all"],
    "az_index": "data/az_phewas_470k.sqlite",
}
result = assess_target_safety(target, disease=disease, phewas=options)
```

Gene-level records retain the stable Ensembl ID, gene symbol, raw phenotype identifier, mapped ontology ID, tested model, burden p-value, effect size, available confidence interval, cohort, and source. The built-in phenotype map covers exact names for the existing lethal outcomes. To extend it, supply `phenotypes[source][native_id]` records with a reviewed `id`, `organ`, and `severity` (`lethal`, `clinical`, or `minor`). For AZ, use the full `Phenotype` value as `native_id` because a UK Biobank field number can cover multiple distinct outcomes. Set `exclude=True` for irrelevant phenotypes. For quantitative effects supply `effect_scale="standardized_beta"` and an outcome-specific `adverse_direction` of `increase` or `decrease`. Use `effect_scale="log_odds"` only where the source documents that interpretation. The score uses the directional burden p-value alongside its corresponding effect estimate. Synonymous models and SKAT-only results cannot contribute.

| Source | Coverage and QC |
| --- | --- |
| Genebass | Queries the pLoF model first and retains low-confidence missense-containing masks for review. Public responses inspected here omit the QC flags needed to award a score. |
| AZ PheWAS | Scores supported PTV, combined PTV/damaging missense, and rare damaging models with finite effect estimates and usable reported sample and carrier counts. The default minimum is five carriers. |
| All by All | The Python wrapper queries the public gene PheWAS endpoint and joins phenotype QC and cohort metadata. A passing phenotype burden QC flag and minimum allele count are required. Rows with direction alone and no comparable effect size remain unscored. |

The association score is the product of statistics, effect, severity, and functional relevance, on a 0–1 scale. The `levels` option overrides the ordered three entries for `statistics`, `odds_ratio`, or `beta`. Supply each entry as `[cutoff, weight]` and use null for the third cutoff. A wider statistical cutoff requires rebuilding the AZ index with a matching `--p-max`. Use `severity_weights` and `functional_weights` for optional category-weight overrides.

| Factor | Default score tiers |
| --- | --- |
| Statistics | `p < 5e-8` → 1, `p < 1e-5` → 0.5, otherwise 0 |
| Binary adverse effect | OR ≥ 2 → 1, OR ≥ 1.2 → 0.5, OR > 1 → 0.25 |
| Standardized adverse quantitative effect | Absolute beta ≥ 0.5 → 1, ≥ 0.2 → 0.5, otherwise 0.25 |
| Severity | Lethal → 1, clinically relevant → 0.5, minor → 0.25 |
| Functional relevance | pLoF/PTV → 1, combined pLoF and damaging missense → 0.5, damaging missense → 0.25 |

A mapped adverse association with a nonzero score contributes its organ to the affected-organ count. Multiple signals for the same organ contribute once. Open Targets and verified literature organ mappings take precedence for phenotypes they already cover. The queried disease remains exempt from the phenome-wide penalty. A supplemental source can trigger the genetic red-flag gate only for a scored pLoF/PTV association with a configured lethal outcome and `p < 5e-8`.

Set `phewas.organ_penalties` to change the penalty tiers. Each entry contains the minimum organ count and the deduction in 0–10 points. The default is `[[1, 2.5], [2, 5]]`. Counts must be positive and strictly increasing. Penalties must be nondecreasing and between 0 and 10. Use `{"sources": [], "organ_penalties": [[1, 2], [2, 4]]}` to change the tiers without enabling supplemental sources.

Rows and scoring reasons appear in `findings.supplemental_phewas`. Source coverage appears in `phewas_sources`, with statuses `ok`, `empty`, `unavailable`, `partial`, or `error`. An empty source or the absence of qualifying adverse findings from these supplemental lookups cannot supply a passing phenome-wide component by itself. [Genebass methods](https://app.genebass.org/walkthrough) · [All by All gene API](https://github.com/broadinstitute/all-by-all-aou-browser/blob/main/axaou-server/src/genes/routes.rs) · [AZ PheWAS Portal](https://www.azphewas.com/)

### Expected output structure

`assess_target_safety(target, disease=None, *, phewas=None)` returns a dictionary that can be serialized as JSON.

| Field | Type and contents |
| --- | --- |
| `contract_version`, `agent`, `agent_version` | Strings containing the result format version (`0.3`), agent name (`safety`), and Git revision or `unknown`. |
| `query_id`, `run_at` | Optional query ID and UTC timestamp. The scanner adapter leaves `query_id` null. |
| `target`, `disease` | Objects with nullable fields. `target` contains `symbol` and `uniprot`. `disease` contains `name` and `efo`, where `efo` carries the supplied ontology ID. |
| `target_id` | UniProt accession, Ensembl ID, gene symbol, or null, in that order of preference. |
| `status` | `ok`, `empty`, or `error`. An `error` result may still include partial evidence. |
| `safety_status` | `Concern identified`, `No concern identified`, or `Insufficient evidence`. |
| `evidence_status` | `sufficient` or `insufficient`. Inspect `a3_items` and `caveats` for coverage gaps. An `empty` phenome-wide result indicates no usable evidence was returned. An `error` indicates a failed lookup or assessment. |
| `a3_items` | Object keyed by `phewas`, `lof`, `expression`, and `knockout`. Each item has `status` (`ok`, `empty`, or `error`), `points` (number or null), and `evidence_ids` (array of strings). PheWAS also has `evidence_state`, `phenotype_evidence` keyed by phenotype identifier or label, `affected_organs`, and `penalty`. |
| `rule_basis` | Version identifier for the component and red-flag rules. |
| `red_flags` | Array of objects containing a `reason` string and an `evidence_ids` array. |
| `findings` | Object containing `burden_associations`, `manual_genetic`, and `mouse_phenotypes` arrays and `constraint` and `expression` objects. |
| `evidence` | Array of objects containing `id`, `claim`, `value`, `unit`, `direction`, `counts_toward`, and `source`. The source object contains `database`, `version`, `url`, `query`, and `retrieved_at`. Curated literature also has `strength`. |
| `caveats` | Array of strings describing assumptions, gaps, and source failures. |
| `baseline_score`, `baseline_component_count` | Baseline score from 0 to 10, or null when the number of available baseline components is zero. The count ranges from 0 to 3. |
| `phewas_penalty`, `safety_score` | PheWAS deduction and final score, both on the 0–10 scale. The final score is null when the baseline is unavailable. |
| `exclusion_reason` | Null at the target level. The SL screen records a reason at the pair level. |

When validation or assembly fails before components are assembled, `a3_items` and `rule_basis` may be absent. The adapter still returns `findings: {}` and `red_flags: []`. The JSON CLI emits the score breakdown with the runner result. The adapter adds `target_id`, `safety_status`, `evidence_status`, and `exclusion_reason`.

## SL pair safety screen

Pass ranked, resolved SL pairs to `screen_sl_safety()`. Use the same optional disease record for both targets. The screen assesses each UniProt accession once per call and preserves the input ranking within each output list.

```python
from tools.safety.screen import screen_sl_safety

screened = screen_sl_safety(ranked_pairs, disease={"id": "MONDO_0005105"})
```

| Field | Contents |
| --- | --- |
| `eligible_pairs` | Pairs for which neither target returned a red flag, including pairs with incomplete evidence or component concerns. |
| `excluded_pairs` | Pairs for which at least one target returned a red flag, including assessments that also report a source error. |
| `pair["safety"]` | The full `target_a` and `target_b` assessments, pair `safety_score`, `evidence_status` that is sufficient only when both targets have sufficient coverage, `red_flags` with target attribution, and `exclusion_reason` equal to `target_red_flag` for excluded pairs or null for eligible pairs. |

The pair score is the lower of the two target scores. It is null when either target score is unavailable. The score is available for downstream ranking, and the screen preserves input order. Keep excluded pairs for reporting and pass eligible pairs to the planned degrader lookup. Eligibility means the current rule found no exclusion trigger. Target-level status and source caveats communicate evidence limitations.

## RIPTAC-like anchor safety screen

Pass the `pairs` list returned by `rank_riptac_pairs()` to the safety screen.

```python
from tools.safety.screen import screen_riptac_safety

screened = screen_riptac_safety(ranked_report["pairs"], disease=disease)
```

The screen returns `eligible_orientations` and `excluded_orientations` in input order within each list. It assesses each anchor accession once per call and excludes an orientation when its anchor returns a red flag. Component concerns and missing evidence remain visible in eligible orientations. If both directions appear in the shortlist, each direction is assessed independently.

Each result updates `anchor_safety_status` and adds a `safety` record with the complete `anchor` assessment, its nullable 0–10 `safety_score` and `evidence_status`, and `exclusion_reason` set to `anchor_red_flag` for excluded orientations or null for eligible orientations. The screen covers the supplied shortlist. A reverse orientation outside that shortlist has no safety result.

## Regression cases from the original handoff

- **PCSK9** exercises manual evidence and conflicting findings. The curated diabetes signals include a reference to FOURIER (PMID 28927706). Contradicted rows remain visible without a phenome-wide deduction.
- **SOST** exercises the manual evidence path when database coverage is limited. An associated myocardial infarction or stroke appears in caveats under the current rule.
- An unresolved target should return insufficient evidence. A failed gnomAD lookup should mark loss-of-function tolerance as an error while retaining evidence gathered from other sources.
