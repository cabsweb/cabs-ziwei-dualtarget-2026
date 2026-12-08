# Protein target safety checker

The checker screens each resolved protein target after identifier mapping and before degrader lookup. It uses genetic loss of function as a proxy for protein degradation. The scoring rules come from the October 2026 TargetCheckup handoff and are preliminary.

## Structure

| File | Responsibility |
| --- | --- |
| [`tools/identifiers.py`](../tools/identifiers.py) | Resolves candidate protein identifiers through the shared UniProt resolver. |
| [`tools/adapters/safety.py`](../tools/adapters/safety.py) | Exposes `assess_target_safety(target, disease=None)` and assigns the screening status. |
| [`tools/safety/run_for_targetcheckup.py`](../tools/safety/run_for_targetcheckup.py) | Retrieves evidence, loads verified manual records, calls the scoring rules, and assembles the result. Also exposes a JSON CLI via `--query` and `--out`. |
| [`tools/safety/fetch_genetics.py`](../tools/safety/fetch_genetics.py) | Retrieves human constraint from gnomAD, tissue expression from the Human Protein Atlas (HPA), and genetic burden associations, therapeutic areas, and mouse phenotypes from Open Targets. |
| [`tools/safety/judge.py`](../tools/safety/judge.py) | Applies the scoring and red-flag rules without network access. |
| [`data/raw/genetic_safety_manual.csv`](../data/raw/genetic_safety_manual.csv) | Supplements database coverage with curated literature. The runner uses rows marked `verified=yes` for the resolved gene and retains their provenance. |

The adapter accepts the resolver's target record. The gene symbol identifies the manual records and gnomAD query. The Ensembl ID supports the burden, expression, and knockout lookups. Pass the selected disease's ontology `id` when the phenotype for that disease should be excluded from the phenome-wide point deduction.

## Scoring

| Component | Rule |
| --- | --- |
| Phenome-wide association scan | Starts at 8 points and deducts 4 per distinct affected organ system, with a floor of 0. The rule looks for increased risk with reduced gene function, excludes the selected disease and curated signals marked as contradicted, and uses the first eligible therapeutic area. A row without an eligible area remains visible as evidence. |
| Loss-of-function tolerance | LOEUF below 0.45 earns 1 point, 0.45 to below 0.60 earns 2, and 0.60 or above earns 3. LOEUF is the upper confidence bound on the observed-to-expected loss-of-function variant ratio. |
| Tissue expression | HPA RNA detected in a single tissue or in some tissues earns 3 points, detection in many earns 2, and detection in all earns 1. |
| Mouse knockout phenotypes | The draft filter retains single-gene `tm` or IMPC models. Mortality, aging, or reproductive phenotype classes earn 1 point, other abnormalities earn 2, and exclusively normal phenotypes earn 3. |

A genetic red flag requires a harmful loss-of-function association, a p-value below `5e-8`, and an ontology ID in the configured lethal phenotype list. The list includes sudden death, malignant neoplasm, heart failure, liver failure, ventricular fibrillation, and cardiac arrest. Myocardial infarction and stroke signals appear in caveats. Constraint, expression, and knockout findings contribute to their component scores.

## Results and evidence

- Each component returns `status`, `points`, and `evidence_ids`. Missing or failed components have null points.
- `findings` contains source records. `evidence` contains claims and references with source, query, retrieval time, and release where available. Curated literature cites its PMID and marks records with contradictory evidence as `conflicting`.
- The adapter reports `Concern identified` when a red flag fires or a component loses points. It reports `Insufficient evidence` when evidence is incomplete and no concern is identified. `No concern identified` means all four components were assessed without triggering the draft concern criteria.
- An empty database result may reflect limited coverage. Source failures appear in caveats, and the result can retain findings and flags from other sources. Source records preserve the language and values supplied by the underlying dataset.
- The aggregate `safety_score` and `exclusion_reason` remain null pending validation of ranking and pair-exclusion rules.

## Regression cases from the original handoff

- **PCSK9** exercises manual evidence and conflicting findings. The curated diabetes signals include a reference to FOURIER (PMID 28927706). Contradicted rows remain visible without a phenome-wide deduction.
- **SOST** exercises the manual evidence path when database coverage is limited. An associated myocardial infarction or stroke appears in caveats under the current rule.
- An unresolved target should return insufficient evidence. A failed gnomAD lookup should mark loss-of-function tolerance as an error while retaining evidence gathered from other sources.
