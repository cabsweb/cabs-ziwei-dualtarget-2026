# Degrader conjugation literature search

Run the standalone literature module after reviewing the pair report. Select pairs with degrader coverage for both proteins to retrieve published conjugation strategies and structure-based reaction precedents in a separate report. The search is outside scoring and ranking. [Workflow](workflow.md#optional-degrader-conjugation-review)

## Input and usage

Copy the `pair_id` values for the pairs you want to review. Pass these IDs with the report returned by `search_candidate_degraders()`. The module reads `pairs`, `targets`, and `compounds` and submits queries for the selected pairs with `coverage == "both"`.

```python
from tools.pipeline import search_candidate_literature

report = search_candidate_literature(
    degrader_report,
    pair_ids=["O00311:P15056", "O00444:P15056"],
    compound_limit=2,
    result_limit=10,
)
```

From the repository root, run the same entry point on a saved degrader report.

```bash
python -m tools.literature.literature \
  tmp/mel_degrader_search.json tmp/mel_conjugation_literature.json \
  --pair-id O00311:P15056 --pair-id O00444:P15056 --compound-limit 2 --result-limit 10
```

The CLI requires a selection. Repeat `--pair-id` to choose individual records, use `--pair-limit N` to review the first N fully covered pairs in report order, or use `--all-covered` for a full run. The library retains its full-run default when called without selection arguments. Unknown, ineligible, or ambiguous IDs are rejected before network requests. The output follows report order.

The module uses the existing `requests` dependency. It needs network access to Europe PMC, PubChem, the Open Reaction Database, SureChEMBL, and Google Patents. `result_limit` caps the results kept per query, and `remaining_fully_covered_count` records all fully covered pairs outside the selection.

## Search strategy

| Stage | Method | Evidence returned |
| --- | --- | --- |
| Select compounds | Start with shared dual-degrader hits, then favor curated records and compounds with structures. Select up to two per target by default. | Selected IDs and the number of available compound matches for each target. |
| Resolve structures | Query PubChem by InChIKey or SMILES to recover exact identity, names, or a missing structure. Use the local record and retain the lookup status. | PubChem identity records keyed by compound ID. |
| Search primary sources | Query Europe PMC using target and compound names with conjugation and linker terms. Look up up to three references per selected compound and target. Follow a bounded set of relevant references from reviews. Retrieve numbered patent descriptions when compound records or search results supply a patent identifier. | Original articles and patents with a linked passage describing a chemical reaction. |
| Search published reactions | Query the full ORD corpus and run a separate search restricted to US patent provenance. Both searches require the motifs to occur in the same product. For individual degraders, also require an exact input reactant match and exclude records returning the unchanged reactant as a product. | Reaction identifiers, compound IDs, match types, and primary patent links when returned by the patent search. |
| Find European and international patents | Search SureChEMBL by substructure using the selected compound SMILES and inspect the original descriptions of returned `EP` and `WO` publications. Deduplicate by publication number before fetching the description. | Patent numbers in the query report and a publication entry for each patent with a qualifying reaction passage. |

The publication search starts without a cancer filter. An experiment in a different model can still provide an attachment-site precedent. Reviews supply citations for one search pass and are excluded from `publications`. The module inspects abstracts, up to five accessible full-text XML articles per pair, and publicly available patent descriptions. A qualifying passage must describe a reported chemical transformation and mention a selected compound or both targets. Each retained passage links to the source and carries any attachment-site, linker, and degradation-activity cues. Proposed reactions and keyword-only hits are excluded.

## Structure queries

By default, the compound's SMILES supplies the product pattern. ORD evaluates that pattern as SMARTS. Use a scaffold SMARTS when the full degrader structure is too restrictive, for example when a reported attachment changes a group on the parent molecule. Use the same override through the library argument `scaffold_smarts` or the CLI option `--scaffold-smarts path/to/map.json`. The JSON object maps a degrader report compound ID to its vetted SMARTS pattern.

| Match basis | Interpretation |
| --- | --- |
| `two_product_motifs` | Both patterns matched one recorded product. Their atom matches may overlap. Review the reaction structure to confirm the attachment and that the two components were chemically joined. |
| `exact_reactant_retained_motif` | A reported reactant matches the selected degrader and a product contains the selected motif. Review the record to identify whether the transformation offers a relevant attachment precedent. |

The USPTO search uses the hosted ORD corpus, which includes the USPTO grant datasets for 1976–2016. The full-corpus and US-patent searches each have their own result limit. A reaction found by both searches appears once by ORD ID. Patent links accompany structural leads for review. The publication evidence filter still requires a linked reaction passage in the article or patent. [ORD structure search](https://open-reaction-database.org/search) · [ORD dataset inventory](https://github.com/Open-Reaction-Database/ord-data#retired-dataset-ids)

SureChEMBL associates structures with patent documents. The module filters a bounded page of results for `EP` and `WO` and marks capped searches as `partial`. A structure hit leads to document review. It enters `publications` only if the original patent description supplies a qualifying reaction passage. The SMARTS override applies to ORD queries. [SureChEMBL REST API](https://www.surechembl.org/api/docs)

## Output and verification

| Field | Contents |
| --- | --- |
| `fully_covered_count`, `searched_count`, `remaining_fully_covered_count` | Input and run scope. |
| `pairs[].queries` | Per-source request status, search input, count where available, and any validation or service error. A capped result is marked `partial`. |
| `pairs[].publications` | Original article or patent IDs, citations, query provenance, and at least one linked reaction passage. |
| `pairs[].publication_exclusions` | Counts of reviews, other publication types, and records without a qualifying reaction passage. |
| `pairs[].reactions` | ORD reaction links, matched compounds, and contributing sources, grouped by reaction ID. US patent matches also include `patent_number` and `patent_url`. |
| `pairs[].search_status` and `literature_status` | Retrieval completeness and the literature review state. A completed search with no relevant work identified has a distinct label from an incomplete search. |

The offline suite checks gating, identifier deduplication, review citation expansion, patent paragraph links, reaction-passage filtering, source errors, and same-product matching.

```bash
python -m unittest tests.literature.test_literature
```
