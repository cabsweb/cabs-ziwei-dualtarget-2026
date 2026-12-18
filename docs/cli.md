# Command-line reference

Run these entry points from the repository root with the project Python environment active. Each configurable command accepts `-h` or `--help`. Paths supplied on the command line are relative to the working directory unless absolute. The defaults shown as `data/` paths resolve from the repository root. See the [preprocessing walkthrough](preprocess.md) for dependency installation and the raw input manifest.

## Preprocessing

```sh
python -m tools.data_processors --help
python -m tools.data_processors --stage expression --cohort LUAD --limit 100
```

| Option | Default | What it controls |
| --- | --- | --- |
| `--stage {all,inventory,identifiers,cohorts,expression,dependency,protein,features}` | `all` | Selects a stage. A full build runs the stages in dependency order, and its features stage also builds the protein evidence table. |
| `--raw-dir PATH` | `data/raw/` | Source file directory. Pass `--catalog` separately if the catalog also lives outside its default location. |
| `--output-dir PATH` | `data/` | Existing directory for generated Parquet and JSON files. Later stages read their intermediate files from this directory. Use the same path across stages. |
| `--cohort-rules PATH` | `data/cancer_cohort_rules.tsv` | Mapping rules used by the cohorts stage. |
| `--catalog PATH` | `data/raw/oncotree_2026_11_20.json` | OncoTree tumor-type JSON array for the pinned release, used by the cohorts stage. |
| `--cohort CODE` | All explicitly mapped TCGA cohorts | Selects a cohort for an expression pilot. Repeat the option to select several codes. |
| `--limit N` | All matched genes | Sets a positive pilot limit on matched genes read from each Xena matrix. |

Both `--cohort` and `--limit` require `--stage expression` and write files with a `_pilot` suffix. Downstream stages consume the full expression filenames. For stage prerequisites and expected outputs, see the [build instructions](preprocess.md#3-run-a-luad-pilot-then-build-the-tables).

### Expression and specificity options

These options apply to `--stage expression` and the expression portion of `--stage all`. TPM means transcripts per million. Fold changes use linear DESeq2-normalized counts.

| Option | Default | What it controls |
| --- | --- | --- |
| `--coverage-tpm FLOAT` | `10.0` | Minimum TPM for an individual tumor sample to count toward expression coverage. Changing it recalculates coverage from the Xena matrix. |
| `--median-tpm FLOAT` | `10.0` | Minimum median tumor TPM for RNA specificity. |
| `--min-coverage FLOAT` | `0.5` | Minimum fraction of measured tumor samples meeting the per-sample TPM cutoff. Accepts values from 0 to 1. |
| `--healthy-fold FLOAT` | `4.0` | Minimum tumor-to-matched-healthy fold change. |
| `--systemic-fold FLOAT` | `2.0` | Minimum tumor fold change relative to the highest-expressing GTEx tissue for that gene. |
| `--systemic-fold-excl-brain FLOAT` | `2.0` | Minimum alternate systemic fold change for the blood–brain barrier (BBB) review group. See the [tissue and eligibility rules](RIPTAC_like_pairs.md#44-specificity-classification). |
| `--exclude-spinal-cord` | Off | Also omits the GTEx spinal cord group from the brain-excluded reference. The full systemic comparison still includes it. |
| `--min-samples N` | `10` | Positive minimum measured sample count for each required group. The check covers tumor TPM, tumor DESeq2 counts, and matched healthy DESeq2 counts. |
| `--fold-pseudocount FLOAT` | `1.0` | Positive value added to both group medians when calculating a fold change, in normalized-count units. |

### DepMap dependency options

These options apply to `--stage dependency` and the dependency portion of `--stage all`.

| Option | Default | What it controls |
| --- | --- | --- |
| `--effect-threshold FLOAT` | `-0.5` | Maximum CRISPR gene-effect score for a measured model to count as dependent. The cohort median must also meet this cutoff. |
| `--min-models N` | `3` | Positive minimum number of models with a gene-effect measurement for a dependency decision. |
| `--min-dependency-coverage FLOAT` | `0.5` | Minimum fraction of measured models that meet the effect cutoff. Accepts values from 0 to 1. |

## Cancer specificity summary

```sh
python -m tools.specificity.features LUAD --data-dir data
```

| Argument or option | Default | What it controls |
| --- | --- | --- |
| `cancer` | Required | OncoTree cancer code, such as `LUAD`. |
| `--data-dir PATH` | `data/` | Directory containing the full specificity table, cohort mapping, Xena audit, and HPA protein evidence. |

The command prints counts for RNA specificity, BBB-dependent candidates, and HPA support. It reports when the selected code has no processed specificity rows. Python callers can pass classification overrides through `build_specificity_features()` or `assess_specificity()`. See the [specificity module interfaces](RIPTAC_like_pairs.md#46-specificity-module).

## RIPTAC-like pair generation

```sh
python -m tools.riptac.candidates LUAD --limit 10 --data-dir data > luad_pairs.json
```

| Argument or option | Default | What it controls |
| --- | --- | --- |
| `cancer` | Required | OncoTree cancer code, such as `LUAD`. |
| `--limit N` | `20` | Positive maximum number of ranked orientations in the JSON output. The orientation count covers the full eligible candidate stream. |
| `--data-dir PATH` | `data/` | Directory containing the processed specificity, dependency, HPA, and model tables, plus their mapping, crosswalk, and audit inputs. |

The report is written to standard output and can be redirected to a file. It includes pool sizes, excluded mappings, the total orientation count, and the ranked records. Python callers can pass specificity, dependency, or model TPM overrides through `rank_riptac_pairs()`. See the [pair-generation interface](RIPTAC_like_pairs.md#74-module-inputs-and-outputs).

## Standalone target safety runner

```sh
python -m tools.safety.run_for_targetcheckup --query query.json --out safety.json
```

| Option | Default | What it controls |
| --- | --- | --- |
| `--query PATH` | Required | Input JSON file with the resolved target and optional disease context. |
| `--out PATH` | Required | Destination for the runner result JSON. The runner creates any missing parent directories and replaces an existing output file at this path. |

For the query, set `status` to `"ok"` and supply a resolved gene symbol in `target.symbol`. Include `target.ensembl` for Ensembl-based evidence lookups and `target.uniprot` for protein identity. An optional `disease` object can supply `id` for the disease exclusion rule and `label` or `name` for display. An optional `query_id` is copied to the output.

```json
{
  "status": "ok",
  "target": {
    "symbol": "KPNA2",
    "ensembl": "ENSG00000182481"
  }
}
```

The runner reports assessment success, partial evidence, or failure in the JSON `status` field. The command exits with code 0 after it successfully writes the JSON, including when that field is `"error"`. The result uses the runner's evidence structure. See the [safety checker documentation](safety_checker.md#expected-output-structure) for the fields added by the Python adapter.

## Inventory and diagnostic entry points

| Command | Behavior |
| --- | --- |
| `python -m tools.data_preprocess` | Prints the input inventory for `data/raw/` as JSON. This compatibility command takes zero arguments. Use the configurable preprocessing inventory stage to select a different source or output directory. |
| `python -m tools.idmap` | Runs fixed UniProt and Open Targets resolver examples and prints their results. |
| `python -m tools.pair_evidence.seed` | Runs a fixed melanoma seed lookup against Open Targets as a developer check. |
| `python -m tools.safety.fetch_genetics` | Prints gnomAD responses for the fixed developer examples. |
