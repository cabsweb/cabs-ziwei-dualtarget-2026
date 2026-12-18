# Reproduce the RIPTAC-like preprocessing run

The processor builds gene identifiers, cancer cohorts, and seven Parquet tables from local source files. Start from a checkout that includes [the processor](../tools/data_processors.py), [the cohort rules](../data/cancer_cohort_rules.tsv), and [the Python requirements](../requirements.txt). The raw downloads and generated tables are local to each checkout.

## 1. Set up Python and collect the inputs

Activate a Python virtual environment and run these commands from the project root.

```sh
python -m pip install -r requirements.txt
mkdir -p data/raw
```

The reference run used Python 3.10.12, NumPy 2.2.6, pandas 2.3.1, and PyArrow 23.0.1. If PyArrow is installed under `tmp/parquet_deps` in this checkout, add that directory to `PYTHONPATH` before invoking the processor.

Save each input under `data/raw/` with the filename shown below. Keep Xena files compressed and preserve the original HPA ZIP member names. The reference inputs in this list occupy about 4 GB. The streaming runs fit under the project's 16 GB RAM target.

| Local filename | Source and reference snapshot |
|---|---|
| `TcgaTargetGtex_rsem_gene_tpm.gz` | UCSC Toil, TCGA TARGET GTEx, **RSEM tpm**, version 2016-09-03. [Xena Toil hub](https://xenabrowser.net/datapages/?host=https%3A%2F%2Ftoil.xenahubs.net) |
| `TCGA-GTEx-TARGET-gene-exp-counts.deseq2-normalized.log2.gz` | UCSC Toil, **RSEM expected_count (DESeq2 standardized)**, version 2018-05-08. [Xena dataset](https://xenabrowser.net/datapages/?dataset=TCGA-GTEx-TARGET-gene-exp-counts.deseq2-normalized.log2&host=https%3A%2F%2Ftoil.xenahubs.net) |
| `TcgaTargetGTEX_phenotype.txt.gz` | TCGA TARGET GTEx phenotype metadata. The reference archive is identified by its checksum below. [Xena Toil hub](https://xenabrowser.net/datapages/?host=https%3A%2F%2Ftoil.xenahubs.net) |
| `gencode.v23.annotation.gtf.gz` | Human release 23, GRCh38.p3, comprehensive annotation for the reference chromosomes (CHR), GTF. [GENCODE release 23](https://www.gencodegenes.org/human/release_23.html) · [GTF download](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_23/gencode.v23.annotation.gtf.gz) |
| `hgnc_complete_set.tsv` | Save the complete approved HGNC TSV as this filename. The live download changes over time. Use a matching archived snapshot if available. [HGNC download and archive information](https://www.genenames.org/download/) · [Current TSV download](https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt) |
| `oncotree_2026_11_20.json` | OncoTree `oncotree_2026_11_20`, JSON array returned by the API request below. [OncoTree](https://oncotree.mskcc.org/) |
| `normal_ihc_data.tsv.zip` | HPA normal tissue IHC. [HPA downloads](https://www.proteinatlas.org/about/download) |
| `cancer_data.tsv.zip` | HPA cancer IHC staining counts. [HPA downloads](https://www.proteinatlas.org/about/download) |
| `subcellular_location.tsv.zip` | HPA subcellular localization. [HPA downloads](https://www.proteinatlas.org/about/download) |
| `cancer_cptac.tsv.zip` | HPA CPTAC protein abundance comparisons. The protein stage can omit it when run on its own with an existing crosswalk. The full build requires it for identifier collection. [HPA cancer data](https://www.proteinatlas.org/humanproteome/cancer/data) |
| `rna_tissue_consensus.tsv.zip` | HPA normal tissue RNA consensus, used to collect gene identifiers. [HPA downloads](https://www.proteinatlas.org/about/download) |
| `CRISPRGeneEffect.csv` | DepMap model-by-gene CRISPR effects. The gene headers use `SYMBOL (Entrez ID)`. [DepMap downloads](https://depmap.org/portal/data_page/) |
| `Model.csv` | DepMap model metadata with `ModelID`, `OncotreeCode`, and `CellLineName`. [DepMap downloads](https://depmap.org/portal/data_page/) |
| `OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv` | DepMap model RNA, log2(TPM + 1). The input needs `ModelID` and `IsDefaultEntryForModel` metadata and `SYMBOL (Entrez ID)` gene headers. [DepMap downloads](https://depmap.org/portal/data_page/) |

Fetch the pinned OncoTree catalog with this command.

```sh
curl --fail --silent --show-error \
  'https://oncotree.mskcc.org/api/tumorTypes?version=oncotree_2026_11_20' \
  --output data/raw/oncotree_2026_11_20.json
```

Keep the three DepMap files from a compatible release and record their release identifiers. The exact local DepMap and HPA releases used for the reference run remain unverified. The HGNC checksum identifies the downloaded snapshot, but its archived equivalent has yet to be confirmed. Use the checksums to distinguish an exact input match from a rebuild with newer files. Expect results to change when the inputs change.

## 2. Verify the reference input snapshot

Run this check from the project root with GNU `sha256sum`. These are hashes of the input bytes used locally.

```sh
sha256sum -c <<'SHA256'
a8c36cb16ef82eccb0b6e1e62a2af3ab9d54c1f56735bc59dfac4cbbe2391d4d  data/raw/TcgaTargetGtex_rsem_gene_tpm.gz
0dc8f6781e0902d4ef20556220e30869558846366e36a85968ce1fc16e4c7aa2  data/raw/TCGA-GTEx-TARGET-gene-exp-counts.deseq2-normalized.log2.gz
ba4d4461cff0fe5e91cc3e58f793aa47ff3c5d6fbf77d65ccff5a07231aaf2db  data/raw/TcgaTargetGTEX_phenotype.txt.gz
adfda26c291cfb68ae13b54b285f1c0023abc2dfc703b8871f43b9655ab64a56  data/raw/gencode.v23.annotation.gtf.gz
40c6b8be5076a51627fad2ce94a7d3b454d02eeae29a235548b1d73834bca4ea  data/raw/hgnc_complete_set.tsv
a60fd6e33caaf766d5dbb74d9ee844d5670c311381cfbf23cede8a7de4ddcf44  data/raw/oncotree_2026_11_20.json
d53cc1d677892359489528fd9ac733656a23f19106b0c975bd84b61b56d99846  data/raw/normal_ihc_data.tsv.zip
37fdc5beb4ccb27196dc41baa262f886ad68ffbf9951eecc8de50ce784011a0e  data/raw/cancer_data.tsv.zip
f01de8b4102bc0b8922d40cd036719830d3274392add11ea558229d652af3d08  data/raw/subcellular_location.tsv.zip
af11ef2158e35435989b1adbbe1be4930f34ebd67c8fe1c5ddcfc9219b3c64a9  data/raw/cancer_cptac.tsv.zip
1238e89fb1094c031db0b44cba9ed97e69f2465bdcc9065d13771fd05414108b  data/raw/rna_tissue_consensus.tsv.zip
1e0c492944a7297c0eda179081a1e81a1cfe41a97628facd7eddbdda1a7504ee  data/raw/CRISPRGeneEffect.csv
65eb1895800e71a963a3ab56e5d08c8d006cb0d9e7aa68f7e34a3810a2a3cbc7  data/raw/Model.csv
252d1fedc7014953b19ffe5d68151b4df973c8078b12c9e5ccd97e292548d177  data/raw/OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv
SHA256
```

## 3. Run a LUAD pilot, then build the tables

From the project root, run the stages in this order.

```sh
python -m tools.data_processors --stage inventory
python -m tools.data_processors --stage identifiers
python -m tools.data_processors --stage cohorts
python -m tools.data_processors --stage expression --cohort LUAD --limit 100
```

On the reference inputs, `data/xena_preprocessing_audit_pilot.json` reports **5,100 normal tissue rows** and **100 LUAD specificity rows**. Both Xena matrices match **513 LUAD primary tumors**, **59 adjacent normals**, and **288 GTEx lung samples**. The pilot writes `normal_tissue_expression_pilot.parquet` and `cancer_specificity_pilot.parquet`, so the full tables retain their own paths.

After the pilot, reuse the crosswalk and cohort mapping with these commands.

```sh
python -m tools.data_processors --stage expression
python -m tools.data_processors --stage dependency
python -m tools.data_processors --stage features
```

For a full build in one command, run `python -m tools.data_processors`. For a separate working directory, create it first and pass the same `--output-dir` to every stage. See the [preprocessing command options](cli.md#preprocessing) for path overrides, pilot settings, and thresholds.

| Stage | Required inputs from earlier stages | Main output under `data/` |
|---|---|---|
| `inventory` | Raw source files | `input_inventory.json` |
| `identifiers` | Raw inputs from Xena, HPA, DepMap, HGNC, and GENCODE | `gene_crosswalk_gencode_v23.jsonl` and `gene_crosswalk_audit.json` |
| `cohorts` | Xena phenotype, DepMap `Model.csv`, OncoTree catalog, and the tracked cohort rules | `cancer_cohort_mapping.json` |
| `expression` | Final gene crosswalk and cohort mapping | `normal_tissue_expression.parquet` and `cancer_specificity.parquet` |
| `dependency` | Final gene crosswalk and cohort mapping | `cancer_model_expression.parquet`, `cancer_model_gene_effect.parquet`, and `cancer_dependency.parquet` |
| `features` | Final gene crosswalk, cohort mapping, full specificity and dependency tables, and raw HPA archives | `protein_expression_evidence.parquet` and `cancer_gene_features.parquet` |

The optional `protein` stage writes the protein evidence table from the raw HPA archives and an existing crosswalk. The `features` stage includes this work and adds the joined cancer-gene table. The sample and model membership needed by the pipeline is stored in the cohort mapping. Audit files record the run's settings and counts.

## 4. Check the outputs

Use these dimensions to check a full run with the reference inputs and default settings. Each example shows selected columns in JSON notation. The KPNA2 specificity example uses rounded values from the reference run. The other examples are mock data.

| Parquet table | Reference dimensions | Row and use | Example fields |
|---|---:|---|---|
| `normal_tissue_expression` | 1,008,729 rows | One gene per GTEx tissue. Compare median TPM, 90th-percentile TPM, and sample counts across normal tissues. | `{"ensembl_id": "ENSG00000182481", "tissue_name": "Lung", "median_tpm": 5.2, "p90_tpm": 9.8, "sample_count": 288}` |
| `cancer_specificity` | 435,138 rows across 22 TCGA cohorts | One gene per cancer. Review tumor abundance and coverage, normal reference values, fold changes, and the RNA specificity decision. | `{"cancer_type": "LUAD", "gene_symbol": "KPNA2", "healthy_fold_change": 8.784, "systemic_fold_change": 1.027, "max_count_normal_tissue_name": "Testis", "is_specific": false}` |
| `cancer_model_expression` | 2,130 models × 18,802 gene columns | One DepMap model per row and one Ensembl ID per gene column. Use TPM to check which models express both candidate genes. | `{"model_id": "ACH-000001", "cancer_type": "LUAD", "source_release": null, "ENSG00000182481": 24.3}` |
| `cancer_model_gene_effect` | 1,361 models × 18,276 gene columns | One DepMap model per row and one Ensembl ID per gene column. Join by model ID to check effector dependency in models that express both candidates. | `{"model_id": "ACH-000001", "cancer_type": "LUAD", "source_release": null, "ENSG00000182481": -0.72}` |
| `cancer_dependency` | 365,520 rows | One gene per cancer. Review median CRISPR gene effect, the fraction of measured models classified as dependent, and the number of measured models. | `{"ensembl_id": "ENSG00000182481", "cancer_type": "LUAD", "median_gene_effect": -0.71, "dependency_coverage": 0.75, "measured_model_count": 24, "is_dependent": true}` |
| `protein_expression_evidence` | 1,568,170 rows | One HPA evidence record. The measurement type indicates tumor staining, normal tissue or cell-type staining, CPTAC, or localization. | `{"ensembl_id": "ENSG00000182481", "measurement_type": "cancer_ihc", "tissue_or_cancer_type": "lung cancer", "staining_high_count": 6, "sample_count": 12}` |
| `cancer_gene_features` | 435,138 rows | One gene per cancer. Review RNA specificity, dependency, and selected HPA evidence together. | `{"ensembl_id": "ENSG00000182481", "cancer_type": "LUAD", "is_specific": false, "is_dependent": true, "hpa_cancer_ihc_detected_count": 9}` |

For KPNA2 in LUAD, the specificity table stores median DESeq2-normalized counts of about 6,116 in tumors, 695 in matched healthy lung, and 5,956 in testis, the highest-expressing normal tissue for this comparison. Adding the run's pseudocount of 1 to the numerator and denominator gives the two ratios in the example. The table stores tumor TPM and coverage in separate columns.

The cohort mapping records which Xena samples and DepMap models belong to each cancer. The gene crosswalk records how source identifiers were linked. To trace a result, check `xena_preprocessing_audit.json` for sample availability and specificity settings, `depmap_preprocessing_audit.json` for model coverage and dependency settings, and `hpa_preprocessing_audit.json` for evidence counts. A null source release denotes an unverified release.

Xena TPM is decoded with `2**x - 0.001`. Xena DESeq2-standardized counts and DepMap RNA TPM are both decoded with `2**x - 1` on their respective measurement scales. Xena fold changes use median normalized counts and a default analytical pseudocount of 1 count. These formulas describe the source units and run settings. [UCSC Xena Toil hub](https://xenabrowser.net/datapages/?host=https%3A%2F%2Ftoil.xenahubs.net)

The specificity table stores `systemic_fc_excl_brain` along with the highest
retained normal tissue, its normalized-count median, and the number of retained
tissues with data. The Xena audit records the exact excluded labels and the
`systemic_fold_excl_brain` threshold. Runtime threshold changes use the stored
ratio. Changing which tissues are excluded, such as by passing
`--exclude-spinal-cord`, requires rerunning expression preprocessing. Rerun
the features stage to carry the updated data into `cancer_gene_features.parquet`.

See the [screening design](RIPTAC_like_pairs.md) for field definitions and interpretation of the evidence.
