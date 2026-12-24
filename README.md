# A dual-target protein degradation search agent in cancer therapy
**2026 CABS Winter Internship - Ziwei He|Yongli Shan**

> **Beta prerelease.** This build is for testing and feedback.

## Local deployment

1. [Download DualTarget Local UI v0.1.0 beta](https://github.com/cabsweb/cabs-ziwei-dualtarget-2026/releases/download/local-ui-v0.1.0-beta/DualTarget-Local-UI-v0.1.0-beta.zip) and unzip it. The archive includes the source code, launcher, MEL demo, and verified data files in their expected locations.
2. Open a terminal in the extracted folder that contains this README. Have Python 3.10 or later installed. Python 3.12 is recommended.
3. Run the commands for your operating system. The dependency install needs internet access the first time.

**macOS or Linux**

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r tools/web/requirements.txt
.venv/bin/python -m tools.web.launch_local
```

**Windows PowerShell**

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r tools/web/requirements.txt
.\.venv\Scripts\python.exe -m tools.web.launch_local
```

For later sessions, run only the last command for your platform. The launcher opens `http://127.0.0.1:8501` in your default browser. Keep the terminal open while using the app and press Ctrl+C to stop it. If port 8501 is in use, pass `--port 8502`. Use `--no-browser` to print the address and open it yourself.

For an IDE launch, choose the project interpreter, set the working directory to the repository root, and run the module `tools.web.launch_local`. Streamlit's file watcher is disabled to avoid the Linux inotify instance limit. Restart the app after editing its code.

The **MEL demo works immediately** after installing the dependencies. The included data cover part of the live pipeline. To run a new screen, add the remaining provider files and processed tables to the extracted `data/` folder, or open **Data folder** in the sidebar and point to an existing, complete data directory. The app remembers your choice and lists missing files for the selected pathway. The launcher reads local files. Individual searches still contact live evidence sources. [Data setup and preprocessing](docs/preprocess.md)

Once the required files are present, use **Run screen** in the sidebar and the **Conjugation review** tab for selected fully covered pairs. The earlier HTML draft is still available via `python -m tools.web.app`.

The Streamlit pair report shows how many candidates each selected pathway found and sent to safety screening. Its rank columns show the original within-pathway order before safety screening. Use the **Pathway** filter to view SL or RIPTAC-like results in rank order.

### Cloud deployment

In Streamlit Community Cloud, choose the `feature/UI` branch, `tools/web/streamlit_app.py` as the entry point, and Python 3.12 in Advanced settings. The entry point's requirements file pins Streamlit and includes the pipeline dependencies. Keep the app private and invite pilot users
through the app's Share settings.

The saved MEL demo opens without host datasets. It includes summary counts and 20 example pair identifiers from the saved screen. Live screening is enabled per pathway when the host has the corresponding runtime inputs. The sidebar lists missing files. Local operators can point
`DUALTARGET_DATA_DIR` to an existing data directory.

For Community Cloud live screening, provision an approved private ZIP through the app's Secrets settings. Give the archive entries the same paths they have under the repository's `data/` directory, for example `data/raw/Model.csv` and `data/cancer_specificity.parquet`. Include only files cleared for the pilot. The service accepts runtime data paths, verifies the complete archive, and caches the extracted files for the lifetime of the app process.

```toml
[data_bundle]
url = "https://your-approved-storage.example/runtime.zip"
sha256 = "REPLACE_WITH_THE_ARCHIVE_SHA256"
# token = "OPTIONAL_BEARER_TOKEN"
```

Users can run a bounded screen from the sidebar, then select fully covered pairs on the Conjugation review tab. Only one job runs at a time, and job state is held in memory. A host restart clears live results and may require the host to reload its data bundle.

## Data usage and citation

This project supports non-clinical research on cancer target pairs and degraders. The project's MIT software license and the terms of third-party datasets apply independently. Cite the underlying dataset or publication for each reported result and record the release, retrieval date, and any processing or filtering applied.

### Downloaded data

[Download the verified data snapshot](https://github.com/cabsweb/cabs-ziwei-dualtarget-2026/archive/refs/tags/data-v0.1.0.zip).
The snapshot includes the CRISPR workbook, OncoTree and HGNC snapshots, and Human Protein Atlas files with the processed protein evidence table. It also includes file checksums and source credits. Obtain the remaining pipeline inputs from the providers below.

| Source | Usage and citation |
| --- | --- |
| Pan-cancer combinatorial CRISPR screen | The runtime workbook `data/raw/CRISPR_scan.xlsx` is Additional file 1 under CC BY 4.0. Cite the [study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12445041/) and [the Figshare supplement](https://doi.org/10.6084/m9.figshare.30162350.v1). |
| OncoTree | Cite the pinned release used for cancer resolution and cohort mapping. [OncoTree](https://oncotree.mskcc.org/) is released under [CC BY 4.0](https://github.com/cBioPortal/oncotree/blob/master/LICENSE.md). |
| HGNC and GENCODE | Cite the [HGNC data](https://www.genenames.org/download/) and [GENCODE Human release 23](https://www.gencodegenes.org/human/release_23.html) used for identifier mapping. HGNC data are [CC0](https://www.genenames.org/about/license/). |
| DepMap | Cite the specific release for model metadata, expression, and dependency data. Follow the terms for that release, including any downstream obligations for rehosting. [Citation guidance](https://depmap.org/portal/data_page/) · [Portal terms](https://depmap.org/portal/terms) |
| UCSC Xena Toil | Obtain the TCGA, TARGET, and GTEx snapshots from [UCSC Xena](https://xenabrowser.net/datapages/?host=https%3A%2F%2Ftoil.xenahubs.net) and cite [Vivian et al.](https://doi.org/10.1038/nbt.3772). |
| Human Protein Atlas and CPTAC | Cite the Human Protein Atlas and the specific files or records used. Retain applicable third-party notices. [Licenses and citation guidance](https://www.proteinatlas.org/about/licence) |
| AZ PheWAS | Cite AstraZeneca UK Ltd and the publications named in the [AZ PheWAS agreement](https://public.cgr.astrazeneca.com/BULK-DOWNLOAD/V01/LICENSE.html). The research-use terms apply to the optional local index. Record the source archive version and index filters. |
| Degrader catalogs | Obtain [MolGlueDB](https://www.molgluedb.com/download) and [TPDdb](https://tpddb.idrblab.net/download) from their providers. Cite the [MolGlueDB paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807675/), the [TPDdb paper](https://doi.org/10.1093/nar/gkaf996), and original assay references as appropriate. |

### Live sources

- For pair and target evidence, cite [SynLethDB](https://github.com/JieZheng-ShanghaiTech/SynLethDB), [UniProt](https://www.uniprot.org/help/license), and [Open Targets](https://platform-docs.opentargets.org/licence) when used. Keep the original source references returned by each service.
- For target safety, cite the evidence sources used, including [gnomAD](https://registry.opendata.aws/broad-gnomad/), [Genebass](https://app.genebass.org/terms), and [All by All](https://allbyall.researchallofus.org/about), where applicable.
- For standalone conjugation review, cite original papers, patent publications, and reaction IDs. Follow article-specific terms in [Europe PMC](https://europepmc.org/Copyright), contributor terms in [PubChem](https://pubchem.ncbi.nlm.nih.gov/docs/downloads), [SureChEMBL's data license](https://chembl.gitbook.io/surechembl/faq), and the [Open Reaction Database data license](https://github.com/Open-Reaction-Database/ord-data/blob/main/LICENSE) for reaction records, including those retrieved through the USPTO search.

See the [workflow](docs/workflow.md#databases-and-access-requirements) and [preprocessing guide](docs/preprocess.md) for source acquisition and local file layout.
