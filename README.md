# A dual-target protein degradation search agent in cancer therapy
**2026 CABS Winter Internship - Ziwei He|Yongli Shan**

> **Beta prerelease.** This build is for testing and feedback.

## Local deployment

1. [Download DualTarget Local UI v1.2](https://github.com/cabsweb/cabs-ziwei-dualtarget-2026/releases/tag/v1.2) and unzip it. 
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

The **startup melanoma demo** works immediately after installing the dependencies. It shows a saved cutaneous melanoma (`SKCM`) screen with 20 regular candidates per pathway before safety screening, using the live report's columns, filters, exports, and evidence panels. To run a new screen, add the remaining provider files and processed tables to the extracted `data/` folder, or open **Data folder** in the sidebar and point to an existing, complete data directory. The app remembers your choice and lists missing files for the selected pathway. The launcher reads local files. Individual searches still contact live evidence sources. [Data setup and preprocessing](docs/preprocess.md)

Once the required files are present, use **Run screen** in the sidebar and the **Conjugation review** tab for selected fully covered pairs. The earlier HTML draft is still available via `python -m tools.web.app`.

The Streamlit pair report shows how many candidates each selected pathway found and sent to safety screening. It sorts eligible pairs by their weighted score, with complete scores ahead of provisional ones. Use the **Pathway** filter to rank by SL or RIPTAC-like assessments. The pathway assessments table and its CSV show separate SL and RIPTAC-like shortlist ranks from before safety screening. [Scoring rules](docs/workflow.md#pair-scoring)

The screen also reads the optional curated experimental pair table in the active data folder. In **Explore pair evidence**, dual-degrader matches appear first. Curated assessments show the reported cancer subtype, your resolved query cancer, the experimental evidence level, and a link to the source. [Curated evidence rules](docs/workflow.md#curated-experimental-pair-evidence)

### Cloud deployment

Go to [dualtarget.streamlit.app](https://dualtarget-davidhe.streamlit.app/) and try it yourself!

The saved melanoma demo opens without host datasets. Datasets are hosted in Hugging Face. The sidebar lists missing files. Local operators can point `DUALTARGET_DATA_DIR` to an existing data directory.

Users can run a bounded screen from the sidebar, then select fully covered pairs on the Conjugation review tab. Only one job runs at a time, and job state is held in memory. A host restart clears live results and may require the host to reload its data bundle.

## Data usage and citation

This project supports non-clinical research on cancer target pairs and degraders. The project's MIT software license and the terms of third-party datasets apply independently. Cite the underlying dataset or publication for each reported result and record the release, retrieval date, and any processing or filtering applied.

The release includes the CRISPR workbook, OncoTree and HGNC snapshots, and Human Protein Atlas files with the processed protein evidence table from source data. It also includes file checksums and source credits. Licenses and citation of the data sets are provided below. Note that **some data carries narrower terms**.

| Source                                 | Usage, license, and citation                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         |
| -------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Pan-cancer combinatorial CRISPR screen | The runtime workbook `data/raw/CRISPR_scan.xlsx` is used to find SL pairs. It is additional file 1 under CC BY 4.0. Source paper [Harle et al](https://pmc.ncbi.nlm.nih.gov/articles/PMC12445041/) and [their Figshare supplement](https://doi.org/10.6084/m9.figshare.30162350.v1).                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 |
| OncoTree                               | Resolving cancer query. [OncoTree](https://oncotree.mskcc.org/) is released under [CC BY 4.0](https://github.com/cBioPortal/oncotree/blob/master/LICENSE.md).                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                        |
| HGNC and GENCODE                       | The [HGNC data](https://www.genenames.org/download/) and [GENCODE Human release 23](https://www.gencodegenes.org/human/release_23.html) are used for identifier mapping. HGNC data are released under [CC0](https://www.genenames.org/about/license/).                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                               |
| DepMap                                 | Use [CRISPR gene effect](https://depmap.org/portal/data_page/?tab=allData&releasename=DepMap%20Public%2026Q3&filename=CRISPRGeneEffect.csv), [Omic Expression human protein coding genes](https://depmap.org/portal/data_page/?tab=allData&releasename=DepMap%20Public%2026Q3&filename=OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv), for mapping and RIPTAC-like candidate search from DepMap, Broad (2026). DepMap Public 26Q3. Dataset.<br>DepMap program: Arafeh, R., Shibue, T., Dempster, J.M. _et al._ The present and future of the Cancer Dependency Map. _Nat Rev Cancer_ **25**, 59-73 (2025). https://doi.org/10.1038/s41568-024-00763-x                                                                                                                                                                                           |
| UCSC Xena Toil                         | Use TcgaTargetGtex_rsem_gene_tpm.gz,  TCGA-GTEx-TARGET-gene-exp-counts.deseq2-normalized.log2.gz, TcgaTargetGTEX_phenotype.txt.gz for mapping and specificity<br>UCSC Xena: [Vivian, J., Rao, A.A., Nothaft, F.A., et al. Toil enables reproducible, open source, big biomedical data analyses. Nat Biotechnol. 2017 Apr 11;35(4):314-316](https://doi.org/10.1038/nbt.3772).                                                                                                                                                                                                                                                                                                                                                                                                                                                                        |
| Human Protein Atlas and CPTAC          | For comparing cancer and normal cell expression and subcellular colocalization. Downloaded [normal_ihc_data.tsv.zip](https://www.proteinatlas.org/humanproteome/tissue/data#normal_tissues_ihc), [cancer_data.tsv.zip](https://www.proteinatlas.org/humanproteome/cancer/data#hpa_cancer_types_ihc), [subcellular_location.tsv.zip](https://www.proteinatlas.org/humanproteome/subcellular/data#locations), [cancer_cptac.tsv.zip](https://www.proteinatlas.org/humanproteome/cancer/data#cptac_cancer_types_ms), [rna_tissue_consensus.tsv.zip](https://www.proteinatlas.org/humanproteome/tissue/data#consensus_tissues_rna) from HPA v.26.0 and Ensembl v. 109. HPA data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)<br>Citation: <br>1. Uhlén M et al., Tissue-based map of the human proteome.  Science (2015) |
| AZ PheWAS                              | Use azphewas-com-470k-phewas-quantitative and azphewas-com-470k-phewas-binary from AstraZeneca [CGR portal](https://az.app.box.com/v/azphewas-com/folder/233621623132) for building SQLite index. Data released by AstraZeneca UK Ltd under [AZ PheWAS agreement](https://public.cgr.astrazeneca.com/BULK-DOWNLOAD/V01/LICENSE.html)license.<br>Zou _et al_. Copy number variants contribute to a spectrum of human phenotypes in 470,727 UK Biobank genomes.                                                                                                                                                                                                                                                                                                                                                                                        |
| Degrader catalogs                      | Obtain degrader list from [MolGlueDB](https://www.molgluedb.com/download) and [TPDdb](https://tpddb.idrblab.net/download)<br>MolGlueDB: Wang, X., Zhuang, Z., Zhang, C., et al Nucleic Acids Research 2025, doi: 10.1093/nar/gkaf811                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 |

### Spatial evidence and benchmark

| Source | Use and citation |
| --- | --- |
| Human Cell Map | Directed BioID and shared labeling neighborhoods from local exports. [Human Cell Map downloads](https://cell-map.org/explore/reports/) · [Go et al., *Nature* (2021)](https://doi.org/10.1038/s41586-021-03592-2) |
| IntAct | Experimental protein interaction evidence from the local human export. Preserve the underlying publication and interaction IDs. [IntAct downloads](https://www.ebi.ac.uk/intact/downloads) · [del Toro et al., *Nucleic Acids Research* (2022)](https://doi.org/10.1093/nar/gkab1006) |
| XLinkDB 6.0 | Experimental interprotein cross-links from a local export. Cite the contributing cross-link dataset when identifiable. [XLinkDB 6.0](https://xlinkdb.gs.washington.edu/) · [XLinkDB site-confidence publication](https://doi.org/10.1021/acs.jproteome.5c01264) |
| PSI-MI controlled vocabulary | Method and interaction-type classification for IntAct preprocessing. [HUPO-PSI ontology](https://github.com/HUPO-PSI/psi-mi-CV) |
| LuTHy supplementary reference sets | Standalone benchmark of molecular retrieval and HPA fallback. [Trepte et al., *Molecular Systems Biology* (2018)](https://doi.org/10.15252/msb.20178071) · [Benchmark results and interpretation](docs/RIPTAC_like_pairs.md#64-luthy-reference-test) |

The Human Protein Atlas localization export supplies HPA compartment overlap
when the molecular search retrieves no qualifying evidence. [Offline spatial preprocessing](docs/preprocess.md#offline-molecular-evidence-build)

### Live sources

- For pair and target evidence, cite [SynLethDB](https://github.com/JieZheng-ShanghaiTech/SynLethDB), [UniProt](https://www.uniprot.org/help/license), and [Open Targets](https://platform-docs.opentargets.org/licence) when used. Keep the original source references returned by each service.
- For target safety, cite the evidence sources used, including [gnomAD](https://registry.opendata.aws/broad-gnomad/), [Genebass](https://app.genebass.org/terms), and [All by All](https://allbyall.researchallofus.org/about), where applicable.
- For standalone conjugation review, cite original papers, patent publications, and reaction IDs. Follow article-specific terms in [Europe PMC](https://europepmc.org/Copyright), contributor terms in [PubChem](https://pubchem.ncbi.nlm.nih.gov/docs/downloads), [SureChEMBL's data license](https://chembl.gitbook.io/surechembl/faq), and the [Open Reaction Database data license](https://github.com/Open-Reaction-Database/ord-data/blob/main/LICENSE) for reaction records, including those retrieved through the USPTO search.

See the [workflow](docs/workflow.md#databases-and-access-requirements) and [preprocessing guide](docs/preprocess.md) for source acquisition and local file layout.
