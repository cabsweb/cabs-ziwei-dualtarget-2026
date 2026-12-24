# A dual-target protein degradation search agent in cancer therapy
**2026 CABS Winter Internship - Ziwei He|Yongli Shan**

## Browser workspace

On the machine that holds the screening data, activate the project Python
environment and run `python -m tools.web.app`. Open
`http://127.0.0.1:8765` to run a cancer screen or choose fully covered
pairs for a separate conjugation review. The optional `--data-dir` and
`--report` arguments select operator-managed data and a saved starting
report. Browser users receive results, while the source files and search
processes stay on the screening machine.

The service listens on loopback. To support users on other machines, run
it on an authorized data host behind an authenticated HTTPS reverse proxy.
GitHub Pages can host project information, while searches need the Python
service.

## Data usage and citation

This project supports non-clinical research on cancer target pairs and
degraders. The project's MIT software license and the terms of third-party
datasets apply independently. Cite the underlying dataset or publication for
each reported result and record the release, retrieval date, and any
processing or filtering applied.

### Downloaded data

[Download the verified data snapshot](https://github.com/cabsweb/cabs-ziwei-dualtarget-2026/archive/refs/tags/data-v0.1.0.zip).
The snapshot includes the CRISPR workbook, OncoTree and HGNC snapshots, and
Human Protein Atlas files with the processed protein evidence table. It also
includes file checksums and source credits. Obtain the remaining pipeline
inputs from the providers below.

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

See the [workflow](docs/workflow.md#databases-and-access-requirements) and
[preprocessing guide](docs/preprocess.md) for source acquisition and local
file layout.
