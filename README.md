<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/assets/readme/cleo_readme_banner_dark.png">
  <img src="docs/assets/readme/cleo_readme_banner_light.png" alt="Cleo" width="100%">
</picture>

<p align="center"><b>Reconstruction of enhancer-based gene regulatory networks from multi-sample single-cell multiomics data augmented by prior knowledge</b></p>

<p align="center">
  <a href="https://functionalgenecontrol.github.io/Cleo/"><img alt="Docs" src="https://img.shields.io/badge/docs-online-FFAD29?style=flat-square"></a>
  <img alt="Version 0.1.0" src="https://img.shields.io/badge/version-v0.1.0-141416?style=flat-square">
  <a href="LICENSE"><img alt="Licence MIT" src="https://img.shields.io/badge/licence-MIT-8A5A00?style=flat-square"></a>
  <img alt="Snakemake 8 or newer" src="https://img.shields.io/badge/snakemake-%E2%89%A58-A86F0C?style=flat-square">
  <a href="https://doi.org/PREPRINT_DOI_TODO"><img alt="Preprint" src="https://img.shields.io/badge/preprint-coming%20soon-F7F3EA?style=flat-square&labelColor=141416"></a>
  <a href="https://doi.org/10.5281/zenodo.25754011"><img alt="Data DOI 10.5281/zenodo.25754011" src="https://img.shields.io/badge/data%20DOI-10.5281%2Fzenodo.25754011-F7F3EA?style=flat-square&labelColor=141416"></a>
  <a href="https://doi.org/10.5281/zenodo.25751620"><img alt="Resources DOI 10.5281/zenodo.25751620" src="https://img.shields.io/badge/resources%20DOI-10.5281%2Fzenodo.25751620-F7F3EA?style=flat-square&labelColor=141416"></a>
</p>

<p align="center">
  <a href="https://functionalgenecontrol.github.io/Cleo/">Documentation</a> ·
  <a href="https://functionalgenecontrol.github.io/Cleo/QUICKSTART/">Quickstart</a> ·
  <a href="https://functionalgenecontrol.github.io/Cleo/tutorials/recreate_paper_figures/">Try the demo</a> ·
  <a href="https://functionalgenecontrol.github.io/Cleo/manual/own_data/">Start from your own data</a> ·
  <a href="https://functionalgenecontrol.github.io/Cleo/tutorials/recreate_paper_figures/#2-run">Recreate the paper figures</a> ·
  <a href="#citation">Cite</a>
</p>

<p align="center">
  <img src="docs/assets/cleo_overview.png" alt="Cleo overview: multi-sample multiome input → QC and metacells → feature selection → hyperparameter optimisation and joint fused graphical ridge with prior knowledge → per-sample and fused eGRNs" width="100%">
</p>
<p align="center"><sub>Many multiome samples → QC and metacells → feature selection → prior-informed, fused graphical ridge → per-sample and fused enhancer GRNs.</sub></p>

## Why Cleo

- **Many samples, one model.** The samples of a condition are fitted jointly with a fused graphical ridge: each keeps
  its own network and borrows strength from the others.
- **Prior knowledge, kept in check.** TF motifs and TSS proximity are built in; any other knowledge that links the
  features (PCHi-C, ChIP-Atlas, your own links) can be given as the shrinkage target, and a safety rule keeps the
  prior alone from creating an edge. Prebuilt priors for monocytes / macrophages and pancreatic islets are downloaded
  automatically from the Cleo resources record on Zenodo.
- **TFs, enhancers and genes in one network.** A joint partial-correlation network: enhancer–gene and enhancer–TF
  links are told apart from TF–gene, gene–gene and enhancer–enhancer links.
- **Calibrated edge calls.** Every network is called at a fixed FDR against a permutation null without the prior,
  next to a data-only network for comparison.
- **Reports and figures.** Self-contained HTML reports per run, condition and sample, and the summary figures of the
  paper.
- **Reproducible, start anywhere.** One Snakemake pipeline from Cell Ranger ARC files to networks, with pinned
  environments and coded errors; or start from your own QC'd cells, feature matrices or prior.

## Quick start

You need **conda** first (we recommend [Miniforge](https://github.com/conda-forge/miniforge)). Cleo builds its
software environments with conda itself, never mamba, so every command that runs jobs has `--conda-frontend conda`
(or a profile that sets it): mamba 2 does not work as Snakemake's frontend
([Troubleshooting](https://functionalgenecontrol.github.io/Cleo/faq/#conda-environment-creation-fails)).

```bash
git clone https://github.com/FunctionalGeneControl/Cleo && cd Cleo
conda create -n cleo -c conda-forge -c bioconda \
    python=3.11 snakemake=8.20.5 pandas=2.3.3 pyyaml jsonschema
conda activate cleo
```

<details open>
<summary><b>Try the demo / recreate the paper figures</b> (no raw data needed)</summary>

```bash
# one command: the demo data are downloaded into demo_data/ on the first run (md5-checked), then the networks
snakemake --configfile config/demo/demo_monocytes.yaml --cores 4 --use-conda --conda-frontend conda
# paper mode, with the paper's figures
snakemake --configfile config/demo/paper_monocytes.yaml config/demo/paper_figures_monocytes.yaml \
    --cores 8 --use-conda --conda-frontend conda
```

The first run builds Cleo's software environments before any step starts (about 35 min and 5 GB, with little
output: it is not stuck); the quick demo itself then takes about 40 min on one core. The paper mode reproduces the
paper's networks.

**Offline, or from a local copy:** give Cleo a copy of the two records with one extra config
file, listed after the demo config ([Use a local or mirrored copy of the Zenodo records](https://functionalgenecontrol.github.io/Cleo/tutorials/recreate_paper_figures/#use-a-local-or-mirrored-copy-of-the-zenodo-records)).

</details>

<details>
<summary><b>Your own data from Cell Ranger ARC</b></summary>

```bash
cp config/metadata.example.csv config/metadata.csv   # one row per sample
# edit config/config.yaml: inputs.raw, prior.tissue_preset, cleo.group_by
snakemake -n                                         # dry run: checks every input
snakemake --profile profiles/local                   # or --profile profiles/slurm
```

Reference files are downloaded on the first run ([Install](https://functionalgenecontrol.github.io/Cleo/INSTALL/), [Quickstart](https://functionalgenecontrol.github.io/Cleo/QUICKSTART/)).

</details>

<details>
<summary><b>Your own preprocessed data or your own prior</b></summary>

Start from one `.h5mu` of QC'd cells (`entry_point: h5mu_qc`), from feature matrices (`entry_point: matrices`), or
give your own prior file: [Start from your own data](https://functionalgenecontrol.github.io/Cleo/manual/own_data/) and
[Build your own prior](https://functionalgenecontrol.github.io/Cleo/manual/own_prior/).

</details>

## The pipeline

| module | what it does |
|---|---|
| 00 inputs | checks every input before anything heavy runs |
| 01 preprocessing | ambient-RNA removal (optional), RNA and ATAC QC, doublets, RNA embedding |
| 02 metacells | SEACells metacells per sample, peak calling, counts summed per metacell |
| 03 features | variable genes and enhancer-like peaks across samples |
| 04 prior | motifs, TSS proximity and the tissue prior, mapped onto your peaks |
| 05 cleo | prior strength, fused ridge, networks, permutation-FDR calls, PageRank, comparisons |
| 12 network summary | value of the prior and of fusion, network modules |
| 10 / 13 reports and figures | HTML reports of the run, every condition and sample; the summary figures |

## What you get

<p align="center"><img src="docs/assets/readme/report_example.png" alt="A Cleo group report (demo data, GM-CSF)" width="85%"></p>

Called networks with partial correlations, edge types and prior support, PageRank, comparisons between conditions,
network summaries, HTML reports and figures, all under `output/results/` ([Output files](https://functionalgenecontrol.github.io/Cleo/OUTPUTS/)).

## Documentation

- [Documentation website](https://functionalgenecontrol.github.io/Cleo/): [Quickstart](https://functionalgenecontrol.github.io/Cleo/QUICKSTART/), [Manual](https://functionalgenecontrol.github.io/Cleo/INSTALL/),
  [Methods](https://functionalgenecontrol.github.io/Cleo/METHODS/), [Config keys](https://functionalgenecontrol.github.io/Cleo/CONFIG/), [Error and warning codes](https://functionalgenecontrol.github.io/Cleo/ERRORS/),
  [Troubleshooting](https://functionalgenecontrol.github.io/Cleo/faq/)
- [Use Cleo with an AI assistant](https://functionalgenecontrol.github.io/Cleo/downloads/assistant/) and the [PDF manual](https://functionalgenecontrol.github.io/Cleo/downloads/Cleo_v0.1.0_manual.pdf)

## Getting help

Check the Manual and Troubleshooting (every error and warning code has its own explanation and fix) and the
[preprint](https://doi.org/PREPRINT_DOI_TODO). Unclear docs or messages:
[Discussions, Q&A](https://github.com/FunctionalGeneControl/Cleo/discussions/categories/q-a). Feature ideas, after
checking the [Roadmap](ROADMAP.md): [Discussions, Ideas](https://github.com/FunctionalGeneControl/Cleo/discussions/categories/ideas).
Bugs: a [GitHub issue](https://github.com/FunctionalGeneControl/Cleo/issues) with your config, the error code and the log
file. Otherwise email [sa23@ic.ac.uk](mailto:sa23@ic.ac.uk).

## Citation

If you use Cleo, please cite the preprint (details to follow) and see [CITATION.cff](CITATION.cff):

```bibtex
@article{acharya2026cleo,
  title   = {Reconstruction of enhancer-based gene regulatory networks from multi-sample single-cell multiomics data augmented by prior knowledge},
  author  = {Acharya, Shvetangi and Masaki, Nobuaki and Koturan, Surya and Skene, Nathan and Malysheva, Valeriya and Spivakov, Mikhail},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {PREPRINT_DOI_TODO}
}
```

The data on Zenodo:

- Cleo demo data (feature matrices, feature tables and priors of the monocyte and pancreatic islet (T2D) analyses):
  [10.5281/zenodo.25754011](https://doi.org/10.5281/zenodo.25754011), CC BY 4.0.
- Cleo resources v0.1.0 (reference files of the Cleo pipeline):
  [10.5281/zenodo.25751620](https://doi.org/10.5281/zenodo.25751620), licences of the sources (see its README).

Licence: MIT ([LICENSE](LICENSE)).

Developed by [Shvetangi Acharya](https://www.linkedin.com/in/shvetangiacharya) and [Nobuaki Masaki](https://www.linkedin.com/in/nobuaki-masaki-99155111b/), under the supervision of [Mikhail Spivakov](https://www.linkedin.com/in/mikhail-spivakov-2225031/), in the [Functional Gene Control group](https://www.functionalgenecontrol.group/), MRC Laboratory of Medical Sciences and Imperial College London.

<sub>With input from [Surya Koturan](https://www.linkedin.com/in/skoturan/), [Valeriya Malysheva](https://www.linkedin.com/in/valeriya-malysheva-5ba62b54/) and [Nathan Skene](https://www.linkedin.com/in/nathan-skene-506a311b/).</sub>
