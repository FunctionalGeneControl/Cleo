# Cleo { .cleo-sr-only }

<div class="cleo-hero" markdown>
<img class="cleo-hero-logo cleo-only-light" src="assets/brand/cleo_stacked_transparent_dark.svg" alt="Cleo">
<img class="cleo-hero-logo cleo-only-dark" src="assets/brand/cleo_stacked_transparent_white.svg" alt="Cleo">
<p class="cleo-tagline">From Multiome to Mechanism</p>
<p class="cleo-subtitle">Reconstruction of enhancer-based gene regulatory networks from multi-sample single-cell multiomics data augmented by prior knowledge</p>

[Get started](QUICKSTART.md){ .md-button .md-button--primary }
[Try the demo](tutorials/recreate_paper_figures.md){ .md-button }
[Use your own data](manual/own_data.md){ .md-button }
[GitHub](https://github.com/FunctionalGeneControl/Cleo){ .md-button }
</div>

<p class="cleo-credit">Developed by <a href="https://www.linkedin.com/in/shvetangiacharya" target="_blank" rel="noopener">Shvetangi Acharya</a> and <a href="https://www.linkedin.com/in/nobuaki-masaki-99155111b/" target="_blank" rel="noopener">Nobuaki Masaki</a>, under the supervision of <a href="https://www.linkedin.com/in/mikhail-spivakov-2225031/" target="_blank" rel="noopener">Mikhail Spivakov</a>, in the <a href="https://www.functionalgenecontrol.group/" target="_blank" rel="noopener">Functional Gene Control group</a>, MRC Laboratory of Medical Sciences and Imperial College London.</p>
<p class="cleo-credit cleo-credit-input">With input from <a href="https://www.linkedin.com/in/skoturan/" target="_blank" rel="noopener">Surya Koturan</a>, <a href="https://www.linkedin.com/in/valeriya-malysheva-5ba62b54/" target="_blank" rel="noopener">Valeriya Malysheva</a> and <a href="https://www.linkedin.com/in/nathan-skene-506a311b/" target="_blank" rel="noopener">Nathan Skene</a>.</p>

<div class="cleo-preprint" markdown>
<p class="cleo-eyebrow">Preprint</p>
<p class="cleo-preprint-title">Reconstruction of enhancer-based gene regulatory networks from multi-sample single-cell multiomics data augmented by prior knowledge</p>
<p class="cleo-preprint-authors">Acharya, Masaki, Koturan, Skene, Malysheva, Spivakov</p>

[Read the preprint →](https://doi.org/PREPRINT_DOI_TODO){ .md-button .md-button--primary }
</div>

<div class="cleo-cards" markdown>
<div class="cleo-card" markdown>
<p class="cleo-card-title">Many samples, one model</p>
The samples of a condition are fitted jointly with a fused graphical ridge: each sample keeps its own network and
borrows strength from the others.
</div>
<div class="cleo-card" markdown>
<p class="cleo-card-title">Prior knowledge, kept in check</p>
TSS proximity and TF motifs are built in; any other knowledge that links the features (PCHi-C, ChIP-Atlas, your own
links) can be given as the shrinkage target. A safety rule keeps the prior alone from creating an edge.
</div>
<div class="cleo-card" markdown>
<p class="cleo-card-title">TFs, enhancers and genes in one network</p>
A joint partial-correlation network over TFs, enhancers and genes: enhancer–gene and enhancer–TF links are told apart
from TF–gene, gene–gene and enhancer–enhancer links.
</div>
<div class="cleo-card" markdown>
<p class="cleo-card-title">Calibrated edge calls</p>
Every network is called at a fixed FDR against a no-prior permutation null, next to a data-only arm for comparison.
</div>
<div class="cleo-card" markdown>
<p class="cleo-card-title">Reports and figures</p>
Self-contained HTML reports per run, group and sample, and the summary figures of the paper from the saved tables.
</div>
<div class="cleo-card" markdown>
<p class="cleo-card-title">Reproducible end to end</p>
One Snakemake pipeline from Cell Ranger ARC files to networks, with pinned environments and coded errors; or start
from your own QC'd cells, feature matrices or prior ([start from your own data](manual/own_data.md)).
</div>
</div>

## Cleo in one picture

<p align="center"><img class="cleo-figure-light" src="assets/cleo_overview.png" alt="Cleo overview: multi-sample multiome input → QC and metacells → feature selection → hyperparameter optimisation and joint fused graphical ridge with prior knowledge → per-sample and fused eGRNs" width="100%"></p>
<p class="cleo-caption">Many multiome samples → QC and metacells → feature selection → prior-informed, fused graphical ridge → per-sample and fused enhancer GRNs.</p>

**Cleo** is a Snakemake pipeline that infers **enhancer gene regulatory networks** (TF – enhancer – gene) from
single-cell multiome data (RNA and ATAC measured in the same cells), for many samples and conditions at once. For each
sample it builds metacells and selects variable genes, enhancers and TFs. It then fits a ridge partial-correlation
network whose shrinkage target carries prior knowledge (motifs, TSS proximity and a tissue prior), with a prior
strength calibrated so that the prior alone cannot put an edge into a network. The samples of a group are fitted
jointly with a fused ridge, and every network is called against a no-prior permutation null at a fixed FDR. Version
0.1.0 (a first, developmental release), human (hg38).

## Where to start

| if you want to | read |
|---|---|
| recreate our paper figures (demo data, no raw data needed) | [Recreate our paper figures](tutorials/recreate_paper_figures.md) |
| start from your own QC'd cells, feature matrices or prior | [Start from your own data](manual/own_data.md) |
| install Snakemake, the environments and the reference files | [Install](INSTALL.md) |
| go from your files to a first dry run and run | [Quickstart](QUICKSTART.md) |
| try Cleo without data (dry run) and on a small synthetic object | [Tutorial](VIGNETTE.md) |
| see what each module does, and its inputs and outputs | [Pipeline overview](guide/overview.md) |
| prepare the sample sheet and the 10x files | [Input data and metadata](guide/inputs.md) |
| understand the settings that matter most | [Configuration](guide/configuration.md), then [Config keys](CONFIG.md) |
| run on a Slurm cluster | [Running on a cluster](guide/cluster.md) |
| find and read the results | [Outputs](guide/outputs.md), then [Output files and columns](OUTPUTS.md) |
| understand the statistics | [Methods](METHODS.md) |
| fix a stopped run | [Error and warning codes](ERRORS.md), [Troubleshooting / FAQ](faq.md) |
| get your AI assistant up to speed on Cleo | [Use Cleo with an AI assistant](downloads/assistant.md) |

## The pipeline at a glance

![The Cleo modules at a glance](assets/diagrams/module_graph.svg){ .cleo-diagram }

The module-by-module description, with the stage target of each module, is on the
[Pipeline overview](guide/overview.md) page.

## Example outputs

| output | where |
|---|---|
| called networks (edges with partial correlation, edge type, prior support; PageRank) per sample, group and prior arm | `results/05_cleo/group/<group>/<arm>/called/` ([Output files](OUTPUTS.md)) |
| value of the prior and of fusion, network modules | `results/12_network_summary/` |
| HTML reports of the run, every group and every sample | `results/10_reports/index.html` ([Reports](REPORTS.md)) |
| the paper's figures (Venn diagrams, module edges, network wheels, PageRank movers, ego networks) | `results/13_figures/summary/` ([Summary figures](FIGURES.md); [recreate them](tutorials/recreate_paper_figures.md)) |

## What is in v0.1.0 and what is not

- Implemented: modules 00-05, 10 (HTML reports and run summary), 12 (network summary) and 13 (summary figures); entry
  points `raw` (Cell Ranger ARC files), `h5mu_qc` (one multi-sample `.h5mu` of QC'd cells) and `matrices` (ready
  feature matrices, e.g. the demo data).
- No container images; the Slurm partition names in `profiles/slurm` are placeholders to edit.

See the [Changelog](changelog.md) for the full list.

## Issues using Cleo?

If you have questions about using Cleo, please first check the searchable [Manual](INSTALL.md), the
[Troubleshooting](faq.md) page (every error and warning code has its own explanation and fix) and the
[preprint](https://doi.org/PREPRINT_DOI_TODO). You can also give your AI assistant the [Cleo assistant pack](downloads/assistant.md), so it can answer questions
about the pipeline, its settings and its error codes.

If you think the documentation, or a message from Cleo, is unclear, please post in
[GitHub Discussions](https://github.com/FunctionalGeneControl/Cleo/discussions) using the [Q&A](https://github.com/FunctionalGeneControl/Cleo/discussions/categories/q-a) category. If a feature you need is missing and you
have already searched the Manual and the [Roadmap](https://github.com/FunctionalGeneControl/Cleo/blob/main/ROADMAP.md), post it in GitHub Discussions under
[Ideas](https://github.com/FunctionalGeneControl/Cleo/discussions/categories/ideas). If you have found a bug, please open a [GitHub issue](https://github.com/FunctionalGeneControl/Cleo/issues) with your config, the
error code and the log file.

If none of these help, email us at [sa23@ic.ac.uk](mailto:sa23@ic.ac.uk). We will do our best to answer questions
not already covered in the documentation.
