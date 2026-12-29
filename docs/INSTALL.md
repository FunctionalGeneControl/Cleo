# Installing Cleo

Cleo is a Snakemake workflow. You need one small **launch environment** with Snakemake; every rule then runs in its
own pinned conda environment (`workflow/envs/`), which Snakemake builds on first use.

!!! note "Before you start: install conda"
    Cleo needs **conda** (we recommend [Miniforge](https://github.com/conda-forge/miniforge); Miniconda or Anaconda
    also work). Cleo builds its environments with conda itself, not mamba: mamba 2 does not work as Snakemake's
    frontend ([Troubleshooting](faq.md#conda-environment-creation-fails)). Miniforge also installs mamba; that is
    fine, Cleo's commands do not use it.

## 1. Get the code

```bash
git clone <repository URL> Cleo
cd Cleo
```

Run every `snakemake` command from the repository root (relative paths in the config are relative to the folder you
launch from).

## 2. The launch environment

```bash
conda create -n cleo -c conda-forge -c bioconda python=3.11 snakemake=8.20.5 pandas=2.3.3 pyyaml jsonschema
conda activate cleo
```

- **Snakemake:** the Snakefile requires 8.0 or later (`min_version("8.0")`); v0.1.0 was tested with **8.20.5**
  (Python 3.11, pandas 2.3.3).
- The launch environment itself runs the workflow-level code (config validation, the sample sheet, `input_check_raw_sample`),
  so it needs pandas, PyYAML and jsonschema.
- For `profiles/slurm` also install the Slurm executor plugin: `pip install snakemake-executor-plugin-slurm`.

## 3. The rule environments (conda)

Use **conda, not mamba**: mamba 2.x breaks environment creation with Snakemake 8.20.5, and Snakemake 8.20.5 asks
for mamba unless told otherwise. So every command in these docs that runs jobs says which frontend to use, in one of
two ways:

- the demo and paper commands, and single commands, add the two flags **`--use-conda --conda-frontend conda`**;
- the runs on your own data use a profile (`--profile profiles/local` or `--profile profiles/slurm`, section 4),
  which sets `software-deployment-method: conda` and `conda-frontend: conda` for you.

**The first run builds the environments** before any job starts: for the demo 4 environments, about 35 min and about
5 GB of disk (environments plus conda's package cache), with internet access; a run from raw data builds more.
Snakemake prints `Creating conda environment ...` and then little else for a long time: it is not stuck. Later runs
reuse the environments.

Snakemake also prints, on every run, `Your conda installation is not configured to use strict channel priorities`.
For Cleo this is safe to ignore: its environments pin their versions and were built and tested with conda's default
(flexible) channel priority. You do not need `conda config --set channel_priority strict` for Cleo, and strict
priority is not checked for every environment (`scanpy.yaml` keeps the old channel list with `pytorch`, `nvidia` and
`defaults`).

| env | used by | notes |
|---|---|---|
| `cellbender.yaml` | `prep_remove_ambient_rna` | needs a CUDA GPU |
| `solo.yaml` | `prep_remove_rna_doublets` | Linux + CUDA GPU (`preprocessing.rna_doublets.require_gpu: false` allows CPU) |
| `archr.yaml` | `prep_build_atac_arrow`, `mc_call_peaks`, `mc_count_peaks` | Linux only; includes MACS2 2.2.9.1 |
| `scanpy.yaml`, `scanpy_embed.yaml` | RNA steps, metacell objects, `h5mu_qc` entry, some module 12 rules, the run summary | |
| `figures_summary.yaml` | the module 13 summary-figure Python rules | the `scanpy_embed` pins + pyarrow; the figures use the font Arial when it is installed (else CLEO-W594 and a fallback font) |
| `seacells.yaml` | `mc_assign_metacells` | |
| `seurat.yaml` | module 03 ranking and combining | |
| `prior.yaml` | module 04, `cleo_select_features`, `cleo_build_feature_matrix` | also used by the resource builders |
| `cleo.yaml` (+ `cleo.post-deploy.sh`) | module 05, most of module 12, the two R steps of module 13 | see below |
| `fragments.yaml` | `metacell_fragments_all` only | |

The full table (versions and where each pin comes from) is in `workflow/envs/README.md`.

**`cleo.yaml` needs internet once.** rags2ridges 2.2.9 and gRbase 2.0.3 are not on conda. Right after Snakemake
creates the env it runs `workflow/envs/cleo.post-deploy.sh`, which installs both from CRAN
(https://cloud.r-project.org) at those versions into the env's own R library and stops if rags2ridges 2.2.9 does not
load. The machine that builds the envs therefore needs internet access.

To build every env before a run (for example on a login node):

```bash
snakemake --use-conda --conda-frontend conda --conda-create-envs-only
```

## 4. Profiles

| profile | what it does |
|---|---|
| `profiles/local` | everything runs inside one allocation (a workstation, or one large Slurm job): `snakemake --profile profiles/local --cores $SLURM_CPUS_PER_TASK`. Set `resources: gpu=` to the GPUs you have (0 = no GPU rule can run). |
| `profiles/slurm` | one Slurm job per rule (`executor: slurm`, `jobs: 100`). Edit `default-resources.slurm_partition` and the GPU partition of `prep_remove_ambient_rna` / `prep_remove_rna_doublets` for your cluster. |

Both profiles use `rerun-triggers: mtime`, `keep-going` and `rerun-incomplete`. Rule-level runtimes and memory are set
in the rules (`resources:`) and in `profiles/slurm/config.yaml` (`set-resources`).

**Containers** (Apptainer images per env) are not provided in v0.1.0.

## 5. Resource files

External reference files are listed in `resources/manifest.yaml` (file name, md5, version). **Cleo downloads them
from the Cleo resources record on Zenodo on the first run** (rule `resources_download`), into `resources.cache_dir`
(default `resources/cache/`), and keeps a file only when its md5 equals the manifest's (CLEO-E801). Offline, or on a
cluster without internet: copy the files into `resources.cache_dir` under the names in the manifest, or set
`resources.base_url` to a mirror (a URL, or a local folder as `file:///path`). A failed download, or a manifest entry
without an md5, stops with CLEO-E807. The record is "Cleo resources v0.1.0", DOI
[10.5281/zenodo.25751620](https://doi.org/10.5281/zenodo.25751620); a mirror or a local copy of it is set up as in
[Use a local or mirrored copy of the Zenodo records](tutorials/recreate_paper_figures.md#use-a-local-or-mirrored-copy-of-the-zenodo-records).
In a demo or paper run a missing source stops already at the dry run; in other runs, at the download step.

Which files are fetched, and which you supply:

| manifest id | file | fetched by `resources_download` | used by | checked |
|---|---|---|---|---|
| `encode_ccres_grch38` | `GRCh38-cCREs.bed.gz` | yes | module 03 enhancer-like filter | md5 of the unzipped content (CLEO-E405) |
| `jaspar2024_core_pwm` | `JASPAR2024_CORE_pwm.rds` | yes | module 04 motif scan, TF list; module 03 identity TFs | content fingerprint (CLEO-E406) |
| `jaspar2024_unvalidated_pwm` | `JASPAR2024_UNVALIDATED_pwm.rds` | yes | motif scan (`prior.motifs.unvalidated.use`) | content fingerprint (CLEO-E406) |
| `lambert2018_tfs` | `DatabaseExtract_v_1.01.csv` | yes | TF list | md5 (CLEO-E406) |
| `refseq_gtf_hg38` | `hg38.ncbiRefSeq.gtf.gz` | yes | TSS±25kb layer (`prior.tss_layer.enabled`) | md5 (CLEO-E410) |
| `tss_annotation_hg38` | `tss_knownGene_hg38.tsv.gz` | yes | module 05 feature selection, module 12 modules | md5 of the unzipped content (CLEO-E413) |
| `general_prior_monocyte` | `general_prior_monocyte.parquet` | yes | module 04 (`prior.tissue_preset: monocyte`) | md5 (CLEO-E415) |
| `general_prior_islet` | `general_prior_islet.parquet` | yes | module 04 (`prior.tissue_preset: islet`) | md5 (CLEO-E415) |
| `general_prior_skin` | `General_Skin_PN_Sept2026.parquet` | **no, supply it** (it has a GeneHancer layer and is not redistributed); or use `prior.source: user` | module 04 (`prior.tissue_preset: skin`) | md5 (CLEO-E415) |
| `tf_annotation` | `cleo_tf_annotation_uniprot2026_03.tsv` | yes | module 12 TF labels (`network_summary.tf_annotation`) | |

Some of these are built once with the builder scripts (not pipeline rules):

- `workflow/scripts/04_prior/builders/build_jaspar_pwms.R` — both PWM files from the official `JASPAR2024.sqlite`.
- `workflow/scripts/04_prior/builders/build_general_prior.R` — a per-tissue general prior (see `workflow/scripts/04_prior/builders/README.md`).
- `workflow/scripts/05_cleo/builders/build_tss_annotation.R` — the frozen TSS table from the Bioconductor 3.22 TxDb / org.Hs.eg.db files.
- `workflow/scripts/12_network_summary/build_tf_annotation.py` — the TF annotation table (Lambert 2018 + UniProt; online).

Instead of a preset general prior you can give your own: `prior.source: user` and `prior.user_parquet`
(columns `node_1` = region `chr-start-end`, `node_2` = gene, `method`).

Two small files ship with the code in `workflow/resources/` (hg38 chromosome sizes, the KEGG ribosomal gene list); their
md5s are in `workflow/resources/MD5SUMS` and checked at run time (CLEO-E806).

## 6. Check the installation

```bash
bash .test/make_dryrun_inputs.sh
snakemake -n --configfile .test/config/config.yaml
```

This plans the whole pipeline on six empty placeholder samples and runs nothing. See [Tutorial](VIGNETTE.md) and
`tests/README.md` for the tests.
