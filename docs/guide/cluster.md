# Running on a cluster (Slurm)

Cleo ships two Snakemake profiles. Both use one conda environment per rule; they differ in who starts the jobs.

| profile | how jobs run | use it when |
|---|---|---|
| `profiles/local` | every job inside the current allocation (`cores: all`) | a workstation, or one large Slurm job that runs the whole workflow |
| `profiles/slurm` | one Slurm job per rule (`executor: slurm`, at most `jobs: 100` at once) | a cluster where each step should get its own resources |

The settings both profiles share: `software-deployment-method: conda`, `conda-frontend: conda`, `keep-going: true`,
`rerun-incomplete: true`, `rerun-triggers: mtime`.

## Environments: conda per rule

Every rule names its environment file (`conda:` line, `workflow/envs/*.yaml`, pinned versions, conda-forge +
bioconda; `workflow/envs/README.md` lists the two exceptions: the conda part of `seacells.yaml` is not locked, and
`figures_summary.yaml` has not been dry-solved for linux-64). Snakemake builds each environment the first time a rule needs it and reuses it afterwards. The table of
environments and rules is in [Install, section 3](../INSTALL.md#3-the-rule-environments-conda) and in
`workflow/envs/README.md`.

- Use **conda, not mamba** (`conda-frontend: conda`): mamba 2.x breaks environment creation with Snakemake 8.20.5.
- `cleo.yaml` installs rags2ridges 2.2.9 and gRbase 2.0.3 from CRAN right after it is created
  (`workflow/envs/cleo.post-deploy.sh`), so the machine that builds the environments needs internet once.
- `archr.yaml` and `solo.yaml` are Linux-only.
- On a cluster whose compute nodes have no internet, build every environment on a login node first:

```bash
snakemake --use-conda --conda-frontend conda --conda-create-envs-only
```

Container images (Apptainer) are **not provided** in v0.1.0.

## One Slurm job per rule: `profiles/slurm`

Install the executor plugin into the launch environment, then launch Snakemake from a login node (or a small,
long-running job; the Snakemake process must stay alive while the jobs run):

```bash
pip install snakemake-executor-plugin-slurm
snakemake --profile profiles/slurm -n        # check the plan
snakemake --profile profiles/slurm
```

### What to edit for your cluster

`profiles/slurm/config.yaml` contains **placeholders** that must be set for your cluster:

| setting | value shipped | what to put |
|---|---|---|
| `default-resources.slurm_partition` | `"cpu"` (placeholder, marked `TODO(DECISION)`) | your cluster's default partition |
| `set-resources.prep_remove_ambient_rna.slurm_partition` | `"gpu"` (placeholder) | a partition with CUDA GPUs (CellBender) |
| `set-resources.prep_remove_rna_doublets.slurm_partition` | `"gpu"` (placeholder) | a partition with CUDA GPUs (SOLO) |
| `slurm_extra: "'--gres=gpu:1'"` on the two GPU rules | one GPU | your cluster's GPU request syntax, if it differs |

Add `slurm_account` (and any other Slurm executor setting) under `default-resources` if your cluster needs it.

### Resources shipped

Defaults for every rule: `runtime: 240` minutes, `mem_mb: 16000`, `cpus_per_task: 1`. Rules that need more set it
themselves (`resources:` and `threads:` in the rule files) or in `set-resources` of the profile:

| rule | resources (as shipped) | note |
|---|---|---|
| `prep_remove_ambient_rna` | GPU partition, 1 GPU, 600 min | CellBender |
| `prep_remove_rna_doublets` | GPU partition, 1 GPU, 32 GB (doubled on the automatic retry), 120 min, CPUs = `preprocessing.rna_doublets.threads` | SOLO; `rna_doublets.require_gpu: false` allows CPU |
| `prep_build_atac_arrow` | 24 GB, 180 min; **1 CPU** on Slurm (see below) | ArchR Arrow files; the rule runs `archr.threads` (4) threads |
| `mc_assign_metacells` | 64 GB, 600 min, 8 CPUs | SEACells, CPU only |
| `mc_call_peaks` | 64 GB, 720 min; **1 CPU** on Slurm (see below) | runs `archr.threads` (4) threads; not benchmarked on a large run |
| `cleo_calibrate_prior` | 16 GB, 480 min | |
| `cleo_fit_fusion` | 8 GB, 2880 min (48 h), CPUs = `cleo.fusion.threads` (10) | the folds of the CV run in parallel with identical results; the runtime is an estimate: measure one group of your data, then lower it |
| `cleo_perm_null_group` | 4 GB, 720 min | |
| `cleo_perm_null_sample` | 4 GB, 240 min | |
| `ns_prior_effect_sample` | 12 GB, 120 min | paired bootstrap, `n_boot` 2000 |

**CPUs of the threaded rules.** On the Slurm executor the `cpus_per_task` resource, not the rule's `threads:`,
decides how many CPUs a job gets. `profiles/slurm/config.yaml` sets `default-resources: cpus_per_task: 1` and asks
for the rule's threads only for SOLO, SEACells and fusion (`cpus_per_task: "threads"`; the comment above the SOLO
entry explains why). The shipped profile therefore gives **1 CPU** to `prep_build_atac_arrow`, `mc_call_peaks`
(both `archr.threads`, 4 threads) and `mc_make_metacell_fragments` (4 threads): they run correctly, only slower. To
give them their threads, add this line to your command (or the equivalent entries under `set-resources:` in your
copy of the profile):

```bash
snakemake --profile profiles/slurm --set-resources prep_build_atac_arrow:cpus_per_task=4 mc_call_peaks:cpus_per_task=4 mc_make_metacell_fragments:cpus_per_task=4
```

(use your `archr.threads` value for the first two).

Several of these values are marked as estimates in the rule files (no benchmark on a large real run yet). After a
first run, the measured time and memory of every job are in `<output_dir>/benchmarks/` (same layout as `results/`);
use them to set `set-resources` for your data. To change a rule's resources without editing the profile:

```bash
snakemake --profile profiles/slurm --set-resources cleo_fit_fusion:runtime=600
```

## Everything in one allocation: `profiles/local`

Inside one Slurm job (or on a workstation):

```bash
#!/bin/bash
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=3-00:00:00
#SBATCH --gres=gpu:1            # only if CellBender / SOLO run in this job
snakemake --profile profiles/local --cores $SLURM_CPUS_PER_TASK
```

`profiles/local/config.yaml` declares `resources: gpu=1`: set it to the number of GPUs in the allocation (0 = no GPU
rule can run). The two GPU rules ask for `gpu=1` each, so with `gpu=1` they run one at a time. The `#SBATCH` values
above are an example only; size them from the table above and your data.

A common pattern is to run the GPU stages first and the rest later, with stage targets:

```bash
snakemake --profile profiles/local rna_qc_all       # CellBender + RNA QC + SOLO (GPU allocation)
snakemake --profile profiles/local                  # everything else (CPU allocation)
```

## Logs and restarts

- Each job writes its log to `<output_dir>/logs/<NN_module>/...` (the same layout as `results/`). A coded stop is
  printed there and on the console as `[CLEO-Exxx]` with a fix ([Error and warning codes](../ERRORS.md)).
- `keep-going: true`: independent jobs continue after a failure. `rerun-incomplete: true`: jobs interrupted by a
  killed Snakemake process are redone on the next start.
- `rerun-triggers: mtime`: only newer input files rerun a job, not code, environment or parameter edits. To redo a
  step after a config change, delete its outputs or use `--forcerun <rule>`.
- `snakemake --profile profiles/local run_summary_all --forcerun report_run_summary` writes a summary page of every sample through every stage
  from the logs so far. Run it between runs: Snakemake locks the working folder while another Snakemake process
  is running there.
