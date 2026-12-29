# Recreate our paper figures

The paper's networks and figures can be made again from a small download: the **demo data** record ("Cleo demo data",
DOI [10.5281/zenodo.25754011](https://doi.org/10.5281/zenodo.25754011)) holds, for the
monocyte and the pancreatic islet (T2D) analyses, the feature matrices of every sample (metacells x features), the
feature table, the prior and the sample sheet. Cleo starts at the network fit (module 05) from these files
(`entry_point: matrices`), so no raw data, no GPU and no preprocessing are needed.

## 1. Download: automatic

```bash
git clone https://github.com/FunctionalGeneControl/Cleo && cd Cleo
# conda and the launch environment with Snakemake (see Install), then one command:
snakemake --configfile config/demo/demo_monocytes.yaml --cores 4 --use-conda --conda-frontend conda
```

`--conda-frontend conda` is needed: Snakemake 8.20.5 asks for mamba otherwise, and Cleo builds its environments
with conda ([Install, section 3](../INSTALL.md#3-the-rule-environments-conda)).

On the first run (also a dry run, `-n`) Cleo downloads the dataset of the config from the demo data record
(`cleo_demo_monocytes.zip` or `cleo_demo_t2d.zip`), checks its md5, unpacks it into `demo_data/monocytes/` or
`demo_data/t2d/` and checks every file against the folder's `MD5SUMS.txt`. Later runs only check the files and never
download again. Errors stop the run: no source (CLEO-E809: the manifest names no demo data
record and `demo_data.base_url` is not set), the download failed (CLEO-E810), or a file does not match its md5 (CLEO-E811:
delete that `demo_data/<dataset>/` folder and rerun). The run also needs two reference files from the second record,
Cleo resources (DOI [10.5281/zenodo.25751620](https://doi.org/10.5281/zenodo.25751620); the TSS table and the TF
annotation, below); without a source for them the dry run stops with CLEO-E807. The data are always read
from `demo_data/` in the folder you run Snakemake from (to keep them on another disk, make `demo_data/` a symbolic
link).

### Use a local or mirrored copy of the Zenodo records

Without internet (or to use a copy of your own), point Cleo at a copy of them. There are **two keys, one per
record**, and the demo needs both:

| key | record | files fetched from it |
|---|---|---|
| `demo_data.base_url` | Cleo demo data ([10.5281/zenodo.25754011](https://doi.org/10.5281/zenodo.25754011)) | `cleo_demo_monocytes.zip`, `cleo_demo_t2d.zip` |
| `resources.base_url` | Cleo resources ([10.5281/zenodo.25751620](https://doi.org/10.5281/zenodo.25751620)) | the reference files of `resources/manifest.yaml` (for the demo: the TSS table and the TF annotation) |

Each value is a URL or `file:///absolute/path` of a folder that holds the record's files side by side. Put both in a
small file, for example `mirror.yaml`:

```yaml
demo_data:
  base_url: "file:///data/cleo_zenodo/record_demo_data"
resources:
  base_url: "file:///data/cleo_zenodo/record_resources"
```

and list it **after** the demo config (a later `--configfile` file wins, nested keys are merged):

```bash
snakemake --configfile config/demo/demo_monocytes.yaml mirror.yaml --cores 4 --use-conda --conda-frontend conda
```

For your own data only `resources.base_url` is used; put it in your own config.

**Offline, by hand:** download the record by hand from Zenodo
([10.5281/zenodo.25754011](https://doi.org/10.5281/zenodo.25754011)), unzip `cleo_demo_monocytes.zip`
and `cleo_demo_t2d.zip` into `demo_data/` (giving `demo_data/monocytes/...`, `demo_data/t2d/...`); Cleo then only
checks the files.

What each file holds, column by column, is in `Cleo_demo_data_guide.xlsx` of the record (sheet "Read me first"
first). The record also has a `prior_networks/` folder: the two tissue-level general priors
(`general_prior_monocyte.parquet`, `general_prior_islet.parquet`) before they are matched to a run's peaks, as worked
examples of a prior file (columns `node_1`, `node_2`, `method`; ChIP-Atlas and PCHi-C layers). Inspect one with
`python tools/check_prior.py general_prior_islet.parquet` ([Build your own prior](../manual/own_prior.md)).
Two reference files (the TF annotation and the TSS table, for the network summary) are downloaded by the pipeline
itself from the Cleo resources record (`resources_download`; md5-checked). If that record cannot be reached, point
`resources.base_url` at a copy of its files ([above](#use-a-local-or-mirrored-copy-of-the-zenodo-records)) or put the
two files into `resources/cache/` ([Install, section 5](../INSTALL.md#5-resource-files)).

## 2. Run

Every config of `config/demo/` is used **on top of** `config/config.yaml` (only the keys it lists change). With a
mirror file, add it last: `--configfile config/demo/paper_monocytes.yaml config/demo/paper_figures_monocytes.yaml mirror.yaml`.

| config | what | results |
|---|---|---|
| `demo_monocytes.yaml` | quick demo: GM-CSF and M-CSF (3 samples each), 50 permutations | close to, not identical to, the paper |
| `demo_t2d.yaml` | quick demo: islets of 15 donors (5 per group), 50 permutations | close to, not identical to, the paper |
| `paper_monocytes.yaml` | paper mode: 500 permutations, the paper's settings and seeds | the paper's networks |
| `paper_t2d.yaml` | paper mode: 500 permutations, the paper's settings and seeds | the paper's networks |
| `paper_figures_monocytes.yaml`, `paper_figures_t2d.yaml` | the figure settings of the paper (groups, colours, modules, highlighted nodes); use with the paper-mode config | the paper's figures |

```bash
# quick demo (monocytes)
snakemake --configfile config/demo/demo_monocytes.yaml --cores 4 --use-conda --conda-frontend conda

# the paper's networks and figures (monocytes; T2D: replace monocytes by t2d)
snakemake --configfile config/demo/paper_monocytes.yaml config/demo/paper_figures_monocytes.yaml \
    --cores 8 --use-conda --conda-frontend conda
```

Start with a dry run (`-n`): it lists the jobs (162 for the quick monocyte demo, 312 for the quick T2D demo; no
module 01-04 job).

## 3. What you get

- `demo_output/<dataset>/` (quick) or `paper_output/<dataset>/` (paper mode), with `results/` and `logs/`.
- The networks: `results/05_cleo/group/<group>/<arm>/called/perm0.15/` (`average/called_edges.tsv.gz` = the group
  network shown in the paper; PageRank in `pagerank_all.tsv.gz`).
- The reports: open `results/10_reports/index.html`. In the demo the sample reports show only the network sections:
  the QC, metacell and feature parts ("Not produced in this run") need a run from raw data, so they are not a failure.
- With the figure config: `results/13_figures/summary/`: Venn diagrams of the fused networks, within-module edges,
  Table S1, PageRank movers, network wheels by module, prior with / without; for T2D also the NFKB1-WWC1 link
  strength and the ego networks of the variant enhancers V1 and V9 (`ego_network/`). The modules drawn are the
  paper's (the module tables of the record); without a module table the figures use the pipeline's own module 12
  communities, which differ from the paper's modules.
- Not made from the demo data: the accessibility panels of single enhancers (`feature_panel`); they need the
  metacell objects of a full run (the T2D figure config shows the settings, commented out).

Paper numbers to compare with (fused average networks, prior-informed arm): GM-CSF 1,186 edges and M-CSF 1,040 edges;
Non-diabetic 2,125, Pre-T2D 1,899 and T2D 2,862 edges.

## 4. Runtime

**The first run** builds the software environments the demo uses (4 of them) before any job starts: about 35 min
and about 5 GB of disk (environments and conda's package cache), with internet access. Snakemake prints
`Creating conda environment ...` and then little else for a long time: it is not stuck. Later runs reuse the
environments.

**The demo itself:** on one laptop core (one job at a time, `--cores 1`) the 162 jobs of the quick monocyte demo took
between about 40 min and 1 h 40 min depending on the laptop, most of it in the prior-strength calibration; more cores
(`--cores 8`) run the samples and groups in parallel.
Paper mode adds the 500 permutations per network and the full module 12 settings; the T2D runs are larger (15
donors, 352 features). On a cluster use `--profile profiles/slurm` ([Running on a cluster](../guide/cluster.md)).

## 5. How close is "close"?

- **Quick mode** uses 50 instead of 500 permutations for the network calls and for the safety rule of the prior
  strength, and fewer resamples in module 12, so the cut-offs, and therefore the edge counts, differ slightly.
- **Paper mode** uses the paper's inputs, settings and seeds. The permutation seeds are fixed hashes of the group,
  the arm and the network (never of the machine), so the networks are reproduced. Paper mode gives every permutation
  null the seed it had in the paper run from a seed table (`config/demo/paper_monocytes_seeds.tsv`,
  `config/demo/paper_t2d_seeds.tsv`: integers only), so every network matches the paper exactly while every name
  shown or written is the display name. If a sample is renamed or left out, the run says which table keys it did not
  use (CLEO-W519). Keep the row order of the sample sheets: the
  order of the samples in a group sets the order of the shuffles.
- The paper's monocyte run also had an unstimulated control sample and a second grouping level; neither changes the
  GM-CSF and M-CSF networks (the prior strength, the penalties and the nulls are chosen per group).
