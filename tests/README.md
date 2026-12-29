# tests/

Unit tests and Snakefile tests on **synthetic** data (no real data, no cluster). Run each suite from the repository
root as its own pytest call, single-threaded:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m pytest -q -p no:cacheprovider tests/<suite>
```

Most suites run the REAL scripts of `workflow/scripts/` with a Snakemake-like `snakemake` object, or the real Snakefile
(dry runs, or small real runs) in temporary run folders. They do not use conda: the Python that runs pytest, and
`Rscript` on the PATH (or `CLEO_RSCRIPT`), must have the packages the scripts need.

| suite | covers | needs |
|---|---|---|
| `atac/` | ATAC helpers (barcodes, peak groups, peak names, doublet cap, fragment counting), metacell ATAC summing vs the old R loop, ArchR doublet refusal (W223 / E222), every committed config vs the schema | R with ArchR helpers' packages; `e2e/run_e2e.sh` (manual) needs ArchR 1.0.3 + MACS2 |
| `rna_part2/` | RNA QC part 2, embedding, selection, SEACells, summing, metacell embedding, RNA + ATAC join (vs the old code) | scanpy 1.11.5, SEACells 0.3.3, kneed, igraph, leidenalg, mudata |
| `h5mu_qc/` | entry point h5mu_qc: every coded error of the check / split script, dry runs of the route, and a real run to `metacells_all` (`test_e2e.py`, settings in `fixtures/config.yaml`) | as `rna_part2/`; SEACells (else skipped) |
| `features/` | module 03 scripts on synthetic MuData (detection boundary, force_include, C-locale ties, rank-then-ELS, E403-E405, E110-E113) and identity TFs | R with Seurat, rhdf5, GenomicRanges; `CLEO_CCRE` = the real ENCODE file for one optional test |
| `prior/` | module 04 scripts: motif cap tie modes, coordinate reading, motif -> gene mapping, TF rule, restriction, TSS±25kb layer, general-prior builder; prior config keys; the seed-sensitivity side target | R with TFBSTools, motifmatchr, BSgenome.Hsapiens.UCSC.hg38, GenomicRanges, rtracklayer, arrow, data.table, valr |
| `cleo/` | module 05 scripts: selection and matrices, the 2 x 2 arms, calibration safety, calling (global_fdr, local_p, perm_noprior), permutation null, prior floor, consensus sign, grouping levels, comparisons, empty tables, fusion gain | R with rags2ridges 2.2.9, fdrtool, igraph, data.table, arrow; Python with pyarrow |
| `network_summary/` | module 12: value of the prior / fusion with hand-computed answers, TF annotation join, feature summaries, prior effect bootstrap, network modules, the rules' wiring | as `cleo/` + mudata, leidenalg |
| `run_summary/` | the run summary parsers and page (real Snakefile on synthetic run folders); `CLEO_REAL_LOGS_DIR` optionally adds checks on real logs | Python standard library + Snakemake |
| `metacell_fragments/` | metacell fragment files and bigWigs | gawk, bgzip, tabix (`CLEO_FRAGMENTS_BIN=<bin>`) and pyBigWig; skipped otherwise |
| `summary_figures/` | module 13: every summary figure on a synthetic finished run (`make_synthetic*.py`; smoke tests, fail-hard tests E590-E593, W594 and the feature-panel E591 / E592 cases, the rule-env check), and, when the private test folder is set (`private_tests_dir`), the comparison of the plotted values with the approved preprint tables on two private test runs. Not pytest: `python -I tests/summary_figures/reproduce_preprint.py [--snakemake] [case ...]`; `--snakemake` runs the cases through the rules of `workflow/Snakefile`. Private locations: `tests/summary_figures/local_paths.yaml` (gitignored; copy `local_paths.example.yaml`); without it those cases are SKIPPED | pandas, matplotlib, pyyaml, networkx (wheels), the configured font (Arial); R with data.table |
| `safety/` | a placeholder rule stops with CLEO-E014 and leaves no output; a fresh copy of the code does not rerun finished steps under `rerun-triggers mtime`; a changed built-in file stops with CLEO-E806 | Snakemake |

**Dry run** of the whole pipeline on placeholder inputs:

```bash
bash .test/make_dryrun_inputs.sh
snakemake -n --configfile .test/config/config.yaml
```

`.test/` also has synthetic-data makers: `make_synthetic_rna_h5.py` (a Cell Ranger-like RNA `.h5`, with the overlay
configs `rna_synthetic*.yaml`) and `make_synthetic_h5mu_qc.py` (a multi-sample `.h5mu` for the h5mu_qc entry).

## Skin reproduction (`reproduction/`)

Scripts that run modules 03, 04 and 05 through the Snakefile on the keratinocyte (Skin) analysis inputs and compare
every number with the original analysis (`skin_reference.yaml`). They need those inputs, which are not in the
repository; the locations are given by environment variables (`CLEO_SKIN_INPUTS`, `CLEO_SKIN_GTF`,
`CLEO_SKIN_PRIOR_REF`, and the arguments of each script):

- `module01_rna_qc/` — old vs new RNA QC part 1 on synthetic data; the mito cut checks.
- `module03/` — `export_skin_counts.R` -> `build_skin_h5mu.py` -> `run_skin_features.sh` (settings `skin_features_run.yaml`,
  checks `check_skin_features.R`).
- `module04/` — `run_skin_prior.sh` (settings `skin_prior_run.yaml`, checks `check_skin_prior.R`); `seed_sensitivity.sh`.
- `module05/` — `run_skin_selection.sh` + `check_skin_selection.R` (the 245 features); `run_keratinocytes.R` +
  `compare_reference.R` (the module 05 networks).

## Test-only metacell route

The reproduction scripts (`tests/reproduction/module03`-`05`), `tests/features/e2e/identity_tfs_e2e.py` and two
safety tests feed ready metacell objects (`<dir>/<Sample_ID>.h5mu`) straight into module 03. This route is not a user
entry point: it is switched on only by the environment variable `CLEO_TEST_METACELL_DIR=<dir>` (the config's
`entry_point` is then ignored; its two input rules are placeholders that stop with CLEO-E014). A user-facing
metacell entry point is planned (ROADMAP.md).
