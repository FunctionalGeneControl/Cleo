# Changelog

All notable changes to Cleo are documented here (Keep a Changelog style; semantic versioning).

## [0.1.0] — 2026-12-30

First public release, and a developmental one (0.x: settings, outputs and names may still change before 1.0): the
enhancer GRN pipeline from Cell Ranger ARC outputs (or a QC'd `.h5mu`, or ready feature matrices)
to called networks, a network summary, summary figures and an HTML report (modules 00-05, 10, 12 and 13).

### Pipeline
- **00 inputs:** input checks before any heavy step (`input_check_raw_sample`; `input_check_h5mu_qc`).
- **01 preprocessing** (entry point `raw`): optional CellBender, RNA QC (cell filters, per-sample or fixed
  mitochondrial cut, mitochondrial / ribosomal gene removal), SOLO doublets, RNA embedding with a per-sample PCA elbow,
  optional manual cell-type selection from a cluster PDF + template; ArchR Arrow files, ATAC QC, ArchR doublet calls.
- **Entry point `h5mu_qc`:** one multi-sample `.h5mu` of QC'd cells, used as it is (gene QC applied), with Cleo's own
  embedding and metacells.
- **02 metacells:** SEACells per sample; RNA and per-cell peak counts summed per metacell; ArchR / MACS2 peak calling on
  sample x metacell-cluster groups (blacklist removed); a minimum ATAC coverage per metacell; one metacell `.h5mu` per
  sample; optional per-metacell fragment files and bigWigs (`metacell_fragments_all`).
- **03 features:** detection filter, Seurat VST ranking per sample, min-rank combination across samples, ENCODE
  enhancer-like peak filter; optional identity TFs.
- **04 prior:** JASPAR 2024 motif scan with a promiscuity cap (ties: summit distance, accessibility, then seeded random), in-pipeline TSS±25kb layer,
  prebuilt per-tissue general prior or a user prior, TF list (Lambert 2018 + JASPAR CORE), restriction to the data;
  opt-in seed-sensitivity side target (`prior_seed_sensitivity_all`).
- **05 cleo:** feature selection; per-sample matrices; target Q = aL + (1 - a)I; prior-strength calibration per group
  with the safety rule judged by the calling rule (`safety_mode: perm`); ridge λ by CV; fused ridge across the samples
  of a group (λF by CV on the same folds); single-sample, fused per-sample, average and consensus networks for a
  prior-informed and a data-only arm; network calling against a no-prior permutation null (`perm_noprior`,
  FDR 0.15, 500 shuffles) with a prior floor on prior pairs, edge types and classes, a block-null direct call, paths;
  PageRank on every called network; replication, fusion effect, the 2 x 2 arms table and between-group comparisons
  within named grouping levels. `global_fdr` and `local_p` calling remain available.
- **Entry point `matrices`:** starts at module 05 from per-sample feature matrices (z-scored, or log1p values that
  Cleo z-scores), a feature table and a prior edge list (`inputs.matrices`); modules 01-04 are skipped; inputs checked
  first (CLEO-E120 to E123). Demo and paper configs in `config/demo/` for the demo data record
  ("Cleo demo data", DOI [10.5281/zenodo.25754011](https://doi.org/10.5281/zenodo.25754011);
  `docs/tutorials/recreate_paper_figures.md`); `cleo.calling.seed_table` (advanced) gives listed permutation nulls a
  fixed seed (the paper configs use it to reproduce the paper's networks exactly; CLEO-E519 / W519).
- **Resources:** `resources_download` fetches a missing resource file from `<resources.base_url>/<file>` or the Zenodo
  record of `resources/manifest.yaml` ("Cleo resources v0.1.0", DOI
  [10.5281/zenodo.25751620](https://doi.org/10.5281/zenodo.25751620)), md5-checked (CLEO-E801; CLEO-E807 when it cannot be fetched). Files that may not
  be redistributed (the skin general prior, which has a GeneHancer layer) are never downloaded (CLEO-E808).
- **AI assistant pack:** `tools/build_assistant_pack.py` generates `docs/llms.txt`, `docs/llms-full.txt` and
  `dist/assistant/` (manual, instructions, platform notes) from the code and the docs; checked in the docs workflow.
- **12 network summary:** TF annotation, feature summaries, value of the prior, value of fusion, paired bootstrap of the
  prior effect per sample, network modules with a stability check and module matching between groups.
- **10 reports:** one self-contained HTML report per run (`results/10_reports/index.html`), per group and per sample,
  built last by the default target (`reports.enabled: true`) or alone with `reports_all`; read-only, every number from
  the saved tables (QC from the logs, features, prior by source, hyperparameters with the module 13 tuning figures,
  network sizes, fusion and prior effects, edge overlap between samples, PageRank, modules, warnings, versions,
  settings);
  `reports.results_root` reports on a finished run elsewhere; new codes CLEO-E015 / E016. Docs: `docs/REPORTS.md`;
  tests: `tests/reports/`.
- **10 run summary:** `run_summary_all`, one self-contained HTML page and tables from the logs.
- **13 figures (summary figures, on by default):** figures of the run drawn from its saved tables only
  (`summary_figures_all`; one switch `figures.enabled`; a missing font gives CLEO-W594 and a fallback font): prior-strength, ridge and fusion tuning;
  networks with vs without the prior; Venn diagrams; module edge bars (+ partially shared version); Table S1; PageRank
  movers with a local noise band; network wheels; ego networks, link strength and feature panels of user-listed nodes /
  pairs / features. The module figures use the module 12 communities by default (`figures.summary.modules`; a table of
  your own also works). Arial or Helvetica by default (another configured font, or DejaVu Sans with CLEO-W594 when
  none is installed); env
  `workflow/envs/figures_summary.yaml`; new codes CLEO-E590 to E596. Docs: `docs/FIGURES.md`; tests: `tests/summary_figures/`.

### Docs
- Documentation site (MkDocs Material) with a numbered manual, tutorials, the config keys and error codes generated
  from the schema and the error registry (`docs/make_config_md.py`, `docs/make_errors_md.py`), a PDF manual and an
  offline copy (`tools/build_pdf.py`), and an assistant pack for AI tools (`tools/build_assistant_pack.py`).

### Known limitations
- No container images.
