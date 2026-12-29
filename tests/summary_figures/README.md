# tests/summary_figures/

Tests of the module 13 summary figures (`workflow/scripts/13_figures/summary/`, rules in `workflow/rules/13_figures.smk`).

```bash
python -I tests/summary_figures/reproduce_preprint.py                 # every case, figure scripts
python -I tests/summary_figures/reproduce_preprint.py --snakemake     # + the same through the rules of workflow/Snakefile
python -I tests/summary_figures/reproduce_preprint.py 'synthetic_*'   # only the synthetic smoke + fail-hard cases
```

Run single-process (`nice -n 20`, `OMP_NUM_THREADS=1`), with a Python that has pandas, matplotlib, pyyaml, numpy and
pyarrow (networkx for the wheels; anndata for the feature panels and the synthetic metacells: `python_networkx`,
`python_full` in `local_paths.yaml`), R with data.table on the PATH (or `rscript:`), and the font Arial installed.

- **Synthetic (no private data):** `make_synthetic.py` (then the add-ons `make_synthetic_A2.py`,
  `make_synthetic_metacells.py`) builds a tiny finished run (20 features; groups of 3, 3, 2 and 1
  samples; both arms; every table the figures read, internally consistent) plus broken copies, at the start of every
  test run, in `out/synthetic/`. `cases/cases_synthetic.py`: every figure script on it (figure + TSVs written) and
  fail-hard tests (missing file E590, unknown group E590, tables that disagree E591 x2, module table without a
  module column E593, missing font W594 (warning + fallback), a feature not in the metacell files E592, metacell files of another run
  E591), and the env check `check_rule_envs.py` (every sfig rule's conda env file pins the packages its script imports;
  `--import <python>` also imports them in that interpreter).
- **Preprint reproduction (private data, not in the repository):** the cases, their dataset configs, the module tables
  and the truth tables live in a private folder (`private_tests_dir` in `local_paths.yaml`; layout
  `<dir>/tests/summary_figures/{cases,configs,data,truth}/`, placeholder `{private_tests}`). Without it the harness prints
  one SKIP line for them and runs only the public cases below. Each private case runs a figure on one of two private finished runs and compares
  the plotted values with the approved preprint table: same columns (after documented renames), same rows (matched by
  key columns), integers exact, floats |diff| <= 1e-9, text exact. The locations (run roots, private folders under `places:`
  such as the T2D metacell files `{t2d_atac_h5ad_dir}` / `{cleo_publish}`, truth files by `<case id>/<table>` key, the
  Pythons, snakemake) are read from `local_paths.yaml` (gitignored; copy
  `local_paths.example.yaml`).
- `--snakemake` makes one run folder per dataset under `out/snakemake_<dataset>/` (the default `config/config.yaml`, an
  overlay with the figures on and the cases' settings, a sample sheet made from the groups' samples) and runs the
  `results/13_figures/summary/<figure>` targets with the release Snakefile, without conda (the script rules use the
  Python of the snakemake that runs them).
- `mutation_check_B2.py` (private; after the case `t2d_ego_V1`): a one-value change of the truth table makes the comparison FAIL.
- Results: `out/RESULTS*.tsv`, per-case outputs in `out/<case>/`.
