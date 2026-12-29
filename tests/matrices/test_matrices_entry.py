"""entry_point matrices (start at module 05 from feature matrices, a feature table and a prior edge list) through the
REAL Snakefile, on a tiny synthetic data set (no real data, no conda; the Python running pytest must have Snakemake
8.x, pandas, pyarrow, pyyaml; Rscript with rags2ridges, data.table, arrow on the PATH).

1. The default target plans no rule of modules 01-04 and the three import rules + the input check instead.
2. Inputs are checked before anything is fitted: a missing file (E120), a bad feature table (E121), a bad matrix
   (E122: wrong columns, not z-scored with values zscored, negative values with values log1p) and a bad prior edge
   list (E123: unknown node, duplicated pair) each stop with their code.
3. values zscored: the imported matrix holds exactly the given values; values log1p: every column is centred and
   scaled within the sample (sd with n - 1), as cleo_build_feature_matrix does.
4. cleo_all runs end to end on the synthetic data (both arms, fused groups of 3).
5. entry_point matrices without inputs.matrices, or with the real arm and no prior edge list, stops with E010.

Run:  python -m pytest tests/matrices -q
"""
import os
import re
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
SAMPLES = {"A1": "GA", "A2": "GA", "A3": "GA", "B1": "GB", "B2": "GB", "B3": "GB"}
GENES = [("TF1", "TF"), ("TF2", "TF"), ("TF3", "TF"), ("G1", "HVG"), ("G2", "HVG"), ("G3", "HVG"), ("G4", "HVG")]
ENH = ["chr1_1000_1500", "chr1_5000_5500", "chr2_2000_2500", "chr3_100_600", "chr3_9000_9500"]
UPSTREAM = re.compile(r"^(?:localrule|rule) ((?:input_check_raw|prep|mc|feat|prior)_\S+):$", re.M)


def make_data(d, values="zscored", seed=1):
    rng = np.random.default_rng(seed)
    os.makedirs(os.path.join(d, "matrices"))
    feats = [g for g, _ in GENES] + ENH
    ft = pd.DataFrame({"feature": feats, "type": [t for _, t in GENES] + ["Enhancer"] * len(ENH),
                       "order": range(1, len(feats) + 1)})
    ft.to_csv(os.path.join(d, "selected_features.tsv"), sep="\t", index=False)
    pd.DataFrame({"node_1": ["TF1", "G1", "TF2"], "node_2": ["chr1_1000_1500", "chr1_5000_5500", "G2"],
                  "sources": ["JASPAR2024_CORE", "PCHi-C_high_confidence", "ChIP-Atlas"], "n_sources": [1, 1, 1]}) \
        .to_csv(os.path.join(d, "prior_edges.tsv"), sep="\t", index=False)
    for s in SAMPLES:
        n = 40
        z = rng.normal(size=(n, 3))
        x = rng.normal(size=(n, len(feats))) * 0.8
        x[:, 0] += z[:, 0]; x[:, 7] += z[:, 0]; x[:, 3] += z[:, 0]           # TF1 - enhancer 1 - G1
        x[:, 1] += z[:, 1]; x[:, 4] += z[:, 1]                               # TF2 - G2
        x[:, 2] += z[:, 2]; x[:, 9] += z[:, 2]
        if values == "log1p":
            x = np.log1p(np.exp(x))                                          # >= 0
        else:
            x = (x - x.mean(0)) / x.std(0, ddof=1)
        m = pd.DataFrame(x, columns=feats)
        m.insert(0, "metacell", [f"SEACell-{i}" for i in range(n)])
        m.to_parquet(os.path.join(d, "matrices", f"{s}.feature_matrix.parquet"), index=False)
    with open(os.path.join(d, "sample_sheet.csv"), "w") as fh:
        fh.write("Sample_ID,Condition,Donor,Batch,Timepoint,Expected_Cells\n")
        for i, (s, g) in enumerate(SAMPLES.items()):
            fh.write(f"{s},{g},D{i},1,16,NA\n")
    return d


def make_run(run, data, values="zscored", extra=None):
    os.makedirs(os.path.join(run, "config"), exist_ok=True)
    shutil.copy(os.path.join(REPO, "config", "config.yaml"), os.path.join(run, "config", "config.yaml"))
    ov = {"run_name": "matrices_test", "output_dir": "output", "metadata": os.path.join(data, "sample_sheet.csv"),
          "entry_point": "matrices",
          "inputs": {"raw": None, "matrices": {"dir": os.path.join(data, "matrices"), "values": values,
                                               "features": os.path.join(data, "selected_features.tsv"),
                                               "prior_edges": os.path.join(data, "prior_edges.tsv")}},
          "cleo": {"group_by": "Condition", "comparisons": {"k_vs_rest": True},
                   "calibration": {"a_grid": [0, 0.01, 0.05]}, "ridge": {"lambda_grid": {"min": 0.01, "max": 1000, "n": 15}},
                   "fusion": {"threads": 1, "lambda_range": {"min": 0.1, "max": 100}},
                   "calling": {"n_perm": 5, "block_null": {"enabled": False}}, "k_fold": 3},
          "network_summary": {"enabled": False}, "reports": {"enabled": False}}
    for k, v in (extra or {}).items():
        ov[k] = v
    yaml.safe_dump(ov, open(os.path.join(run, "config", "overlay.yaml"), "w"), sort_keys=False)
    return run


def smk(run, *args):
    p = subprocess.run([sys.executable, "-m", "snakemake", "-s", os.path.join(REPO, "workflow", "Snakefile"), "-d", run,
                        "--configfile", os.path.join(run, "config", "config.yaml"), os.path.join(run, "config", "overlay.yaml"),
                        "-c1", *args], capture_output=True, text=True, cwd=run)
    return p.returncode, p.stdout + p.stderr


def planned(out):
    return re.findall(r"^(?:localrule|rule) (\S+):$", out, re.M)


@pytest.fixture()
def data(tmp_path):
    return make_data(str(tmp_path / "data"))


def test_default_target_skips_modules_01_to_04(data, tmp_path):
    run = make_run(str(tmp_path / "run"), data)
    code, out = smk(run, "-n")
    assert code == 0, out[-3000:]
    rules = set(planned(out))
    assert {"input_check_matrices", "cleo_import_features", "cleo_import_real_prior", "cleo_import_feature_matrix"} <= rules
    assert not UPSTREAM.findall(out), UPSTREAM.findall(out)
    assert not {"cleo_select_features", "cleo_build_feature_matrix", "cleo_prepare_real_prior"} & rules
    assert planned(out).count("cleo_import_feature_matrix") == len(SAMPLES)


def check_fails(run, code_, *needles):
    code, out = smk(run, os.path.join("output", "results", "00_inputs", "global", "matrices", "matrices_check.tsv"))
    log = os.path.join(run, "output", "logs", "00_inputs", "global", "matrices", "input_check_matrices.log")
    text = out + (open(log).read() if os.path.exists(log) else "")
    assert code != 0 and f"[CLEO-{code_}]" in text, text[-3000:]
    for n in needles:
        assert n in text, (n, text[-3000:])


def test_missing_matrix_is_e120(data, tmp_path):
    os.remove(os.path.join(data, "matrices", "B2.feature_matrix.parquet"))
    run = make_run(str(tmp_path / "run"), data)
    code, out = smk(run, "-n")
    assert code != 0 and "B2.feature_matrix.parquet" in out, out[-2000:]   # Snakemake: missing input, before any job


def test_empty_feature_table_is_e120(data, tmp_path):
    open(os.path.join(data, "selected_features.tsv"), "w").close()
    check_fails(make_run(str(tmp_path / "run"), data), "E120", "empty")


def test_bad_feature_table_is_e121(data, tmp_path):
    f = os.path.join(data, "selected_features.tsv")
    ft = pd.read_csv(f, sep="\t")
    ft.loc[0, "type"] = "gene"
    ft.to_csv(f, sep="\t", index=False)
    check_fails(make_run(str(tmp_path / "run"), data), "E121", "TF1 (gene)")


def test_matrix_with_other_columns_is_e122(data, tmp_path):
    f = os.path.join(data, "matrices", "A2.feature_matrix.parquet")
    pd.read_parquet(f).drop(columns=["G4"]).to_parquet(f, index=False)
    check_fails(make_run(str(tmp_path / "run"), data), "E122", "A2.feature_matrix.parquet", "1 missing (G4)")


def test_unscaled_matrix_with_values_zscored_is_e122(data, tmp_path):
    f = os.path.join(data, "matrices", "B1.feature_matrix.parquet")
    m = pd.read_parquet(f)
    m["G1"] = m["G1"] * 3 + 5
    m.to_parquet(f, index=False)
    check_fails(make_run(str(tmp_path / "run"), data), "E122", "not centred and scaled", "values: log1p")


def test_negative_values_with_values_log1p_is_e122(tmp_path):
    d = make_data(str(tmp_path / "data"))                 # z-scored values have negatives
    check_fails(make_run(str(tmp_path / "run"), d, values="log1p"), "E122", "negative values")


@pytest.mark.parametrize("change,needle", [("unknown", "not in the feature table"), ("dup", "listed twice")])
def test_bad_prior_edges_is_e123(data, tmp_path, change, needle):
    f = os.path.join(data, "prior_edges.tsv")
    pe = pd.read_csv(f, sep="\t")
    if change == "unknown":
        pe.loc[0, "node_2"] = "NOT_A_FEATURE"
    else:
        pe = pd.concat([pe, pe.iloc[[0]].rename(columns={"node_1": "node_2", "node_2": "node_1"})])
    pe.to_csv(f, sep="\t", index=False)
    check_fails(make_run(str(tmp_path / "run"), data), "E123", needle)


def test_entry_without_inputs_or_prior_is_e010(data, tmp_path):
    run = make_run(str(tmp_path / "run"), data, extra={"inputs": {"raw": None, "matrices": None}})
    code, out = smk(run, "-n")
    assert code != 0 and "[CLEO-E010]" in out and "inputs.matrices is empty" in out, out[-2000:]
    run = make_run(str(tmp_path / "run2"), data)
    ov = yaml.safe_load(open(os.path.join(run, "config", "overlay.yaml")))
    ov["inputs"]["matrices"]["prior_edges"] = None
    yaml.safe_dump(ov, open(os.path.join(run, "config", "overlay.yaml"), "w"))
    code, out = smk(run, "-n")
    assert code != 0 and "[CLEO-E010]" in out and "prior_edges" in out, out[-2000:]


def test_import_keeps_zscored_values_and_scales_log1p(tmp_path):
    for values in ("zscored", "log1p"):
        d = make_data(str(tmp_path / f"data_{values}"), values=values)
        run = make_run(str(tmp_path / f"run_{values}"), d, values=values)
        target = os.path.join("output", "results", "05_cleo", "sample", "A1", "A1.feature_matrix.parquet")
        code, out = smk(run, target)
        assert code == 0, out[-3000:]
        got = pd.read_parquet(os.path.join(run, target))
        given = pd.read_parquet(os.path.join(d, "matrices", "A1.feature_matrix.parquet"))
        assert list(got.columns) == list(given.columns) and list(got.metacell) == list(given.metacell)
        x = given.iloc[:, 1:].to_numpy()
        want = x if values == "zscored" else (x - x.mean(0)) / x.std(0, ddof=1)
        d_max = np.abs(got.iloc[:, 1:].to_numpy() - want).max()
        assert (d_max == 0) if values == "zscored" else (d_max < 1e-12), d_max
        ft = os.path.join(run, "output", "results", "05_cleo", "global", "features", "selected_features.tsv")
        if values == "zscored":
            smk(run, os.path.join("output", "results", "05_cleo", "global", "features", "selected_features.tsv"))
            assert open(ft, "rb").read() == open(os.path.join(d, "selected_features.tsv"), "rb").read()


def test_cleo_all_runs_end_to_end(data, tmp_path):
    run = make_run(str(tmp_path / "run"), data)
    code, out = smk(run, "cleo_all")
    assert code == 0, out[-4000:]
    for g in ("GA", "GB"):
        for arm in ("real", "identity"):
            cs = pd.read_csv(os.path.join(run, "output", "results", "05_cleo", "group", g, arm, "called", "perm0.15",
                                          "calling_summary.tsv"), sep="\t", comment="#")
            assert "average" in set(cs.network), cs
    pe = os.path.join(run, "output", "results", "05_cleo", "global", "prior", "real", "prior_edges.tsv")
    assert open(pe, "rb").read() == open(os.path.join(data, "prior_edges.tsv"), "rb").read()
