"""entry_point h5mu_qc END TO END through the REAL Snakefile, target metacells_all, on a SYNTHETIC GRETA-shaped object,
with the keratinocyte run config (tests/h5mu_qc/fixtures/config.yaml) as the settings: only the input path,
the output folder and requested_metacells (synthetic samples have 300 cells) are changed. No conda (the python that runs
pytest must have scanpy 1.11.5, mudata, SEACells 0.3.3 + palantir, kneed, python-igraph, leidenalg); skipped otherwise.
Checks against values recomputed HERE from the input object: the metacell ATAC / RNA counts = the sums over the member
cells, X = log1p CP10k, every peak of the object kept in object order, every cell used, every metacell has ATAC for all
its members, the peak-set BED, and that no CellBender / RNA QC / SOLO / ArchR output exists."""
import os
import subprocess
import sys

import mudata as md
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
import yaml

from conftest import REPO

pytest.importorskip("SEACells")
pytest.importorskip("kneed")

REQUESTED = 20


@pytest.fixture(scope="module")
def e2e_run(tmp_path_factory):
    import make_synthetic_h5mu_qc as mk

    run = str(tmp_path_factory.mktemp("h5q_e2e"))
    os.makedirs(os.path.join(run, "config"))
    h5 = os.path.join(run, "skin_synthetic.h5mu")
    mk.make(n_per=300, n_genes=2500, n_peaks=3000, seed=7).write(h5)
    pc = os.path.join(REPO, "tests", "h5mu_qc", "fixtures")
    c = yaml.safe_load(open(os.path.join(pc, "config.yaml")))
    c["inputs"]["h5mu_qc"]["file"] = h5
    c["output_dir"] = "output"
    c["metacells"]["requested_metacells"] = REQUESTED
    yaml.safe_dump(c, open(os.path.join(run, "config", "config.yaml"), "w"), sort_keys=False)
    with open(os.path.join(pc, "metadata.csv")) as src, open(os.path.join(run, "config", "metadata.csv"), "w") as dst:
        dst.write(src.read())
    p = subprocess.run([sys.executable, "-m", "snakemake", "-s", os.path.join(REPO, "workflow", "Snakefile"), "-d", run,
                        "-c4", "metacells_all"], capture_output=True, text=True)
    with open(os.path.join(run, "snakemake_stdout.txt"), "w") as fh:
        fh.write(p.stdout + p.stderr)
    assert p.returncode == 0, (p.stdout + p.stderr)[-4000:]
    return run, h5


def test_metacell_objects_are_the_sums_of_their_cells(e2e_run):
    run, h5 = e2e_run
    R = os.path.join(run, "output", "results")
    src = md.read_h5mu(h5)
    atac = src.mod["atac"]
    used = []
    for s, val in (("KerS1", "S1"), ("KerS2", "S2")):
        mc = md.read_h5mu(os.path.join(R, "02_metacells", "sample", s, f"{s}.metacells.h5mu"))
        cmap = pd.read_csv(os.path.join(R, "02_metacells", "sample", s, f"{s}.cell_to_metacell.tsv"), sep="\t", dtype=str)
        cells = list(src.obs_names[src.obs["batch"].astype(str) == val])
        assert sorted(cmap["barcode"]) == sorted(cells)                 # every cell of the sample, no QC
        used += cells
        a, r = mc.mod["atac"], mc.mod["rna"]
        assert list(a.var_names) == list(atac.var_names)                # every peak, object order
        kept = [g for g in src.mod["rna"].var_names if not g.startswith("MT-")
                and g not in ("RPS3", "RPL10", "RPL41", "RPS14")]
        assert list(r.var_names) == kept                                # raw route gene QC: 3 mito + 4 ribo out
        lab = cmap.set_index("barcode")["SEACell"]
        for m in a.obs_names:
            mem = lab.index[lab == m]
            exp_a = np.asarray(atac[mem].layers["counts"].sum(axis=0)).ravel()
            got_a = a[m].layers["counts"]
            got_a = (got_a.toarray() if sp.issparse(got_a) else got_a).ravel()
            assert np.array_equal(got_a, exp_a), m
            exp_r = np.asarray(src.mod["rna"][mem][:, kept].layers["counts"].sum(axis=0)).ravel()
            got_r = r[m].layers["counts"]
            got_r = (got_r.toarray() if sp.issparse(got_r) else got_r).ravel()
            assert np.allclose(got_r, exp_r), m
        A = a.layers["counts"].toarray().astype(np.float64)
        X = a.X.toarray() if sp.issparse(a.X) else a.X
        assert np.allclose(X, np.log1p(A / A.sum(axis=1, keepdims=True) * 1e4), atol=1e-4)   # log1p CP10k
        cov = pd.read_csv(os.path.join(R, "02_metacells", "sample", s, f"{s}.metacell_atac_coverage.tsv"), sep="\t")
        assert (cov["n_atac_cells"] == cov["n_rna_cells"]).all()       # every member has ATAC
        assert set(cov.loc[cov["kept"], "SEACell"]) == set(a.obs_names)
        assert (cov.loc[~cov["kept"], "n_atac_cells"] < 3).all()       # min_atac_cells 3 (paper config) is what drops
        assert a.uns["cleo_atac"]["count_unit"].startswith("per-cell peak counts of the input .h5mu")
        log = open(os.path.join(run, "output", "logs", "02_metacells", "sample", s, "mc_aggregate_atac.log")).read()
        assert "ATAC members per metacell" in log and "metacells kept for ATAC" in log
    assert sorted(used) == sorted(src.obs_names)


def test_peak_set_and_no_skipped_steps(e2e_run):
    run, h5 = e2e_run
    R = os.path.join(run, "output", "results")
    bed = pd.read_csv(os.path.join(R, "00_inputs", "global", "h5mu_qc", "peaks.bed"), sep="\t", header=None)
    names = list(md.read_h5mu(h5).mod["atac"].var_names)
    assert sorted(bed[3]) == sorted(names)
    parts = bed[3].str.split("-", expand=True)
    assert (parts[0] == bed[0]).all() and (parts[1].astype(int) == bed[1]).all() and (parts[2].astype(int) == bed[2]).all()
    chk = pd.read_csv(os.path.join(R, "00_inputs", "global", "h5mu_qc", "h5mu_qc_check.tsv"), sep="\t")
    assert (chk["result"] == "PASS").sum() == 8
    for s in ("KerS1", "KerS2"):
        d = os.path.join(R, "01_preprocessing", "sample", s)
        assert not os.path.exists(os.path.join(d, "rna", "ambient"))
        for f in ("qc.h5ad", "singlets.h5ad", "qc_genes.h5ad", "raw.h5ad"):
            assert not os.path.exists(os.path.join(d, "rna", f"{s}.{f}")), f
        assert not os.path.exists(os.path.join(d, "atac", f"{s}.arrow"))
        assert os.path.exists(os.path.join(d, "rna", f"{s}.embedded.h5ad"))
        el = pd.read_csv(os.path.join(d, "rna", f"{s}.pca_elbow.tsv"), sep="\t")
        assert el["n_pcs_used"].iloc[0] == 40                            # paper config: n_pcs 40 (= monocytes)
        fit = pd.read_csv(os.path.join(R, "02_metacells", "sample", s, f"{s}.seacells_fit.tsv"), sep="\t")
        assert fit.shape[0] >= 1
    assert not os.path.exists(os.path.join(R, "02_metacells", "global", "atac"))   # no peak calling


def test_rerun_is_identical(e2e_run, tmp_path):
    """Seed 42: a second run from scratch gives the same metacell assignments (SEACells + embedding deterministic on CPU)."""
    run, h5 = e2e_run
    run2 = str(tmp_path / "again")
    os.makedirs(os.path.join(run2, "config"))
    for f in ("config.yaml", "metadata.csv"):
        with open(os.path.join(run, "config", f)) as a, open(os.path.join(run2, "config", f), "w") as b:
            b.write(a.read())
    p = subprocess.run([sys.executable, "-m", "snakemake", "-s", os.path.join(REPO, "workflow", "Snakefile"), "-d", run2,
                        "-c4", "metacells_all"], capture_output=True, text=True)
    assert p.returncode == 0, (p.stdout + p.stderr)[-3000:]
    for s in ("KerS1", "KerS2"):
        f = os.path.join("output", "results", "02_metacells", "sample", s, f"{s}.metacell_assignments.tsv")
        a = pd.read_csv(os.path.join(run, f), sep="\t")
        b = pd.read_csv(os.path.join(run2, f), sep="\t")
        assert a.equals(b), s
