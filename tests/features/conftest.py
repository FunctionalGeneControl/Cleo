"""Shared helpers for the module 03 (features) unit tests. Laptop only, synthetic data only.

run_r_rule(): runs a REAL module-03 R script exactly as Snakemake would, with the same 'snakemake' S4 object
(the preamble is made by Snakemake's own REncoder, snakemake/script/__init__.py), so the scripts under test are
the files in workflow/scripts/03_features, unchanged. Needs Rscript with Seurat, rhdf5, GenomicRanges, data.table, yaml.
"""
import os
import subprocess
import sys
import textwrap

import numpy as np
import pandas as pd
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
SCRIPTS = os.path.join(REPO, "workflow", "scripts")
sys.path.insert(0, os.path.join(SCRIPTS, "common"))
sys.path.insert(0, os.path.join(SCRIPTS, "03_features"))
RSCRIPT = os.environ.get("CLEO_RSCRIPT", "Rscript")


def _namedlist(x):
    """dict -> named entries (+ positional copies), list -> positional only: the shape of Snakemake's own Namedlists."""
    from snakemake.io import Namedlist

    if isinstance(x, dict):
        return Namedlist(fromdict=x)
    return Namedlist(x)


def run_r_rule(script, tmp, rule, input_, output, params, wildcards=None):
    """Run workflow/scripts/03_features/<script> with a Snakemake-made preamble. Returns (exit code, log text)."""
    from snakemake.script import REncoder

    os.makedirs(tmp, exist_ok=True)
    log = os.path.join(tmp, f"{rule}_{len(os.listdir(tmp))}.log")
    enc = REncoder.encode_namedlist
    pre = textwrap.dedent("""
        library(methods)
        Snakemake <- setClass("Snakemake", slots = c(input = "list", output = "list", params = "list", wildcards = "list",
            threads = "numeric", log = "list", resources = "list", config = "list", rule = "character",
            bench_iteration = "numeric", scriptdir = "character", source = "function"))
        snakemake <- Snakemake(input = {}, output = {}, params = {}, wildcards = {}, threads = 1, log = {},
            resources = list(), config = list(), rule = {}, bench_iteration = as.numeric(NA), scriptdir = {},
            source = function(...) source(...))
        """).format(enc(_namedlist(input_)), enc(_namedlist(output)), enc(_namedlist(params)),
                    enc(_namedlist(wildcards or {})), enc(_namedlist([log])),
                    REncoder.encode_value(rule), REncoder.encode_value(os.path.join(SCRIPTS, "03_features")))
    src = open(os.path.join(SCRIPTS, "03_features", script)).read()
    path = os.path.join(tmp, f"{rule}_run.R")
    open(path, "w").write(pre + "\n" + src)
    p = subprocess.run([RSCRIPT, path], capture_output=True, text=True)
    txt = open(log).read() if os.path.exists(log) else ""
    return p.returncode, txt + p.stdout + p.stderr


def write_h5mu(path, rna_counts, rna_genes, atac_counts, atac_peaks, metacells, fmt="csr", rna_dtype=np.float64):
    """A metacell MuData laid out like mc_build_multiome's output (module 02 report §3): X = log1p CP10k,
    layers['counts'] = raw counts (RNA float64 whole numbers, ATAC int64), sparse csr (or csc)."""
    import anndata as ad
    import mudata as md
    import scipy.sparse as sp

    mods = {}
    for name, cnt, feats, dtype in (("rna", rna_counts, rna_genes, rna_dtype), ("atac", atac_counts, atac_peaks, np.int64)):
        m = sp.csr_matrix(np.asarray(cnt, dtype=np.float64))
        tot = np.asarray(m.sum(axis=1)).ravel()
        tot[tot == 0] = 1
        x = sp.csr_matrix(sp.diags(1e4 / tot) @ m).log1p().astype(np.float32)
        a = ad.AnnData(X=x, obs=pd.DataFrame(index=list(metacells)), var=pd.DataFrame(index=list(feats)))
        c = m.astype(dtype)
        a.layers["counts"] = c.tocsc() if fmt == "csc" else c
        mods[name] = a
    md.MuData(mods).write(path)


@pytest.fixture(scope="session")
def synth(tmp_path_factory):
    """3 samples x 60 metacells. Genes: 25 planted variable genes (bursty: x8 in a random third of the metacells),
    tricky names, a gene detected in EXACTLY 6/60 metacells (= 10 %, the boundary),
    one in 5/60, one absent in S2. Peaks: chr1_<start+1>_<end> names (Cleo's format), some overlapping synthetic cCREs."""
    rng = np.random.default_rng(42)
    d = tmp_path_factory.mktemp("synth")
    n_mc, samples = 60, ["S1", "S2", "S3"]
    special = ["GENE_UNDER_SCORE", "HLA-A", "NA", "Gene.dot", "EDGE6", "EDGE5", "ABSENT_IN_S2", "TP63X"]
    genes = special + [f"G{i:03d}" for i in range(400)]
    planted = [f"G{i:03d}" for i in range(0, 400, 16)]   # 25 genes
    peaks_start = np.arange(100_000, 100_000 + 600 * 2000, 2000)
    peaks = [f"chr1_{s + 1}_{s + 500}" for s in peaks_start]          # name start = BED start + 1 (call_peaks.R:27-29)
    planted_p = peaks[:40]
    out = {"dir": str(d), "samples": samples, "genes": genes, "planted_genes": planted, "peaks": peaks, "planted_peaks": planted_p,
           "h5mu": {}}
    # Baseline expression shared by the samples (same "tissue"), spread over two orders of magnitude. The planted genes
    # are spread over the same range (every 16th gene), so Seurat's loess fit of variance on mean is not made by them
    # (if they were the only highly expressed genes, the fit would "expect" their variance and they would not stand out).
    mus = np.exp(rng.normal(0.8, 1.0, size=len(genes)))
    mup = rng.gamma(1.5, 0.6, size=len(peaks)) + 0.2
    for si, s in enumerate(samples):
        lam = np.tile(mus, (n_mc, 1))
        for g in planted:
            j = genes.index(g); hit = rng.random(n_mc) < 0.3; lam[hit, j] *= 6
        c = rng.poisson(lam).astype(float)
        for g, k in (("EDGE6", 6), ("EDGE5", 5)):
            j = genes.index(g); c[:, j] = 0; c[rng.choice(n_mc, k, replace=False), j] = 3
        if s == "S2":
            c[:, genes.index("ABSENT_IN_S2")] = 0
        lp = np.tile(mup, (n_mc, 1))
        for p in planted_p:
            j = peaks.index(p); hit = rng.random(n_mc) < 0.33; lp[hit, j] *= 10
        cp = rng.poisson(lp)
        f = os.path.join(d, f"{s}.h5mu")
        write_h5mu(f, c, genes, cp, peaks, [f"SEACell-{i}" for i in range(n_mc)], fmt="csc" if s == "S3" else "csr")
        out["h5mu"][s] = f
    bed = pd.DataFrame({"chr": "chr1", "start0": peaks_start, "end": peaks_start + 500, "name": peaks})
    out["bed"] = os.path.join(d, "peaks.bed")
    bed.to_csv(out["bed"], sep="\t", header=False, index=False)
    # cCREs: one per peak for the first 300 peaks, classes cycling; peak 300 has a cCRE ending EXACTLY at its start0
    # (no shared base, half-open: no overlap), peak 301 one ending at start0 + 1 (1 shared base: overlap).
    classes = ["dELS", "pELS", "PLS", "dELS,CTCF-bound", "pELS,CTCF-bound", "CTCF-only,CTCF-bound"]
    rows = [("chr1", int(s + 100), int(s + 300), f"EH38D{i}", f"EH38E{i}", classes[i % len(classes)]) for i, s in enumerate(peaks_start[:300])]
    rows.append(("chr1", int(peaks_start[300] - 200), int(peaks_start[300]), "EH38Dx", "EH38Ex", "dELS"))
    rows.append(("chr1", int(peaks_start[301] - 200), int(peaks_start[301] + 1), "EH38Dy", "EH38Ey", "dELS"))
    rows.append(("chr2", 1, 1000, "EH38Dz", "EH38Ez", "dELS"))
    out["ccres"] = os.path.join(d, "ccres.bed")
    pd.DataFrame(rows).to_csv(out["ccres"], sep="\t", header=False, index=False)
    out["els_peaks"] = {peaks[i] for i in range(300) if "ELS" in classes[i % len(classes)]} | {peaks[301]}
    return out
