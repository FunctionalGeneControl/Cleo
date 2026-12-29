"""Helpers for the module 04 (prior) unit tests. Laptop only; small synthetic inputs + a few real
resource files (JASPAR sqlite-built PWMs, Lambert, hg38 genome via BSgenome) when they are available.

run_r_rule(): runs a REAL module-04 R script exactly as Snakemake would, with the 'snakemake' S4 object made by
Snakemake's own REncoder (as tests/features/conftest.py), so the scripts under test are the files in
workflow/scripts/04_prior, unchanged. r_eval(): R code with features_lib.R + prior_lib.R loaded; cleo_fail() raises
"CLEO-<code>" and cleo_warn() prints "WARN-<code>".
"""
import os
import subprocess
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
SCRIPTS = os.path.join(REPO, "workflow", "scripts")
PRIOR = os.path.join(SCRIPTS, "04_prior")
RSCRIPT = os.environ.get("CLEO_RSCRIPT", "Rscript")


def _namedlist(x):
    from snakemake.io import Namedlist

    if isinstance(x, dict):
        return Namedlist(fromdict=x)
    return Namedlist(x)


def run_r_rule(script, tmp, rule, input_, output, params, scriptdir=PRIOR):
    """Run <scriptdir>/<script> (default workflow/scripts/04_prior) with a Snakemake-made preamble. Returns (exit code,
    log + stdout + stderr)."""
    from snakemake.script import REncoder

    os.makedirs(tmp, exist_ok=True)
    log = os.path.join(tmp, f"{rule}_{len(os.listdir(tmp))}.log")
    enc = REncoder.encode_namedlist
    pre = textwrap.dedent("""
        library(methods)
        Snakemake <- setClass("Snakemake", slots = c(input = "list", output = "list", params = "list", wildcards = "list",
            threads = "numeric", log = "list", resources = "list", config = "list", rule = "character",
            bench_iteration = "numeric", scriptdir = "character", source = "function"))
        snakemake <- Snakemake(input = {}, output = {}, params = {}, wildcards = list(), threads = 1, log = {},
            resources = list(), config = list(), rule = {}, bench_iteration = as.numeric(NA), scriptdir = {},
            source = function(...) source(...))
        """).format(enc(_namedlist(input_)), enc(_namedlist(output)), enc(_namedlist(params)), enc(_namedlist([log])),
                    REncoder.encode_value(rule), REncoder.encode_value(scriptdir))
    src = open(os.path.join(scriptdir, script)).read()
    path = os.path.join(tmp, f"{rule}_run.R")
    open(path, "w").write(pre + "\n" + src)
    p = subprocess.run([RSCRIPT, path], capture_output=True, text=True)
    txt = open(log).read() if os.path.exists(log) else ""
    return p.returncode, txt + p.stdout + p.stderr


def r_eval(code):
    pre = (
        'suppressPackageStartupMessages({library(data.table); library(GenomicRanges)})\n'
        'cleo_fail <- function(code, detail = "") stop(paste0("CLEO-", code, " ", detail), call. = FALSE)\n'
        'cleo_warn <- function(code, detail = "") cat(paste0("WARN-", code, " ", detail, "\\n"))\n'
        f'source("{os.path.join(SCRIPTS, "03_features", "features_lib.R")}"); source("{os.path.join(PRIOR, "prior_lib.R")}")\n'
        f'source("{os.path.join(SCRIPTS, "common", "cleo_tables.R")}")\n'
    )
    p = subprocess.run([RSCRIPT, "-e", pre + code], capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def md5_plain(path):
    import hashlib

    return hashlib.md5(open(path, "rb").read()).hexdigest()


def write_atac_h5mu(path, counts, peaks, metacells):
    """A metacell MuData with an ATAC counts layer (int64, csr), laid out like mc_build_multiome's output (as
    tests/features/conftest.py write_h5mu), plus a 1-gene RNA modality."""
    import anndata as ad
    import mudata as md
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    c = sp.csr_matrix(np.asarray(counts, dtype=np.int64))
    atac = ad.AnnData(X=c.astype(np.float32), obs=pd.DataFrame(index=list(metacells)), var=pd.DataFrame(index=list(peaks)))
    atac.layers["counts"] = c
    rna = ad.AnnData(X=sp.csr_matrix(np.ones((len(metacells), 1), dtype=np.float32)), obs=pd.DataFrame(index=list(metacells)),
                     var=pd.DataFrame(index=["G1"]))
    rna.layers["counts"] = sp.csr_matrix(np.ones((len(metacells), 1)))
    md.MuData({"rna": rna, "atac": atac}).write(path)
