"""Shared helpers for the module 05 unit tests. Laptop only, synthetic data only.

run_r_rule(): runs a REAL workflow/scripts/05_cleo R script exactly as Snakemake would, with the same 'snakemake' S4
object (preamble made by Snakemake's own REncoder, as tests/features/conftest.py), threads included. Needs Rscript with
rags2ridges, fdrtool, data.table, arrow, yaml, igraph (envs/cleo.yaml) and GenomicRanges, rhdf5, Matrix (envs/prior.yaml).
"""
import gzip
import hashlib
import os
import subprocess
import textwrap

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
SCRIPTS = os.path.join(REPO, "workflow", "scripts", "05_cleo")
RSCRIPT = os.environ.get("CLEO_RSCRIPT", "Rscript")
COMMON = os.path.join(REPO, "workflow", "scripts", "common")


def read_table(path, **kw):
    """The pipeline's reader of tables that may be written EMPTY (workflow/scripts/common/cleo_tables.py)."""
    import importlib.util

    spec = importlib.util.spec_from_file_location("cleo_tables", os.path.join(COMMON, "cleo_tables.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.read_table(path, **kw)


def _namedlist(x):
    from snakemake.io import Namedlist

    return Namedlist(fromdict=x) if isinstance(x, dict) else Namedlist(x)


def run_r_rule(script, tmp, rule, input_, output, params, wildcards=None, threads=1, src=None):
    """Run workflow/scripts/05_cleo/<script> (or the code in `src`, e.g. an old version from git) with a Snakemake-made
    preamble; scriptdir is always workflow/scripts/05_cleo. Returns (exit code, log + stdout + stderr)."""
    from snakemake.script import REncoder

    os.makedirs(tmp, exist_ok=True)
    log = os.path.join(tmp, f"{rule}_{len(os.listdir(tmp))}.log")
    for f in (output.values() if isinstance(output, dict) else output):
        os.makedirs(os.path.dirname(f), exist_ok=True)
    enc = REncoder.encode_namedlist
    pre = textwrap.dedent("""
        library(methods)
        Snakemake <- setClass("Snakemake", slots = c(input = "list", output = "list", params = "list", wildcards = "list",
            threads = "numeric", log = "list", resources = "list", config = "list", rule = "character",
            bench_iteration = "numeric", scriptdir = "character", source = "function"))
        snakemake <- Snakemake(input = {}, output = {}, params = {}, wildcards = {}, threads = {}, log = {},
            resources = list(), config = list(), rule = {}, bench_iteration = as.numeric(NA), scriptdir = {},
            source = function(...) source(...))
        """).format(enc(_namedlist(input_)), enc(_namedlist(output)), enc(_namedlist(params)),
                    enc(_namedlist(wildcards or {})), int(threads), enc(_namedlist([log])),
                    REncoder.encode_value(rule), REncoder.encode_value(SCRIPTS))
    path = os.path.join(tmp, f"{rule}_{len(os.listdir(tmp))}_run.R")
    open(path, "w").write(pre + "\n" + (src if src is not None else open(os.path.join(SCRIPTS, script)).read()))
    p = subprocess.run([RSCRIPT, path], capture_output=True, text=True)
    txt = open(log).read() if os.path.exists(log) else ""
    return p.returncode, txt + p.stdout + p.stderr


def write_tss(path, rows):
    """Frozen TSS table (chr, tss 1-based, strand, entrez_id, gene) as builders/build_tss_annotation.R writes it; returns
    the md5 of the decompressed content (what cleo_select_features checks)."""
    txt = "chr\ttss\tstrand\tentrez_id\tgene\n" + "".join(f"{c}\t{t}\t{s}\t{e}\t{g}\n" for c, t, s, e, g in rows)
    with gzip.open(path, "wt") as fh:
        fh.write(txt)
    return hashlib.md5(txt.encode()).hexdigest()


def selection_inputs(d, samples=("S1", "S2"), n_genes=30, tfs=("TF1", "TF2", "TF3"), extra_genes=(), gene_pct=None,
                     peaks_per_gene=2, peak_score=0.9, extra_peaks=(), tss_extra=()):
    """Synthetic module 03 / 04 outputs on chr1: genes G01.. (scores falling with the rank) + TFs; every gene has a TSS
    every 1 Mb and `peaks_per_gene` distal ELS peaks 10 kb / 20 kb downstream of its TSS. Returns the input dict + md5."""
    os.makedirs(d, exist_ok=True)
    names = list(tfs) + [f"G{i:02d}" for i in range(1, n_genes + 1)] + list(extra_genes)
    g = pd.DataFrame({"feature": names, "rank": range(1, len(names) + 1)})
    g["combined"] = np.linspace(0.99, 0.5, len(names))
    g["mean_pct"] = g["combined"]
    for s in samples:
        g[f"pct_{s}"] = g["combined"]
    if gene_pct:
        for (gene, s), v in gene_pct.items():
            g.loc[g.feature == gene, f"pct_{s}"] = v
    g["forced"] = False
    tss_rows, prow = [], []
    for i, n in enumerate(names):
        t = 1_000_000 * (i + 1)
        tss_rows.append(("chr1", t, "+", str(1000 + i), n))
        for k in range(peaks_per_gene):
            s0 = t + 10_000 * (k + 1)
            prow.append((f"chr1_{s0 + 1}_{s0 + 500}", "chr1", s0, s0 + 500, peak_score - 0.01 * k))
    for pk in extra_peaks:
        prow.append(pk)
    tss_rows += list(tss_extra)
    p = pd.DataFrame(prow, columns=["feature", "chr", "start0", "end", "combined"])
    p.insert(1, "rank", range(1, len(p) + 1))
    p["mean_pct"] = p["combined"]
    for s in samples:
        p[f"pct_{s}"] = p["combined"]
    f = {k: os.path.join(d, v) for k, v in dict(genes="variable_genes.tsv", peaks="variable_peaks.tsv", tfs="tfs.tsv",
                                                 prior="prior_network.data.tsv.gz", tss="tss.tsv.gz").items()}
    g.to_csv(f["genes"], sep="\t", index=False)
    p.to_csv(f["peaks"], sep="\t", index=False)
    pd.DataFrame({"feature": list(tfs)}).to_csv(f["tfs"], sep="\t", index=False)
    pd.DataFrame({"node_1": [p.feature[0]], "node_2": [names[0]], "method": ["PCHi-C_high_confidence"]}).to_csv(
        f["prior"], sep="\t", index=False, compression="gzip")
    md5 = write_tss(f["tss"], tss_rows)
    return f, md5, g, p


def sel_params(samples=("S1", "S2"), md5="", **kw):
    p = dict(window_bp=250000, n_targets=100, min_enhancer_score=0, max_features=250, force_include=[], min_tss_dist_bp=2000,
             tf_target_mode="all_first", exclude_targets=[], samples=list(samples), tss_md5_unzipped=md5, seed=42)
    p.update(kw)
    return p


def read_parquet(path):
    """Read a parquet file through R arrow (the test venv has no pyarrow): exact doubles via a binary dump."""
    b, n = path + ".bin", path + ".names"
    code = (f'x <- as.data.frame(arrow::read_parquet("{path}")); num <- vapply(x, is.numeric, TRUE); '
            f'writeLines(c(paste(names(x)[!num], collapse = "\\t"), paste(names(x)[num], collapse = "\\t"), '
            f'unlist(lapply(x[!num], as.character))), "{n}"); writeBin(as.vector(as.matrix(x[num])), "{b}")')
    p = subprocess.run([RSCRIPT, "-e", code], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    lines = open(n).read().split("\n")
    txt_cols = lines[0].split("\t") if lines[0] else []
    num_cols = lines[1].split("\t") if lines[1] else []
    vals = np.fromfile(b, dtype="<f8")
    nrow = len(vals) // max(1, len(num_cols))
    df = pd.DataFrame(vals.reshape(len(num_cols), nrow).T, columns=num_cols)
    for i, c in enumerate(txt_cols):
        df.insert(i, c, lines[2 + i * nrow: 2 + (i + 1) * nrow])
    return df


def write_parquet(df, path):
    """Write a metacell x feature table as parquet through R arrow (first column 'metacell'), exact doubles."""
    b, n = path + ".bin", path + ".names"
    open(n, "w").write("\n".join([str(df.shape[0])] + list(df.columns[1:]) + list(df.iloc[:, 0].astype(str))))
    np.asarray(df.iloc[:, 1:].values, dtype="<f8").T.tofile(b)
    code = (f'l <- readLines("{n}"); nr <- as.integer(l[1]); nc <- length(l) - 1 - nr; v <- readBin("{b}", "double", nr * nc); '
            f'm <- matrix(v, nr, nc); colnames(m) <- l[2:(nc + 1)]; '
            f'arrow::write_parquet(data.frame(metacell = l[(nc + 2):length(l)], m, check.names = FALSE), "{path}")')
    p = subprocess.run([RSCRIPT, "-e", code], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr


# ── called networks: the downstream scripts read cleo_call_network outputs ─────────────────────────
def networks_of(smps):
    """= 05_cleo.smk called_networks(): 1-sample group -> ridge_<s>; else fused_<s>, average, consensus, single_<s>."""
    if len(smps) == 1:
        return [f"ridge_{smps[0]}"]
    return [f"fused_{s}" for s in smps] + ["average", "consensus"] + [f"single_{s}" for s in smps]


def spec_of(net, smps):
    """= 05_cleo.smk call_spec(): (source dir: group | sample, spec)."""
    if net in ("average", "consensus"):
        return "group", dict(kind=net, pcor_col="pcor_average", p_col=f"p_nonnull_{net}", p_raw_col=f"p_nonnull_{net}_raw",
                             members=list(smps), floor=True, summary_network=net)
    fam, s = net.split("_", 1)
    if fam in ("fused", "ridge"):
        return "group", dict(kind="sample", pcor_col=f"pcor_{s}", p_col=f"p_nonnull_{s}", p_raw_col=f"p_nonnull_{s}", members=[],
                             floor=False, summary_network=s)
    return s, dict(kind="sample", pcor_col="pcor", p_col="p_nonnull", p_raw_col="p_nonnull", members=[], floor=False, summary_network=s)


def called_in(R, entries, calls, whats=("called_edges.tsv.gz",)):
    """(files, keys) for the downstream rules (= 05_cleo.smk called_entries()); entries = [(group, prior, network)]."""
    out = [(f"{g}|{p}|{n}|{c}|{w}", os.path.join(R, "group", g, p, "called", c, n, w))
           for g, p, n in dict.fromkeys(entries) for c, _, _ in calls for w in whats]
    return [f for _, f in out], [k for k, _ in out]


def cnet(fit, s, smps):
    return f"ridge_{smps[0]}" if len(smps) == 1 else (fit if fit in ("average", "consensus") else f"{fit}_{s}")


def call_group(T, G, g, pr, smps, sf, pe, st, calls, k="all", wc_extra=None):
    """call_network.R on every network of one group and prior arm, every call -> G/called/<call>/<network>/."""
    for cid, mode, thr in calls:
        for net in networks_of(smps):
            src, sp = spec_of(net, smps)
            D = os.path.join(G, "network") if src == "group" else os.path.join(G, "sample_network", src)
            O = os.path.join(G, "called", cid, net)
            rc, log = run_r_rule("call_network.R", T, "cleo_call_network",
                                 dict(edges=f"{D}/edges.tsv.gz", summary=f"{D}/network_summary.tsv", features=sf, prior=pe, strength=st),
                                 dict(edges=f"{O}/called_edges.tsv.gz", pagerank=f"{O}/pagerank.tsv", summary=f"{O}/summary.tsv"),
                                 dict(spec=sp, mode=mode, threshold=thr, consensus_min_samples=k, lfdr_cut=0.5, safety_margin=0.9,
                                      damping=0.85), dict(**(wc_extra or {}), group=g, prior=pr, call=cid, network=net))
            assert rc == 0, log


def groups_called_in(R, groups, arms, calls, single=True):
    """(files, keys) of compare_groups (= 05_cleo.smk groups_called()): per group the called average,
    consensus, its members fused_<s>, single_<s> (if single) + the average / consensus summary.tsv. groups: {g: [samples]}."""
    f, k = [], []
    for g, smps in groups.items():
        nets = [cnet(n, smps[0], smps) for n in ("average", "consensus")] + [cnet("fused", s, smps) for s in smps]
        if single:
            nets += [cnet("single", s, smps) for s in smps]
        a, b = called_in(R, [(g, p, n) for p in arms for n in nets], calls)
        c, d = called_in(R, [(g, p, cnet(n, smps[0], smps)) for p in arms for n in ("average", "consensus")], calls, ("summary.tsv",))
        f += a + c
        k += b + d
    return f, k


def design_for(groups, labels, columns=("Condition", "Timepoint"), pairs="rule", k_vs_rest=True, level="replicate"):
    """The compare_groups params$design (workflow/scripts/common/grouping.py comparison_design + design_param) for hand-made
    groups: groups = {g: [samples]}, labels = {g: (Condition, Timepoint)} (every sample of g gets them)."""
    import sys

    sys.path.insert(0, COMMON)
    import grouping

    rows = [dict(Sample_ID=s, Condition=labels[g][0], Timepoint=str(labels[g][1])) for g, smps in groups.items() for s in smps]
    meta = pd.DataFrame(rows).set_index("Sample_ID", drop=False)
    levels = {level: list(columns)}
    d, notes = grouping.comparison_design(meta, levels, {level: list(groups)}, groups, pairs, k_vs_rest)
    return grouping.design_param(d[level]), d[level]


def compare_outputs(d, tag=""):
    """every output of cleo_compare_groups (05_cleo.smk COMPARE_OUTPUTS) under directory d (file names + tag)."""
    names = dict(summary="comparisons_summary.tsv", edges="between_group_edges.tsv.gz", groups="comparison_groups.tsv",
                 pairs="comparison_pairs.tsv", kvr_edges="k_vs_rest_edges.tsv.gz", kvr_summary="k_vs_rest_summary.tsv",
                 donor_matrix="donor_matrix.tsv", donor_recurrence="donor_recurrence.tsv.gz", readme="README_comparisons.txt")
    out = {}
    for k, n in names.items():
        stem, ext = (n[:-7], n[-7:]) if n.endswith(".tsv.gz") else os.path.splitext(n)
        out[k] = os.path.join(d, f"{stem}{tag}{ext}")
    return out


def plant_fused_at_target(fit_rds, donors, matrices, prior_edges, strength):
    """Fix round 3: PLANT the prior-floor failure (the CLEO-E510 condition) in fused per-sample networks.
    Each donor's precision matrix in the saved fusion fit is replaced by its ridge fit at lambda 1e6 with the group's
    target (module 05's own fit_ridge / target_for, as the single-sample tests plant lambda_min = 1e6): the network is then
    the prior target, so the prior alone passes its edges. Only the fit file changes (the other donors are untouched)."""
    code = textwrap.dedent(f"""
        suppressPackageStartupMessages(library(methods))
        setClass("FakeSM", representation(scriptdir = "character"))
        snakemake <- new("FakeSM", scriptdir = {SCRIPTS!r})
        source(file.path(snakemake@scriptdir, "cleo_common.R"))
        fit <- readRDS({fit_rds!r}); feats <- fit$features
        st <- read_strength({strength!r}); A <- read_prior_adjacency({prior_edges!r}, feats)
        donors <- c({", ".join(repr(d) for d in donors)}); mats <- c({", ".join(repr(m) for m in matrices)})
        for (i in seq_along(donors)) {{
          if (!donors[i] %in% names(fit$Plist)) stop("no donor ", donors[i], " in the fit")
          Y <- read_feature_matrix(mats[i], features = feats, label = donors[i]); S <- covML(Y)
          P <- fit_ridge(S, 1e6, target_for(st, A, S = S)); if (is.null(P)) stop("planting fit failed")
          dimnames(P) <- dimnames(fit$Plist[[donors[i]]]); fit$Plist[[donors[i]]] <- P
        }}
        saveRDS(fit, {fit_rds!r})
        cat("PLANTED", length(donors), "\\n")
    """)
    p = subprocess.run([RSCRIPT, "--vanilla", "-e", code], capture_output=True, text=True)
    assert p.returncode == 0 and "PLANTED" in p.stdout, p.stdout + p.stderr
