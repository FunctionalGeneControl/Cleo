"""Shared helpers for the module 12 (network summary) tests. Laptop only, SYNTHETIC data only.

run_ns_rule(): runs a REAL workflow/scripts/12_network_summary R script exactly as Snakemake would (preamble made by
Snakemake's own REncoder, as tests/cleo/cleo_helpers.py), scriptdir = workflow/scripts/12_network_summary.
make_world(): a synthetic module 05 layout (features, real prior, all-pairs edge tables, called networks + summaries,
ridge / fusion tables) whose answers are counted by hand in test_values.py.
"""
import gzip
import os
import subprocess
import sys
import textwrap

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
NS_SCRIPTS = os.path.join(REPO, "workflow", "scripts", "12_network_summary")
sys.path.insert(0, os.path.join(REPO, "tests", "cleo"))
from cleo_helpers import RSCRIPT, _namedlist, read_table  # noqa: E402,F401

CALL = "fdr0.15"
FEATS = [("TF1", "TF"), ("TF2", "TF"), ("G1", "HVG"), ("G2", "HVG"), ("G3", "HVG"), ("E1", "Enhancer"), ("E2", "Enhancer"),
         ("E3", "Enhancer")]
TYPE = dict(FEATS)
# the REAL prior: 4 pairs, all strict type; sources as module 05 prepare_real_prior writes them (comma-separated)
PRIOR = [("E1", "TF1", "JASPAR"), ("E1", "G1", "PCHiC"), ("E2", "G2", "JASPAR,PCHiC"), ("E3", "TF2", "ChIP")]
CLEO_EMPTY = "# CLEO: this step ran; 0 rows passed (test: empty network, CLEO-W512)"


def run_ns_rule(script, tmp, rule, input_, output, params, wildcards=None):
    """Run workflow/scripts/12_network_summary/<script> with a Snakemake-made preamble. Returns (exit code, log + out)."""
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
        snakemake <- Snakemake(input = {}, output = {}, params = {}, wildcards = {}, threads = 1, log = {},
            resources = list(), config = list(), rule = {}, bench_iteration = as.numeric(NA), scriptdir = {},
            source = function(...) source(...))
        """).format(enc(_namedlist(input_)), enc(_namedlist(output)), enc(_namedlist(params)),
                    enc(_namedlist(wildcards or {})), enc(_namedlist([log])), REncoder.encode_value(rule),
                    REncoder.encode_value(NS_SCRIPTS))
    path = os.path.join(tmp, f"{rule}_{len(os.listdir(tmp))}_run.R")
    open(path, "w").write(pre + "\n" + open(os.path.join(NS_SCRIPTS, script)).read())
    p = subprocess.run([RSCRIPT, path], capture_output=True, text=True)
    txt = open(log).read() if os.path.exists(log) else ""
    return p.returncode, txt + p.stdout + p.stderr


def pairs():
    names = [f for f, _ in FEATS]
    return [(names[i], names[j]) for i in range(len(names)) for j in range(i + 1, len(names))]


def key(a, b):
    return "|".join(sorted((a, b)))


def edge_type(a, b):
    t = sorted([TYPE[a], TYPE[b]])
    if t.count("Enhancer") == 1:
        return "TF-enhancer" if "TF" in t else "enhancer-gene"
    return "other"


def write_called(path, rows, network, local_p=False, consensus_signs=None):
    """called_edges.tsv.gz as module 05 cleo_call_network writes it; rows = [(n1, n2, pcor, strict_called, lfdr)].
    [] -> the empty-table form (CLEO line + header). local_p: no strict_called column (strict filter). A consensus
    network also gets consensus_sign (default: the pcor's sign; consensus_signs = one +1 / -1 per row to override), as
    call_network.R writes it (the readers take the consensus sign from it)."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    cons = network == "consensus"
    cols = ["network", "node_1", "node_2", "type_1", "type_2", "edge_type", "strict"] + ([] if local_p else ["strict_called"]) + \
           ["prior", "pcor", "p_nonnull", "lfdr", "qval"] + (["consensus_sign", "n_samples_called", "n_samples_called_opposite", "sign_conflict", "k"] if cons else [])
    pk = {key(a, b) for a, b, _ in PRIOR}
    recs = []
    for i, (a, b, pc, sc, lf) in enumerate(rows):
        et = edge_type(a, b)
        r = dict(network=network, node_1=a, node_2=b, type_1=TYPE[a], type_2=TYPE[b], edge_type=et, strict=et != "other",
                 strict_called=sc, prior=key(a, b) in pk, pcor=pc, p_nonnull=1 - lf, lfdr=lf, qval=lf)
        if cons:
            r.update(consensus_sign=(consensus_signs[i] if consensus_signs else (1 if pc > 0 else -1)), n_samples_called=2,
                     n_samples_called_opposite=0, sign_conflict=False, k=2)
        if local_p:
            r.pop("strict_called")
        recs.append(r)
    with gzip.open(path, "wt") as fh:
        if not recs:
            fh.write(CLEO_EMPTY + "\n" + "\t".join(cols) + "\n")
        else:
            pd.DataFrame(recs, columns=cols).to_csv(fh, sep="\t", index=False)


def write_summary(path, group, prior, network, n_called, fdr, fdr_strict, kind="sample", members=None, eta0=0.9, local_p=False):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    d = dict(group=group, prior=prior, call=CALL, mode="local_p" if local_p else "global_fdr", threshold=0.15, network=network,
             kind=kind, n_samples=1, k=("NA" if kind != "consensus" else 2), n_pairs=28, eta0=eta0, n_called=n_called, n_strict=0,
             realised_fdr=fdr, realised_fdr_strict=fdr_strict, member_realised_fdr=members or "NA",
             member_realised_fdr_strict=members or "NA", n_floored=0, builtin_prior_pcor=0.01 if prior == "real" else 0)
    pd.DataFrame([d]).to_csv(path, sep="\t", index=False)


STUB_LINE = ('# CLEO WARNING W561: NETWORK NOT BUILT - prior floor (E510): {s}, prior arm {a} (group {g}): P > 0.5: built-in '
             'prior pcor 0.0500 >= weakest kept |pcor| 0.0400 (12 edges at this cut). This is NOT "0 edges called".')


def write_stub(path, cols, line, rows=()):
    """A CLEO-W561 NOT-BUILT stub table as build_sample_network.R / call_network.R write it (cleo_write_stub)."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "wt") as fh:
        fh.write(line + "\n" + "\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
