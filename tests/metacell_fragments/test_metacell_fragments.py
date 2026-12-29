"""Tests for the metacell fragment files + bigWig tracks (rules mc_make_metacell_fragments / mc_make_metacell_bigwigs).
Laptop only, synthetic data only.

Run (from the repo root):  <python with pytest, numpy, pandas, pyyaml, scipy, pyBigWig> -m pytest tests/metacell_fragments -q
gawk, bgzip and tabix must be on PATH (the fragments env has them), or set CLEO_FRAGMENTS_BIN to their folder
(e.g. the bin/ of an env built from workflow/envs/fragments.yaml).
The scripts run in a subprocess with a Snakemake-like 'snakemake' object (the scripts under test are the files in
workflow/scripts/02_metacells, unchanged). The cell set is built with the REAL aggregate_atac.py functions, so the test
also shows that the fragments hold exactly the cells mc_aggregate_atac summed. bigWig values are checked against a
brute-force per-base count written independently here, and against numbers worked out by hand.
"""
import gzip
import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
SCRIPTS = os.path.join(REPO, "workflow", "scripts")
sys.path.insert(0, os.path.join(SCRIPTS, "02_metacells"))
sys.path.insert(0, os.path.join(SCRIPTS, "common"))
CHROM_SIZES = os.path.join(REPO, "workflow", "resources", "hg38_primary.chrom.sizes")
ENV = dict(os.environ)
if os.environ.get("CLEO_FRAGMENTS_BIN"):
    ENV["PATH"] = os.environ["CLEO_FRAGMENTS_BIN"] + os.pathsep + ENV["PATH"]

import aggregate_atac as agg  # noqa: E402
import make_metacell_bigwigs as mbw  # noqa: E402

pyBigWig = pytest.importorskip("pyBigWig")

RUNNER = r'''
import json, runpy, sys
spec = json.load(open(sys.argv[1]))
class NL(dict):
    def __getattr__(self, k):
        try:
            return self[k]
        except KeyError:
            raise AttributeError(k)
class SM:
    pass
sm = SM()
for k in ("input", "output", "params", "wildcards"):
    setattr(sm, k, NL(spec[k]))
sm.log, sm.threads, sm.rule = [spec["log"]], spec.get("threads", 1), spec["rule"]
mod = sys.argv[2]
if len(sys.argv) > 3:                       # optional: override a module constant, e.g. MAX_OPEN=2
    k, v = sys.argv[3].split("=")
    import importlib.util
    spec_m = importlib.util.spec_from_file_location("m", mod); m = importlib.util.module_from_spec(spec_m)
    spec_m.loader.exec_module(m); setattr(m, k, int(v)); m.main(sm)
else:
    runpy.run_path(mod, init_globals={"snakemake": sm}, run_name="cleo_test")
'''


def run_script(name, tmp, rule, input_, output, params, sample="S1", threads=1, override=None):
    """Run workflow/scripts/02_metacells/<name> as Snakemake would. Returns (exit code, log text)."""
    os.makedirs(tmp, exist_ok=True)
    log = os.path.join(tmp, f"{rule}.log")
    spec = {"input": input_, "output": output, "params": {"seed": 42, **params}, "wildcards": {"sample": sample},
            "log": log, "threads": threads, "rule": rule}
    sp_path, rn_path = os.path.join(tmp, f"{rule}.json"), os.path.join(tmp, "runner.py")
    json.dump(spec, open(sp_path, "w"))
    open(rn_path, "w").write(RUNNER)
    script = os.path.join(SCRIPTS, "02_metacells", name)
    if name == "make_metacell_fragments.py":   # the script must run as __main__-like with 'snakemake' in globals
        args = [sys.executable, rn_path, sp_path, script]
    else:
        args = [sys.executable, rn_path, sp_path, script] + ([override] if override else [])
    p = subprocess.run(args, capture_output=True, text=True, env=ENV)
    txt = open(log).read() if os.path.exists(log) else ""
    return p.returncode, txt + p.stdout + p.stderr


# ── synthetic sample ─────────────────────────────────────────────────────────────────────────────────────────────
# 12 RNA metacell members in 4 metacells; 'usable' = in mc_count_peaks' barcode list.
#   SEACell-0: A1 A2 (usable) A3 (no ATAC)            -> kept
#   SEACell-1: B1 B2 (usable)                          -> kept
#   SEACell-2: C1 C2 (no ATAC)                         -> dropped by mc_aggregate_atac (0 ATAC cells, W320)
#   SEACell-3: D1 (usable) D2 D3 (no ATAC)             -> kept
# Fragments file also has X1 (not a metacell member, e.g. an ambient barcode) and C1 (member without usable ATAC).
MEMBERS = {"SEACell-0": ["A1-1", "A2-1", "A3-1"], "SEACell-1": ["B1-1", "B2-1"], "SEACell-2": ["C1-1", "C2-1"],
           "SEACell-3": ["D1-1", "D2-1", "D3-1"]}
USABLE = ["A1-1", "A2-1", "B1-1", "B2-1", "D1-1"]
IN_FRAGS = ["A1-1", "A2-1", "A3-1", "B1-1", "B2-1", "C1-1", "D1-1", "D3-1", "X1-1"]  # D3: fragments but not usable


def write_inputs(d, chroms=("chr1", "chr2", "chrM", "KI270728.1"), ncol=5, seed=42, n_per=60, shuffle=False,
                 min_atac_cells=None, sample="S1"):
    """Writes cell_to_metacell.tsv, atac_cell_barcodes.txt, metacell_atac_coverage.tsv (made by the REAL
    aggregate_atac.aggregate + apply_minimums on a peak-count matrix of the usable cells) and a sorted, bgzipped,
    tabix-indexed fragments file. Returns the dict of input paths and the fragments DataFrame."""
    os.makedirs(d, exist_ok=True)
    rng = np.random.default_rng(seed)
    cm = pd.DataFrame([(b, sample, m, "0") for m, bs in MEMBERS.items() for b in bs],
                      columns=["barcode", "Sample_ID", "SEACell", "seacells_leiden"])
    cm.to_csv(os.path.join(d, f"{sample}.cell_to_metacell.tsv"), sep="\t", index=False)
    open(os.path.join(d, f"{sample}.atac_cell_barcodes.txt"), "w").write("\n".join(USABLE) + "\n")
    counts = sp.csr_matrix(rng.integers(1, 4, size=(len(USABLE), 7)).astype(float))
    sums, cov = agg.aggregate(counts, USABLE, cm)
    cov = agg.apply_minimums(cov, min_atac_cells, None)
    cov.reset_index().to_csv(os.path.join(d, f"{sample}.metacell_atac_coverage.tsv"), sep="\t", index=False)
    rows = []
    for c in chroms:
        for b in IN_FRAGS:
            for _ in range(n_per if c in ("chr1", "1") else 8):
                s = int(rng.integers(10_000, 10_600))
                rows.append((c, s, s + int(rng.integers(30, 400)), b, int(rng.integers(1, 5)), "+"))
    fr = pd.DataFrame(rows, columns=["chrom", "start", "end", "barcode", "count", "strand"]).iloc[:, :ncol]
    order = {c: i for i, c in enumerate(chroms)}
    fr = fr.sort_values(["chrom", "start", "end"], key=lambda s: s.map(order) if s.name == "chrom" else s,
                        kind="stable").reset_index(drop=True)
    if shuffle:
        fr = fr.sample(frac=1, random_state=1).reset_index(drop=True)
    txt = os.path.join(d, f"{sample}_atac_fragments.tsv")
    with open(txt, "w") as fh:
        fh.write(f"# id={sample}\n# pipeline_name=cellranger-arc\n# reference_path=/refs/GRCh38\n")
        fr.to_csv(fh, sep="\t", index=False, header=False)
    subprocess.run(["bgzip", "-f", txt], check=True, env=ENV)
    if not shuffle:
        subprocess.run(["tabix", "-p", "bed", txt + ".gz"], check=True, env=ENV)
    paths = {"fragments": txt + ".gz", "cell_map": os.path.join(d, f"{sample}.cell_to_metacell.tsv"),
             "atac_barcodes": os.path.join(d, f"{sample}.atac_cell_barcodes.txt"),
             "coverage": os.path.join(d, f"{sample}.metacell_atac_coverage.tsv")}
    return paths, fr, cov


def frag_outputs(d):
    return {"fragments": os.path.join(d, "out", "S1.metacell_fragments.tsv.gz"),
            "tbi": os.path.join(d, "out", "S1.metacell_fragments.tsv.gz.tbi"),
            "cells": os.path.join(d, "out", "S1.metacell_fragments_cells.tsv"),
            "metacells": os.path.join(d, "out", "S1.metacell_fragments_metacells.tsv")}


def make_frags(d, chrom_names="input", **kw):
    inp, fr, cov = write_inputs(os.path.join(d, "in"), **kw)
    out = frag_outputs(d)
    os.makedirs(os.path.dirname(out["fragments"]), exist_ok=True)
    rc, log = run_script("make_metacell_fragments.py", d, "mc_make_metacell_fragments", inp, out,
                         {"chrom_names": chrom_names}, threads=2)
    return rc, log, inp, out, fr, cov


def read_out(path):
    with gzip.open(path, "rt") as fh:
        lines = fh.read().splitlines()
    head = [x for x in lines if x.startswith("#")]
    body = [x.split("\t") for x in lines if not x.startswith("#")]
    return head, body


def make_bw(d, out, coverage="insertions", normalisation="cpm", override=None, bin_bp=1):
    tag = f"{coverage}_{normalisation}_{bin_bp}"
    bw_out = {"bigwig_dir": os.path.join(d, "out", f"bigwig_{tag}"),
              "table": os.path.join(d, "out", f"S1.metacell_bigwigs_{tag}.tsv")}
    inp = {"fragments": out["fragments"], "tbi": out["tbi"], "metacells": out["metacells"], "chrom_sizes": CHROM_SIZES}
    rc, log = run_script("make_metacell_bigwigs.py", d, f"mc_make_metacell_bigwigs_{tag}", inp, bw_out,
                         {"coverage": coverage, "normalisation": normalisation, "bin_bp": bin_bp}, override=override)
    return rc, log, bw_out


def brute_force(body, coverage, chrom_set):
    """Independent per-base count: {metacell: {(chrom, pos): value}} from the written fragment lines."""
    res = {}
    for r in body:
        c, s, e, m = r[0], int(r[1]), int(r[2]), r[3]
        if c not in chrom_set:
            continue
        dd = res.setdefault(m, {})
        bases = (s, e - 1) if coverage == "insertions" else range(s, e)
        for b in bases:
            dd[(c, b)] = dd.get((c, b), 0) + 1
    return res


def bw_bases(path):
    """{(chrom, pos): value} for every base a bigWig has data on."""
    bw = pyBigWig.open(path)
    out = {}
    for c in bw.chroms():
        for s, e, v in (bw.intervals(c) or []):
            for b in range(s, e):
                out[(c, b)] = v
    bw.close()
    return out


# ── metacell fragments ───────────────────────────────────────────────────────────────────────────────────────────
@pytest.fixture(scope="module")
def ucsc(tmp_path_factory):
    d = str(tmp_path_factory.mktemp("ucsc"))
    rc, log, inp, out, fr, cov = make_frags(d)
    assert rc == 0, log
    return d, log, inp, out, fr, cov


def test_cell_set_is_mc_aggregate_atacs(ucsc):
    d, log, inp, out, fr, cov = ucsc
    assert cov.loc["SEACell-2", "kept"] == False  # noqa: E712  (0 ATAC cells: dropped by the real apply_minimums)
    head, body = read_out(out["fragments"])
    got = {r[3] for r in body}
    assert got == {"S1#SEACell-0", "S1#SEACell-1", "S1#SEACell-3"}
    # every written line comes from a usable cell of a kept metacell, and every such input line is written
    keep = {b: f"S1#{m}" for m, bs in MEMBERS.items() for b in bs if b in USABLE and cov.loc[m, "kept"]}
    expected = fr[fr["barcode"].isin(keep)]
    assert len(body) == len(expected)
    assert set(expected["barcode"]) == {"A1-1", "A2-1", "B1-1", "B2-1", "D1-1"}   # not A3/C1/D3 (no ATAC), not X1
    assert "... in a kept metacell (= cells in the fragments file): 5" in log


def test_metacell_dropped_by_a_minimum_leaves_with_its_usable_cells(tmp_path):
    """metacells.atac.min_atac_cells 2: SEACell-3 (1 usable cell, D1) is dropped by the real apply_minimums, so D1 is
    NOT written although its ATAC is usable; the table says usable_atac True, metacell_kept False."""
    rc, log, inp, out, fr, cov = make_frags(str(tmp_path), min_atac_cells=2)
    assert rc == 0, log
    assert not cov.loc["SEACell-3", "kept"] and cov.loc["SEACell-3", "drop_reason"] == "n_atac_cells < 2"
    head, body = read_out(out["fragments"])
    assert {r[3] for r in body} == {"S1#SEACell-0", "S1#SEACell-1"}
    t = pd.read_csv(out["cells"], sep="\t", dtype={"barcode": str}).set_index("barcode")
    assert t.loc["D1-1", "usable_atac"] and not t.loc["D1-1", "metacell_kept"] and not t.loc["D1-1", "in_fragments_file"]


def test_barcode_rewrite_and_other_columns_unchanged(ucsc):
    d, log, inp, out, fr, cov = ucsc
    head, body = read_out(out["fragments"])
    keep = {b: f"S1#{m}" for m, bs in MEMBERS.items() for b in bs if b in USABLE}
    exp = fr[fr["barcode"].isin(keep)].copy()
    exp["barcode"] = exp["barcode"].map(keep)
    assert [r for r in body] == exp.astype(str).values.tolist()    # same order, same columns, barcode replaced
    assert head[0].startswith("# cleo_metacell_fragments: sample S1") and "# pipeline_name=cellranger-arc" in head


def test_sorted_and_tabix_readable(ucsc):
    d, log, inp, out, fr, cov = ucsc
    lst = subprocess.run(["tabix", "-l", out["fragments"]], capture_output=True, text=True, env=ENV, check=True)
    assert lst.stdout.split() == ["chr1", "chr2", "chrM", "KI270728.1"]   # input order kept
    q = subprocess.run(["tabix", out["fragments"], "chr2:10100-10300"], capture_output=True, text=True, env=ENV, check=True)
    head, body = read_out(out["fragments"])
    exp = [r for r in body if r[0] == "chr2" and int(r[1]) < 10300 and int(r[2]) > 10099]
    assert [x.split("\t") for x in q.stdout.splitlines()] == exp and len(exp) > 0


def test_mapping_table(ucsc):
    d, log, inp, out, fr, cov = ucsc
    t = pd.read_csv(out["cells"], sep="\t", dtype={"barcode": str}).set_index("barcode")
    assert list(t.columns) == ["Sample_ID", "SEACell", "metacell_id", "usable_atac", "metacell_kept", "in_fragments_file"]
    assert len(t) == 10 and t.loc["A3-1", "metacell_id"] == "S1#SEACell-0"
    assert t["usable_atac"].sum() == 5 and not t.loc["D2-1", "usable_atac"]
    assert not t.loc["C1-1", "metacell_kept"] and t.loc["A3-1", "metacell_kept"]
    assert sorted(t.index[t["in_fragments_file"]]) == sorted(USABLE)
    m = pd.read_csv(out["metacells"], sep="\t").set_index("metacell_id")
    assert m["n_cells"].to_dict() == {"S1#SEACell-0": 2, "S1#SEACell-1": 2, "S1#SEACell-3": 1}
    head, body = read_out(out["fragments"])
    for mid in m.index:
        rows = [r for r in body if r[3] == mid]
        assert m.loc[mid, "n_fragments"] == len(rows)
        assert m.loc[mid, "n_fragments_bigwig_chroms"] == sum(r[0] in ("chr1", "chr2") for r in rows)


def test_six_column_ensembl_file_kept_as_is(tmp_path):
    """T2D style: chromosomes 1, 2, MT, a contig; 6 columns. chrom_names input keeps every column as read."""
    rc, log, inp, out, fr, cov = make_frags(str(tmp_path), chroms=("1", "2", "MT", "KI270728.1"), ncol=6)
    assert rc == 0, log
    head, body = read_out(out["fragments"])
    assert {len(r) for r in body} == {6} and {r[0] for r in body} == {"1", "2", "MT", "KI270728.1"}
    m = pd.read_csv(out["metacells"], sep="\t")
    assert (m["n_fragments_bigwig_chroms"] == [sum(r[0] in ("1", "2") and r[3] == x for r in body)
                                               for x in m["metacell_id"]]).all()


def test_ucsc_renaming(tmp_path):
    rc, log, inp, out, fr, cov = make_frags(str(tmp_path), chrom_names="ucsc", chroms=("1", "2", "MT", "KI270728.1"))
    assert rc == 0, log
    head, body = read_out(out["fragments"])
    assert [c for c in dict.fromkeys(r[0] for r in body)] == ["chr1", "chr2", "chrM", "KI270728.1"]
    lst = subprocess.run(["tabix", "-l", out["fragments"]], capture_output=True, text=True, env=ENV, check=True)
    assert lst.stdout.split() == ["chr1", "chr2", "chrM", "KI270728.1"]
    assert "renamed to UCSC" in head[1]


def test_unsorted_input_stops_with_E330(tmp_path):
    rc, log, *_ = make_frags(str(tmp_path), shuffle=True)
    assert rc != 0 and "CLEO-E330" in log and "not sorted" in log


def test_coverage_table_that_disagrees_stops_with_E303(tmp_path):
    d = str(tmp_path)
    inp, fr, cov = write_inputs(os.path.join(d, "in"))
    c = pd.read_csv(inp["coverage"], sep="\t")
    c.loc[c["SEACell"] == "SEACell-1", "n_atac_cells"] = 1          # not the cells mc_aggregate_atac summed
    c.to_csv(inp["coverage"], sep="\t", index=False)
    out = frag_outputs(d)
    os.makedirs(os.path.dirname(out["fragments"]), exist_ok=True)
    rc, log = run_script("make_metacell_fragments.py", d, "mc_make_metacell_fragments", inp, out, {"chrom_names": "input"})
    assert rc != 0 and "CLEO-E303" in log and "SEACell-1" in log


def test_kept_metacell_without_fragments_stops_with_E330(tmp_path):
    d = str(tmp_path)
    inp, fr, cov = write_inputs(os.path.join(d, "in"))
    cm = pd.read_csv(inp["cell_map"], sep="\t", dtype=str)               # rename B1/B2 on the RNA side only
    cm["barcode"] = cm["barcode"].replace({"B1-1": "Z1-1", "B2-1": "Z2-1"})
    cm.to_csv(inp["cell_map"], sep="\t", index=False)
    open(inp["atac_barcodes"], "w").write("\n".join(["A1-1", "A2-1", "Z1-1", "Z2-1", "D1-1"]) + "\n")
    out = frag_outputs(d)
    os.makedirs(os.path.dirname(out["fragments"]), exist_ok=True)
    rc, log = run_script("make_metacell_fragments.py", d, "mc_make_metacell_fragments", inp, out, {"chrom_names": "input"})
    assert rc != 0 and "CLEO-E330" in log and "S1#SEACell-1" in log


# ── bigWig ───────────────────────────────────────────────────────────────────────────────────────────────────────
def test_coverage_runs_by_hand():
    """Two fragments of metacell 0 on a 100 bp chromosome: [10, 20) and [15, 30); one of metacell 1: [10, 11)."""
    s, e, c = np.array([10, 15, 10]), np.array([20, 30, 11]), np.array([0, 0, 1])
    # insertions (BED start and end - 1): metacell 0 at 10, 19, 15, 29; metacell 1 at 10 and 10 (a 1 bp fragment)
    cc, rs, re_, v = mbw.coverage_runs(s, e, c, 100, "insertions")
    assert list(zip(cc, rs, re_, v)) == [(0, 10, 11, 1), (0, 15, 16, 1), (0, 19, 20, 1), (0, 29, 30, 1), (1, 10, 11, 2)]
    # fragments: metacell 0 covers 10-14 once, 15-19 twice, 20-29 once; metacell 1 covers base 10 once
    cc, rs, re_, v = mbw.coverage_runs(s, e, c, 100, "fragments")
    assert list(zip(cc, rs, re_, v)) == [(0, 10, 15, 1), (0, 15, 20, 2), (0, 20, 30, 1), (1, 10, 11, 1)]
    # adjacent bases with the same value become one run: [0, 5) and [5, 9) -> one run 0-9 of 1
    cc, rs, re_, v = mbw.coverage_runs(np.array([0, 5]), np.array([5, 9]), np.array([0, 0]), 100, "fragments")
    assert list(zip(cc, rs, re_, v)) == [(0, 0, 9, 1)]


def test_coverage_bins_by_hand():
    """Bins of 10 bp; metacell 0: fragments [100, 110) and [105, 120); metacell 1: [3, 4) on a 25 bp chromosome."""
    s, e, c = np.array([100, 105, 3]), np.array([110, 120, 4]), np.array([0, 0, 1])
    # insertions 100, 109, 105 -> bin 100-110 = 3; 119 -> bin 110-120 = 1; metacell 1: 3 and 3 -> bin 0-10 = 2
    cc, rs, re_, v = mbw.coverage_runs(s, e, c, 200, "insertions", bin_bp=10)
    assert list(zip(cc, rs, re_, v)) == [(0, 100, 110, 3), (0, 110, 120, 1), (1, 0, 10, 2)]
    # fragments: bases 100-104 x1, 105-109 x2 -> mean 1.5; 110-119 x1 -> 1; metacell 1: one base of 10 -> 0.1
    cc, rs, re_, v = mbw.coverage_runs(s, e, c, 200, "fragments", bin_bp=10)
    assert list(zip(cc, rs, re_, v)) == [(0, 100, 110, 1.5), (0, 110, 120, 1.0), (1, 0, 10, 0.1)]
    # the last bin stops at the chromosome end (25 bp: bin 20-25 has 5 bases): one fragment [20, 25) -> mean 1
    cc, rs, re_, v = mbw.coverage_runs(np.array([20]), np.array([25]), np.array([0]), 25, "fragments", bin_bp=10)
    assert list(zip(cc, rs, re_, v)) == [(0, 20, 25, 1.0)]


@pytest.mark.parametrize("coverage", ["insertions", "fragments"])
def test_bigwig_bins_equal_brute_force(ucsc, coverage):
    d, log, inp, out, fr, cov = ucsc
    rc, blog, bw_out = make_bw(d, out, coverage, "none", bin_bp=25)
    assert rc == 0, blog
    head, body = read_out(out["fragments"])
    for mid, base in brute_force(body, coverage, {"chr1", "chr2"}).items():
        exp = {}
        for (ch, b), x in base.items():
            exp[(ch, b // 25)] = exp.get((ch, b // 25), 0) + x
        if coverage == "fragments":
            exp = {k: x / 25 for k, x in exp.items()}            # mean over the 25 bases (no bin at a chromosome end here)
        f = pd.read_csv(bw_out["table"], sep="\t").set_index("metacell_id").loc[mid, "file"]
        bw = pyBigWig.open(os.path.join(bw_out["bigwig_dir"], f))
        got = {}
        for ch in ("chr1", "chr2"):
            for s0, e0, x in bw.intervals(ch):
                assert s0 % 25 == 0 and e0 % 25 == 0
                for k in range(s0 // 25, e0 // 25):
                    got[(ch, k)] = x
        bw.close()
        assert set(got) == set(exp) and max(abs(got[k] - exp[k]) / exp[k] for k in exp) < 1e-6


@pytest.mark.parametrize("coverage,normalisation", [("insertions", "cpm"), ("insertions", "none"),
                                                    ("fragments", "cpm"), ("fragments", "none")])
def test_bigwig_values_equal_brute_force(ucsc, coverage, normalisation):
    d, log, inp, out, fr, cov = ucsc
    rc, blog, bw_out = make_bw(d, out, coverage, normalisation)
    assert rc == 0, blog
    head, body = read_out(out["fragments"])
    bf = brute_force(body, coverage, {"chr1", "chr2"})                 # chrM and the contig are not in the tracks
    tab = pd.read_csv(bw_out["table"], sep="\t").set_index("metacell_id")
    assert sorted(os.listdir(bw_out["bigwig_dir"])) == ["S1.SEACell-0.bw", "S1.SEACell-1.bw", "S1.SEACell-3.bw"]
    for mid, exp in bf.items():
        n = sum(exp.values()) if coverage == "insertions" else sum(1 for r in body if r[3] == mid and r[0] in ("chr1", "chr2"))
        assert tab.loc[mid, "n_units"] == n
        scale = 1e6 / n if normalisation == "cpm" else 1.0
        got = bw_bases(os.path.join(bw_out["bigwig_dir"], tab.loc[mid, "file"]))
        assert set(got) == set(exp)
        assert max(abs(got[k] - exp[k] * scale) / (exp[k] * scale) for k in exp) < 1e-6   # bigWig stores float32
    if coverage == "insertions" and normalisation == "cpm":   # CPM: the values of a track sum to 1e6
        got = bw_bases(os.path.join(bw_out["bigwig_dir"], "S1.SEACell-1.bw"))
        assert abs(sum(got.values()) - 1e6) < 1


def test_bigwig_by_hand(tmp_path):
    """Hand-made file: metacell S1#SEACell-0 has two fragments on chr1, [100, 110) and [105, 120), one on chrM."""
    d = str(tmp_path)
    os.makedirs(os.path.join(d, "out"))
    frag = os.path.join(d, "out", "S1.metacell_fragments.tsv")
    open(frag, "w").write("chr1\t100\t110\tS1#SEACell-0\t1\nchr1\t105\t120\tS1#SEACell-0\t3\nchrM\t5\t50\tS1#SEACell-0\t1\n")
    subprocess.run(["bgzip", "-f", frag], check=True, env=ENV)
    subprocess.run(["tabix", "-p", "bed", frag + ".gz"], check=True, env=ENV)
    pd.DataFrame({"metacell_id": ["S1#SEACell-0"], "SEACell": ["SEACell-0"], "n_cells": [1], "n_fragments": [3],
                  "n_fragments_bigwig_chroms": [2]}).to_csv(os.path.join(d, "out", "m.tsv"), sep="\t", index=False)
    out = {"fragments": frag + ".gz", "tbi": frag + ".gz.tbi", "metacells": os.path.join(d, "out", "m.tsv")}
    # insertions, CPM: 4 insertions (100, 109, 105, 119) on chr1 -> each base 1e6 / 4 = 250000
    rc, log, bw_out = make_bw(d, out, "insertions", "cpm")
    assert rc == 0, log
    got = bw_bases(os.path.join(bw_out["bigwig_dir"], "S1.SEACell-0.bw"))
    assert got == {("chr1", 100): 250000.0, ("chr1", 105): 250000.0, ("chr1", 109): 250000.0, ("chr1", 119): 250000.0}
    # fragments, CPM: 2 fragments -> 1 fragment = 500000; 100-104: 1, 105-109: 2, 110-119: 1
    rc, log, bw_out = make_bw(d, out, "fragments", "cpm")
    assert rc == 0, log
    got = bw_bases(os.path.join(bw_out["bigwig_dir"], "S1.SEACell-0.bw"))
    exp = {**{("chr1", b): 500000.0 for b in range(100, 105)}, **{("chr1", b): 1e6 for b in range(105, 110)},
           **{("chr1", b): 500000.0 for b in range(110, 120)}}
    assert got == exp
    bw = pyBigWig.open(os.path.join(bw_out["bigwig_dir"], "S1.SEACell-0.bw"))
    assert bw.intervals("chr1") == ((100, 105, 500000.0), (105, 110, 1e6), (110, 120, 500000.0))
    assert bw.chroms("chr1") == 248956422 and "chrM" not in bw.chroms()
    bw.close()


def test_bigwig_ensembl_names(tmp_path):
    """T2D-style names: the bigWig chromosomes are spelled 1, 2, ... with the hg38 lengths; MT and contigs left out."""
    d = str(tmp_path)
    rc, log, inp, out, fr, cov = make_frags(d, chroms=("1", "2", "MT", "KI270728.1"), ncol=6)
    assert rc == 0, log
    rc, blog, bw_out = make_bw(d, out)
    assert rc == 0, blog
    bw = pyBigWig.open(os.path.join(bw_out["bigwig_dir"], "S1.SEACell-0.bw"))
    ch = bw.chroms()
    assert ch["1"] == 248956422 and ch["X"] == 156040895 and len(ch) == 24 and "chr1" not in ch
    assert bw.intervals("1") and bw.intervals("2")
    bw.close()
    head, body = read_out(out["fragments"])
    bf = brute_force(body, "insertions", {"1", "2"})["S1#SEACell-3"]
    got = bw_bases(os.path.join(bw_out["bigwig_dir"], "S1.SEACell-3.bw"))
    n = sum(bf.values())
    assert set(got) == set(bf) and max(abs(got[k] - bf[k] * 1e6 / n) for k in bf) < 1e-3


def test_bigwig_mixed_names_stop_with_E331(tmp_path):
    d = str(tmp_path)
    rc, log, inp, out, fr, cov = make_frags(d, chroms=("chr1", "2"))
    assert rc == 0, log
    rc, blog, _ = make_bw(d, out)
    assert rc != 0 and "CLEO-E331" in blog


def test_bigwig_batches_give_the_same_files(ucsc):
    """More metacells than MAX_OPEN: several passes, same values."""
    d, log, inp, out, fr, cov = ucsc
    d2 = os.path.join(d, "batch")
    rc, blog, bw2 = make_bw(d2, out, override="MAX_OPEN=2")
    assert rc == 0, blog
    rc, blog, bw1 = make_bw(os.path.join(d, "one"), out)
    assert rc == 0, blog
    for f in os.listdir(bw1["bigwig_dir"]):
        assert bw_bases(os.path.join(bw1["bigwig_dir"], f)) == bw_bases(os.path.join(bw2["bigwig_dir"], f))


def test_chrom_sizes_resource_is_hg38_primary():
    sizes = mbw.read_chrom_sizes(CHROM_SIZES)
    assert [c for c, _ in sizes] == [f"chr{i}" for i in list(range(1, 23)) + ["X", "Y"]]
    assert dict(sizes)["chr1"] == 248956422 and dict(sizes)["chrY"] == 57227415


def test_config_defaults_fill_in():
    """A config without the metacell_fragments section validates and gets the defaults (old run configs)."""
    validate = pytest.importorskip("snakemake.utils").validate
    import yaml

    cfg = yaml.safe_load(open(os.path.join(REPO, "config", "config.yaml")))
    del cfg["metacell_fragments"]
    validate(cfg, os.path.join(REPO, "workflow", "schemas", "config.schema.yaml"))
    assert cfg["metacell_fragments"] == {"chrom_names": "input", "bigwig": True, "bigwig_coverage": "insertions",
                                         "bigwig_normalisation": "cpm", "bigwig_bin_bp": 1}
