"""Independent checks of one finished e2e run (tests/atac/e2e/run_e2e.sh), recomputed from the synthetic truth and the
fragments file, NOT from the scripts' own logic. Prints one line per check and exits 1 if any check fails.
Usage: python check_run.py <run_dir> <data_dir> <rna_cells> [user_bed]
"""
import gzip
import os
import sys
from collections import Counter

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io

run, data, rna_cells = sys.argv[1:4]
user_bed = sys.argv[4] if len(sys.argv) > 4 else None
R = os.path.join(run, "output", "results")
fails = []


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))
    if not ok:
        fails.append(name)


peaks = pd.read_csv(os.path.join(R, "02_metacells/global/atac/peaks.tsv"), sep="\t", dtype={"name": str})
bed = pd.read_csv(os.path.join(R, "02_metacells/global/atac/peaks.bed"), sep="\t", header=None)
check("peaks.bed = peaks.tsv (same peaks, BED 0-based start = start0, name start = BED start + 1)",
      len(bed) == len(peaks) and (bed[1].values == peaks["start0"].values).all()
      and (peaks["name"] == peaks["chr"] + "_" + (peaks["start0"] + 1).astype(str) + "_" + peaks["end"].astype(str)).all())
if user_bed is None:
    w = peaks["end"] - peaks["start0"]
    check("called peaks are all 501 bp", (w == 501).all(), f"widths {sorted(set(w))}")

for s in ("S1", "S2"):
    truth = pd.read_csv(os.path.join(data, f"{s}.truth.tsv"), sep="\t").set_index("barcode")
    valid = [x.strip() for x in open(os.path.join(data, f"{s}.valid_barcodes.txt")) if x.strip()]
    qc = pd.read_csv(os.path.join(R, f"01_preprocessing/sample/{s}/atac/{s}.atac_qc_cells.tsv"), sep="\t").set_index("barcode")
    kind = pd.Series({b: (truth.loc[b, "kind"] if b in truth.index else "no_fragments") for b in valid})
    # fragments per valid barcode, counted here in Python
    tot, chrm = Counter(), Counter()
    vs = set(valid)
    with gzip.open(os.path.join(data, f"{s}_atac_fragments.tsv.gz"), "rt") as fh:
        for line in fh:
            f = line.split("\t", 4)
            if f[3] in vs:
                tot[f[3]] += 1
                if f[0] == "chrM":
                    chrm[f[3]] += 1
    check(f"{s} QC table: one row per valid barcode", sorted(qc.index) == sorted(valid))
    check(f"{s} frags_in_file / frags_chrM = Python count", all(qc.loc[b, "frags_in_file"] == tot[b] and qc.loc[b, "frags_chrM"] == chrm[b] for b in valid))
    nf = kind[kind == "no_fragments"].index
    check(f"{s} M1: barcodes with no fragments -> in_fragments False ({len(nf)})", (~qc.loc[nf, "in_fragments"]).all() and len(nf) == 20)
    lo, hi = kind[kind == "lowFrag"].index, kind[kind == "highFrag"].index
    check(f"{s} M1: lowFrag cells flagged fails_fragment_range + below_min ({len(lo)})",
          qc.loc[lo, "in_fragments"].all() and qc.loc[lo, "fails_fragment_range"].all() and qc.loc[lo, "below_min_frags"].all() and len(lo) == 5)
    check(f"{s} M1: highFrag cells flagged fails_fragment_range + above_max ({len(hi)})",
          qc.loc[hi, "in_fragments"].all() and qc.loc[hi, "fails_fragment_range"].all() and qc.loc[hi, "above_max_frags"].all() and len(hi) == 3)
    check(f"{s} M1: no other cell fails the fragment range", int(qc["fails_fragment_range"].sum()) == 8)
    pre = qc[qc["in_arrow_prefilter"]]
    check(f"{s} Cleo fragment count (ArchR chromosomes) == ArchR nFrags for every Pre-Filter cell",
          (pre["frags_archr_chroms"] == pre["nFrags"]).all(), f"{int((pre['frags_archr_chroms'] == pre['nFrags']).sum())}/{len(pre)}")
    good = kind[kind == "good"].index
    low = kind[kind == "lowTSS"].index
    check(f"{s} chrM fraction: good ~3 %, lowTSS ~25 %",
          abs(qc.loc[good, "chrM_fraction"].median() - 0.03) < 0.01 and abs(qc.loc[low, "chrM_fraction"].median() - 0.25) < 0.03,
          f"good {qc.loc[good, 'chrM_fraction'].median():.4f}, lowTSS {qc.loc[low, 'chrM_fraction'].median():.4f}")
    check(f"{s} lowTSS cells fail TSS, never in the Arrow", (~qc.loc[low, "pass_tss"]).all() and (~qc.loc[low, "atac_qc_pass"]).all())
    junk = truth.index[truth["kind"] == "junk_not_valid"]
    arr_cells = set(qc.index[qc["atac_qc_pass"]])
    check(f"{s} validBarcodes: no junk barcode in the Arrow", not (set(junk) & arr_cells))

    calls = pd.read_csv(os.path.join(R, f"01_preprocessing/sample/{s}/{s}.cell_calls.tsv"), sep="\t").set_index("barcode")
    expect = {"all": calls["solo_call"] == "singlet", "drop_atac_doublets": ~calls["doublet_any"],
              "paired_only": calls["keep_atac"]}[rna_cells]
    rb = [x.strip() for x in open(os.path.join(R, f"01_preprocessing/sample/{s}/{s}.rna_metacell_barcodes.txt")) if x.strip()]
    check(f"{s} A-1 rna_cells={rna_cells}: keep_rna and rna_metacell_barcodes.txt = the expected cells",
          (calls["keep_rna"] == expect).all() and sorted(rb) == sorted(calls.index[expect]), f"{len(rb)} cells")
    check(f"{s} keep_atac = ATAC QC pass and no doublet by either caller",
          (calls["keep_atac"] == (calls["atac_qc_pass"] & (calls["solo_call"] == "singlet") & ~calls["archr_doublet"])).all())

    cm = pd.read_csv(os.path.join(R, f"02_metacells/sample/{s}/{s}.cell_to_metacell.tsv"), sep="\t", dtype=str)
    mtx = scipy.io.mmread(os.path.join(R, f"02_metacells/sample/{s}/atac/{s}.atac_cell_counts.mtx.gz")).tocsr()
    bcs = [x.strip() for x in open(os.path.join(R, f"02_metacells/sample/{s}/atac/{s}.atac_cell_barcodes.txt")) if x.strip()]
    check(f"{s} ATAC cells = metacell members with keep_atac",
          sorted(bcs) == sorted(set(cm["barcode"]) & set(calls.index[calls["keep_atac"]])), f"{len(bcs)} cells")
    check(f"{s} counts <= ceiling 4", mtx.max() <= 4)
    a = ad.read_h5ad(os.path.join(R, f"02_metacells/sample/{s}/{s}.metacell_atac.h5ad"))
    cov = pd.read_csv(os.path.join(R, f"02_metacells/sample/{s}/{s}.metacell_atac_coverage.tsv"), sep="\t").set_index("SEACell")
    dense = mtx.toarray()  # peaks x cells
    lab = cm.set_index("barcode")["SEACell"]
    ok = True
    for m in a.obs_names:
        cols = [i for i, b in enumerate(bcs) if lab[b] == m]
        ok &= np.array_equal(a.layers["counts"][list(a.obs_names).index(m)].toarray().ravel(), dense[:, cols].sum(axis=1))
    check(f"{s} metacell counts = sum of member cells (independent loop)", ok)
    raw = a.layers["counts"].toarray().astype(float)
    check(f"{s} X = log1p CP10k", np.allclose(a.X.toarray(), np.log1p(raw / raw.sum(1, keepdims=True) * 1e4), atol=1e-4))
    n_atac = cm.groupby("SEACell")["barcode"].apply(lambda x: len(set(x) & set(bcs)))
    dropped = set(cov.index[~cov["kept"]])
    expect_drop = set(n_atac.index[n_atac == 0])
    check(f"{s} dropped metacells = those with 0 ATAC cells (W320)", dropped == expect_drop and set(a.obs_names) == set(cov.index) - dropped,
          f"dropped {sorted(dropped)}")
    check(f"{s} var names = peaks.tsv names", list(a.var_names) == list(peaks["name"]))

check("no ArchRLogs / Rplots.pdf in the run folder root (L1)",
      not os.path.exists(os.path.join(run, "ArchRLogs")) and not os.path.exists(os.path.join(run, "Rplots.pdf")))
print(f"{'ALL CHECKS PASSED' if not fails else 'FAILED: ' + ', '.join(fails)}")
sys.exit(1 if fails else 0)
