"""Checks on a module 03 end-to-end run (run_e2e.sh), recomputed independently in Python where possible.
Usage: python check_e2e.py <run_dir> <cCRE .bed.gz>        (exit 1 if any check fails)
Optional 2nd run: python check_e2e.py --compare <run_dir_1> <run_dir_2>  (module 03 outputs identical)
"""
import gzip
import os
import sys

import mudata as md
import numpy as np
import pandas as pd

FAIL = []


def ok(cond, msg):
    print(("PASS " if cond else "FAIL ") + msg)
    if not cond:
        FAIL.append(msg)


def tsv(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, na_filter=False)


def check(run, ccre):
    R = os.path.join(run, "output", "results")
    F = os.path.join(R, "03_features")
    samples = ["S1", "S2"]
    cfg = __import__("yaml").safe_load(open(os.path.join(run, "config", "config.yaml")))["features"]
    peaks_tsv = tsv(os.path.join(R, "02_metacells", "global", "atac", "peaks.tsv")).set_index("name")
    genes = tsv(os.path.join(F, "global", "variable_genes.tsv"))
    vpeaks = tsv(os.path.join(F, "global", "variable_peaks.tsv"))
    gall = tsv(os.path.join(F, "global", "genes_ranking_all.tsv.gz"))
    pall = tsv(os.path.join(F, "global", "peaks_ranking_all.tsv.gz"))
    pct = {}
    for s in samples:
        mc = md.read_h5mu(os.path.join(R, "02_metacells", "sample", s, f"{s}.metacells.h5mu"))
        n = mc.n_obs
        for mod, key in (("rna", "gene"), ("atac", "peak")):
            t = tsv(os.path.join(F, "sample", s, f"{s}.{key}_ranks.tsv")).set_index("feature")
            a = mc.mod[mod]
            ok(set(t.index) == set(a.var_names) and len(t) == a.n_vars,
               f"{s} {mod}: rank table lists every feature of the object, names unchanged ({len(t)})")
            cnt = a.layers["counts"]
            ndet = np.asarray((cnt > 0).sum(axis=0)).ravel()
            ok((t.loc[a.var_names, "n_detected"].astype(int).values == ndet).all(), f"{s} {mod}: n_detected = Python recount")
            kmin = min(k for k in range(n + 1) if k / n >= cfg["min_detected_fraction"])
            ok(((ndet >= kmin) == (t.loc[a.var_names, "passed_detection"] == "TRUE").values).all(),
               f"{s} {mod}: kept <=> detected in >= {kmin} of {n} metacells (Skin's n/N >= {cfg['min_detected_fraction']})")
            if mod == "atac":
                ok(list(a.var_names) == list(peaks_tsv.index), f"{s}: atac feature names = peaks.tsv names, same order")
            pct[(s, key)] = t["percentile"].astype(float)
    # genes: combined = min of the per-sample percentiles (0 where absent); n = min(n_hvg, #combined > 0)
    allg = sorted(set(pct[("S1", "gene")].index) | set(pct[("S2", "gene")].index))
    comb = pd.concat([pct[(s, "gene")].reindex(allg).fillna(0) for s in samples], axis=1).min(axis=1)
    n_exp = min(cfg["n_hvg"], int((comb > 0).sum()))
    n_id = int((genes["identity_tf"] == "TRUE").sum()) if "identity_tf" in genes else 0
    ok(len(genes) - n_id == n_exp + len(set(cfg["force_include"]) - set(genes["feature"])), f"variable genes: {len(genes)} (= min(n_hvg {cfg['n_hvg']}, {int((comb > 0).sum())} with score > 0) + {n_id} identity TFs)")
    idc = cfg.get("identity_tfs", {})
    if idc.get("enabled"):
        # identity TFs: mean log1p CP10k recomputed in numpy; rank among genes passing detection; top k; guard
        tfc = tsv(os.path.join(F, "global", "tf_candidates.tsv"))
        tf_up = set(tfc.loc[tfc["has_core_motif"] == "TRUE", "up"])
        frac = idc["mean_expression_top_fraction"]
        good = None
        for s in samples:
            a = md.read_h5mu(os.path.join(R, "02_metacells", "sample", s, f"{s}.metacells.h5mu")).mod["rna"]
            c = np.asarray(a.layers["counts"].todense() if hasattr(a.layers["counts"], "todense") else a.layers["counts"], dtype=float)
            tot = c.sum(axis=1, keepdims=True)
            x = np.log1p(np.divide(c, tot, out=np.zeros_like(c), where=tot > 0) * 1e4)
            e = tsv(os.path.join(F, "sample", s, f"{s}.gene_expression.tsv")).set_index("feature")
            ok(np.allclose(e.loc[a.var_names, "mean_log1p_cp10k"].astype(float).values, x.mean(axis=0), rtol=0, atol=1e-12),
               f"{s}: mean log1p CP10k = numpy recount")
            t = tsv(os.path.join(F, "sample", s, f"{s}.gene_ranks.tsv")).set_index("feature")
            m = pd.Series(x.mean(axis=0), index=a.var_names)[t.loc[a.var_names, "passed_detection"].values == "TRUE"]
            r = m.rank(ascending=False, method="min")
            k = min(k for k in range(len(m) + 1) if k / len(m) >= frac)
            okg = set(r.index[r <= k]) & {g for g in m.index if float(t.at[g, "percentile"]) > 0 and float(t.at[g, "variance"]) > 0
                                          and e.at[g, "constant"] == "FALSE"}
            good = okg if good is None else good & okg
        exp_id = {g for g in good if g.upper() in tf_up}
        it = tsv(os.path.join(F, "global", "identity_tfs.tsv"))
        ok(set(it.loc[it["identity_tf"] == "TRUE", "feature"]) == exp_id, f"identity TFs = numpy recomputation ({len(exp_id)}: {sorted(exp_id)})")
        ok(set(genes.loc[genes["identity_tf"] == "TRUE", "feature"]) == exp_id - set(genes.loc[genes["identity_tf"] == "FALSE", "feature"]),
           "variable_genes.tsv identity_tf = identity TFs not already selected")
    ok(np.allclose(genes["combined"].astype(float).values, comb.loc[genes["feature"]].values, atol=1e-12), "gene combined scores = min of per-sample percentiles (Python)")
    ok(set(genes["feature"]) == set(gall.loc[gall["selected_final"] == "TRUE", "feature"]), "genes_ranking_all flags = variable_genes.tsv")
    # peaks: top ceiling(n_all * pct / 100) by (combined desc, mean desc, name), then ELS overlap with the cCRE file
    p1 = pct[("S1", "peak")]; p2 = pct[("S2", "peak")].reindex(p1.index)
    pc = pd.DataFrame({"combined": np.minimum(p1, p2), "mean": (p1 + p2) / 2})
    n_all = int(((p1 > 0) & (p2 > 0)).sum())
    n_top = int(np.ceil(n_all * cfg["hvp_top_percent"] / 100))
    ranked = sorted(pc.index, key=lambda x: (-pc.at[x, "combined"], -pc.at[x, "mean"], x.encode()))   # C-locale tie-break
    top = set(ranked[:n_top])
    ok(top == set(pall.loc[pall["selected_top"] == "TRUE", "feature"]), f"top {cfg['hvp_top_percent']} % peaks: {n_top} of {n_all} detected in both = Python re-ranking")
    cc = pd.read_csv(ccre, sep="\t", header=None, names=["chr", "s", "e", "d", "id", "type"], dtype={"chr": str, "type": str})
    cc = cc[cc["type"].str.contains("ELS")]
    els = set()
    for p in top:
        r = peaks_tsv.loc[p]
        c, s0, e = r["chr"], int(r["start0"]), int(r["end"])
        sub = cc[(cc["chr"] == c) & (cc["s"] < e) & (cc["e"] > s0)]   # half-open BED overlap: >= 1 shared base
        if len(sub):
            els.add(p)
    ok(els == set(vpeaks["feature"]), f"ELS peaks: {len(vpeaks)} = top peaks overlapping a pELS/dELS cCRE (Python, half-open)")
    ok(all(vpeaks.set_index("feature").loc[p, "start0"] == peaks_tsv.loc[p, "start0"] for p in vpeaks["feature"]),
       "variable_peaks coordinates = peaks.tsv (joined by name)")
    for s in samples:
        a = md.read_h5mu(os.path.join(R, "02_metacells", "sample", s, f"{s}.metacells.h5mu"))
        b = md.read_h5mu(os.path.join(F, "sample", s, f"{s}.variable.h5mu"))
        ok(list(b.mod["rna"].var_names) == list(genes["feature"]) and list(b.mod["atac"].var_names) == list(vpeaks["feature"]),
           f"{s}: variable.h5mu features = the two tables, same order")
        for mod, feats in (("rna", list(genes["feature"])), ("atac", list(vpeaks["feature"]))):
            x0 = a.mod[mod][:, feats]
            ok((x0.X != b.mod[mod].X).nnz == 0 and (x0.layers["counts"] != b.mod[mod].layers["counts"]).nnz == 0,
               f"{s} {mod}: X and counts unchanged (not re-normalised)")
            ok(x0.obs.equals(b.mod[mod].obs) and set(a.mod[mod].obsm) == set(b.mod[mod].obsm), f"{s} {mod}: obs / obsm kept")
        ok("cleo_metacells" in b.uns and "cleo_features" in b.uns, f"{s}: uns kept + cleo_features added")


def read_any(p):
    return gzip.open(p).read() if p.endswith(".gz") else open(p, "rb").read()


def compare(r1, r2):
    base = os.path.join("output", "results", "03_features")
    files = []
    for root, _, fs in os.walk(os.path.join(r1, base)):
        files += [os.path.relpath(os.path.join(root, f), r1) for f in fs]
    for f in sorted(files):
        p1, p2 = os.path.join(r1, f), os.path.join(r2, f)
        if f.endswith(".h5mu"):
            a, b = md.read_h5mu(p1), md.read_h5mu(p2)
            same = all(list(a.mod[m].var_names) == list(b.mod[m].var_names) and (a.mod[m].X != b.mod[m].X).nnz == 0
                       and (a.mod[m].layers["counts"] != b.mod[m].layers["counts"]).nnz == 0 for m in ("rna", "atac"))
        else:
            same = read_any(p1) == read_any(p2)
        ok(same, f"identical in both runs: {f}")


if __name__ == "__main__":
    if sys.argv[1] == "--compare":
        compare(sys.argv[2], sys.argv[3])
    else:
        check(sys.argv[1], sys.argv[2])
    print("ALL E2E CHECKS PASSED" if not FAIL else f"{len(FAIL)} CHECK(S) FAILED")
    sys.exit(1 if FAIL else 0)
