"""Synthetic Cleo logs for the run-summary tests, written with the SAME format strings as the scripts (cleo_log.py /
cleo_log.R and the f-strings / sprintf calls quoted in each function). Made-up samples and numbers; no real data.
write_run(output_dir, samples, upto=...) builds an output tree as a run that finished up to a given stage."""
import os

STAGE_ORDER = ["ambient", "qc1", "solo", "arrow", "doublets", "qc2", "embed", "assign", "call_peaks", "agg_atac",
               "multiome", "rank", "combine"]


def _w(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text)


def py_head(rule, sample, params=()):
    head = f"======== CLEO | rule {rule} | {{'sample': '{sample}'}} ========\n"
    return head + "".join(f"PARAM  {k}: {v}\n" for k, v in params)


def r_head(rule, sample, params=()):
    head = f"======== CLEO | rule {rule} | ={sample}, sample={sample} ========\n" if sample else \
        f"======== CLEO | rule {rule} |  ========\n"
    return head + "".join(f"PARAM  {k}: {v}\n" for k, v in params)


DONE = "======== FINISHED in 1.0 s ========\n"


def cellbender(s, found, expected):
    # 01_preprocessing.smk prep_remove_ambient_rna shell block
    return (f"======== CLEO | rule prep_remove_ambient_rna | sample {s} | Tue 13 Oct 04:43:57 BST 2026 ========\n"
            f"INPUT  raw_h5: /data/{s}_raw_feature_bc_matrix.h5\n"
            f"PARAM  expected_cells: {expected} | epochs: 150 | fpr: 0.01 | exclude_feature_types: Peaks\n"
            "cellbender:remove-background: [epoch 001]  average training loss: 2105.4525\n"
            f"OUTPUT metrics ({s}.ambient_removed_metrics.csv):\n"
            "total_raw_counts,7885.000\nfraction_counts_removed,0.004\n"
            f"expected_cells,{expected}.000\nfound_cells,{found}.000\n"
            f"ratio_of_found_cells_to_expected_cells,{found / expected:.3f}\n"
            "======== FINISHED Tue 13 Oct 05:26:46 BST 2026 ========\n")


def convert(s, n):
    return py_head("prep_convert_rna_to_h5ad", s, [("seed", 42)]) + f"COUNT  cells x genes: {n} x 39587\n" + DONE


def qc1(s, n_in, n_out):
    return (py_head("prep_rna_qc1_cells", s, [("seed", 42), ("min_genes", 100), ("min_cells", 3), ("max_genes", 4000),
                                              ("mito_mode", "manual"), ("mito_n_mads", 3), ("mito_manual_max_percent", 20)])
            + f"COUNT  cells x genes in: {n_in} x 39587\nCOUNT  cells, n_genes >= 100: {n_in} -> {n_out}\n"
            f"COUNT  cells x genes out: {n_out} x 27948\nCOUNT  valid barcodes written for ArchR: {n_out}\n" + DONE)


def solo(s, n, d, attempt=1):
    # remove_rna_doublets.py:123,140,152,156
    return (py_head("prep_remove_rna_doublets", s, [("seed", 42), ("require_gpu", True)])
            + f"INFO   JOB    attempt {attempt} (the rule allows 1 automatic retry) | threads: 8 | mem_mb: 32000\n"
            f"COUNT  cells in (after RNA QC part 1): {n}\n"
            f"COUNT  SOLO doublets: {d} of {n} cells ({100 * d / n:.2f} %)\n"
            f"COUNT  cells, SOLO singlets kept: {n} -> {n - d}\n" + DONE)


def arrow(s, valid, found, passed, doublets, refused_r=None):
    # build_atac_arrow.R:67,193-199,228-236 (the refusal branch as in the current code, W223 via cleo_warn)
    t = r_head("prep_build_atac_arrow", s, [("seed", 42), ("min_tss", 4), ("min_frags", 1000), ("max_frags", "1e+05")])
    t += f"COUNT  RNA valid barcodes (QC part 1, before SOLO): {valid}\n"
    if refused_r is not None:
        msg = (f"{s}: ArchR did not score doublets (UMAP re-projection correlation r = {refused_r:.3f} < 0.9). ArchR's "
               "message: \"Correlation of UMAP Projection is below 0.9 (normally this is ~0.99). This means there is little "
               "heterogeneity in your sample and thus doubletCalling is inaccurate.\" Doublets for this sample come from SOLO only.")
        t += ("\n[CLEO-W223] WARNING: ArchR did not score doublets for this sample (UMAP re-projection correlation r < 0.9).\n"
              f"  Detail : {msg}\n  Note   : Doublets for this sample come from SOLO only.\n  Docs   : docs/ERRORS.md#w223\n")
    t += (f"COUNT  RNA valid barcodes found in the fragments file: {valid} -> {found}\n"
          f"COUNT    failing the fragment range (ArchR: 1000 <= fragments <= 100000): {found - passed} (below min {found - passed}, above max 0; Cleo's count)\n"
          f"COUNT  in ArchR's Pre-Filter metadata (fragment range passed): {passed}\nCOUNT    failing min TSS enrichment: 0\n"
          f"COUNT  cells passing ATAC QC (in the Arrow file): {found} -> {passed}\n")
    if refused_r is None:
        t += f"COUNT  ArchR doublets (filterDoublets; removes up to n^2/1e5 = {passed ** 2 // 100000} of {passed}): {doublets}\n"
    else:
        t += "COUNT  ArchR doublets: not scored (ArchR refused; W223): SOLO only for this sample\n"
        t += f"REPORT {msg} \n"
    t += (f"REPORT {s}: median TSS enrichment 9.50 | median fragments 7146 | median nucleosome ratio 1.156 | "
          "median blacklist ratio 0.0063 (no filter on the last two, D4)\n")
    return t + DONE


def combine_doublets(s, n, keep):
    return (py_head("prep_combine_doublet_calls", s, [("seed", 42), ("rna_cells", "all")])
            + f"COUNT  RNA QC part-1 cells: {n}\nCOUNT  ArchR doublets: 0\nCOUNT  doublets by EITHER caller: 10\n"
            f"COUNT  cells kept for ATAC (keep_atac): {n} -> {keep}\n" + DONE)


def assign(s, n, req, med, mn=1, mx=40):
    # assign_metacells.py:92,104-106,136-140
    return (py_head("mc_assign_metacells", s, [("seed", 42), ("requested_metacells", req)])
            + f"COUNT  cells in: {n}\nCOUNT  kernel PCs (elbow, obsm['X_pca_elbow']): 20\n"
            f"INFO   mean cells per metacell will be {n / req:.1f}\n"
            f"COUNT  SEACells iterations: fit (converged at) + extra steps: 31 (31) + 5\n"
            f"COUNT  metacells requested -> with >= 1 cell: {req} -> {req}\n"
            f"INFO   cells per metacell: min {mn}, median {med}, mean {n / req:.1f}, max {mx}; metacells with 1 cell: 0 (0.0 %)\n" + DONE)


def agg_atac(s, n_mc, dropped, members, with_atac):
    # aggregate_atac.py:147-161 (W320 Detail as in the code)
    t = (py_head("mc_aggregate_atac", s, [("seed", 42), ("min_atac_cells", 3), ("min_atac_fraction", None)])
         + f"COUNT  metacells (from RNA): {n_mc}\nCOUNT  RNA member cells -> with ATAC: {members} -> {with_atac}\n"
         "INFO   ATAC members per metacell, quantiles: {0.0: 1.0, 0.1: 2.0, 0.5: 6.0, 1.0: 20.0}\n")
    if dropped:
        det = "; ".join(f"SEACell-{i} (n_atac_cells < 3)" for i in range(dropped))
        t += ("[CLEO-W320] WARNING: some metacells have no (or too little) ATAC and were dropped from the ATAC side.\n"
              f"  Detail : {s}: {dropped} metacells dropped: {det}\n  Note   : x\n  Docs   : docs/ERRORS.md#w320\n")
    return t + f"COUNT  metacells kept for ATAC: {n_mc} -> {n_mc - dropped}\n" + DONE


def multiome(s, n_mc, dropped):
    t = py_head("mc_build_multiome", s, [("seed", 42)]) + f"COUNT  metacells: RNA / ATAC (after mc_aggregate_atac): {n_mc} / {n_mc - dropped}\n"
    t += "".join(f"INFO   dropped RNA metacell SEACell-{i}: n_atac_cells < 3\n" for i in range(dropped))
    return t + (f"COUNT  metacells with RNA and ATAC (kept): {n_mc} -> {n_mc - dropped}\n"
                "COUNT  features: rna genes / atac peaks (CP10k + log1p of each modality is over exactly these): 20000 / 1000\n" + DONE)


def rank(s, what, n_mc, universe, detected, own):
    # rank_features.R:36,46,54
    k = max(1, round(0.1 * n_mc))
    return (r_head(f"feat_rank_{what}", s, [("min_detected_fraction", 0.1), ("seed", 42)])
            + f"COUNT  {s}: metacells x {what} in the object (= the feature universe): {n_mc} x {universe}\n"
            f"COUNT  {s}: {what} detected in >= {k} metacells: {universe} -> {detected}\n"
            f"COUNT  {s}: {what} in this sample's own top list (diagnostic only; the final list is made across samples): {own}\n" + DONE)


def call_peaks(samples, usable, frip):
    # call_peaks.R:92,107,156,168,170,196 (FRiP medians unnamed, in sorted sample order)
    t = r_head("mc_call_peaks", None, [("seed", 42), ("samples", ", ".join(samples)), ("peaks_source", "call")])
    for s in samples:
        t += f"COUNT  {s}: metacell cells -> with a usable ATAC profile (ATAC QC pass, no doublet): {usable[s][0]} -> {usable[s][1]}\n"
    t += ("COUNT  cells in the global project (all Arrow cells -> kept cells): 5000 -> 3000\n"
          "REPORT peaks overlapping the blacklist (removed here):\n"
          "REPORT blacklist: ArchR hg38 blacklist, 1362 regions; peaks overlapping it: 2 of 1002 (called peaks: removed (A-10))\n"
          "COUNT  peaks in the final set: 1000\nREPORT peak widths: min 501 | median 501 | max 501 (fixed width expected: 501)\n"
          f"REPORT FRiP per sample (median): {' | '.join(f'{frip[s]:.3f}' for s in sorted(samples))}\n")
    return t + DONE


def combine_genes(samples, own):
    t = r_head("feat_combine_genes", None, [("samples", ", ".join(samples)), ("n_hvg", 100), ("rank_method", "min"),
                                             ("force_include", "INS"), ("seed", 42)])
    t += "COUNT  genes per sample: in the object / passing detection: " + " | ".join(f"{s} 20000 / 9000" for s in samples) + "\n"
    t += ("COUNT  genes passing detection in EVERY sample / in any sample: 8000 / 12000\n"
          "COUNT  variable genes (top features.n_hvg by min percentile across samples): 100\n"
          "REPORT lowest combined percentile kept: 0.2101\n"
          "REPORT force_include genes (per-sample percentile; combined cut-off 0.2101):\n"
          f"REPORT   INS: {', '.join(f'{s} 0.500' for s in samples)} | combined 0.050 | already among the variable genes: FALSE\n"
          "COUNT  force_include genes added (not already selected): INS\nCOUNT  variable genes written (incl. force_include): 101\n"
          f"REPORT genes: Spearman rho of standardised variance between samples (shared features), 1 pair(s): median 0.326 | min 0.326 ({samples[0]} vs {samples[-1]}) | max 0.326 ({samples[0]} vs {samples[-1]})\n")
    t += "".join(f"REPORT genes: {s} own top list 100 | selected features also in it: {own[s]} of 101\n" for s in samples)
    return t + "REPORT genes: features in EVERY sample's own top list: 5\n" + DONE


def combine_peaks(samples, detected, own):
    t = r_head("feat_combine_peaks", None, [("samples", ", ".join(samples)), ("top_percent", 10), ("rank_method", "min"), ("seed", 42)])
    t += ("COUNT  peaks: in the peak-set BED / in the metacell objects: 1000 / 1000\n"
          "COUNT  peaks per sample passing detection: " + " | ".join(f"{s} {detected[s]}" for s in samples) + "\n"
          "COUNT  peaks passing detection in EVERY sample (the denominator of hvp_top_percent) / in any sample: 100 / 990\n"
          "COUNT  variable peaks before the ENCODE filter (top 10 % of 100, min percentile across samples): 10\n"
          "REPORT lowest combined percentile kept: 0.1437\n"
          "COUNT  variable peaks overlapping an ENCODE ELS cCRE (>= 1 base): 10 -> 8\n"
          "REPORT make-up of the 8 kept peaks: overlap a dELS 5 | a pELS 4 | pELS but no dELS 3 | also a PLS 1\n"
          "REPORT all peaks detected in any sample that overlap an ELS cCRE: 600 of 990\n")
    t += "".join(f"REPORT peaks (before the ENCODE filter): {s} own top list 50 | selected features also in it: {own[s]} of 10\n" for s in samples)
    return t + "REPORT peaks (before the ENCODE filter): features in EVERY sample's own top list: 0\n" + DONE


# ── a whole output tree ──────────────────────────────────────────────────────────────────────────────────────────────
# S1 normal; S2 small, ArchR refusal, many metacells dropped, sparse ATAC (low peak detection)
NUMBERS = {
    "S1": dict(found=5000, expected=4800, qc1=4500, d=500, pass_=4000, keep=3600, mc_in=4000, med=30, dropped=0, det=900),
    "S2": dict(found=900, expected=600, qc1=800, d=320, pass_=300, keep=200, mc_in=480, med=4, dropped=20, det=100),
}


def L(out, module, s, rule):
    return os.path.join(out, "logs", module, "sample" if s else "global", *( [s] if s else []), rule + ".log")


def write_run(out, samples=("S1", "S2"), upto="combine"):
    """Logs of a run that finished up to `upto` (see STAGE_ORDER)."""
    stop = STAGE_ORDER.index(upto)
    on = lambda st: STAGE_ORDER.index(st) <= stop  # noqa: E731
    for s in samples:
        n = NUMBERS[s]
        if on("ambient"):
            _w(L(out, "01_preprocessing", s, "prep_remove_ambient_rna"), cellbender(s, n["found"], n["expected"]))
            _w(L(out, "01_preprocessing", s, "prep_convert_rna_to_h5ad"), convert(s, n["found"]))
        if on("qc1"):
            _w(L(out, "01_preprocessing", s, "prep_rna_qc1_cells"), qc1(s, n["found"], n["qc1"]))
        if on("solo"):
            _w(L(out, "01_preprocessing", s, "prep_remove_rna_doublets"), solo(s, n["qc1"], n["d"]))
        if on("arrow"):
            _w(L(out, "01_preprocessing", s, "prep_build_atac_arrow"),
               arrow(s, n["qc1"], n["qc1"] - 5, n["pass_"], 7, refused_r=0.853 if s == "S2" else None))
        if on("doublets"):
            _w(L(out, "01_preprocessing", s, "prep_combine_doublet_calls"), combine_doublets(s, n["qc1"], n["keep"]))
        if on("assign"):
            _w(L(out, "02_metacells", s, "mc_assign_metacells"), assign(s, n["mc_in"], 100, n["med"]))
        if on("agg_atac"):
            _w(L(out, "02_metacells", s, "mc_aggregate_atac"), agg_atac(s, 100, n["dropped"], n["mc_in"], n["keep"]))
        if on("multiome"):
            _w(L(out, "02_metacells", s, "mc_build_multiome"), multiome(s, 100, n["dropped"]))
        if on("rank"):
            _w(L(out, "03_features", s, "feat_rank_genes"), rank(s, "genes", 100 - n["dropped"], 20000, 9000, 100))
            _w(L(out, "03_features", s, "feat_rank_peaks"), rank(s, "peaks", 100 - n["dropped"], 1000, n["det"], 50))
    if on("call_peaks"):
        _w(L(out, "02_metacells", None, "mc_call_peaks"),
           call_peaks(list(samples), {s: (NUMBERS[s]["mc_in"], NUMBERS[s]["keep"]) for s in samples},
                      {s: 0.40 if s == "S1" else 0.15 for s in samples}))
    if on("combine"):
        _w(L(out, "03_features", None, "feat_combine_genes"), combine_genes(list(samples), {s: 40 for s in samples}))
        _w(L(out, "03_features", None, "feat_combine_peaks"),
           combine_peaks(list(samples), {s: NUMBERS[s]["det"] for s in samples}, {s: 3 for s in samples}))
