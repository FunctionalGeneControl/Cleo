"""Seed sensitivity of the motif cap's random tie step (opt-in side target prior_seed_sensitivity_all).
Run: <venv>/bin/python -m pytest tests/prior/test_seed_sensitivity.py -q
  1. the seed changes ONLY the random tie step of cleo_cap_motifs (summit / accessibility decisions never move);
  2. seed_compare_priors.R on a hand-built tie case (numbers by hand) + its CLEO-E582 guards;
  3. seed_compare_networks.R on hand-built called networks (identical / added / dropped / sign flips / Jaccard, strict =
     strict_called, a W561 stub excluded + labelled, a seed with an unchanged prior labelled, E562);
  4. the REAL rules under Snakemake on the synthetic motif world of test_module04.py: the side target's seed 42 rebuilds
     the main prior byte-identically, another seed changes only rows of motifs left to the random step, the report
     matches a recount, and NO main output is rewritten or touched (md5 + mtime; main dry run: nothing to do);
  5. config: the committed configs have the block, the Skin overlays switch it off, E580 / E581 / E583 at DAG time.
"""
import gzip
import hashlib
import os
import subprocess
import sys
import textwrap

import pandas as pd
import pytest
import yaml

from prior_helpers import PRIOR, REPO, r_eval, run_r_rule
from test_module04 import motif_inputs  # noqa: F401  (the synthetic motif world: a module fixture)

SMK = [sys.executable, "-m", "snakemake"]


def _tsv(p):
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False, comment=None)


# ── 1. only the random step depends on the seed ────────────────────────────────────────────────────────────────
def test_seed_changes_only_the_random_tie_step():
    rc, out = r_eval(textwrap.dedent("""
        nm <- sprintf("p%02d", 1:20)
        # motif A: scores 5 5 5 | 4 4 4 4 4 | 3 3 on p1..p10, keep 5 (0.25 x 20): 5 tied (p4..p8) for 2 places.
        #   summit distance: p7, p8 far -> out (2 by summit); accessibility: p4 0.9 > p5 = p6 0.5 -> p4 in (1); p5 / p6 random (2)
        # motif B: the same scores on p11..p20, distances all different -> summit decides everything (0 random)
        df <- rbind(data.frame(motif = "A", peak = 1:10, score = c(5, 5, 5, 4, 4, 4, 4, 4, 3, 3), dist = c(0, 0, 0, 10, 10, 10, 50, 60, 0, 0)),
                    data.frame(motif = "B", peak = 11:20, score = c(5, 5, 5, 4, 4, 4, 4, 4, 3, 3), dist = c(0, 0, 0, 1, 2, 3, 4, 5, 0, 0)))
        acc <- rep(0.1, 20); acc[4:6] <- c(0.9, 0.5, 0.5)
        res <- lapply(c(42L, 1:40), function(s) cleo_cap_motifs(df, 20, 0.25, "summit_then_accessibility", nm, seed = s, access = acc))
        A <- lapply(res, function(r) sort(r$df$peak[r$df$motif == "A"])); B <- lapply(res, function(r) sort(r$df$peak[r$df$motif == "B"]))
        stopifnot(all(sapply(B, identical, 11:15)))                                   # no random step: every seed the same
        stopifnot(all(sapply(A, function(k) length(k) == 5 && all(1:4 %in% k) && !any(c(7, 8) %in% k) && sum(c(5, 6) %in% k) == 1)))
        stopifnot(any(sapply(A, function(k) 5 %in% k)), any(sapply(A, function(k) 6 %in% k)))   # the seed does decide p5 vs p6
        tabs <- lapply(res, function(r) r$table); stopifnot(all(sapply(tabs, identical, tabs[[1]])))   # tie counts seed-free
        t <- tabs[[1]]; stopifnot(t$n_random[t$motif == "A"] == 2, t$n_random[t$motif == "B"] == 0, t$n_by_summit[t$motif == "B"] == 5)
        # the same seed twice = the same choice (set.seed per motif, names sorted first)
        stopifnot(identical(cleo_cap_motifs(df, 20, 0.25, "summit_then_accessibility", nm, seed = 7L, access = acc)$df,
                            cleo_cap_motifs(df, 20, 0.25, "summit_then_accessibility", nm, seed = 7L, access = acc)$df))
        # keep_all / legacy_order: the seed is not used at all
        for (m in c("keep_all", "legacy_order"))
          stopifnot(identical(cleo_cap_motifs(df, 20, 0.25, m, nm, seed = 1L)$df, cleo_cap_motifs(df, 20, 0.25, m, nm, seed = 2L)$df))
        cat("OK\\n")"""))
    assert rc == 0 and "OK" in out, out


# ── 2. the prior report on a hand-built tie case ────────────────────────────────────────────────────────────────
def scan_log(left_core=2, w403=((("M1", "TF1"), 2),), unval_none=True):
    """A finished prior_scan_motifs log with the REPORT / W403 lines the report parses (scan_motifs.R formats)."""
    L = ["======== CLEO | rule prior_scan_motifs |  ========",
         "REPORT settings: p < 1e-05 | centre window +/- 150 bp | cap 0.1 of the peaks | cap ties: summit_then_accessibility | coordinates: BED (start0 + 1)",
         "── CORE: scanning 50 peaks for 3 motifs ──",
         "REPORT CORE cap (0.1 x 50 peaks = 5): 1 motifs over it (cap_ties summit_then_accessibility); per motif: ...",
         "REPORT CORE capped motifs: 1 | cut inside a score tie: 1 | keep more than 5 peaks: 0 | effectively uncapped (all hits kept): 0",
         f"REPORT CORE tie totals over the 1 motifs cut inside a tie: tied peaks 6 | resolved by summit distance 3 | by accessibility 1 | left to random {left_core} (in {1 if left_core else 0} motifs) | places filled from ties 3"]
    for (m, n), k in w403:
        for _ in range(2):                                     # cleo_warn prints to the log and to stderr (both sunk)
            L += ["", "[CLEO-W403] WARNING: ...", f"  Detail : CORE motif {m} ({n}): 9 hits, cut score 4.0000, 6 peaks tied at the cut for 3 remaining place(s); cap_ties = summit_then_accessibility: 3 resolved by summit distance, 1 by accessibility, {k} left to random; kept 5"]
    if unval_none:
        L += ["── UNVALIDATED: scanning 50 peaks for 1 motifs ──", "REPORT UNVALIDATED cap: no motif over 5 peaks"]
    L += ["======== FINISHED in 1.0 s ========"]
    return "\n".join(L) + "\n"


def write_world(d, seed_rows_core, extra_seed_prior=None):
    """main + one seed: motif hits, prior (all peaks / data), prior pairs among the selected features, features."""
    os.makedirs(d, exist_ok=True)
    feats = pd.DataFrame({"feature": ["TF1", "TF2", "G1", "chr1-100-600", "chr1-1000-1500", "chr1-2000-2500"],
                          "type": ["TF", "TF", "HVG", "Enhancer", "Enhancer", "Enhancer"]})
    feats.to_csv(f"{d}/features.tsv", sep="\t", index=False)
    pd.DataFrame({"feature": ["TF1", "TF2"]}).to_csv(f"{d}/tfs.tsv", sep="\t", index=False)

    def motif(rows, f):                                  # parquet written by R (arrow), as scan_motifs.R does
        pd.DataFrame(rows, columns=["tf", "peak", "method", "motif_ids", "best_score"]).to_csv(f + ".tsv", sep="\t", index=False)
        rc, o = r_eval(f'x <- read.delim("{f}.tsv", colClasses = c(rep("character", 4), "numeric")); arrow::write_parquet(x, "{f}")')
        assert rc == 0, o

    main_core = [("TF1", "chr1-100-600", "JASPAR2024_CORE", "M1", 5), ("TF1", "chr1-1000-1500", "JASPAR2024_CORE", "M1", 5),
                 ("TF2", "chr1-100-600", "JASPAR2024_CORE", "M2", 4), ("TF1", "chr9-1-500", "JASPAR2024_CORE", "M1", 5)]
    general = [("chr1-100-600", "G1", "Genehancer"), ("chr1-2000-2500", "G1", "PCHi-C_high_confidence")]
    for side, core in (("main", main_core), ("seed", seed_rows_core)):
        motif(core, f"{d}/{side}_motifs.parquet")
        rows = [(t, p, m) for t, p, m, _, _ in core] + general + (extra_seed_prior or [] if side == "seed" else [])
        pr = pd.DataFrame(rows, columns=["node_1", "node_2", "method"])
        with gzip.open(f"{d}/{side}_prior.tsv.gz", "wt") as fh:
            pr.to_csv(fh, sep="\t", index=False)
        data = pr[~pr.node_1.str.startswith("chr9") & ~pr.node_2.str.startswith("chr9")]   # chr9 peak: not variable
        with gzip.open(f"{d}/{side}_data.tsv.gz", "wt") as fh:
            data.to_csv(fh, sep="\t", index=False)
        sel = set(feats.feature)
        e = data[data.node_1.isin(sel) & data.node_2.isin(sel)].copy()
        e["a"] = e[["node_1", "node_2"]].min(axis=1); e["b"] = e[["node_1", "node_2"]].max(axis=1)
        pairs = e.groupby(["a", "b"]).method.apply(lambda m: ",".join(sorted(set(m)))).reset_index()
        pairs.columns = ["node_1", "node_2", "sources"]; pairs["n_sources"] = pairs.sources.str.count(",") + 1
        pairs.to_csv(f"{d}/{side}_edges.tsv", sep="\t", index=False)
    feats.to_csv(f"{d}/seed_features.tsv", sep="\t", index=False)


def run_compare_priors(d, logs, seeds=(1,)):
    seeds = list(seeds)
    out = {k: f"{d}/out/{v}" for k, v in dict(table="prior_comparison.tsv", ties="tie_counts.tsv", plan="refit_plan.tsv",
                                               summary="prior_summary.txt").items()}
    os.makedirs(f"{d}/out", exist_ok=True)
    for i, txt in enumerate(logs):
        open(f"{d}/scan_{i}.log", "w").write(txt)
    inp = {"main_motifs": f"{d}/main_motifs.parquet", "main_prior": f"{d}/main_prior.tsv.gz", "main_data": f"{d}/main_data.tsv.gz",
           "main_edges": f"{d}/main_edges.tsv", "main_features": f"{d}/features.tsv", "tfs": f"{d}/tfs.tsv",
           "motifs": [f"{d}/seed_motifs.parquet"] * len(seeds), "prior": [f"{d}/seed_prior.tsv.gz"] * len(seeds),
           "data": [f"{d}/seed_data.tsv.gz"] * len(seeds), "edges": [f"{d}/seed_edges.tsv"] * len(seeds),
           "features": [f"{d}/seed_features.tsv"] * len(seeds), "scan_logs": [f"{d}/scan_{i}.log" for i in range(len(seeds))]}
    rc, log = run_r_rule("seed_compare_priors.R", f"{d}/run", "prior_seed_compare_priors", inp, out,
                         {"seeds": seeds, "ref_seed": 42, "cap_ties": "summit_then_accessibility"})
    return rc, log, out


SEED_CORE = [("TF1", "chr1-100-600", "JASPAR2024_CORE", "M1", 5), ("TF1", "chr1-2000-2500", "JASPAR2024_CORE", "M1", 5),   # p1000 -> p2000
             ("TF2", "chr1-100-600", "JASPAR2024_CORE", "M2", 4), ("TF1", "chr9-1-500", "JASPAR2024_CORE", "M1", 5)]


def test_prior_report_on_a_hand_built_tie_case(tmp_path):
    d = str(tmp_path)
    write_world(d, SEED_CORE)
    rc, log, out = run_compare_priors(d, [scan_log()])
    assert rc == 0, log
    t = _tsv(out["table"])
    row = lambda lv, src="all", et="all": t[(t.level == lv) & (t.source == src) & (t.edge_type == et)].iloc[0]
    # motif rows: TF1 swaps chr1-1000-1500 for chr1-2000-2500 (M1 left 2 peaks to the random step)
    r = row("motif_hits")
    assert (r.n_ref, r.n_seed, r.identical, r.added, r.dropped, r.changed_values) == ("4", "4", "3", "1", "1", "0")
    assert abs(float(r.jaccard) - 3 / 5) < 1e-12 and r.ties_left_to_random == "2" and r.motifs_with_random_ties == "1"
    assert row("motif_hits", "JASPAR2024_CORE").added == "1" and row("motif_hits", "JASPAR2024_CORE").ties_left_to_random == "2"
    # prior over all peaks: 4 motif + 2 general rows; by source and edge type
    r = row("prior_all_peaks")
    assert (r.n_ref, r.identical, r.added, r.dropped) == ("6", "5", "1", "1")
    assert row("prior_all_peaks", "Genehancer").added == "0" and row("prior_all_peaks", "Genehancer").identical == "1"
    # fix S3: a non-motif source has no tie counts (NA, not the JASPAR total); source all = the total
    assert row("prior_all_peaks", "Genehancer").ties_left_to_random == "NA" and row("prior_all_peaks", "PCHi-C_high_confidence").motifs_with_random_ties == "NA"
    assert row("prior_all_peaks").ties_left_to_random == "2"
    assert row("prior_all_peaks", et="TF-enhancer").dropped == "1" and row("prior_all_peaks", et="enhancer-gene").dropped == "0"
    # the data level drops the chr9 rows; among the selected features: (TF1, chr1-1000-1500) -> (TF1, chr1-2000-2500)
    r = row("prior_data"); assert (r.n_ref, r.identical, r.added, r.dropped) == ("5", "4", "1", "1")
    r = row("prior_selected_features")
    assert (r.n_ref, r.n_seed, r.identical, r.added, r.dropped) == ("5", "5", "4", "1", "1")
    assert row("prior_selected_features", "PCHi-C_high_confidence").identical == "1"
    assert row("prior_selected_features", "JASPAR2024_CORE").added == "1"
    r = row("selected_features"); assert (r.n_ref, r.identical, r.added, r.dropped) == ("6", "6", "0", "0")
    plan = _tsv(out["plan"])
    assert plan.refit.tolist() == ["yes"] and plan.pairs_added.tolist() == ["1"] and plan.features_changed.tolist() == ["FALSE"]
    ties = _tsv(out["ties"])
    assert ties[ties.collection == "JASPAR2024_CORE"].left_to_random.tolist() == ["2"]
    assert ties[ties.collection == "JASPAR2024_UNVALIDATED"].motifs_capped.tolist() == ["0"]
    s = open(out["summary"]).read()
    assert "2 tied peak(s) in 1 motif(s) reached it" in s
    assert "seed 1 change 1 of 5 prior pairs among the selected features (what the fit uses) of seed 42 (20.00 %)" in s, s
    # an identical seed: refit no, labelled
    write_world(d, [r for r in [("TF1", "chr1-100-600", "JASPAR2024_CORE", "M1", 5), ("TF1", "chr1-1000-1500", "JASPAR2024_CORE", "M1", 5),
                                 ("TF2", "chr1-100-600", "JASPAR2024_CORE", "M2", 4), ("TF1", "chr9-1-500", "JASPAR2024_CORE", "M1", 5)]])
    rc, log, out = run_compare_priors(d, [scan_log(), scan_log()], seeds=(1, 2))
    assert rc == 0, log
    plan = _tsv(out["plan"])
    assert plan.refit.tolist() == ["no", "no"] and plan.reason.tolist()[0] == "prior identical for seed 1, no refit needed"
    assert "seeds 1, 2 change 0 of 5 prior pairs" in open(out["summary"]).read()


@pytest.mark.parametrize("case", ["non_motif_row", "no_random_motif", "tie_counts_differ", "unreadable_log"])
def test_prior_report_fails_hard_when_not_the_random_step(tmp_path, case):
    d = str(tmp_path)
    if case == "non_motif_row":
        write_world(d, SEED_CORE, extra_seed_prior=[("chr1-1000-1500", "G1", "Genehancer")])
        logs, seeds = [scan_log()], (1,)
    elif case == "no_random_motif":
        write_world(d, SEED_CORE)
        logs, seeds = [scan_log(left_core=0, w403=((("M1", "TF1"), 0),))], (1,)
    elif case == "tie_counts_differ":
        write_world(d, SEED_CORE)
        logs, seeds = [scan_log(), scan_log(left_core=3, w403=((("M1", "TF1"), 3),))], (1, 2)
    else:
        write_world(d, SEED_CORE)
        logs, seeds = ["REPORT nothing\n======== FINISHED in 1 s ========\n"], (1,)
    rc, log, _ = run_compare_priors(d, logs, seeds)
    assert rc != 0 and "[CLEO-E582]" in log, log


# ── 3. the network report on hand-built called networks ───────────────────────────────────────────────────────
def _called(path, rows, stub=None, strict_called=True, extra_col=False):
    cols = ["network", "node_1", "node_2", "type_1", "type_2", "edge_type", "strict"] + (["strict_called"] if strict_called else []) + ["prior", "pcor", "p_nonnull", "lfdr"] + (["qval"] if extra_col else [])
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with gzip.open(path, "wt") as fh:
        if stub:
            fh.write(stub + "\n")
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            n1, n2, et, pc, sc = r
            vals = ["x", n1, n2, "TF", "Enhancer", et, "TRUE" if et != "other" else "FALSE"] + (["TRUE" if sc else "FALSE"] if strict_called else []) + ["FALSE", str(pc), "0.99", "0.01"] + (["0.01"] if extra_col else [])
            fh.write("\t".join(vals) + "\n")


def _call_summary(called_path, mode="global_fdr", n_pairs=6):
    """The call summary next to a called table (call_network.R: one row; E584 reads mode and n_pairs)."""
    pd.DataFrame({"group": ["Grp"], "prior": ["real"], "call": ["fdr0.15"], "mode": [mode], "threshold": [0.15],
                  "network": ["x"], "kind": ["sample"], "n_samples": [1], "k": [""], "n_pairs": [n_pairs]}).to_csv(
        os.path.join(os.path.dirname(called_path), "summary.tsv"), sep="\t", index=False)


def run_compare_networks(d, strict_called=True, bad=None):
    """bad (fix S2, E584): node | columns | mode | n_pairs | not_called = one thing wrong with the s1 pair."""
    ss, main = f"{d}/ss", f"{d}/main05"
    keys = ["Grp|s1|single_s1", "Grp|s2|single_s2"]
    plan = f"{d}/plan.tsv"
    pd.DataFrame({"seed": [1, 2], "ref_seed": [42, 42], "refit": ["yes", "no"], "reason": ["x", "prior identical for seed 2, no refit needed"]}).to_csv(plan, sep="\t", index=False)
    open(f"{d}/prior_summary.txt", "w").write("prior line\n")
    # s1: main AB+ (strict called), AC+, BC- ; seed AB+ (strict called), AC- (flip), CD+ (added); BC dropped
    _called(f"{main}/group/Grp/real/called/fdr0.15/single_s1/called_edges.tsv.gz",
            [("A", "B", "TF-enhancer", 0.3, True), ("A", "C", "enhancer-gene", 0.2, False), ("B", "C", "other", -0.1, False)], strict_called=strict_called)
    _called(f"{ss}/seed_1/05_cleo/group/Grp/real/called/fdr0.15/single_s1/called_edges.tsv.gz",
            [("B", "A", "TF-enhancer", 0.25, True), ("A", "C", "enhancer-gene", -0.2, False), ("C", "D", "TF-enhancer", 0.1, False)], strict_called=strict_called)
    _called(f"{main}/group/Grp/real/called/fdr0.15/single_s2/called_edges.tsv.gz", [("A", "B", "TF-enhancer", 0.3, True)], strict_called=strict_called)
    _called(f"{ss}/seed_1/05_cleo/group/Grp/real/called/fdr0.15/single_s2/called_edges.tsv.gz", [],
            stub="# CLEO WARNING W561: NETWORK NOT BUILT - prior floor (E510): s2, prior arm real (group Grp): numbers. This is NOT \"0 edges called\".",
            strict_called=strict_called)
    seed_c = [f"{ss}/seed_1/05_cleo/group/Grp/real/called/fdr0.15/single_{s}/called_edges.tsv.gz" for s in ("s1", "s2")]
    main_c = [f"{main}/group/Grp/real/called/fdr0.15/single_{s}/called_edges.tsv.gz" for s in ("s1", "s2")]
    pd.DataFrame({"feature": ["A", "B", "C", "D"], "type": ["TF", "Enhancer", "Enhancer", "HVG"]}).to_csv(f"{d}/features.tsv", sep="\t", index=False)
    for f in seed_c + main_c:
        _call_summary(f)
    if bad == "node":          # a called node that is not a selected feature
        _called(seed_c[0], [("B", "A", "TF-enhancer", 0.25, True), ("A", "Z", "enhancer-gene", -0.2, False)], strict_called=strict_called)
    elif bad == "columns":     # same calling mode, other columns
        _called(seed_c[0], [("B", "A", "TF-enhancer", 0.25, True)], strict_called=strict_called, extra_col=True)
    elif bad == "mode":
        _call_summary(seed_c[0], mode="local_p")
    elif bad == "n_pairs":     # the main network was fitted on another feature set (5 features)
        _call_summary(main_c[0], n_pairs=10)
    elif bad == "not_called":  # the reviewer's case: not a called_edges table at all
        with gzip.open(seed_c[0], "wt") as fh:
            fh.write("node_1\tnode_2\tpcor\n")
    inp = {"plan": plan, "prior_table": plan, "ties": plan, "prior_summary": f"{d}/prior_summary.txt",
           "seed_called": seed_c, "seed_summary": [os.path.join(os.path.dirname(f), "summary.tsv") for f in seed_c],
           "main_called": main_c, "main_summary": [os.path.join(os.path.dirname(f), "summary.tsv") for f in main_c],
           "features": f"{d}/features.tsv"}
    out = {"table": f"{d}/out/network_comparison.tsv", "summary": f"{d}/out/seed_sensitivity_summary.txt"}
    os.makedirs(f"{d}/out", exist_ok=True)
    rc, log = run_r_rule("seed_compare_networks.R", f"{d}/run", "prior_seed_compare_networks", inp, out,
                         {"seeds": [1, 2], "ref_seed": 42, "net_keys": keys, "calls": ["fdr0.15"], "ss_root": ss, "main_root": main})
    return rc, log, out


def test_network_report_on_hand_built_networks(tmp_path):
    rc, log, out = run_compare_networks(str(tmp_path))
    assert rc == 0, log
    t = _tsv(out["table"])
    c = t[(t.status == "compared") & (t["sample"] == "s1")]
    full = c[(c.edge_set == "full") & (c.edge_type == "all")].iloc[0]
    assert (full.n_ref, full.n_seed, full.identical, full.sign_flips, full.added, full.dropped) == ("3", "3", "1", "1", "1", "1")
    assert abs(float(full.jaccard) - 1 / 4) < 1e-12                                # same-sign shared / union of pairs
    st = c[(c.edge_set == "strict") & (c.edge_type == "all")].iloc[0]              # strict = strict_called: AB only, both sides
    assert (st.n_ref, st.n_seed, st.identical, st.added, st.dropped) == ("1", "1", "1", "0", "0") and st.jaccard == "1"
    assert "strict_called" in st.note
    te = c[(c.edge_set == "full") & (c.edge_type == "TF-enhancer")].iloc[0]
    assert (te.n_ref, te.n_seed, te.identical, te.added) == ("1", "2", "1", "1")
    stub = t[t["sample"] == "s2"]
    assert len(stub) == 1 and stub.status.iloc[0] == "not_built_prior_floor" and stub.n_ref.iloc[0] == "NA"
    assert "seed network NOT BUILT (CLEO-W561)" in stub.note.iloc[0]
    same = t[t.seed == "2"]
    assert len(same) == 1 and same.status.iloc[0] == "prior_identical_no_refit" and same.note.iloc[0] == "prior identical for seed 2, no refit needed"
    s = open(out["summary"]).read()
    assert "(1 excluded: NOT BUILT, W561)" in s and "seed 2: prior identical for seed 2, no refit needed" in s and "prior line" in s


def test_network_report_requires_strict_called_in_global_fdr(tmp_path):
    rc, log, _ = run_compare_networks(str(tmp_path), strict_called=False)
    assert rc != 0 and "[CLEO-E562]" in log, log


@pytest.mark.parametrize("bad,detail", [("node", "not among the selected features"), ("columns", "different columns"),
                                        ("mode", "different calling modes"), ("n_pairs", "not on the main run's feature set"),
                                        ("not_called", "different columns")])
def test_network_report_e584(tmp_path, bad, detail):
    """Fix S2 / S3: E584 checks what it promises (calling mode, columns, feature set)."""
    rc, log, _ = run_compare_networks(str(tmp_path), bad=bad)
    assert rc != 0 and "[CLEO-E584]" in log and detail in log, log


def test_prior_report_w580_when_the_feature_set_would_change(tmp_path):
    """Fix S3: W580 when a seed's feature selection keeps other features (the network check keeps the main set)."""
    d = str(tmp_path)
    write_world(d, SEED_CORE)
    f = pd.read_csv(f"{d}/seed_features.tsv", sep="\t")
    f[f.feature != "chr1-2000-2500"].to_csv(f"{d}/seed_features.tsv", sep="\t", index=False)
    rc, log, out = run_compare_priors(d, [scan_log()])
    assert rc == 0, log
    assert "[CLEO-W580]" in log, log
    assert _tsv(out["plan"]).features_changed.tolist() == ["TRUE"]
    assert "The feature selection would change with seed(s) 1 (CLEO-W580" in open(out["summary"]).read()


# ── 4. the real rules under Snakemake (synthetic motif world) ─────────────────────────────────────────────────
MINI = '''
import os, sys
import pandas as pd
configfile: "config.yaml"
OUTPUT_DIR = "output"
def RES(r): return os.path.join("output", "results", r)
def LOG(r): return os.path.join("output", "logs", r)
def BENCH(r): return os.path.join("output", "benchmarks", r)
def cleo_fail(code, detail=""):
    from snakemake.exceptions import WorkflowError
    raise WorkflowError(f"[CLEO-{{code}}] {{detail}}")
RESOURCE_MANIFEST = {{"jaspar2024_core_pwm": {{"file": "core.rds"}}, "jaspar2024_unvalidated_pwm": {{"file": "unval.rds"}},
                     "tss_annotation_hg38": {{"file": "tss.tsv.gz", "md5_unzipped": "x"}}, "encode_ccres_grch38": {{"file": "c.bed.gz", "md5_unzipped": "x"}},
                     "refseq_gtf_hg38": {{"file": "g.gtf.gz", "md5": "x"}}, "lambert2018_tfs": {{"file": "l.csv", "md5": "x"}}}}
def resource(rid): return os.path.join("cache", RESOURCE_MANIFEST[rid]["file"])
SAMPLES = ["S1", "S2"]; GROUPS = ["G"]; SAMPLES_IN_GROUP = {{"G": ["S1", "S2"]}}
def metacell_multiome(s): return os.path.join("mc", f"{{s}}.h5mu")
def peak_set(): return "peaks.bed"
FT = config["features"]; CL = config["cleo"]; CALLING = CL["calling"]; ARMS = ["real", "identity"]
CALLS = {{"perm0.15": ("perm_noprior", 0.15)}} if CALLING["mode"] == "perm_noprior" else {{"fdr0.15": ("global_fdr", 0.15)}}
include: "{r04}"
include: "{rss}"
rule main_prepare_real_prior:      # = cleo_prepare_real_prior (05_cleo.smk), the real script
    input: prior=RES("04_prior/global/prior_network.data.tsv.gz"), features=RES("05_cleo/global/features/selected_features.tsv")
    output: RES("05_cleo/global/prior/real/prior_edges.tsv")
    log: LOG("05_cleo/global/prior/real/cleo_prepare_real_prior.log")
    script: "{prep}"
'''


@pytest.fixture(scope="module")
def mini_world(tmp_path_factory, motif_inputs):
    import shutil

    mi = motif_inputs
    d = tmp_path_factory.mktemp("seedworld")
    run = d / "run"
    for sub in ("cache", "mc", "output/results/03_features/global", "output/results/04_prior/global", "output/results/05_cleo/global/features"):
        (run / sub).mkdir(parents=True, exist_ok=True)
    shutil.copy(mi["core"], run / "cache" / "core.rds"); shutil.copy(mi["unval"], run / "cache" / "unval.rds")
    for i, f in enumerate(mi["mc"]):
        shutil.copy(f, run / "mc" / f"S{i + 1}.h5mu")
    open(run / "cache" / "tss.tsv.gz", "w").close()
    peaks = mi["peak_df"]
    peaks.to_csv(run / "output/results/03_features/global/variable_peaks.tsv", sep="\t", index=False)
    peaks[["chr", "start0", "end", "feature"]].to_csv(run / "peaks.bed", sep="\t", header=False, index=False)
    genes = ["EBOXTF", "GATA1", "FOS", "JUN", "ZNFX", "G1"]
    pd.DataFrame({"feature": genes}).to_csv(run / "output/results/03_features/global/variable_genes.tsv", sep="\t", index=False)
    pd.DataFrame({"feature": genes[:5]}).to_csv(run / "output/results/04_prior/global/tfs.tsv", sep="\t", index=False)
    r = subprocess.run(["Rscript", "-e", f'arrow::write_parquet(data.frame(node_1 = "chr1-5000000-5000100", node_2 = "G1", method = "Genehancer"), "{run}/general.parquet")'],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    feats = pd.DataFrame({"feature": genes + list(peaks.feature),
                          "type": ["TF"] * 5 + ["HVG"] + ["Enhancer"] * len(peaks)})
    feats.to_csv(run / "output/results/05_cleo/global/features/selected_features.tsv", sep="\t", index=False)
    cfg = yaml.safe_load(open(os.path.join(REPO, ".test", "config", "config.yaml")))
    cfg["prior"]["source"] = "user"; cfg["prior"]["user_parquet"] = "general.parquet"; cfg["prior"]["tss_layer"] = {"enabled": False}
    # cap_ties random: in this small world summit distance + accessibility settle every tie, so the default mode never
    # reaches the random step; "random" makes every seed matter (the default mode's random step: test 1 and the Skin runs)
    cfg["prior"]["motifs"].update({"p_cutoff": 1e-3, "max_peak_fraction": 0.02, "cap_ties": "random"})
    cfg["prior"]["seed_sensitivity"] = {"enabled": True, "seeds": [42, 1, 2, 3]}
    cfg["cleo"]["calling"]["mode"] = "global_fdr"   # the refit world; perm_noprior: test_perm_* below
    cfg["organism"] = "hg38"; cfg["seed"] = 42
    yaml.safe_dump(cfg, open(run / "config.yaml", "w"), sort_keys=False, allow_unicode=True)
    (run / "Snakefile").write_text(MINI.format(r04=os.path.join(REPO, "workflow", "rules", "04_prior.smk"),
                                               rss=os.path.join(REPO, "workflow", "rules", "04_prior_seed_sensitivity.smk"),
                                               prep=os.path.join(REPO, "workflow", "scripts", "05_cleo", "prepare_real_prior.R")))
    return run


def _smk(run, *args):
    p = subprocess.run(SMK + ["-s", str(run / "Snakefile"), "-d", str(run)] + list(args), capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def _snapshot(run):
    out = {}
    for root, _, files in os.walk(run / "output"):
        if "seed_sensitivity" in root:
            continue
        for f in files:
            p = os.path.join(root, f)
            out[p] = (os.stat(p).st_mtime_ns, hashlib.md5(open(p, "rb").read()).hexdigest())
    return out


SIDE_RULES = ["prior_seed_scan_motifs", "prior_seed_build_network", "prior_seed_restrict_to_data", "prior_seed_prepare_real_prior",
              "prior_seed_compare_priors"]


def test_side_target_real_rules(mini_world):
    run = mini_world
    main_t = ["output/results/04_prior/global/prior_network.data.tsv.gz", "output/results/05_cleo/global/prior/real/prior_edges.tsv"]
    rc, out = _smk(run, *main_t, "--cores", "2", "--rerun-triggers", "mtime", "--allowed-rules", "prior_scan_motifs",
                   "prior_build_network", "prior_restrict_to_data", "main_prepare_real_prior")
    assert rc == 0, out[-4000:]
    scan_log = open(run / "output/logs/04_prior/global/prior_scan_motifs.log").read()
    assert "left to random" in scan_log and "cap ties: random" in scan_log
    before = _snapshot(run)
    # the side files of every seed: selected features = the main ones (select_features.R needs module 03's pct columns
    # and the TSS table, which this synthetic world does not have; it is covered by the Skin run, dev note)
    for s in (42, 1, 2, 3):
        f = run / f"output/results/04_prior/seed_sensitivity/seed_{s}/05_cleo/global/features/selected_features.tsv"
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_bytes((run / "output/results/05_cleo/global/features/selected_features.tsv").read_bytes())
    rc, out = _smk(run, "output/results/04_prior/seed_sensitivity/prior_comparison.tsv", "--cores", "2", "--rerun-triggers", "mtime",
                   "--allowed-rules", *SIDE_RULES)
    assert rc == 0, out[-4000:]
    planned = set(l.split()[1].rstrip(":") for l in out.splitlines() if l.startswith(("rule ", "checkpoint ", "localrule ")))
    assert planned <= set(SIDE_RULES), planned
    # nothing of the main run was rewritten or touched (md5 + mtime), and the main plan is unchanged
    assert _snapshot(run) == before
    rc, out = _smk(run, *main_t, "-n", "--rerun-triggers", "mtime", "--allowed-rules", "prior_scan_motifs", "prior_build_network",
                   "prior_restrict_to_data", "main_prepare_real_prior")
    assert rc == 0 and "Nothing to be done" in out, out[-2000:]
    # seed 42 in the side target = the main prior, byte for byte
    ss = run / "output/results/04_prior/seed_sensitivity/seed_42"
    for side, main in (("04_prior/motif_hits.parquet", "04_prior/global/motif_hits.parquet"),
                       ("04_prior/prior_network.tsv.gz", "04_prior/global/prior_network.tsv.gz"),
                       ("04_prior/prior_network.data.tsv.gz", "04_prior/global/prior_network.data.tsv.gz"),
                       ("05_cleo/global/prior/real/prior_edges.tsv", "05_cleo/global/prior/real/prior_edges.tsv")):
        assert (ss / side).read_bytes() == (run / "output/results" / main).read_bytes(), side
    # the report: seed 42 identical everywhere; the others vs a recount from the files
    t = _tsv(run / "output/results/04_prior/seed_sensitivity/prior_comparison.tsv")
    allrow = t[(t.source == "all") & (t.edge_type == "all")]
    s42 = allrow[allrow.seed == "42"]
    assert (s42.added == "0").all() and (s42.dropped == "0").all() and (s42.changed_values == "0").all()
    rd = lambda p: subprocess.run(["Rscript", "-e", f'x <- as.data.frame(arrow::read_parquet("{p}")); write.table(x, stdout(), sep = "\\t", quote = FALSE, row.names = FALSE)'],
                                  capture_output=True, text=True).stdout
    import io
    main_m = pd.read_csv(io.StringIO(rd(run / "output/results/04_prior/global/motif_hits.parquet")), sep="\t", dtype=str)
    key = lambda d: set(d.tf + "|" + d.peak + "|" + d.method)
    any_change = False
    for s in (1, 2, 3):
        sm = pd.read_csv(io.StringIO(rd(run / f"output/results/04_prior/seed_sensitivity/seed_{s}/04_prior/motif_hits.parquet")), sep="\t", dtype=str)
        r = allrow[(allrow.seed == str(s)) & (allrow.level == "motif_hits")].iloc[0]
        assert int(r.added) == len(key(sm) - key(main_m)) and int(r.dropped) == len(key(main_m) - key(sm)) and int(r.identical) == len(key(sm) & key(main_m))
        any_change |= int(r.added) > 0
        # only motif rows (JASPAR) may differ
        nm = t[(t.seed == str(s)) & t.source.isin(["Genehancer"])]
        assert (nm.added == "0").all() and (nm.dropped == "0").all()
    assert any_change, "the synthetic world should reach the random step for at least one seed"
    ties = _tsv(run / "output/results/04_prior/seed_sensitivity/tie_counts.tsv")
    assert ties.groupby("collection").left_to_random.nunique().eq(1).all()
    assert int(ties[ties.collection == "JASPAR2024_CORE"].left_to_random.iloc[0]) > 0


# ── 5. config + DAG-time errors ───────────────────────────────────────────────────────────────────────────────
def test_configs_and_skin_overlays():
    for p in ("config/config.yaml", ".test/config/config.yaml"):
        c = yaml.safe_load(open(os.path.join(REPO, p)))
        assert c["prior"]["seed_sensitivity"] == {"enabled": True, "seeds": [1, 2, 3]}, p
        assert c["seed"] == 42, p
    for p in ("tests/reproduction/module04/skin_prior_run.yaml", "tests/reproduction/module03/skin_features_run.yaml"):
        assert yaml.safe_load(open(os.path.join(REPO, p)))["prior"]["seed_sensitivity"]["enabled"] is False, p
    import jsonschema
    schema = yaml.safe_load(open(os.path.join(REPO, "workflow", "schemas", "config.schema.yaml")))
    c = yaml.safe_load(open(os.path.join(REPO, "config", "config.yaml")))
    c["prior"]["seed_sensitivity"]["seeds"] = [1, 1]
    with pytest.raises(jsonschema.ValidationError):
        jsonschema.validate(c, schema)


@pytest.mark.parametrize("case,code", [("disabled", "E580"), ("legacy_order", "E581"), ("missing_main", "E583")])
def test_dag_time_errors(mini_world, tmp_path, case, code):
    import shutil

    run = tmp_path / "run"
    shutil.copytree(mini_world, run, symlinks=True)
    shutil.rmtree(run / "output/results/04_prior/seed_sensitivity", ignore_errors=True)
    cfg = yaml.safe_load(open(run / "config.yaml"))
    if case == "disabled":
        cfg["prior"]["seed_sensitivity"]["enabled"] = False
    elif case == "legacy_order":
        cfg["prior"]["motifs"]["cap_ties"] = "legacy_order"
    else:
        os.remove(run / "output/results/03_features/global/variable_peaks.tsv")
    yaml.safe_dump(cfg, open(run / "config.yaml", "w"), sort_keys=False, allow_unicode=True)
    rc, out = _smk(run, "output/results/04_prior/seed_sensitivity/prior_comparison.tsv", "-n", "--allowed-rules", *SIDE_RULES)
    assert rc != 0 and f"[CLEO-{code}]" in out, out[-3000:]


# ── 6. cleo.calling.mode perm_noprior: the prior part runs; only a refit stops (E580) ──────────
MAIN_T = ["output/results/04_prior/global/prior_network.data.tsv.gz", "output/results/05_cleo/global/prior/real/prior_edges.tsv"]
MAIN_RULES = ["prior_scan_motifs", "prior_build_network", "prior_restrict_to_data", "main_prepare_real_prior"]
NET_T = "output/results/04_prior/seed_sensitivity/network_comparison.tsv"
REFIT_RULES = ["prior_seed_tune_ridge", "prior_seed_build_sample_network", "prior_seed_call_network"]


def _mode_world(mini_world, tmp_path, mode, seeds):
    """A copy of the mini world with the main prior built, the given calling mode and extra seeds, and the side
    selected features of every seed = the main ones (as in test_side_target_real_rules)."""
    import shutil

    run = tmp_path / "run"
    shutil.copytree(mini_world, run, symlinks=True)
    shutil.rmtree(run / "output/results/04_prior/seed_sensitivity", ignore_errors=True)
    shutil.rmtree(run / "output/logs/04_prior/seed_sensitivity", ignore_errors=True)
    cfg = yaml.safe_load(open(run / "config.yaml"))
    cfg["cleo"]["calling"]["mode"] = mode
    cfg["prior"]["seed_sensitivity"]["seeds"] = list(seeds)
    yaml.safe_dump(cfg, open(run / "config.yaml", "w"), sort_keys=False, allow_unicode=True)
    rc, out = _smk(run, *MAIN_T, "--cores", "2", "--rerun-triggers", "mtime", "--allowed-rules", *MAIN_RULES)
    assert rc == 0, out[-4000:]
    for s in seeds:
        f = run / f"output/results/04_prior/seed_sensitivity/seed_{s}/05_cleo/global/features/selected_features.tsv"
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_bytes((run / "output/results/05_cleo/global/features/selected_features.tsv").read_bytes())
    return run


def _set_mode(run, mode):
    cfg = yaml.safe_load(open(run / "config.yaml"))
    cfg["cleo"]["calling"]["mode"] = mode
    yaml.safe_dump(cfg, open(run / "config.yaml", "w"), sort_keys=False, allow_unicode=True)


def test_perm_identical_prior_runs_and_labels(mini_world, tmp_path):
    """perm_noprior, a seed whose prior is identical (the run's own seed 42): the whole side check runs (no E580), and
    the network table has the labelled row; no refit rule is planned."""
    run = _mode_world(mini_world, tmp_path, "perm_noprior", [42])
    rc, out = _smk(run, NET_T, "--cores", "2", "--rerun-triggers", "mtime", "--allowed-rules", *SIDE_RULES,
                   "prior_seed_compare_networks")
    assert rc == 0, out[-4000:]
    assert not any(r in out for r in REFIT_RULES), out[-3000:]
    plan = _tsv(run / "output/results/04_prior/seed_sensitivity/refit_plan.tsv")
    assert plan.refit.tolist() == ["no"]
    t = _tsv(run / NET_T)
    assert len(t) == 1 and t.status.iloc[0] == "prior_identical_no_refit"
    assert t.note.iloc[0] == "prior identical for seed 42, no refit needed"
    assert "seed 42: prior identical for seed 42, no refit needed" in open(
        run / "output/results/04_prior/seed_sensitivity/seed_sensitivity_summary.txt").read()


def test_perm_changed_prior_stops_at_the_refit_and_global_fdr_unchanged(mini_world, tmp_path):
    """perm_noprior, seeds that change the prior: the prior part runs (checkpoint written), then E580 at the refit
    (no fallback to global_fdr; a refit target requested directly: E580 too). The same world in global_fdr plans the
    refit as before (no E580)."""
    run = _mode_world(mini_world, tmp_path, "perm_noprior", [42, 1, 2, 3])
    rc, out = _smk(run, NET_T, "--cores", "2", "--rerun-triggers", "mtime", "--allowed-rules", *SIDE_RULES,
                   "prior_seed_compare_networks", *REFIT_RULES)
    assert rc != 0 and "[CLEO-E580]" in out and "changes the prior; the perm-mode network refit is not implemented yet" in out, out[-4000:]
    ss = run / "output/results/04_prior/seed_sensitivity"
    plan = _tsv(ss / "refit_plan.tsv")
    changed = [int(x) for x in plan.loc[plan.refit == "yes", "seed"]]
    assert changed and 42 not in changed
    assert f"seed {changed[0]} changes the prior" in out
    assert (ss / "prior_comparison.tsv").exists() and not (ss / "network_comparison.tsv").exists()
    assert not any((ss / f"seed_{n}" / "05_cleo" / "group").exists() for n in changed)   # nothing refitted
    # the prior part = global_fdr's (the mini world's own side run, when test_side_target_real_rules ran first)
    ref = mini_world / "output/results/04_prior/seed_sensitivity/prior_comparison.tsv"
    if ref.exists():
        assert (ss / "prior_comparison.tsv").read_bytes() == ref.read_bytes()
    # a refit rule requested directly
    tgt = f"output/results/04_prior/seed_sensitivity/seed_{changed[0]}/05_cleo/group/G/real/ridge/S1.ridge.tsv"
    rc, out = _smk(run, tgt, "-n", "--allowed-rules", "prior_seed_tune_ridge")
    assert rc != 0 and "[CLEO-E580]" in out and "perm-mode network refit is not implemented yet" in out, out[-3000:]
    # global_fdr: unchanged (the refit is planned; placeholders stand for the finished main run's module 05 files)
    _set_mode(run, "global_fdr")
    r05 = run / "output/results/05_cleo"
    for f in [r05 / "sample/S1/S1.feature_matrix.parquet", r05 / "sample/S2/S2.feature_matrix.parquet",
              r05 / "group/G/real/calibration/prior_strength.yaml"] + \
             [r05 / f"group/G/real/called/fdr0.15/single_{s}/{n}" for s in ("S1", "S2") for n in ("called_edges.tsv.gz", "summary.tsv")]:
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text("placeholder\n")
    rc, out = _smk(run, NET_T, "-n", "--rerun-triggers", "mtime", "--allowed-rules", *SIDE_RULES,
                   "prior_seed_compare_networks", *REFIT_RULES)
    assert rc == 0 and "CLEO-E580" not in out, out[-4000:]
    for r in REFIT_RULES + ["prior_seed_compare_networks"]:
        assert f"rule {r}:" in out or f"rule {r}" in out, (r, out[-3000:])
