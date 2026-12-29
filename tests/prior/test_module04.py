"""Module 04 (prior) unit tests: the REAL scripts in workflow/scripts/04_prior on small synthetic inputs.
Run from the repo root:  <venv>/bin/python -m pytest tests/prior -q      (venv: Snakemake 8.20.5; Rscript with
TFBSTools, motifmatchr, BSgenome.Hsapiens.UCSC.hg38, GenomicRanges, rtracklayer, arrow, data.table, yaml, valr;
set CLEO_RSCRIPT to use another R).
Covers: the cap tie modes keep_all / random / legacy_order (+ W403, input-order independence), the coordinate reading,
motif -> gene mapping (dimers, mouse names), the TF rule + extra_tfs + W402 / E408, the restriction rule,
region -> peak mapping = valr::bed_intersect (half-open, touching intervals), the TSS±25kb layer (window edges, both
strands, dedupe) and the general prior's TSS rows being replaced, the general-prior builder with and without
GeneHancer (all connected genes kept; rtracklayer keeps one), E406 / E407.
"""
import os
import random
import subprocess
import textwrap

import pandas as pd
import pytest

from prior_helpers import PRIOR, REPO, RSCRIPT, md5_plain, r_eval, run_r_rule, write_atac_h5mu

BUILDER = os.path.join(PRIOR, "builders", "build_general_prior.R")


def read_tsv(p):
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False, na_filter=False)


def read_parquet_r(path, out_tsv):
    rc, out = r_eval(f'x <- as.data.frame(arrow::read_parquet("{path}")); utils::write.table(x, "{out_tsv}", sep = "\\t", quote = FALSE, row.names = FALSE, na = "NA")')
    assert rc == 0, out
    return read_tsv(out_tsv)


# ── synthetic PWMs (TFBSTools) + peaks on real hg38 sequence ────────────────────────────────────────────────────
PWM_R = textwrap.dedent("""
    suppressPackageStartupMessages(library(TFBSTools))
    mk <- function(id, name, seq, sp = "Homo sapiens") {
      b <- strsplit(seq, "")[[1]]
      m <- sapply(b, function(x) as.integer((c("A", "C", "G", "T") == x) * 97 + 1)); rownames(m) <- c("A", "C", "G", "T"); colnames(m) <- NULL
      PFMatrix(ID = id, name = name, profileMatrix = m, tags = list(species = sp))
    }
    core <- toPWM(do.call(PFMatrixList, list(mk("MA0001.1", "EBOXTF", "CAGCTG"), mk("MA0002.1", "Gata1", "AGATAA", "Mus musculus"),
                                              mk("MA0003.1", "FOS::JUN", "TGACTCA"))))
    names(core) <- ID(core); saveRDS(core, "{core}")
    un <- toPWM(do.call(PFMatrixList, list(mk("UN0001.1", "ZNFX", "CCAATCA"), mk("UN0002.1", "EBOXTF", "CAGCTG"),
                                            mk("UN0003.1", "A::B", "TTGCAA"), mk("UN0004.1", "PLANTY", "ACGTAC", "Arabidopsis thaliana"))))
    names(un) <- ID(un); saveRDS(un, "{unval}")
    """)


@pytest.fixture(scope="module")
def motif_inputs(tmp_path_factory):
    d = tmp_path_factory.mktemp("motif")
    core, unval = str(d / "core.rds"), str(d / "unval.rds")
    p = subprocess.run([RSCRIPT, "-e", PWM_R.replace("{core}", core).replace("{unval}", unval)], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    # 120 peaks of 500 bp on chr2 and chr1 (unsorted in the file: chr2 first), real hg38 sequence
    rows = []
    for i in range(60):
        for ch in ("chr2", "chr1"):
            s0 = 5_000_000 + i * 20_000
            rows.append((f"{ch}_{s0 + 1}_{s0 + 500}", ch, s0, s0 + 500))
    peaks = pd.DataFrame(rows, columns=["feature", "chr", "start0", "end"])
    pf = str(d / "variable_peaks.tsv")
    peaks.to_csv(pf, sep="\t", index=False)
    # two samples' metacell objects with all 120 peaks + 30 other peaks; accessibility = a few levels so that some
    # ties survive the summit step and are decided by accessibility, some only at random
    import numpy as np
    rng = np.random.default_rng(42)
    allp = list(peaks.feature) + [f"chr3_{i}_{i + 500}" for i in range(30)]
    mcs = []
    for smp, n in (("S1", 8), ("S2", 5)):
        lvl = np.array([(i % 3) for i in range(len(allp))])               # 3 accessibility levels
        cnt = rng.poisson(1 + 3 * lvl, size=(n, len(allp)))
        f = str(d / f"{smp}.h5mu"); write_atac_h5mu(f, cnt, allp, [f"{smp}_mc{i}" for i in range(n)]); mcs.append(f)
    return {"dir": str(d), "core": core, "unval": unval, "peaks": pf, "peak_df": peaks, "mc": mcs}


MODES = ("summit_then_accessibility", "random", "keep_all", "legacy_order")


def motif_params(cap_ties, legacy=False, max_frac=0.02, p=1e-3):
    return {"motifs": {"p_cutoff": p, "centre_window_bp": 150, "max_peak_fraction": max_frac, "cap_ties": cap_ties,
                       "legacy_coordinates": legacy,
                       "unvalidated": {"use": True, "species": ["Homo sapiens", "Mus musculus"], "keep_dimers": False,
                                       "only_genes_without_core": True}},
            "core_fingerprint": "TODO", "unval_fingerprint": "TODO", "organism": "hg38", "seed": 42}


def scan(mi, tmp, cap_ties, peaks=None, **kw):
    out = os.path.join(tmp, f"hits_{cap_ties}_{len(os.listdir(tmp))}.parquet")
    inp = {"peaks": peaks or mi["peaks"], "core": mi["core"], "unval": mi["unval"]}
    if cap_ties == "summit_then_accessibility":
        inp["mc"] = mi["mc"]
    rc, log = run_r_rule("scan_motifs.R", tmp, "prior_scan_motifs", inp, [out], motif_params(cap_ties, **kw))
    assert rc == 0, log
    return read_parquet_r(out, out + ".tsv"), log


@pytest.fixture(scope="module")
def scans(motif_inputs, tmp_path_factory):
    tmp = str(tmp_path_factory.mktemp("scans"))
    return {m: scan(motif_inputs, tmp, m) for m in MODES}


def test_cap_modes_on_the_real_scan(scans, motif_inputs):
    n_keep = 3                                                     # ceiling(0.02 x 120)
    sa, rd, ka, lo = (scans[m][0] for m in MODES)
    for log in (s[1] for s in scans.values()):
        assert "[CLEO-W403]" in log                                # the exact-consensus motifs tie at the cut
        assert "resolved by summit distance" in log and "effectively uncapped" in log and "tie totals" in log
    assert "metacells | median" in scans["summit_then_accessibility"][1]          # accessibility from the 13 metacells
    assert "13 metacells" in scans["summit_then_accessibility"][1]
    e = {m: set(d.loc[(d.method == "JASPAR2024_CORE") & (d.tf == "EBOXTF"), "peak"]) for m, d in zip(MODES, (sa, rd, ka, lo))}
    for m in ("summit_then_accessibility", "random", "legacy_order"):
        assert len(e[m]) == n_keep, m                              # exactly the 10 % slots (one motif per gene)
        assert e[m] <= e["keep_all"], m
    assert len(e["keep_all"]) > n_keep                             # keep_all keeps every tied peak
    # legacy_order = the first n_keep hit peaks in GENOMIC order (chr1 before chr2, then start), single score
    order = sorted(e["keep_all"], key=lambda p: (0 if p.startswith("chr1_") else 1, int(p.split("_")[1])))
    assert sorted(e["legacy_order"]) == sorted(order[:n_keep])
    assert all(p.startswith("chr1_") for p in e["legacy_order"])   # the chromosome bias of legacy_order (review R1)


def test_cap_modes_do_not_depend_on_the_input_order(scans, motif_inputs, tmp_path):
    shuffled = motif_inputs["peak_df"].sample(frac=1, random_state=7)
    pf = str(tmp_path / "shuffled.tsv")
    shuffled.to_csv(pf, sep="\t", index=False)
    for m in MODES:
        os.makedirs(str(tmp_path / m), exist_ok=True)
        d, _ = scan(motif_inputs, str(tmp_path / m), m, peaks=pf)
        assert d.equals(scans[m][0]), m


def test_random_modes_are_seeded(motif_inputs, tmp_path, scans):
    for m in ("summit_then_accessibility", "random"):
        os.makedirs(str(tmp_path / m), exist_ok=True)
        d, _ = scan(motif_inputs, str(tmp_path / m), m)
        assert d.equals(scans[m][0]), m


def test_motif_to_gene_mapping_and_unvalidated_filters(scans):
    d, log = scans["summit_then_accessibility"]
    core = set(d.loc[d.method == "JASPAR2024_CORE", "tf"])
    assert {"FOS", "JUN", "GATA1"} <= core and "Gata1" not in core and "FOS::JUN" not in core   # upper-case, dimers split
    un = set(d.loc[d.method == "JASPAR2024_UNVALIDATED", "tf"])
    assert "EBOXTF" not in un                       # has a CORE motif (only_genes_without_core)
    assert "A" not in un and "B" not in un         # dimer dropped (keep_dimers false)
    assert "PLANTY" not in un                       # species filter
    assert "4 -> 2" in log                          # UNVALIDATED motifs after species/dimer filters


def test_coordinate_reading(motif_inputs, tmp_path):
    rc, out = r_eval(textwrap.dedent("""
        g0 <- cleo_peak_granges("chr1", 100, 600, FALSE); g1 <- cleo_peak_granges("chr1", 100, 600, TRUE)
        stopifnot(start(g0) == 101, end(g0) == 600, width(g0) == 500)      # BED [100, 600) = bases 101..600
        stopifnot(start(g1) == 100, width(g1) == 501)                       # Skin's reading (P4-5 legacy)
        cat("OK\\n")"""))
    assert rc == 0 and "OK" in out, out
    _, log = scan(motif_inputs, str(tmp_path), "keep_all", legacy=True)
    assert "median width 501" in log and "LEGACY" in log
    assert "all scanned peaks are 501 bp wide" in log


def test_cap_function_modes_directly():
    rc, out = r_eval(textwrap.dedent("""
        # motif A: 10 hits, scores 5 5 5 4 4 4 4 4 3 3 on peaks 1..10 of 20; cap 0.25 -> keep 5: 3 above the cut, 5 tied for 2
        df <- data.frame(motif = c(rep("A", 10), rep("B", 3)), peak = c(1:10, 1:3), score = c(5, 5, 5, 4, 4, 4, 4, 4, 3, 3, 1, 2, 3), dist = 0)
        nm <- sprintf("p%02d", 1:20)
        ka <- cleo_cap_motifs(df, 20, 0.25, "keep_all", nm); lo <- cleo_cap_motifs(df, 20, 0.25, "legacy_order", nm)
        rd <- cleo_cap_motifs(df, 20, 0.25, "random", nm, seed = 42)
        stopifnot(sum(ka$df$motif == "A") == 8, sum(lo$df$motif == "A") == 5, sum(rd$df$motif == "A") == 5)
        stopifnot(identical(sort(lo$df$peak[lo$df$motif == "A"]), 1:5))          # first tied rows in df order
        stopifnot(all(1:3 %in% rd$df$peak[rd$df$motif == "A"]))                     # all above the cut kept
        t <- ka$table; stopifnot(nrow(t) == 1, t$n_hits == 10, t$cut_score == 4, t$n_tied == 5, t$n_kept == 8, t$cut_in_tie)
        stopifnot(sum(ka$df$motif == "B") == 3)                                       # under the cap: untouched
        # random among ties = the same PEAK NAMES whatever the peak numbering
        perm <- sample(20); df2 <- df; df2$peak <- match(df$peak, perm); nm2 <- nm[perm]
        r2 <- cleo_cap_motifs(df2, 20, 0.25, "random", nm2, seed = 42)
        stopifnot(identical(sort(nm[rd$df$peak[rd$df$motif == "A"]]), sort(nm2[r2$df$peak[r2$df$motif == "A"]])))
        # distinct scores: all modes agree, no tie
        d3 <- data.frame(motif = "C", peak = 1:10, score = 10:1, dist = 0)
        k3 <- lapply(c("keep_all", "random", "legacy_order", "summit_then_accessibility"), function(m) cleo_cap_motifs(d3, 20, 0.25, m, nm, access = rep(1, 20)))
        stopifnot(all(sapply(k3, function(k) identical(sort(k$df$peak), 1:5))), !k3[[1]]$table$cut_in_tie)
        # summit_then_accessibility: 5 tied (score 4) peaks 4..8 for 2 places. dist: p4 10, p5 10, p6 10, p7 50, p8 60 ->
        # summit step drops p7, p8 (2 resolved), 3 still tied for 2 places; accessibility p4 0.9, p5 0.5, p6 0.5 -> p4
        # kept (1 resolved), p5/p6 tied for 1 place -> random (2 left to random)
        df$dist <- 0; df$dist[df$motif == "A"] <- c(0, 0, 0, 10, 10, 10, 50, 60, 0, 0)
        acc <- rep(0.1, 20); acc[4:6] <- c(0.9, 0.5, 0.5)
        sa <- cleo_cap_motifs(df, 20, 0.25, "summit_then_accessibility", nm, seed = 42, access = acc)
        ka2 <- sa$df$peak[sa$df$motif == "A"]
        stopifnot(length(ka2) == 5, all(c(1:4) %in% ka2), sum(c(5, 6) %in% ka2) == 1, !any(c(7, 8) %in% ka2))
        t2 <- sa$table; stopifnot(t2$n_tied == 5, t2$n_by_summit == 2, t2$n_by_accessibility == 1, t2$n_random == 2, t2$n_kept == 5)
        # summit alone decides when distances differ enough: no accessibility / random needed
        df3 <- df; df3$dist[df3$motif == "A"] <- c(0, 0, 0, 1, 2, 30, 40, 50, 0, 0)
        s3 <- cleo_cap_motifs(df3, 20, 0.25, "summit_then_accessibility", nm, access = acc)
        stopifnot(setequal(s3$df$peak[s3$df$motif == "A"], 1:5), s3$table$n_by_summit == 5, s3$table$n_random == 0)
        # independent of peak numbering (same names, permuted indices)
        df4 <- df; df4$peak <- match(df$peak, perm); acc4 <- acc[perm]
        s4 <- cleo_cap_motifs(df4, 20, 0.25, "summit_then_accessibility", nm2, seed = 42, access = acc4)
        stopifnot(identical(sort(nm[ka2]), sort(nm2[s4$df$peak[s4$df$motif == "A"]])))
        # max_frac 0 = off
        stopifnot(nrow(cleo_cap_motifs(df, 20, 0, "keep_all", nm)$df) == nrow(df))
        cat("OK\\n")"""))
    assert rc == 0 and "OK" in out, out


# ── TF rule ─────────────────────────────────────────────────────────────────────────────────────────────
@pytest.fixture(scope="module")
def tf_inputs(tmp_path_factory, motif_inputs):
    d = tmp_path_factory.mktemp("tf")
    lam = pd.DataFrame({"Ensembl ID": [f"ENSG{i}" for i in range(7)],
                        "HGNC symbol": ["GATA1", "FOS", "MYC", "GRHL3", "EBOXTF", "NOTVAR", ""],
                        "DBD": ["GATA", "bZIP", "bHLH", "CP2", "bHLH", "x", "y"], "Is TF?": ["Yes", "Yes", "Yes", "Yes", "No", "Yes", "Yes"],
                        "TF assessment": ["Known motif"] * 7})
    lp = str(d / "lambert.csv"); lam.to_csv(lp, index=False)
    gp = str(d / "genes.tsv")
    pd.DataFrame({"feature": ["Gata1", "FOS", "MYC", "GRHL3", "EBOXTF", "ACTB"]}).to_csv(gp, sep="\t", index=False)
    return {"dir": str(d), "lambert": lp, "genes": gp, "core": motif_inputs["core"]}


def run_tfs(t, tmp, extra, genes=None):
    o = {"tfs": os.path.join(tmp, "tfs.tsv"), "selection": os.path.join(tmp, "sel.tsv")}
    rc, log = run_r_rule("identify_tfs.R", tmp, "prior_identify_tfs", {"lambert": t["lambert"], "genes": genes or t["genes"], "core": t["core"]},
                         o, {"extra_tfs": extra, "lambert_md5": md5_plain(t["lambert"]), "core_fingerprint": "TODO", "seed": 42})
    return rc, log, o


def test_tf_rule_and_extra_tfs(tf_inputs, tmp_path):
    rc, log, o = run_tfs(tf_inputs, str(tmp_path), ["GRHL3", "ACTB", "nogene"])
    assert rc == 0, log
    tfs = read_tsv(o["tfs"]).set_index("feature")
    # Gata1 (mouse-style motif name, spelling kept from the gene table), FOS (dimer FOS::JUN): motif; GRHL3: extra_tfs;
    # MYC: Lambert TF without motif -> excluded; EBOXTF: has a motif but Lambert says "No"; ACTB: not a TF
    assert list(tfs.index) == ["FOS", "GRHL3", "Gata1"]
    assert tfs.loc["GRHL3", "extra"] == "TRUE" and tfs.loc["GRHL3", "has_core_motif"] == "FALSE"
    sel = read_tsv(o["selection"]).set_index("feature")
    assert sel.loc["MYC", "selected"] == "FALSE" and "no motif" in sel.loc["MYC", "reason"]
    w402 = {l for l in log.splitlines() if "Detail : prior.extra_tfs" in l}     # each warning goes to the log, stdout and stderr
    assert len(w402) == 2 and any("ACTB" in l for l in w402) and any("NOGENE" in l for l in w402)


def test_tf_rule_e408_and_lambert_md5(tf_inputs, tmp_path):
    gp = str(tmp_path / "g.tsv"); pd.DataFrame({"feature": ["MYC", "ACTB"]}).to_csv(gp, sep="\t", index=False)
    rc, log, _ = run_tfs(tf_inputs, str(tmp_path / "a"), [], genes=gp)
    assert rc != 0 and "[CLEO-E408]" in log
    o = {"tfs": str(tmp_path / "t.tsv"), "selection": str(tmp_path / "s.tsv")}
    rc, log = run_r_rule("identify_tfs.R", str(tmp_path / "b"), "prior_identify_tfs", {"lambert": tf_inputs["lambert"], "genes": tf_inputs["genes"],
                         "core": tf_inputs["core"]}, o, {"extra_tfs": [], "lambert_md5": "0" * 32, "core_fingerprint": "TODO", "seed": 42})
    assert rc != 0 and "[CLEO-E406]" in log


# ── identity TFs: module 03's TF criteria (tf_candidates.R) = module 04's rule; labels; E414 ──────────
def run_tf_candidates(t, tmp, lambert_md5=None):
    o = os.path.join(tmp, "tf_candidates.tsv")
    rc, log = run_r_rule("tf_candidates.R", tmp, "feat_tf_candidates", {"lambert": t["lambert"], "core": t["core"]}, [o],
                         {"lambert_md5": lambert_md5 or md5_plain(t["lambert"]), "core_fingerprint": "TODO", "seed": 42},
                         scriptdir=os.path.join(REPO, "workflow", "scripts", "03_features"))
    return rc, log, o


def test_identity_tf_criteria_identical_to_module04(tf_inputs, tmp_path):
    rc, log, o = run_tf_candidates(tf_inputs, str(tmp_path))
    assert rc == 0, log
    tc = read_tsv(o)
    assert list(tc.columns) == ["gene", "up", "dbd", "tf_assessment", "has_core_motif"]
    # Lambert "Is TF? = Yes" with a symbol: GATA1 FOS MYC GRHL3 NOTVAR (EBOXTF is "No", "" has no symbol)
    assert list(tc["up"]) == ["FOS", "GATA1", "GRHL3", "MYC", "NOTVAR"]
    core_tfs = set(tc.loc[tc["has_core_motif"] == "TRUE", "up"])
    assert core_tfs == {"FOS", "GATA1"}                                   # FOS::JUN dimer, mouse-style Gata1 name
    # module 04 on a gene list holding EVERY gene name: its selected TFs (without extra_tfs) = the CORE candidates
    gp = str(tmp_path / "all.tsv")
    pd.DataFrame({"feature": ["GATA1", "FOS", "MYC", "GRHL3", "EBOXTF", "NOTVAR", "ACTB", "JUN"]}).to_csv(gp, sep="\t", index=False)
    rc, log4, o4 = run_tfs(tf_inputs, str(tmp_path / "m4"), [], genes=gp)
    assert rc == 0, log4
    assert set(read_tsv(o4["tfs"])["feature"].str.upper()) == core_tfs
    rc, log, _ = run_tf_candidates(tf_inputs, str(tmp_path / "bad"), lambert_md5="0" * 32)
    assert rc != 0 and "[CLEO-E406]" in log


def test_identity_tfs_labelled_and_e414(tf_inputs, tmp_path):
    gp = str(tmp_path / "g.tsv")
    pd.DataFrame({"feature": ["Gata1", "FOS", "MYC", "ACTB"], "forced": ["FALSE"] * 4,
                  "identity_tf": ["FALSE", "TRUE", "FALSE", "FALSE"]}).to_csv(gp, sep="\t", index=False)
    rc, log, o = run_tfs(tf_inputs, str(tmp_path / "a"), [], genes=gp)
    assert rc == 0, log
    tfs = read_tsv(o["tfs"]).set_index("feature")
    assert list(tfs.columns) == ["dbd", "tf_assessment", "has_core_motif", "extra", "identity_tf"]
    assert tfs.loc["FOS", "identity_tf"] == "TRUE" and tfs.loc["Gata1", "identity_tf"] == "FALSE"
    sel = read_tsv(o["selection"]).set_index("feature")
    assert sel.loc["FOS", "reason"].startswith("identity_tf") and sel.loc["FOS", "selected"] == "TRUE"
    assert "identity TFs among the selected TFs (added by module 03, features.identity_tfs): 1 = FOS" in log
    # an identity TF that is not a CORE TF here (MYC: Lambert TF, no motif) = different resources -> E414
    pd.DataFrame({"feature": ["FOS", "MYC"], "identity_tf": ["FALSE", "TRUE"]}).to_csv(gp, sep="\t", index=False)
    rc, log, _ = run_tfs(tf_inputs, str(tmp_path / "b"), [], genes=gp)
    assert rc != 0 and "[CLEO-E414]" in log and "MYC" in log


def test_restrict_keeps_identity_tf_edges():
    """prior_restrict_to_data keeps a row when both nodes are variable genes / peaks: an identity TF IS a variable gene."""
    rc, out = r_eval(textwrap.dedent("""
        pn <- data.table(node_1 = c("PDX1", "PDX1", "NOTVAR"), node_2 = c("p1", "p2", "p1"), method = "JASPAR2024_CORE")
        r <- cleo_restrict_prior(pn, c("INS", "PDX1", "p1"))       # PDX1 = an identity TF in variable_genes.tsv
        stopifnot(nrow(r) == 1, r$node_1 == "PDX1", r$node_2 == "p1")
        cat("OK\\n")"""))
    assert rc == 0 and "OK" in out, out


# ── restriction ─────────────────────────────────────────────────────────────────────────────────────────
def test_restriction_rule():
    rc, out = r_eval(textwrap.dedent("""
        pn <- data.table(node_1 = c("TF1", "TF1", "TF1", "p1", "p1", "p9", "TF9", "p1"),
                         node_2 = c("p1",  "p1",  "p1",  "G1", "G1", "G1", "p1",  "TF1"),
                         method = c("JASPAR2024_CORE", "JASPAR2024_CORE", "ChIP-Atlas", "Genehancer", "TSS±25kb", "Genehancer", "ChIP-Atlas", "Genehancer"))
        r <- cleo_restrict_prior(pn, c("TF1", "G1", "p1"))
        stopifnot(nrow(r) == 5)                                                   # within-method duplicate removed
        stopifnot(sum(r$node_1 == "TF1" & r$node_2 == "p1") == 2)                 # cross-method duplicate KEPT
        stopifnot(!any(r$node_1 %in% c("p9", "TF9")))                              # both nodes must be in the data
        stopifnot(any(r$node_1 == "p1" & r$node_2 == "TF1"))                       # an enhancer -> TF-gene edge is kept (no TF_n_E_PN)
        cat("OK\\n")"""))
    assert rc == 0 and "OK" in out, out


# ── region -> peak mapping = valr (half-open) ─────────────────────────────────────────────────────────────────
def test_region_mapping_equals_valr_and_half_open():
    rc, out = r_eval(textwrap.dedent("""
        peaks <- data.frame(chr = "chr1", start0 = c(1000, 2000, 3000), end = c(1500, 2500, 3500), name = c("pA", "pB", "pC"))
        pn <- data.table(node_1 = c("chr1-1500-1600", "chr1-1499-1600", "chr1-900-1000", "chr1-900-1001", "chr1-1400-3100", "TFX"),
                         node_2 = c("G1", "G2", "G3", "G4", "G5", "chr1-3499-3600"), method = c(rep("Genehancer", 5), "ChIP-Atlas"))
        m <- cleo_map_regions(pn, peaks)
        key <- paste(m$node_1, m$node_2)
        stopifnot(!"pA G1" %in% key, "pA G2" %in% key, !"pA G3" %in% key, "pA G4" %in% key)   # touching = no overlap
        stopifnot(all(c("pA G5", "pB G5", "pC G5", "TFX pC") %in% key), nrow(m) == 6)
        # zero-length regions (start = end) share no base with anything: not mapped
        z <- data.table(node_1 = c("chr1-1000-1000", "chr1-1500-1500", "chr1-1200-1200"), node_2 = c("Z1", "Z2", "Z4"), method = "Genehancer")
        stopifnot(nrow(cleo_map_regions(z, peaks)) == 0)
        # valr::bed_intersect (Skin valr_pn.R:41) gives the same rows where the overlap is >= 1 base; it ALSO reports
        # book-ended intervals and zero-length regions (.overlap 0), which Cleo does not map (strict BED semantics)
        pz <- rbind(pn, z)
        reg <- ifelse(grepl(REGION_RE, pz$node_1), pz$node_1, pz$node_2); p <- tstrsplit(reg, "-", fixed = TRUE)
        x <- tibble::tibble(chrom = p[[1]], start = as.numeric(p[[2]]), end = as.numeric(p[[3]]), id = seq_along(reg))
        y <- tibble::tibble(chrom = peaks$chr, start = peaks$start0, end = peaks$end, name = peaks$name)
        v <- valr::bed_intersect(x, y)
        rf <- grepl(REGION_RE, pz$node_1[v$id.x])
        vk <- paste(ifelse(rf, v$name.y, pz$node_1[v$id.x]), ifelse(rf, pz$node_2[v$id.x], v$name.y))
        stopifnot(setequal(vk[v$.overlap > 0], key))
        stopifnot(setequal(vk[v$.overlap == 0], c("pA G1", "pA G3", "pA Z1", "pA Z2", "pA Z4")))   # what valr adds
        cat("OK\\n")"""))
    assert rc == 0 and "OK" in out, out


@pytest.mark.skipif(not os.environ.get("CLEO_SKIN_GRETA_BED") or not os.environ.get("CLEO_SKIN_GENERAL_PARQUET"),
                    reason="set CLEO_SKIN_GRETA_BED (65,536 GRETA peaks) + CLEO_SKIN_GENERAL_PARQUET (builder output) to compare on the Skin layers")
def test_region_mapping_equals_valr_on_skin_layers():
    rc, out = r_eval(textwrap.dedent(f"""
        peaks <- cleo_read_peak_bed("{os.environ.get('CLEO_SKIN_GRETA_BED')}")
        gp <- cleo_read_general_prior("{os.environ.get('CLEO_SKIN_GENERAL_PARQUET')}")
        for (m in unique(gp$method)) {{
          L <- gp[method == m]; ours <- cleo_map_regions(L, peaks)
          p <- tstrsplit(L$node_1, "-", fixed = TRUE)
          x <- tibble::tibble(chrom = p[[1]], start = as.numeric(p[[2]]), end = as.numeric(p[[3]]), node_2 = L$node_2)
          y <- tibble::tibble(chrom = peaks$chr, start = peaks$start0, end = peaks$end, name = peaks$name)
          v <- valr::bed_intersect(y, x); v <- v[v$.overlap > 0, ]       # >= 1 shared base (valr also reports 0)
          vv <- unique(data.table(node_1 = v$name.x, node_2 = v$node_2.y))
          stopifnot(nrow(fsetdiff(vv, ours[, .(node_1, node_2)])) == 0, nrow(fsetdiff(ours[, .(node_1, node_2)], vv)) == 0)
          cat(m, nrow(ours), "rows = valr\\n")
        }}
        cat("OK\\n")"""))
    assert rc == 0 and "OK" in out, out


# ── TSS±25kb layer ──────────────────────────────────────────────────────────────────────────────
def test_tss_windows_edges_strands_and_dedupe():
    rc, out = r_eval(textwrap.dedent("""
        tx <- data.frame(chr = c("chr1", "chr1", "chr1", "chr1", "chrM", "chr1_alt"), start = c(100000, 100000, 300000, 10000, 1, 1),
                         end = c(110000, 120000, 400000, 20000, 100, 100), strand = c("+", "+", "-", "+", "+", "+"),
                         gene = c("PLUS", "PLUS", "MINUS", "EDGE", "MT", "ALT"))
        w <- cleo_tss_windows(tx, 25000)
        stopifnot(nrow(w) == 3)                                                  # 2 PLUS transcripts, one TSS -> one window; no chrM / alt
        stopifnot(w$start[w$gene == "PLUS"] == 75000, w$end[w$gene == "PLUS"] == 125000)       # + strand: TSS = start
        stopifnot(w$start[w$gene == "MINUS"] == 375000, w$end[w$gene == "MINUS"] == 425000)   # - strand: TSS = end
        stopifnot(w$start[w$gene == "EDGE"] == 1)                                # clipped at 1
        stopifnot(all(w$end - w$start + 1 == 50001 | w$gene == "EDGE"))
        peaks <- data.frame(chr = "chr1", start0 = c(124999, 125000, 74000, 74000, 398000, 110000), end = c(125500, 125500, 74999, 75000, 398500, 110500),
                            name = c("right_in", "right_out", "left_out", "left_in", "minus_in", "body"))
        l <- cleo_tss_links(w, peaks)
        stopifnot(setequal(l$node_1, c("right_in", "left_in", "minus_in", "body")))   # +/- 25 kb edges, both included
        stopifnot(all(l$method == TSS_LABEL), TSS_LABEL == "TSS\\u00b125kb", !anyDuplicated(l))
        # a peak between two genes on opposite strands gets both
        tx2 <- data.frame(chr = "chr2", start = c(50000, 1000), end = c(60000, 70000), strand = c("+", "-"), gene = c("GA", "GB"))
        l2 <- cleo_tss_links(cleo_tss_windows(tx2, 25000), data.frame(chr = "chr2", start0 = 60000, end = 60500, name = "mid"))
        stopifnot(setequal(l2$node_2, c("GA", "GB")))
        cat("OK\\n")"""))
    assert rc == 0 and "OK" in out, out


def test_build_network_replaces_general_tss_rows(tmp_path):
    d = str(tmp_path)
    bed = os.path.join(d, "peaks.bed")
    pd.DataFrame([("chr1", 1000, 1500, "pA"), ("chr1", 5000, 5500, "pB")]).to_csv(bed, sep="\t", header=False, index=False)
    gp, mh, tss = os.path.join(d, "gp.parquet"), os.path.join(d, "mh.parquet"), os.path.join(d, "tss.tsv.gz")
    rc, out = r_eval(textwrap.dedent(f"""
        arrow::write_parquet(data.frame(node_1 = c("chr1-1400-1600", "chr1-900-1100", "chr1-5100-5200", "chr1-9000-9100"), node_2 = c("G1", "OLDTSS", "OLDTSS", "G9"),
                                        method = c("Genehancer", TSS_LABEL, TSS_LABEL, "Genehancer")), "{gp}")
        arrow::write_parquet(data.frame(tf = c("TF1", "TF1"), peak = c("pA", "pA"), method = c("JASPAR2024_CORE", "JASPAR2024_UNVALIDATED"),
                                        motif_ids = "M1", best_score = 1), "{mh}")
        data.table::fwrite(data.table(node_1 = "pB", node_2 = "NEWTSS", method = TSS_LABEL), "{tss}", sep = "\\t")
        cat("OK\\n")"""))
    assert rc == 0, out
    for on in (True, False):
        o = os.path.join(d, f"pn_{on}.tsv.gz")
        inp = {"peaks": bed, "motifs": mh, "general": gp}
        if on:
            inp["tss"] = tss
        rc, log = run_r_rule("build_network.R", os.path.join(d, str(on)), "prior_build_network", inp, [o], {"tss_layer": on, "drop_methods": [], "seed": 42})
        assert rc == 0, log
        pn = pd.read_csv(o, sep="\t", dtype=str)
        t = pn[pn.method == "TSS±25kb"]
        if on:
            assert set(t.node_2) == {"NEWTSS"} and "2 'TSS±25kb' rows of the general prior dropped" in log
        else:
            assert set(t.node_2) == {"OLDTSS"} and set(t.node_1) == {"pA", "pB"}
        assert len(pn[pn.method == "JASPAR2024_CORE"]) == 1 and len(pn[pn.method == "JASPAR2024_UNVALIDATED"]) == 1
    # prior.drop_methods: the Genehancer layer of the general prior left out (licence), counted
    o = os.path.join(d, "pn_drop.tsv.gz")
    rc, log = run_r_rule("build_network.R", os.path.join(d, "drop"), "prior_build_network", {"peaks": bed, "motifs": mh, "general": gp},
                         [o], {"tss_layer": False, "drop_methods": ["Genehancer"], "seed": 42})
    assert rc == 0, log
    assert "Genehancer" not in set(pd.read_csv(o, sep="\t", dtype=str).method) and "2 'Genehancer' rows of the general prior left out" in log
    # E407: a row with two regions
    bad = os.path.join(d, "bad.parquet")
    r_eval(f'arrow::write_parquet(data.frame(node_1 = "chr1-1-100", node_2 = "chr1-5-50", method = "Genehancer"), "{bad}")')
    rc, log = run_r_rule("build_network.R", os.path.join(d, "bad"), "prior_build_network", {"peaks": bed, "motifs": mh, "general": bad},
                         [os.path.join(d, "x.tsv.gz")], {"tss_layer": False, "drop_methods": [], "seed": 42})
    assert rc != 0 and "[CLEO-E407]" in log and "GeneHancer row not shown" in log      # never prints GeneHancer rows


def test_build_network_general_prior_md5_check_and_drop_warning(tmp_path):
    """the general prior's md5 vs the manifest md5 (params general_md5): match -> checked; mismatch ->
    CLEO-E415 (stops, no output); manifest TODO -> CLEO-W406 (warns, runs); "user" / absent -> no check. a
    prior.drop_methods entry matching no layer -> CLEO-W407 (was a NOTE), the run continues, the prior is unchanged."""
    d = str(tmp_path)
    bed = os.path.join(d, "peaks.bed")
    pd.DataFrame([("chr1", 1000, 1500, "pA")]).to_csv(bed, sep="\t", header=False, index=False)
    gp, mh = os.path.join(d, "gp.parquet"), os.path.join(d, "mh.parquet")
    rc, out = r_eval(textwrap.dedent(f"""
        arrow::write_parquet(data.frame(node_1 = "chr1-1400-1600", node_2 = "G1", method = "Genehancer"), "{gp}")
        arrow::write_parquet(data.frame(tf = "TF1", peak = "pA", method = "JASPAR2024_CORE", motif_ids = "M1", best_score = 1), "{mh}")
        cat("OK\\n")"""))
    assert rc == 0, out
    good = md5_plain(gp)
    inp = {"peaks": bed, "motifs": mh, "general": gp}

    def run(tag, **par):
        o = os.path.join(d, f"pn_{tag}.tsv.gz")
        rc, log = run_r_rule("build_network.R", os.path.join(d, tag), "prior_build_network", inp, [o],
                             dict({"tss_layer": False, "drop_methods": [], "seed": 42}, **par))
        return rc, log, o

    rc, log, o = run("match", general_md5=good)
    assert rc == 0 and "checked" in log and os.path.exists(o), log
    rc, log, o = run("match_upper", general_md5=good.upper())                      # case does not matter
    assert rc == 0, log
    rc, log, o = run("mismatch", general_md5="0" * 32)
    assert rc != 0 and "[CLEO-E415]" in log and good in log and not os.path.exists(o), log
    rc, log, o = run("todo", general_md5="TODO")
    assert rc == 0 and "[CLEO-W406]" in log and os.path.exists(o), log
    rc, log, o = run("user", general_md5="user")
    assert rc == 0 and "W406" not in log and "E415" not in log and "prior.source user" in log, log
    rc, log, o = run("absent")
    assert rc == 0 and "W406" not in log and "E415" not in log, log
    rc, log, o = run("dropmiss", general_md5=good, drop_methods=["GeneHancer"])    # wrong case: matches nothing
    assert rc == 0 and "[CLEO-W407]" in log and "methods: Genehancer" in log, log
    assert set(pd.read_csv(o, sep="\t", dtype=str).method) == {"Genehancer", "JASPAR2024_CORE"}   # nothing left out


# ── general-prior builder ────────────────────────────────────────────────────────────────────────
GFF = ("##gff-version 3\n"
       "chr1\tGeneHancer\tEnhancer\t1001\t2000\t.\t.\t.\tgenehancer_id=FAKEGH_A;connected_gene=GENE1;score=5.1;connected_gene=GENE2;score=0.5;connected_gene=FAKE2-AS1;score=7\n"
       "chr1\tGeneHancer\tPromoter/Enhancer\t5001\t6000\t.\t.\t.\tgenehancer_id=FAKEGH_B;connected_gene=GENE3;score=9\n"
       "chr2\tGeneHancer\tEnhancer\t101\t900\t.\t.\t.\tgenehancer_id=FAKEGH_C;connected_gene=GENE4;score=3;connected_gene=ENSG000001;score=9\n"
       "chr3\tGeneHancer\tEnhancer\t101\t900\t.\t.\t.\tgenehancer_id=FAKEGH_D;connected_gene=GENE5;score=3\n")


@pytest.fixture(scope="module")
def builder_inputs(tmp_path_factory):
    d = tmp_path_factory.mktemp("builder")
    gff = str(d / "gh.gff"); open(gff, "w").write(GFF)
    ti = str(d / "tissues.txt")
    pd.DataFrame({"GHid": ["FAKEGH_A", "FAKEGH_B", "FAKEGH_C", "FAKEGH_D"], "tissue": ["keratinocyte", "keratinocyte", "NHEK", "liver"]}).to_csv(ti, sep="\t", index=False)
    pc = str(d / "pchic.tsv")
    pd.DataFrame({"otherEnd_id": ["chr1-100-200", "chr1-100-200", "chr1-300-400", "chr1-500-600"], "bait_gene": ["B1", "B1", ".", "B2"]}).to_csv(pc, sep="\t", index=False)
    pm = str(d / "pchic_med.tsv")
    pd.DataFrame({"otherEnd_id": ["chr1-100-200", "chr1-700-800"], "bait_gene": ["B1", "B3"]}).to_csv(pm, sep="\t", index=False)
    return {"dir": str(d), "gff": gff, "tissues": ti, "pchic": pc, "pchic_med": pm}


def run_builder(b, name, layers):
    import yaml

    out = os.path.join(b["dir"], f"{name}.parquet")
    cfg = os.path.join(b["dir"], f"{name}.yaml")
    yaml.safe_dump({"tissue": "test", "output": out, "layers": layers}, open(cfg, "w"))
    p = subprocess.run([RSCRIPT, BUILDER, cfg], capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr, out


def test_builder_with_genehancer_keeps_all_genes(builder_inputs):
    b = builder_inputs
    rc, log, out = run_builder(b, "with_gh", {
        "pchic_high": {"file": b["pchic"]}, "pchic_intermediate": {"file": b["pchic_med"]},
        "genehancer": {"gff": b["gff"], "tissues_file": b["tissues"], "tissue_names": ["keratinocyte", "NHEK"], "min_assoc_score": 1}})
    assert rc == 0, log
    d = read_parquet_r(out, out + ".tsv")
    gh = d[d.method == "Genehancer"]
    assert set(gh.node_1) == {"chr1-1001-2000", "chr2-101-900"}
    assert set(gh.loc[gh.node_1 == "chr1-1001-2000", "node_2"]) == {"GENE1", "FAKE2-AS1"}   # ALL genes >= 1 (GENE2 0.5 out), hyphen kept
    assert "GENE3" not in set(gh.node_2) and "GENE5" not in set(gh.node_2) and "ENSG000001" not in set(gh.node_2)
    pcs = d[d.method == "PCHi-C_high_confidence"]
    assert sorted(pcs.node_2) == ["B1", "B2"]                                                 # distinct, "." dropped
    assert d.loc[d.method == "PCHi-C_intermediate_confidence", "node_2"].tolist() == ["B3"]    # exclusive tiers
    assert "TSS±25kb" not in set(d.method)                                               # TSS off unless asked
    # rtracklayer::import keeps only ONE connected gene per element: the reason for the hand parser
    rc, o2 = r_eval(f'g <- rtracklayer::import("{b["gff"]}"); cat("N_GENES_FAKEGH_A", length(unlist(g$connected_gene[g$genehancer_id == "FAKEGH_A"])), "\\n")')
    assert rc == 0 and "N_GENES_FAKEGH_A 1" in o2, o2


def test_builder_without_genehancer(builder_inputs):
    rc, log, out = run_builder(builder_inputs, "no_gh", {"pchic_high": {"file": builder_inputs["pchic"]}})
    assert rc == 0, log
    d = read_parquet_r(out, out + ".tsv")
    assert set(d.method) == {"PCHi-C_high_confidence"}
    s = read_tsv(out + ".summary.tsv").set_index("item")
    assert s.loc["rows:PCHi-C_high_confidence", "value"] == "2"


def test_builder_rejects_bad_region_ids(builder_inputs, tmp_path):
    bad = str(tmp_path / "bad.tsv")
    pd.DataFrame({"otherEnd_id": ["chr1-1e+05-200"], "bait_gene": ["B1"]}).to_csv(bad, sep="\t", index=False)
    rc, log, _ = run_builder(builder_inputs, "bad", {"pchic_high": {"file": bad}})
    assert rc != 0 and "malformed region IDs" in log


def test_e406_bad_pwm_file(tmp_path):
    f = str(tmp_path / "x.rds")
    rc, out = r_eval(f'saveRDS(list(a = 1), "{f}"); cleo_read_pwms("{f}", "JASPAR CORE")')
    assert rc != 0 and "CLEO-E406" in out


# ── empty tables: tss_links.tsv.gz / prior_network.tsv.gz may be written with 0 rows ─────
def test_empty_prior_tables_are_marked_and_read(tmp_path):
    """tss_links.R (W401: no peak near a TSS) and build_network.R (every layer empty) write a 0-row table through
    cleo_write_table: '# CLEO: this step ran; 0 rows passed (...)' + header, a valid gzip. cleo_read_prior_tsv() (the only
    reader of both) skips that line: 0 rows with node_1, node_2, method; build_network.R runs on an empty TSS layer."""
    import gzip

    d = str(tmp_path)
    bed = os.path.join(d, "peaks.bed")
    pd.DataFrame([("chr1", 1000, 1500, "pA"), ("chr1", 5000, 5500, "pB")]).to_csv(bed, sep="\t", header=False, index=False)
    gp, mh, mh0, tss = (os.path.join(d, f) for f in ("gp.parquet", "mh.parquet", "mh0.parquet", "tss.tsv.gz"))
    rc, out = r_eval(textwrap.dedent(f"""
        arrow::write_parquet(data.frame(node_1 = "chr1-1400-1600", node_2 = "G1", method = "Layer1"), "{gp}")
        arrow::write_parquet(data.frame(tf = "TF1", peak = "pA", method = "JASPAR2024_CORE", motif_ids = "M1", best_score = 1), "{mh}")
        arrow::write_parquet(data.frame(tf = character(0), peak = character(0), method = character(0), motif_ids = character(0),
                                        best_score = numeric(0)), "{mh0}")
        cleo_write_table(data.table(node_1 = character(0), node_2 = character(0), method = character(0)), "{tss}",
                         "no peak of the peak set lies within 25 kb of a RefSeq TSS, CLEO-W401", sep = "\\t")
        x <- cleo_read_prior_tsv("{tss}")
        cat(sprintf("TSSREAD rows=%d cols=%s\\n", nrow(x), paste(names(x), collapse = ",")))"""))
    assert rc == 0, out
    assert "TSSREAD rows=0 cols=node_1,node_2,method" in out
    assert gzip.open(tss, "rt").readline().startswith("# CLEO: this step ran; 0 rows passed (no peak of the peak set")
    # build_network.R on the EMPTY TSS layer: runs, the other layers kept; output not marked
    o = os.path.join(d, "pn.tsv.gz")
    rc, log = run_r_rule("build_network.R", os.path.join(d, "b1"), "prior_build_network", {"peaks": bed, "motifs": mh, "general": gp, "tss": tss},
                         [o], {"tss_layer": True, "drop_methods": [], "seed": 42})
    assert rc == 0, log
    assert gzip.open(o, "rt").readline().startswith("node_1\t")
    assert len(pd.read_csv(o, sep="\t")) == 2
    # every layer empty -> prior_network.tsv.gz written EMPTY (marked), read back as 0 rows
    gp0 = os.path.join(d, "gp0.parquet")
    r_eval(f'arrow::write_parquet(data.frame(node_1 = "chr1-90000-90100", node_2 = "G1", method = "Layer1"), "{gp0}")')
    o0 = os.path.join(d, "pn0.tsv.gz")
    rc, log = run_r_rule("build_network.R", os.path.join(d, "b0"), "prior_build_network", {"peaks": bed, "motifs": mh0, "general": gp0, "tss": tss},
                         [o0], {"tss_layer": True, "drop_methods": [], "seed": 42})
    assert rc == 0, log
    lines = gzip.open(o0, "rt").read().splitlines()
    assert lines == ["# CLEO: this step ran; 0 rows passed (every prior layer has 0 rows on this peak set, CLEO-W401)", "node_1\tnode_2\tmethod"]
    rc, out = r_eval(f'x <- cleo_read_prior_tsv("{o0}"); cat(sprintf("PNREAD rows=%d cols=%s\\n", nrow(x), paste(names(x), collapse = ",")))')
    assert rc == 0 and "PNREAD rows=0 cols=node_1,node_2,method" in out, out
