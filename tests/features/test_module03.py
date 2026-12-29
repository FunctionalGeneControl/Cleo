"""Module 03 (features) unit tests: the REAL scripts in workflow/scripts/03_features on synthetic data.
Run from the repo root:  <venv>/bin/python -m pytest tests/features -q      (venv: Snakemake 8.20.5 + mudata; Rscript
with Seurat, rhdf5, GenomicRanges, data.table, yaml; set CLEO_RSCRIPT to use another R).
Covers T3 (h5mu reader: csr + csc, float64 + int64 counts), T4 (planted features, not detected -> 0, E403,
one sample, ties / reruns identical), T5 (subset: order, values unchanged, E404), the >= vs > boundary at 10 %,
exact name round-trip, the integer check (E112) and the E-codes.
"""
import gzip
import hashlib
import os
import subprocess
import textwrap

import numpy as np
import pandas as pd
import pytest

from conftest import REPO, RSCRIPT, SCRIPTS, run_r_rule, write_h5mu

LIB = os.path.join(SCRIPTS, "03_features", "features_lib.R")
READER = os.path.join(SCRIPTS, "common", "read_h5mu.R")


def r_eval(code):
    """Evaluate R code with the module-03 helpers loaded; cleo_fail() raises 'CLEO-<code>' instead of quitting."""
    pre = (f'suppressPackageStartupMessages({{library(Matrix); library(GenomicRanges)}})\n'
           f'cleo_fail <- function(code, detail = "") stop(paste0("CLEO-", code, " ", detail), call. = FALSE)\n'
           f'source("{LIB}"); source("{READER}")\n')
    p = subprocess.run([RSCRIPT, "-e", pre + code], capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def read_tsv(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, na_filter=False)


def rank_all(synth, tmp, min_fraction=0.10, n_hvg=30, top_percent=10):
    out = {}
    for s in synth["samples"]:
        for mod, script_rule, key in (("rna", "feat_rank_genes", "gene"), ("atac", "feat_rank_peaks", "peak")):
            o = os.path.join(tmp, f"{s}.{key}_ranks.tsv")
            params = {"modality": mod, "min_detected_fraction": min_fraction, "seed": 42}
            params.update({"n_hvg": n_hvg} if mod == "rna" else {"top_percent": top_percent})
            rc, log = run_r_rule("rank_features.R", tmp, script_rule, {"mc": synth["h5mu"][s]}, [o], params, {"sample": s})
            assert rc == 0, log
            out[(s, key)] = o
    return out


@pytest.fixture(scope="module")
def ranked(synth, tmp_path_factory):
    tmp = str(tmp_path_factory.mktemp("ranked"))
    return tmp, rank_all(synth, tmp)


# ── the 10 % boundary: whole-number rule = Skin's double comparison n/N >= f ─────────────────────────
def test_min_detected_count_matches_skin_double_rule():
    rc, out = r_eval(textwrap.dedent("""
        stopifnot(cleo_min_detected_count(0.10, 150) == 15)   # Skin: 15 of 150 metacells = 10 % -> kept
        stopifnot(cleo_min_detected_count(0.07, 100) == 7)    # 0.07 * 100 = 7.0000000000000009:
        stopifnot(ceiling(0.07 * 100) == 8)                    #   a naive ceiling() would ask for 8 (the trap avoided)
        stopifnot(cleo_min_detected_count(0.10, 60) == 6, cleo_min_detected_count(0.10, 30) == 3)
        stopifnot(cleo_min_detected_count(0, 50) == 0, cleo_min_detected_count(1, 50) == 50)
        for (n in 1:400) for (f in c(0.01, 0.05, 0.07, 0.1, 0.15, 0.2, 0.25, 1/3, 0.5, 0.7, 0.9, 0.99)) {
          k <- cleo_min_detected_count(f, n)
          brute <- min(which((0:n) / n >= f)) - 1                # Skin: keep if n_detected / n >= f
          if (k != brute) stop(sprintf("n=%d f=%g: %d vs %d", n, f, k, brute))
        }
        cat("OK\\n")"""))
    assert rc == 0 and "OK" in out, out


def test_boundary_feature_kept_at_exactly_10_percent(synth, ranked):
    tmp, files = ranked
    for s in synth["samples"]:
        t = read_tsv(files[(s, "gene")]).set_index("feature")
        assert t.loc["EDGE6", "n_detected"] == "6" and t.loc["EDGE6", "passed_detection"] == "TRUE"   # 6/60 = 10 %: kept (>=)
        assert t.loc["EDGE5", "n_detected"] == "5" and t.loc["EDGE5", "passed_detection"] == "FALSE"  # 5/60 < 10 %: dropped
        assert t.loc["EDGE5", "percentile"] == "0" and t.loc["EDGE5", "variance_standardized"] == "NA"


# ── h5mu reader (T3) and the integer check (E112) ─────────────────────────────────────────────────────
def test_reader_csr_and_csc_equal_python(synth, tmp_path):
    import mudata as md

    for s in ("S1", "S3"):   # S1 csr, S3 csc
        m = md.read_h5mu(synth["h5mu"][s])
        for mod in ("rna", "atac"):
            ref = os.path.join(tmp_path, f"{s}_{mod}.csv")
            dense = np.asarray(m.mod[mod].layers["counts"].todense())
            pd.DataFrame(dense.T, index=m.mod[mod].var_names, columns=m.mod[mod].obs_names).to_csv(ref)
            rc, out = r_eval(textwrap.dedent(f"""
                x <- cleo_read_h5mu_counts("{synth['h5mu'][s]}", "{mod}")
                ref <- as.matrix(read.csv("{ref}", row.names = 1, check.names = FALSE, na.strings = character(0)))
                stopifnot(identical(x$features, rownames(ref)), identical(x$metacells, colnames(ref)))
                stopifnot(max(abs(as.matrix(x$counts) - ref)) == 0)
                cat("OK\\n")"""))
            assert rc == 0 and "OK" in out, (s, mod, out)


def test_reader_error_codes(tmp_path):
    genes, peaks, mcs = ["A", "B"], ["chr1_1_10", "chr1_21_30"], ["m1", "m2", "m3"]
    ok_rna = np.array([[1, 0], [2, 3], [0, 1]])
    f_nonint = os.path.join(tmp_path, "nonint.h5mu")
    write_h5mu(f_nonint, ok_rna + 0.5, genes, ok_rna, peaks, mcs)
    rc, out = r_eval(f'cleo_read_h5mu_counts("{f_nonint}", "rna")')
    assert rc != 0 and "CLEO-E112" in out
    f_neg = os.path.join(tmp_path, "neg.h5mu")
    write_h5mu(f_neg, -ok_rna, genes, ok_rna, peaks, mcs)
    rc, out = r_eval(f'cleo_read_h5mu_counts("{f_neg}", "rna")')
    assert rc != 0 and "CLEO-E112" in out
    rc, out = r_eval(f'cleo_read_h5mu_counts("{f_nonint}", "protein")')
    assert rc != 0 and "CLEO-E110" in out
    rc, out = r_eval(f'cleo_read_h5mu_counts("{f_nonint}", "atac", layer = "raw")')
    assert rc != 0 and "CLEO-E111" in out
    f_float_whole = os.path.join(tmp_path, "float_whole.h5mu")   # RNA counts as float64 whole numbers = accepted
    write_h5mu(f_float_whole, ok_rna, genes, ok_rna, peaks, mcs, rna_dtype=np.float64)
    rc, out = r_eval(f'x <- cleo_read_h5mu_counts("{f_float_whole}", "rna"); stopifnot(sum(x$counts) == 7); cat("OK\\n")')
    assert rc == 0 and "OK" in out, out


# ── per-sample ranking ────────────────────────────────────────────────────────────────────────────────────────────
def test_rank_tables_list_every_feature_with_exact_names(synth, ranked):
    tmp, files = ranked
    for s in synth["samples"]:
        g = read_tsv(files[(s, "gene")])
        assert sorted(g["feature"]) == sorted(synth["genes"])            # every gene, names byte-identical ("NA" too)
        assert {"GENE_UNDER_SCORE", "HLA-A", "NA", "Gene.dot"} <= set(g["feature"])
        assert list(g["feature"]) == sorted(g["feature"], key=lambda x: x.encode())   # C-locale order
        p = read_tsv(files[(s, "peak")])
        assert sorted(p["feature"]) == sorted(synth["peaks"])            # underscores kept (no Seurat '-' conversion)
        kept = g[g["passed_detection"] == "TRUE"]
        pct = kept["percentile"].astype(float)
        assert pct.max() == 1.0 and (pct > 0).all()


def test_vst_equals_seurat_on_the_kept_counts(synth, ranked):
    """The statistic is Seurat's own FindVariableFeatures(vst) on the counts AFTER the detection filter (filter -> VST)."""
    tmp, files = ranked
    s = "S1"
    rc, out = r_eval(textwrap.dedent(f"""
        suppressPackageStartupMessages(library(Seurat))
        x <- cleo_read_h5mu_counts("{synth['h5mu'][s]}", "rna")
        keep <- Matrix::rowSums(x$counts > 0) / ncol(x$counts) >= 0.10
        h <- FindVariableFeatures(x$counts[keep, ], selection.method = "vst", verbose = FALSE)
        t <- cleo_read_tsv("{files[(s, 'gene')]}", numeric_cols = "variance_standardized", logical_cols = "passed_detection")
        t <- t[t$passed_detection, ]
        stopifnot(setequal(t$feature, rownames(h)))
        d <- max(abs(t$variance_standardized[match(rownames(h), t$feature)] - h$vst.variance.standardized))
        stopifnot(d < 1e-12)   # in memory identical; the TSV round trip (17 digits) costs <= 2 ulp in R's parser
        cat("OK\\n")"""))
    assert rc == 0 and "OK" in out, out


def test_e401_when_nothing_passes_detection(tmp_path):
    sparse = np.zeros((40, 3)); sparse[0, 0] = sparse[1, 1] = sparse[2, 2] = 4      # each gene in 1 of 40 metacells
    f = os.path.join(tmp_path, "sparse.h5mu")
    write_h5mu(f, sparse, ["A", "B", "C"], sparse.astype(int), ["chr1_1_10", "chr1_21_30", "chr1_41_50"], [f"m{i}" for i in range(40)])
    rc, log = run_r_rule("rank_features.R", str(tmp_path), "feat_rank_genes", {"mc": f},
                         [os.path.join(tmp_path, "x.tsv")], {"modality": "rna", "n_hvg": 10, "min_detected_fraction": 0.1, "seed": 42},
                         {"sample": "S1"})
    assert rc != 0 and "[CLEO-E401]" in log


# ── combine genes ─────────────────────────────────────────────────────────────────────────────────────────────────
def combine_genes(synth, files, tmp, n_hvg=30, force=(), samples=None, method="min"):
    samples = samples or synth["samples"]
    out = {k: os.path.join(tmp, f"genes_{k}_{len(os.listdir(tmp))}") for k in ("genes", "ranking", "identity", "plot")}
    out["genes"] += ".tsv"; out["ranking"] += ".tsv.gz"; out["identity"] += ".tsv"; out["plot"] += ".png"
    rc, log = run_r_rule("combine_genes.R", tmp, "feat_combine_genes", {"ranks": [files[(s, "gene")] for s in samples]}, out,
                         {"samples": samples, "n_hvg": n_hvg, "rank_method": method, "force_include": list(force),
                          "identity_enabled": False, "identity_fraction": 0.1, "seed": 42})   # identity TFs: tests/features/test_identity_tfs.py
    return rc, log, out


def test_planted_genes_found_and_scores(synth, ranked, tmp_path):
    tmp, files = ranked
    rc, log, out = combine_genes(synth, files, str(tmp_path), n_hvg=30)
    assert rc == 0, log
    g = read_tsv(out["genes"])
    # planted genes recovered: the top 20 are all planted, and >= 23 of the 25 are in the 30 (one planted gene with a
    # very low baseline mean is not visibly variable in every sample; min-rank asks for variability in EVERY sample)
    assert len(g) == 30 and set(g["feature"][:20]) <= set(synth["planted_genes"])
    assert len(set(synth["planted_genes"]) & set(g["feature"])) >= 23
    comb = g["combined"].astype(float)
    assert (comb.diff().dropna() <= 0).all()                                       # ordered by combined desc
    pct = g[[f"pct_{s}" for s in synth["samples"]]].astype(float)
    assert np.allclose(pct.min(axis=1), comb)                                      # combined = min across samples
    allr = read_tsv(out["ranking"]).set_index("feature")
    assert float(allr.loc["ABSENT_IN_S2", "pct_S2"]) == 0 and float(allr.loc["ABSENT_IN_S2", "combined"]) == 0
    assert "Spearman" in log and "3 pair(s)" in log and os.path.getsize(out["plot"]) > 0   # all pairs


def test_force_include_added_and_e403(synth, ranked, tmp_path):
    tmp, files = ranked
    rc, log, out = combine_genes(synth, files, str(tmp_path), n_hvg=30)
    first = read_tsv(out["genes"])["feature"].iloc[0]
    assert "G301" not in set(read_tsv(out["genes"])["feature"])
    rc, log, out = combine_genes(synth, files, str(tmp_path), n_hvg=30, force=["G301", first])
    assert rc == 0, log
    g = read_tsv(out["genes"])
    assert len(g) == 31 and g["feature"].iloc[-1] == "G301" and g["forced"].iloc[-1] == "TRUE"
    assert g.set_index("feature").loc[first, "forced"] == "FALSE"              # already selected: not "added"
    rc, log, _ = combine_genes(synth, files, str(tmp_path), force=["ABSENT_IN_S2"])
    assert rc != 0 and "[CLEO-E403]" in log and "ABSENT_IN_S2" in log
    rc, log, _ = combine_genes(synth, files, str(tmp_path), force=["NOT_A_GENE"])
    assert rc != 0 and "[CLEO-E403]" in log


def test_one_sample_allowed_with_note(synth, ranked, tmp_path):
    tmp, files = ranked
    rc, log, out = combine_genes(synth, files, str(tmp_path), samples=["S1"])
    assert rc == 0 and "[CLEO] NOTE: one sample" in log
    g = read_tsv(out["genes"])
    assert np.allclose(g["combined"].astype(float), g["pct_S1"].astype(float))


def test_pool_smaller_than_n_hvg_note(synth, ranked, tmp_path):
    tmp, files = ranked
    rc, log, out = combine_genes(synth, files, str(tmp_path), n_hvg=100000)
    assert rc == 0 and "fewer than features.n_hvg" in log
    allr = read_tsv(out["ranking"])
    assert len(read_tsv(out["genes"])) == (allr["combined"].astype(float) > 0).sum()


def test_reruns_identical(synth, ranked, tmp_path):
    tmp, files = ranked
    a = combine_genes(synth, files, str(tmp_path))[2]
    b = combine_genes(synth, files, str(tmp_path))[2]
    for k in ("genes", "ranking"):
        rd = (lambda p: gzip.open(p).read()) if p_gz(a[k]) else (lambda p: open(p, "rb").read())
        assert rd(a[k]) == rd(b[k])


def p_gz(p):
    return p.endswith(".gz")


def test_ties_broken_by_c_locale_name():
    """Equal combined and mean percentile: the name in byte order decides, whatever the R locale."""
    rc, out = r_eval(textwrap.dedent("""
        mk <- function(f, p) data.frame(feature = f, passed_detection = TRUE, percentile = p, stringsAsFactors = FALSE)
        tabs <- list(A = mk(c("b", "B", "a", "_z"), c(0.5, 0.5, 0.5, 1)), C = mk(c("b", "B", "a", "_z"), c(0.5, 0.5, 0.5, 1)))
        o <- cleo_combine(tabs, "min")$order
        stopifnot(identical(o, c("_z", "B", "a", "b")))
        Sys.setlocale("LC_COLLATE", "en_GB.UTF-8"); stopifnot(identical(cleo_combine(tabs, "min")$order, o))
        cat("OK\\n")"""))
    assert rc == 0 and "OK" in out, out


# ── combine peaks + ENCODE filter ─────────────────────────────────────────────────────────────────────────────────
def content_md5(path):
    """md5 of a file's UNCOMPRESSED content (what the rule param ccres_md5_unzipped holds; manifest md5_unzipped)."""
    import hashlib
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rb") as fh:
        return hashlib.md5(fh.read()).hexdigest()


def combine_peaks(synth, files, tmp, ccres=None, bed=None, top_percent=50, samples=None, extra_files=None, md5=None):
    """md5 = the expected content md5 passed as the rule param; by default the md5 of the cCRE file given (the file
    is then 'the expected one', so the other checks are reached)."""
    samples = samples or synth["samples"]
    ccres = ccres or synth["ccres"]
    if md5 is None:
        md5 = content_md5(ccres) if os.path.getsize(ccres) else "0" * 32
    n = len(os.listdir(tmp))
    out = {"peaks": os.path.join(tmp, f"vp{n}.tsv"), "ranking": os.path.join(tmp, f"pr{n}.tsv.gz"), "plot": os.path.join(tmp, f"pp{n}.png")}
    ranks = extra_files or [files[(s, "peak")] for s in samples]
    rc, log = run_r_rule("combine_peaks.R", tmp, "feat_combine_peaks",
                         {"ranks": ranks, "peaks": bed or synth["bed"], "ccres": ccres}, out,
                         {"samples": samples, "top_percent": top_percent, "rank_method": "min", "seed": 42,
                          "ccres_md5_unzipped": md5})
    return rc, log, out


def test_peaks_rank_all_then_els(synth, ranked, tmp_path):
    tmp, files = ranked
    rc, log, out = combine_peaks(synth, files, str(tmp_path), top_percent=50)
    assert rc == 0, log
    allr = read_tsv(out["ranking"])
    n_all = (allr["n_samples_detected"].astype(int) == 3).sum()
    top = allr[allr["selected_top"] == "TRUE"]
    assert len(top) == int(np.ceil(n_all * 50 / 100))                  # Skin: ceiling(n detected in ALL x pct / 100)
    final = read_tsv(out["peaks"])
    assert set(final["feature"]) == set(top["feature"]) & synth["els_peaks"]   # ELS AFTER ranking, pELS + dELS
    assert set(final["feature"]) == set(allr.loc[allr["selected_final"] == "TRUE", "feature"])
    # coordinates come from the BED by name: start0 = name start - 1 (Cleo's names, call_peaks.R:27-29)
    for _, r in final.iterrows():
        c, s1, e = r["feature"].split("_")
        assert r["chr"] == c and int(r["start0"]) == int(s1) - 1 and int(r["end"]) == int(e)
    assert "make-up of the" in log and "[CLEO-" not in log


def test_half_open_overlap_boundary(synth, ranked, tmp_path):
    """A cCRE that ends exactly at a peak's BED start shares no base (no overlap); one base more overlaps."""
    tmp, files = ranked
    rc, log, out = combine_peaks(synth, files, str(tmp_path), top_percent=100)
    assert rc == 0, log
    allr = read_tsv(out["ranking"]).set_index("feature")
    p300, p301 = synth["peaks"][300], synth["peaks"][301]
    assert allr.loc[p300, "has_ELS"] == "FALSE" and allr.loc[p300, "n_ccres"] == "0"
    assert allr.loc[p301, "has_ELS"] == "TRUE" and allr.loc[p301, "n_ccres"] == "1"


def test_e404_names_do_not_match_bed(synth, ranked, tmp_path):
    tmp, files = ranked
    bed = pd.read_csv(synth["bed"], sep="\t", header=None)
    bed[3] = bed[3].str.replace("_", "-")                                # chr1-... vs chr1_...
    b2 = os.path.join(tmp_path, "dash.bed"); bed.to_csv(b2, sep="\t", header=False, index=False)
    rc, log, _ = combine_peaks(synth, files, str(tmp_path), bed=b2)
    assert rc != 0 and "[CLEO-E404]" in log
    b3 = os.path.join(tmp_path, "noname.bed"); bed[[0, 1, 2]].to_csv(b3, sep="\t", header=False, index=False)
    rc, log, _ = combine_peaks(synth, files, str(tmp_path), bed=b3)
    assert rc != 0 and "[CLEO-E404]" in log


def test_e113_different_peak_sets(synth, ranked, tmp_path):
    tmp, files = ranked
    t = read_tsv(files[("S2", "peak")]).iloc[:-1]
    f = os.path.join(tmp_path, "S2_short.tsv"); t.to_csv(f, sep="\t", index=False)
    rc, log, _ = combine_peaks(synth, files, str(tmp_path), extra_files=[files[("S1", "peak")], f, files[("S3", "peak")]])
    assert rc != 0 and "[CLEO-E113]" in log


def test_e405_bad_ccre_files(synth, ranked, tmp_path):
    tmp, files = ranked
    c = pd.read_csv(synth["ccres"], sep="\t", header=None)
    f1 = os.path.join(tmp_path, "five_cols.bed"); c[[0, 1, 2, 3, 4]].to_csv(f1, sep="\t", header=False, index=False)
    rc, log, _ = combine_peaks(synth, files, str(tmp_path), ccres=f1)
    assert rc != 0 and "[CLEO-E405]" in log
    c2 = c.copy(); c2[5] = "PLS"
    f2 = os.path.join(tmp_path, "no_els.bed"); c2.to_csv(f2, sep="\t", header=False, index=False)
    rc, log, _ = combine_peaks(synth, files, str(tmp_path), ccres=f2)
    assert rc != 0 and "[CLEO-E405]" in log
    f3 = os.path.join(tmp_path, "empty.bed.gz"); open(f3, "w").close()     # e.g. an interrupted copy (the old resources_download stub left this; it now fails E014)
    rc, log, _ = combine_peaks(synth, files, str(tmp_path), ccres=f3)
    assert rc != 0 and "[CLEO-E405]" in log and "not ported yet" in log


# ── a cut-off / damaged / different cCRE file stops with E405; the good file passes ──────
MANIFEST_MD5_UNZIPPED = "220dfa7f897a080ecb5bf7235c67cf89"     # resources/manifest.yaml encode_ccres_grch38
REAL_CCRE = os.environ.get("CLEO_CCRE", os.path.join(REPO, "resources", "cache", "GRCh38-cCREs.bed.gz"))   # the real ENCODE file, if present


def test_manifest_md5_is_what_the_rule_passes():
    import yaml
    m = yaml.safe_load(open(os.path.join(REPO, "resources", "manifest.yaml")))["resources"]["encode_ccres_grch38"]
    assert m["md5_unzipped"] == MANIFEST_MD5_UNZIPPED
    rule = open(os.path.join(REPO, "workflow", "rules", "03_features.smk")).read()
    assert 'ccres_md5_unzipped=RESOURCE_MANIFEST["encode_ccres_grch38"]["md5_unzipped"]' in rule


def test_e405_cut_off_damaged_or_wrong_ccre_file(synth, ranked, tmp_path):
    tmp, files = ranked
    good_md5 = content_md5(synth["ccres"])
    raw = open(synth["ccres"], "rb").read()
    gz = gzip.compress(raw * 50, mtime=0)                               # big enough to cut mid-stream
    md5_gz = hashlib.md5(raw * 50).hexdigest()
    full = os.path.join(tmp_path, "full.bed.gz"); open(full, "wb").write(gz)
    rc, log, _ = combine_peaks(synth, files, str(tmp_path), ccres=full, md5=md5_gz)
    assert rc == 0 and "[CLEO-" not in log, log                        # the good (gz) file passes
    cut = os.path.join(tmp_path, "cut.bed.gz"); open(cut, "wb").write(gz[: len(gz) // 2])   # interrupted copy
    rc, log, _ = combine_peaks(synth, files, str(tmp_path), ccres=cut, md5=md5_gz)
    assert rc != 0 and "[CLEO-E405]" in log and "not the expected cCRE file" in log and cut in log, log
    bad = bytearray(gz); bad[len(bad) // 2] ^= 0xFF; bad[len(bad) // 2 + 1] ^= 0xFF        # damaged in the middle
    flip = os.path.join(tmp_path, "flip.bed.gz"); open(flip, "wb").write(bytes(bad))
    rc, log, _ = combine_peaks(synth, files, str(tmp_path), ccres=flip, md5=md5_gz)
    assert rc != 0 and "[CLEO-E405]" in log and ("could not be read completely" in log or "not the expected" in log), log
    rc, log, _ = combine_peaks(synth, files, str(tmp_path), md5="f" * 32)                    # wrong md5, readable file
    assert rc != 0 and "[CLEO-E405]" in log and "not the expected cCRE file" in log and good_md5 in log, log
    rc, log, _ = combine_peaks(synth, files, str(tmp_path), md5="")                          # no md5 passed
    assert rc != 0 and "[CLEO-E405]" in log and "no valid md5" in log, log


@pytest.mark.skipif(not os.path.exists(REAL_CCRE), reason="real cCRE file not on this machine (set CLEO_CCRE)")
def test_real_ccre_file_good_and_cut_after_2mb(tmp_path):
    cut = os.path.join(tmp_path, "cut2mb.bed.gz")
    open(cut, "wb").write(open(REAL_CCRE, "rb").read(2_000_000))        # the reviewer's test: first 2 MB
    rc, out = r_eval(textwrap.dedent(f"""
        cc <- cleo_read_ccres("{REAL_CCRE}", "{MANIFEST_MD5_UNZIPPED}")
        stopifnot(nrow(cc) == 1063878)
        cat("GOOD", nrow(cc), "\\n")
        r <- tryCatch(cleo_read_ccres("{cut}", "{MANIFEST_MD5_UNZIPPED}"), error = function(e) conditionMessage(e))
        stopifnot(is.character(r), grepl("^CLEO-E405 ", r), grepl("not the expected cCRE file", r))
        r <- tryCatch(cleo_read_ccres("{REAL_CCRE}", "{'0' * 32}"), error = function(e) conditionMessage(e))
        stopifnot(is.character(r), grepl("^CLEO-E405 ", r))
        cat("OK\\n")"""))
    assert rc == 0 and "GOOD 1063878" in out and "OK" in out, out


# ── subset (T5) ───────────────────────────────────────────────────────────────────────────────────────────────────
class _NL(dict):
    """Attribute + item access, like Snakemake's Namedlist (enough for CleoLog and the script)."""
    __getattr__ = dict.__getitem__


def run_subset(h5mu, genes, peaks, out):
    """The real subset_metacells.main() with a Snakemake-like object (same attributes the rule passes)."""
    import importlib
    import sys

    import subset_metacells as sm
    importlib.reload(sm)
    snk = _NL(input=_NL(mc=h5mu, genes=genes, peaks=peaks), output=_NL(h5mu=out), params=_NL(seed=42),
              wildcards=_NL(sample="S1"), log=[out + ".log"], rule="feat_subset_metacells")
    so, se = sys.stdout, sys.stderr
    try:
        sm.main(snk)
    finally:
        if sys.stdout not in (so, se):
            sys.stdout.close()
        sys.stdout, sys.stderr = so, se


def test_subset_keeps_values_order_and_names(synth, tmp_path):
    import mudata as md

    genes = ["NA", "GENE_UNDER_SCORE", "HLA-A", "G010", "Gene.dot"]
    peaks = [synth["peaks"][7], synth["peaks"][3]]
    gf = os.path.join(tmp_path, "g.tsv"); pd.DataFrame({"feature": genes, "x": 1}).to_csv(gf, sep="\t", index=False)
    pf = os.path.join(tmp_path, "p.tsv"); pd.DataFrame({"feature": peaks}).to_csv(pf, sep="\t", index=False)
    out = os.path.join(tmp_path, "S1.variable.h5mu")
    run_subset(synth["h5mu"]["S1"], gf, pf, out)
    a, b = md.read_h5mu(synth["h5mu"]["S1"]), md.read_h5mu(out)
    assert list(b.mod["rna"].var_names) == genes and list(b.mod["atac"].var_names) == peaks
    for mod, feats in (("rna", genes), ("atac", peaks)):
        x0, x1 = a.mod[mod][:, feats], b.mod[mod]
        assert (x0.X != x1.X).nnz == 0 and (x0.layers["counts"] != x1.layers["counts"]).nnz == 0   # nothing re-normalised
        assert x1.layers["counts"].dtype == a.mod[mod].layers["counts"].dtype
        assert list(x1.obs_names) == list(a.mod[mod].obs_names)
    assert b.uns["cleo_features"]["n_genes"] == 5


def test_subset_e404_missing_feature(synth, tmp_path):
    gf = os.path.join(tmp_path, "g.tsv"); pd.DataFrame({"feature": ["G001", "NOT_THERE"]}).to_csv(gf, sep="\t", index=False)
    pf = os.path.join(tmp_path, "p.tsv"); pd.DataFrame({"feature": [synth["peaks"][0]]}).to_csv(pf, sep="\t", index=False)
    with pytest.raises(SystemExit):
        run_subset(synth["h5mu"]["S1"], gf, pf, os.path.join(tmp_path, "x.h5mu"))
    assert "[CLEO-E404]" in open(os.path.join(tmp_path, "x.h5mu.log")).read()
