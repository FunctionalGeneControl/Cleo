"""Identity-TF rule (features.identity_tfs): the REAL module 03 scripts (gene_expression.R,
combine_genes.R) on synthetic metacells. Run from the repo root:  <venv>/bin/python -m pytest tests/features -q
The TF criteria themselves (tf_candidates.R = module 04's rule) are tested in tests/prior/test_module04.py.

Rule: Lambert TF with a JASPAR CORE motif (here: a hand-made tf_candidates.tsv) AND top `fraction` of mean log1p CP10k
in EVERY sample (ranked among the genes passing detection; rank <= the smallest whole k with k / n >= fraction; ties
share the best rank) AND detected, percentile > 0, VST variance > 0 and not constant in every sample.
Expected answers are recomputed here in numpy from the counts, independently of the R code.
"""
import os

import numpy as np
import pandas as pd
import pytest

from conftest import run_r_rule, write_h5mu


def read_tsv(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, na_filter=False)


def min_k(fraction, n):
    """Smallest whole k with k / n >= fraction (Skin's double comparison; = cleo_min_detected_count)."""
    k = max(0, int(np.floor(fraction * n)) - 1)
    while k < n and k / n < fraction:
        k += 1
    return k


def log1p_cp10k(c):
    tot = c.sum(axis=1, keepdims=True)
    return np.log1p(np.divide(c, tot, out=np.zeros_like(c), where=tot > 0) * 1e4)


@pytest.fixture(scope="module")
def idset(tmp_path_factory):
    """2 samples x 40 metacells; every metacell has the SAME total (a filler gene), so a gene with the same count in
    every metacell is exactly constant in log1p CP10k. Genes (TF_ = listed as TFs with a CORE motif):
      TF_HIGH     high + bursty in both samples                      -> identity TF
      TF_HIGH2    high + bursty in both                              -> identity TF (forced in one test)
      TF_CONST    high, the same count in every metacell of S2       -> fails ONLY the variability guard (W404)
      TF_ONEMISS  high in S1, low (but detected, variable) in S2     -> fails one sample (W404)
      TF_ABSENT2  high in S1, absent from S2                         -> fails one sample (W404: not ranked)
      TF_LOW      low everywhere                                     -> not an identity TF, no warning
      HIGH_NOTTF  high + bursty, not a TF                            -> never an identity TF
      PLANTVAR    very variable (in the top n_hvg)                    -> a TF already among the variable genes
    + 300 background genes G000.. and FILLER."""
    rng = np.random.default_rng(42)
    d = tmp_path_factory.mktemp("idtf")
    n_mc, samples = 40, ["S1", "S2"]
    special = ["TF_HIGH", "TF_HIGH2", "TF_CONST", "TF_ONEMISS", "TF_ABSENT2", "TF_LOW", "HIGH_NOTTF", "PLANTVAR"]
    bg = [f"G{i:03d}" for i in range(300)]
    genes = special + bg + ["FILLER"]
    mus = np.exp(rng.normal(0.5, 1.0, size=len(bg)))
    counts = {}
    for s in samples:
        c = np.zeros((n_mc, len(genes)))
        c[:, 8:8 + len(bg)] = rng.poisson(np.tile(mus, (n_mc, 1)))
        def bursty(base):
            x = rng.poisson(base, n_mc).astype(float); hit = rng.random(n_mc) < 0.3; x[hit] *= 3; return x
        c[:, 0] = bursty(200); c[:, 1] = bursty(150); c[:, 6] = bursty(180)
        c[:, 7] = rng.poisson(2, n_mc) * (rng.random(n_mc) < 0.4) * 20
        c[:, 2] = 120 if s == "S2" else bursty(120)
        c[:, 3] = bursty(160) if s == "S1" else rng.poisson(0.8, n_mc) + (np.arange(n_mc) % 3 == 0)
        c[:, 4] = bursty(170) if s == "S1" else 0
        c[:, 5] = rng.poisson(0.5, n_mc) + (np.arange(n_mc) % 2 == 0)
        tot = c[:, :-1].sum(axis=1)
        c[:, -1] = tot.max() - tot + 50          # same total in every metacell
        counts[s] = c
        write_h5mu(os.path.join(d, f"{s}.h5mu"), c, genes, np.ones((n_mc, 3), dtype=int), ["chr1_1_500", "chr1_1001_1500", "chr1_2001_2500"],
                   [f"SEACell-{i}" for i in range(n_mc)])
    tfc = pd.DataFrame({"gene": [g for g in special if g.startswith("TF_")] + ["PLANTVAR", "NOT_IN_DATA"]})
    tfc["up"] = tfc["gene"].str.upper(); tfc["dbd"] = "x"; tfc["tf_assessment"] = "Known motif"; tfc["has_core_motif"] = "TRUE"
    tfc.loc[len(tfc)] = ["G000", "G000", "x", "Known motif", "FALSE"]   # a Lambert TF WITHOUT a CORE motif: never a candidate
    tfp = os.path.join(d, "tf_candidates.tsv"); tfc.to_csv(tfp, sep="\t", index=False)
    tmp = str(d / "run")
    files = {}
    for s in samples:
        files[(s, "rank")] = os.path.join(tmp, f"{s}.gene_ranks.tsv")
        rc, log = run_r_rule("rank_features.R", tmp, "feat_rank_genes", {"mc": os.path.join(d, f"{s}.h5mu")}, [files[(s, "rank")]],
                             {"modality": "rna", "n_hvg": 5, "min_detected_fraction": 0.10, "seed": 42}, {"sample": s})
        assert rc == 0, log
        files[(s, "expr")] = os.path.join(tmp, f"{s}.gene_expression.tsv")
        rc, log = run_r_rule("gene_expression.R", tmp, "feat_gene_expression", {"mc": os.path.join(d, f"{s}.h5mu")}, [files[(s, "expr")]],
                             {"seed": 42}, {"sample": s})
        assert rc == 0, log
        files[(s, "expr_log")] = log
    return {"dir": str(d), "tmp": tmp, "samples": samples, "genes": genes, "counts": counts, "files": files, "tf": tfp}


def combine(idset, tmp, enabled=True, fraction=0.10, n_hvg=5, force=(), expr=None, tf=None):
    os.makedirs(tmp, exist_ok=True)
    n = len(os.listdir(tmp))
    out = {"genes": os.path.join(tmp, f"g{n}.tsv"), "ranking": os.path.join(tmp, f"r{n}.tsv.gz"),
           "identity": os.path.join(tmp, f"i{n}.tsv"), "plot": os.path.join(tmp, f"p{n}.png")}
    s = idset["samples"]
    inp = {"ranks": [idset["files"][(x, "rank")] for x in s]}
    if enabled:
        inp["expr"] = expr or [idset["files"][(x, "expr")] for x in s]
        inp["tf_candidates"] = tf or idset["tf"]
    rc, log = run_r_rule("combine_genes.R", tmp, "feat_combine_genes", inp, out,
                         {"samples": s, "n_hvg": n_hvg, "rank_method": "min", "force_include": list(force),
                          "identity_enabled": enabled, "identity_fraction": fraction, "seed": 42})
    return rc, log, out


def expected_identity(idset, fraction, tfs):
    """numpy: per sample, rank genes passing detection by mean log1p CP10k (ties min), top = rank <= k; guard."""
    ok = {g: True for g in tfs}
    for s in idset["samples"]:
        c = idset["counts"][s]; n_mc = c.shape[0]
        x = log1p_cp10k(c)
        m = pd.Series(x.mean(axis=0), index=idset["genes"])
        ndet = pd.Series((c > 0).sum(axis=0), index=idset["genes"])
        passed = ndet >= min_k(0.10, n_mc)
        mu = m[passed]
        rank = mu.rank(ascending=False, method="min")
        k = min_k(fraction, len(mu))
        const = pd.Series(np.ptp(x, axis=0) == 0, index=idset["genes"])
        for g in tfs:
            if g not in passed.index or not passed[g] or rank[g] > k or const[g]:
                ok[g] = False
    return {g for g, v in ok.items() if v}


def test_expression_table_equals_numpy(idset):
    for s in idset["samples"]:
        e = read_tsv(idset["files"][(s, "expr")]).set_index("feature")
        x = log1p_cp10k(idset["counts"][s])
        m = pd.Series(x.mean(axis=0), index=idset["genes"])
        v = pd.Series(x.var(axis=0, ddof=1), index=idset["genes"])
        assert np.allclose(e.loc[m.index, "mean_log1p_cp10k"].astype(float), m, rtol=0, atol=1e-12)
        assert np.allclose(e.loc[v.index, "var_log1p_cp10k"].astype(float), v, rtol=0, atol=1e-9)
        const = set(e.index[e["constant"] == "TRUE"])
        assert const == {g for g, p in zip(idset["genes"], np.ptp(x, axis=0)) if p == 0}
        if s == "S2":
            assert {"TF_CONST", "TF_ABSENT2"} <= const
        else:
            assert "TF_CONST" not in const
    assert "largest |recomputed log1p CP10k - stored X|" in idset["files"][("S2", "expr_log")]


def test_rule_selects_exactly_the_numpy_answer_and_warns(idset, tmp_path):
    rc, log, out = combine(idset, str(tmp_path))
    assert rc == 0, log
    tfs = ["TF_HIGH", "TF_HIGH2", "TF_CONST", "TF_ONEMISS", "TF_ABSENT2", "TF_LOW", "PLANTVAR"]
    exp = expected_identity(idset, 0.10, tfs)
    assert {"TF_HIGH", "TF_HIGH2"} <= exp and not exp & {"TF_CONST", "TF_ONEMISS", "TF_ABSENT2", "TF_LOW"}
    it = read_tsv(out["identity"]).set_index("feature")
    assert set(it.index[it["identity_tf"] == "TRUE"]) == exp
    assert "HIGH_NOTTF" not in it.index and "G000" not in it.index and "NOT_IN_DATA" not in it.index   # TF criteria
    # the variability guard: TF_CONST is top in both samples but constant in S2 -> fails ONLY (3)
    assert it.loc["TF_CONST", "in_top_every_sample"] == "TRUE" and it.loc["TF_CONST", "variable_every_sample"] == "FALSE"
    w = sorted({l for l in log.splitlines() if l.startswith("  Detail :") and "only just miss the rule" in l})
    assert len(w) == 1, w                                                       # ONE W404 for all near misses
    w = w[0]
    assert "TF_CONST (top in every sample; not variable in S2)" in w
    assert "TF_ONEMISS (all samples but S2: mean-expression rank" in w
    assert "TF_ABSENT2 (all samples but S2: does not pass detection there)" in w
    assert "TF_LOW" not in w and "identity_tfs.tsv" in w
    # per-sample counts + the final list with worst rank and lowest percentile
    assert "COUNT  identity TFs: S1: genes ranked by mean expression (passing detection) / in the top 0.1" in log
    for g in exp:
        assert f"REPORT identity TF {g}: worst-sample mean-expression rank" in log


def test_flags_n_hvg_unaffected_and_order(idset, tmp_path):
    rc, log, off = combine(idset, str(tmp_path / "off"), enabled=False)
    assert rc == 0 and "identity_tfs.enabled is false" in log
    rc, log, on = combine(idset, str(tmp_path / "on"))
    assert rc == 0, log
    goff, gon = read_tsv(off["genes"]), read_tsv(on["genes"])
    assert len(goff) == 5 and set(goff["identity_tf"]) == {"FALSE"}
    assert len(read_tsv(off["identity"])) == 0 and "feature" in open(off["identity"]).readline()   # header only when off
    base = gon[(gon["forced"] == "FALSE") & (gon["identity_tf"] == "FALSE")]
    assert list(base["feature"]) == list(goff["feature"])                     # the top n_hvg are unchanged (not counted)
    added = list(gon.loc[gon["identity_tf"] == "TRUE", "feature"])
    it = read_tsv(on["identity"]).set_index("feature")
    ident = set(it.index[it["identity_tf"] == "TRUE"])
    assert set(added) == ident - set(goff["feature"]) and len(gon) == 5 + len(added)
    assert list(gon["feature"][5:]) == added                                   # appended after the n_hvg genes
    rk = read_tsv(on["ranking"]).set_index("feature")
    assert list(rk.loc[added, "rank"].astype(int)) == sorted(rk.loc[added, "rank"].astype(int))   # in ranking order
    assert set(rk.index[rk["identity_tf"] == "TRUE"]) == set(added)
    assert set(rk.index[rk["selected_final"] == "TRUE"]) == set(gon["feature"])
    for g in ident & set(goff["feature"]):                                     # an identity TF already variable: not "added"
        assert f"REPORT identity TF {g}:" in log and "already among the top n_hvg genes" in log


def test_forced_and_identity(idset, tmp_path):
    rc, log, on = combine(idset, str(tmp_path / "on"))
    assert rc == 0, log
    g0 = read_tsv(on["genes"])
    added = list(g0.loc[g0["identity_tf"] == "TRUE", "feature"])
    assert len(added) >= 1, "fixture: at least one identity TF outside the top n_hvg"
    f = added[0]
    nottf = "HIGH_NOTTF" if "HIGH_NOTTF" not in set(g0["feature"]) else "G001"
    rc, log, out = combine(idset, str(tmp_path / "f"), force=[f, nottf])
    assert rc == 0, log
    g = read_tsv(out["genes"]).set_index("feature")
    assert g.loc[f, "forced"] == "TRUE" and g.loc[f, "identity_tf"] == "FALSE"   # forced first: not flagged twice
    assert g.loc[nottf, "forced"] == "TRUE" and g.loc[nottf, "identity_tf"] == "FALSE"
    for x in added[1:]:
        assert g.loc[x, "identity_tf"] == "TRUE" and g.loc[x, "forced"] == "FALSE"
    assert f"REPORT identity TF {f}:" in log and "already added by force_include" in log
    assert len(g) == len(set(g.index)) == len(g0) + 1                           # + the non-TF forced gene only
    assert g[(g.forced == "FALSE") & (g.identity_tf == "FALSE")].shape[0] == 5   # n_hvg unchanged


def test_top_fraction_is_per_sample(idset, tmp_path):
    tfs = ["TF_HIGH", "TF_HIGH2", "TF_CONST", "TF_ONEMISS", "TF_ABSENT2", "TF_LOW", "PLANTVAR"]
    for f in (0.02, 0.10, 0.5, 1.0):
        rc, log, out = combine(idset, str(tmp_path / str(f)), fraction=f)
        assert rc == 0, log
        it = read_tsv(out["identity"]).set_index("feature")
        assert set(it.index[it["identity_tf"] == "TRUE"]) == expected_identity(idset, f, tfs), f
        # per-sample rank columns = numpy ranks among the genes passing detection
        for s in idset["samples"]:
            c = idset["counts"][s]; x = log1p_cp10k(c)
            m = pd.Series(x.mean(axis=0), index=idset["genes"])[pd.Series((c > 0).sum(axis=0), index=idset["genes"]) >= 4]
            r = m.rank(ascending=False, method="min")
            for gname in it.index:
                v = it.loc[gname, f"mean_rank_{s}"]
                assert (v == "NA" and gname not in r.index) or float(v) == r[gname]


def test_e414_mismatched_tables(idset, tmp_path):
    bad = os.path.join(str(tmp_path), "bad.tsv")
    e = read_tsv(idset["files"][("S2", "expr")]); e.iloc[1:].to_csv(bad, sep="\t", index=False)
    rc, log, _ = combine(idset, str(tmp_path / "a"), expr=[idset["files"][("S1", "expr")], bad])
    assert rc != 0 and "[CLEO-E414]" in log
    rc, log, _ = combine(idset, str(tmp_path / "b"), expr=[idset["files"][("S1", "expr")]])
    assert rc != 0 and "[CLEO-E414]" in log


def test_reruns_identical(idset, tmp_path):
    a = combine(idset, str(tmp_path / "a"))[2]; b = combine(idset, str(tmp_path / "b"))[2]
    for k in ("genes", "identity"):
        assert open(a[k], "rb").read() == open(b[k], "rb").read()
