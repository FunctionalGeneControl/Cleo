"""Value of the prior and value of fusion (module 12) on SYNTHETIC called networks with answers counted by
hand: workflow/scripts/12_network_summary/{value_of_prior,value_of_fusion,collect_values}.R run as Snakemake runs them.

World (ns_helpers.py): 8 features (TF1 TF2 | G1 G2 G3 | E1 E2 E3) = 28 pairs, 15 strict-type pairs (6 TF-enhancer, 9
enhancer-gene); real prior = 4 strict pairs (TF1-E1 JASPAR, E1-G1 PCHiC, E2-G2 JASPAR+PCHiC, TF2-E3 ChIP).
Group A (S1, S2; fused): networks fused_S1/S2, average, consensus (EMPTY in both arms: W512 form), single_S1/S2.
Group C (C1): one network ridge_C1.
"""
import os

import numpy as np
import pandas as pd
import pytest
import yaml
from scipy.stats import fisher_exact
from scipy.stats.contingency import odds_ratio

from ns_helpers import CALL, FEATS, PRIOR, key, pairs, read_table, run_ns_rule, write_called, write_summary

# ---- the design (pcor of the saved all-pairs tables; called sets) ------------------------------------------------------
BASE = {k: 0.001 * (i + 1) for i, k in enumerate(key(a, b) for a, b in pairs())}      # every other pair: small, positive
AVG = {"real": {"E1|TF1": 0.30, "E1|G1": 0.25, "E2|G2": -0.20, "G1|G2": 0.15, "TF1|TF2": 0.12},
       "identity": {"E1|G1": 0.20, "G1|G2": -0.10, "G2|G3": 0.18, "E2|G2": -0.15, "E1|TF1": 0.01, "TF1|TF2": -0.02}}
AVG_CALLED = {"real": [("E1|TF1", True), ("E1|G1", True), ("E2|G2", False), ("G1|G2", False), ("TF1|TF2", False)],
              "identity": [("E1|G1", True), ("G1|G2", False), ("G2|G3", False), ("E2|G2", True)]}
SINGLE = {"S1": {"E1|TF1": 0.30, "G1|G2": 0.20, "G2|G3": 0.22, "E1|G1": 0.05, "E2|E3": -0.01},
          "S2": {"E1|G1": 0.30, "E2|E3": -0.25}}
FUSED = {"S1": {"E1|TF1": 0.28, "G1|G2": -0.12, "E1|G1": 0.20, "E2|E3": 0.15, "G2|G3": 0.02},
         "S2": {"E1|G1": 0.27, "E2|E3": -0.01}}
SINGLE_CALLED = {"S1": ["E1|TF1", "G1|G2", "G2|G3"], "S2": ["E1|G1", "E2|E3"]}
FUSED_CALLED = {"S1": ["E1|TF1", "G1|G2", "E1|G1", "E2|E3"], "S2": ["E1|G1"]}
STRICT_TYPE = {"E1|TF1", "E1|G1", "E2|G2"}
NETS_A = ["fused_S1", "fused_S2", "average", "consensus", "single_S1", "single_S2"]


def _pc(over, k):
    return over.get(k, BASE[k])


def _nodes(k):
    """key 'a|b' (sorted) -> the pair in the table's node order"""
    for a, b in pairs():
        if key(a, b) == k:
            return a, b
    raise KeyError(k)


def make_world(root, local_p=False):
    R = os.path.join(root, "results", "05_cleo")
    os.makedirs(os.path.join(R, "global", "features"))
    pd.DataFrame(FEATS, columns=["feature", "type"]).to_csv(os.path.join(R, "global", "features", "selected_features.tsv"), sep="\t", index=False)
    os.makedirs(os.path.join(R, "global", "prior", "real"))
    pd.DataFrame([(a, b, s, len(s.split(","))) for a, b, s in PRIOR], columns=["node_1", "node_2", "sources", "n_sources"]).to_csv(
        os.path.join(R, "global", "prior", "real", "prior_edges.tsv"), sep="\t", index=False)
    pk = {key(a, b) for a, b, _ in PRIOR}
    P = pairs()
    for arm in ("real", "identity"):
        G = os.path.join(R, "group", "A", arm)
        rows = []
        for a, b in P:
            k = key(a, b)
            rows.append(dict(node_1=a, node_2=b, prior=(k in pk) and arm == "real", pcor_S1=_pc(FUSED["S1"], k), p_nonnull_S1=0.5,
                             pcor_S2=_pc(FUSED["S2"], k), p_nonnull_S2=0.5, pcor_average=_pc(AVG[arm], k), p_nonnull_average=0.6,
                             p_nonnull_consensus=0.4))
        os.makedirs(os.path.join(G, "network"))
        pd.DataFrame(rows).to_csv(os.path.join(G, "network", "edges.tsv.gz"), sep="\t", index=False, compression="gzip")
        for s in ("S1", "S2"):
            os.makedirs(os.path.join(G, "sample_network", s))
            pd.DataFrame([dict(node_1=a, node_2=b, pcor=_pc(SINGLE[s], key(a, b)), p_nonnull=0.3) for a, b in P]).to_csv(
                os.path.join(G, "sample_network", s, "edges.tsv.gz"), sep="\t", index=False, compression="gzip")
        C = os.path.join(G, "called", "p0.5" if local_p else CALL)     # the call name carries the mode (E562)
        lf = 0.1
        for s in ("S1", "S2"):
            write_called(os.path.join(C, f"single_{s}", "called_edges.tsv.gz"),
                         [(*_nodes(k), SINGLE[s][k], k in STRICT_TYPE, lf) for k in SINGLE_CALLED[s]], f"single_{s}", local_p)
            write_called(os.path.join(C, f"fused_{s}", "called_edges.tsv.gz"),
                         [(*_nodes(k), FUSED[s][k], k in STRICT_TYPE, lf) for k in FUSED_CALLED[s]], f"fused_{s}", local_p)
            write_summary(os.path.join(C, f"single_{s}", "summary.tsv"), "A", arm, f"single_{s}", len(SINGLE_CALLED[s]), 0.11, 0.09, local_p=local_p)
            write_summary(os.path.join(C, f"fused_{s}", "summary.tsv"), "A", arm, f"fused_{s}", len(FUSED_CALLED[s]), 0.12, 0.08, local_p=local_p)
        write_called(os.path.join(C, "average", "called_edges.tsv.gz"),
                     [(*_nodes(k), AVG[arm][k], sc, lf) for k, sc in AVG_CALLED[arm]], "average", local_p)
        write_summary(os.path.join(C, "average", "summary.tsv"), "A", arm, "average", len(AVG_CALLED[arm]),
                      0.149 if arm == "real" else 0.148, 0.12 if arm == "real" else 0.13, kind="average", local_p=local_p)
        write_called(os.path.join(C, "consensus", "called_edges.tsv.gz"), [], "consensus", local_p)
        write_summary(os.path.join(C, "consensus", "summary.tsv"), "A", arm, "consensus", 0, "NA", "NA", kind="consensus",
                      members="S1:0_edges_called_excluded;S2:0.14", local_p=local_p)
        os.makedirs(os.path.join(G, "calibration"))
        st = dict(group="A", prior=arm, target_type="prior" if arm == "real" else "identity", a=0.02 if arm == "real" else 0, b=0.98)
        if arm == "real":
            st.update(a_cv=0.03, paired_delta_mean=-12.5, paired_se=3.1, paired_p=1e-4, mean_delta_nll_vs_noprior=-10.0)
        yaml.safe_dump(st, open(os.path.join(G, "calibration", "prior_strength.yaml"), "w"))
        os.makedirs(os.path.join(G, "ridge"))
        for s, lam in (("S1", 1.5), ("S2", 2.0)):
            pd.DataFrame([dict(sample=s, lambda_min=lam, lambda_1se=lam * 2, pinned_1se=False, min_mean_nll=50 + lam)]).to_csv(
                os.path.join(G, "ridge", f"{s}.ridge.tsv"), sep="\t", index=False)
        os.makedirs(os.path.join(G, "fusion"))
        pd.DataFrame(dict(sample=["S1", "S2"], lambda_ridge_raw=[1.5, 2.0], lambda_ridge_scaled=[150.0, 200.0], lambda_fusion=42.0,
                          cv_loss=1234.5, n_evaluations=20, n_failed_evaluations=0)).to_csv(
            os.path.join(G, "fusion", "fusion_cv.tsv"), sep="\t", index=False)
        # 1-sample group C: one network ridge_C1 (real: 1 edge; identity: 2 edges)
        GC = os.path.join(R, "group", "C", arm)
        os.makedirs(os.path.join(GC, "network"))
        pd.DataFrame([dict(node_1=a, node_2=b, prior=False, pcor_C1=0.4 if key(a, b) in ("E1|G1", "G1|G2") else BASE[key(a, b)],
                           p_nonnull_C1=0.5, pcor_average=0.0, p_nonnull_average=0.0, p_nonnull_consensus=0.0) for a, b in P]).to_csv(
            os.path.join(GC, "network", "edges.tsv.gz"), sep="\t", index=False, compression="gzip")
        cl = ["E1|G1"] if arm == "real" else ["E1|G1", "G1|G2"]
        CC = "p0.5" if local_p else CALL
        write_called(os.path.join(GC, "called", CC, "ridge_C1", "called_edges.tsv.gz"), [(*_nodes(k), 0.4, k == "E1|G1", lf) for k in cl], "ridge_C1", local_p)
        write_summary(os.path.join(GC, "called", CC, "ridge_C1", "summary.tsv"), "C", arm, "ridge_C1", len(cl), 0.1, 0.1, local_p=local_p)
        os.makedirs(os.path.join(GC, "calibration"))
        yaml.safe_dump(st, open(os.path.join(GC, "calibration", "prior_strength.yaml"), "w"))
        os.makedirs(os.path.join(GC, "ridge"))
        pd.DataFrame([dict(sample="C1", lambda_min=3.0, lambda_1se=6.0, pinned_1se=False, min_mean_nll=60.0)]).to_csv(
            os.path.join(GC, "ridge", "C1.ridge.tsv"), sep="\t", index=False)
    return R


def _called(R, g, priors, nets, call=CALL):
    keys, files = [], []
    for p in priors:
        for n in nets:
            for wh in ("called_edges.tsv.gz", "summary.tsv"):
                keys.append(f"{p}|{n}|{call}|{wh}")
                files.append(os.path.join(R, "group", g, p, "called", call, n, wh))
    return keys, files


def _pairs(R, g, priors, sources):
    keys, files = [], []
    for p in priors:
        for s in sources:
            keys.append(f"{p}|{s}")
            files.append(os.path.join(R, "group", g, p, "network", "edges.tsv.gz") if s == "group" else
                         os.path.join(R, "group", g, p, "sample_network", s, "edges.tsv.gz"))
    return keys, files


def run_vop(R, out, g="A", nets=NETS_A, sources=("group", "S1", "S2"), samples=("S1", "S2"), tmp=None, call=CALL):
    ck, cf = _called(R, g, ["real", "identity"], nets, call)
    pk, pf = _pairs(R, g, ["real", "identity"], sources)
    o = {k: os.path.join(out, g, f"vop_{k}{'.tsv.gz' if k == 'edges' else '.tsv'}") for k in ("summary", "breakdown", "edges")}
    rc, log = run_ns_rule("value_of_prior.R", tmp or out, "ns_value_of_prior",
                          dict(called=cf, pairs=pf, features=os.path.join(R, "global", "features", "selected_features.tsv"),
                               real_prior=os.path.join(R, "global", "prior", "real", "prior_edges.tsv"),
                               strength_real=os.path.join(R, "group", g, "real", "calibration", "prior_strength.yaml"),
                               strength_identity=os.path.join(R, "group", g, "identity", "calibration", "prior_strength.yaml")),
                          o, dict(network_set="cleo", samples=list(samples), networks=list(nets), calls=[call], called_keys=ck, pairs_keys=pk),
                          dict(group=g))
    return rc, log, o


def run_vof(R, out, g="A", prior="real", nets=NETS_A, sources=("group", "S1", "S2"), samples=("S1", "S2"), tmp=None, gain_file=None,
            network_set="cleo", call=CALL):
    ck, cf = _called(R, g, [prior], nets, call)
    pk, pf = _pairs(R, g, [prior], sources)
    o = {k: os.path.join(out, g, prior, f"vof_{k}{'.tsv.gz' if k == 'edges' else '.tsv'}") for k in ("summary", "recurrence", "edges")}
    G = os.path.join(R, "group", g, prior)
    rc, log = run_ns_rule("value_of_fusion.R", tmp or out, "ns_value_of_fusion",
                          dict(called=cf, pairs=pf, features=os.path.join(R, "global", "features", "selected_features.tsv"),
                               real_prior=os.path.join(R, "global", "prior", "real", "prior_edges.tsv"),
                               ridge=[os.path.join(G, "ridge", f"{s}.ridge.tsv") for s in samples],
                               fusion_cv=os.path.join(G, "fusion", "fusion_cv.tsv") if len(samples) > 1 else []),
                          o, dict(network_set=network_set, samples=list(samples), networks=list(nets), calls=[call], called_keys=ck, pairs_keys=pk,
                                  **({} if gain_file is None else dict(fusion_cv_per_sample=gain_file))),
                          dict(group=g, prior=prior))
    return rc, log, o


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    root = str(tmp_path_factory.mktemp("ns"))
    R = make_world(root)
    out = os.path.join(root, "out")
    vop = run_vop(R, out)
    vof = run_vof(R, out)
    return R, out, vop, vof


def _row(df, **kw):
    m = np.ones(len(df), bool)
    for k, v in kw.items():
        m &= (df[k].astype(str) == str(v)).values
    assert m.sum() == 1, (kw, m.sum())
    return df[m].iloc[0]


def _fisher(a, b, n_prior, n_non):
    t = [[a, n_prior - a], [b, n_non - b]]
    return (odds_ratio(t, kind="conditional").statistic, fisher_exact(t)[1], fisher_exact(t, alternative="greater")[1])


def test_value_of_prior_counts_by_hand(world):
    _, _, (rc, log, o), _ = world
    assert rc == 0, log[-3000:]
    s = pd.read_csv(o["summary"], sep="\t")
    assert len(s) == len(NETS_A) * 2                                              # 6 networks x 2 edge sets x 1 call
    r = _row(s, network="average", edge_set="full")
    exp = dict(n_universe_pairs=28, n_universe_prior_pairs=4, edges_real=5, edges_identity=4, shared=3, shared_same_sign=2,
               shared_sign_flip=1, real_only=2, identity_only=1, real_prior_edges=3, identity_prior_edges=2, shared_prior=2,
               real_only_prior=1, identity_only_prior=0, real_only_same_sign_in_identity=1, identity_only_same_sign_in_real=1)
    for k, v in exp.items():
        assert r[k] == v, (k, r[k], v)
    assert r.jaccard_any_sign == pytest.approx(3 / 6) and r.jaccard_same_sign == pytest.approx(2 / 6)
    assert r.share_prior_real == pytest.approx(3 / 5) and r.share_prior_identity == pytest.approx(2 / 4)
    assert r.enrichment_real == pytest.approx((3 / 4) / (2 / 24)) and r.enrichment_identity == pytest.approx((2 / 4) / (2 / 24))
    for arm, (a, b) in (("real", (3, 2)), ("identity", (2, 2))):
        orr, p2, pg = _fisher(a, b, 4, 24)
        assert r[f"fisher_or_{arm}"] == pytest.approx(orr, rel=1e-3)      # R: uniroot on the conditional MLE (tolerance ~1e-4)
        assert r[f"fisher_p_{arm}"] == pytest.approx(p2, rel=1e-6) and r[f"fisher_p_greater_{arm}"] == pytest.approx(pg, rel=1e-6)
    # gained: among the 24 pairs the identity arm did not call (2 prior, 22 non-prior): TF1-E1 (prior), TF1-TF2 (non-prior)
    orr, p2, pg = _fisher(1, 1, 2, 22)
    assert r.gained_rate_prior == pytest.approx(1 / 2) and r.gained_rate_nonprior == pytest.approx(1 / 22)
    assert r.fisher_or_gained == pytest.approx(orr, rel=1e-3) and r.fisher_p_gained == pytest.approx(p2) and r.fisher_p_greater_gained == pytest.approx(pg)
    # lost: among the 4 identity edges (2 prior, 2 non-prior): G2-G3 (non-prior)
    orr, p2, _ = _fisher(0, 1, 2, 2)
    assert r.lost_rate_prior == 0 and r.lost_rate_nonprior == pytest.approx(1 / 2) and r.fisher_p_lost == pytest.approx(p2)
    assert r.real_only_median_abs_pcor_real == pytest.approx(np.median([0.30, 0.12]))
    assert r.real_only_median_abs_pcor_identity == pytest.approx(np.median([0.01, 0.02]))
    assert r.shared_median_delta_pcor == pytest.approx(np.median([0.25 - 0.20, 0.15 + 0.10, -0.20 + 0.15]))
    assert (r.realised_fdr_real, r.realised_fdr_identity) == (0.149, 0.148)
    assert (r.a_real, r.a_cv_real, r.heldout_paired_delta_nll, r.heldout_paired_se, r.heldout_paired_p) == (0.02, 0.03, -12.5, 3.1, 1e-4)
    assert r.fit == "average" and pd.isna(r["sample"]) and r.network_set == "cleo" and r["mode"] == "global_fdr"


def test_value_of_prior_strict_edge_set(world):
    _, _, (_, _, o), _ = world
    r = _row(pd.read_csv(o["summary"], sep="\t"), network="average", edge_set="strict")
    # real strict call {TF1-E1, E1-G1} (E2-G2 is strict TYPE but not in the strict call), identity {E1-G1, E2-G2}
    exp = dict(n_universe_pairs=15, n_universe_prior_pairs=4, edges_real=2, edges_identity=2, shared=1, shared_same_sign=1,
               real_only=1, identity_only=1, real_prior_edges=2, identity_prior_edges=2)
    for k, v in exp.items():
        assert r[k] == v, (k, r[k], v)
    orr, p2, _ = _fisher(2, 0, 4, 11)
    assert r.fisher_p_real == pytest.approx(p2) and (r.realised_fdr_real, r.realised_fdr_identity) == (0.12, 0.13)


def test_value_of_prior_empty_consensus_and_identical_networks(world):
    _, _, (_, _, o), _ = world
    s = pd.read_csv(o["summary"], sep="\t")
    c = _row(s, network="consensus", edge_set="full")
    assert c.edges_real == 0 and c.edges_identity == 0 and pd.isna(c.jaccard_any_sign) and pd.isna(c.realised_fdr_real)
    assert pd.isna(c.share_prior_real) and c.member_realised_fdr_real == "S1:0_edges_called_excluded;S2:0.14"
    f = _row(s, network="fused_S1", edge_set="full")          # both arms have the same fused_S1 network here
    assert f.edges_real == f.edges_identity == f.shared_same_sign == 4 and f.jaccard_any_sign == 1 and f.fit == "fused" and f["sample"] == "S1"


def test_value_of_prior_breakdown_and_edges(world):
    _, _, (_, _, o), _ = world
    b = pd.read_csv(o["breakdown"], sep="\t", keep_default_na=False)
    av = b[(b.network == "average") & (b.edge_set == "full")]
    et = av[av.stratum_kind == "edge_type"].set_index("stratum")
    # 6 pair types (enh-TF = old TF-enhancer, enh-gene = old enhancer-gene; the other 4 = old "other") + classes
    assert et.loc["enh-TF", ["n_universe_pairs", "edges_real", "edges_identity"]].tolist() == [6, 1, 0]
    assert et.loc["enh-gene", ["n_universe_pairs", "edges_real", "edges_identity", "shared"]].tolist() == [9, 2, 2, 2]
    oth = et.loc[["enh-enh", "TF-gene", "gene-gene", "TF-TF"], ["n_universe_pairs", "edges_real", "edges_identity", "shared_same_sign"]]
    assert oth.n_universe_pairs.tolist() == [3, 6, 3, 1] and oth.sum().tolist() == [13, 2, 2, 0]
    ec = av[av.stratum_kind == "edge_class"].set_index("stratum")
    assert ec.loc["direct_regulatory", ["n_universe_pairs", "edges_real", "edges_identity"]].tolist() == [15, 3, 2]
    assert ec.loc[["indirect_regulatory", "conditional_coaccessibility"], ["n_universe_pairs", "edges_real", "edges_identity"]].sum().tolist() == [13, 2, 2]
    ps = av[av.stratum_kind == "prior_source"].set_index("stratum")
    assert sorted(ps.index) == ["ChIP", "JASPAR", "PCHiC"]
    assert ps.loc["JASPAR", ["n_universe_pairs", "edges_real", "edges_identity", "real_only"]].tolist() == [2, 2, 1, 1]
    assert ps.loc["PCHiC", ["n_universe_pairs", "edges_real", "edges_identity", "shared"]].tolist() == [2, 2, 2, 2]
    assert ps.loc["ChIP", ["edges_real", "edges_identity"]].tolist() == [0, 0]
    pr = av[av.stratum_kind == "prior"].set_index("stratum")
    assert pr.loc["prior_pair", "edges_real"] == 3 and pr.loc["non_prior_pair", "n_universe_pairs"] == 24
    strict_strata = set(b[(b.edge_set == "strict") & (b.stratum_kind == "edge_type")].stratum)
    assert strict_strata == {"enh-TF", "enh-gene"}
    e = read_table(o["edges"])
    ea = e[e.network == "average"].assign(k=lambda d: [key(a, c) for a, c in zip(d.node_1, d.node_2)]).set_index("k")
    assert len(ea) == 6
    assert ea.loc["E2|G2", "class"] == "shared_same_sign" and ea.loc["G1|G2", "class"] == "shared_sign_flip"
    assert ea.loc["E1|TF1", "class"] == "real_only" and ea.loc["G2|G3", "class"] == "identity_only"
    assert ea.loc["E1|TF1", "pcor_identity"] == pytest.approx(0.01) and ea.loc["E1|TF1", "delta_pcor"] == pytest.approx(0.29)
    assert bool(ea.loc["E1|TF1", "strict_called_real"]) and not bool(ea.loc["E2|G2", "strict_called_real"]) and bool(ea.loc["E2|G2", "strict_called_identity"])
    assert ea.loc["E2|G2", "prior_sources"] == "JASPAR,PCHiC" and pd.isna(ea.loc["G2|G3", "lfdr_real"])
    assert not (e.network == "consensus").any()


def test_value_of_fusion_counts_by_hand(world):
    _, _, _, (rc, log, o) = world
    assert rc == 0, log[-3000:]
    s = pd.read_csv(o["summary"], sep="\t")
    r = _row(s, sample="S1", edge_set="full")
    exp = dict(edges_single=3, edges_fused=4, shared=2, shared_same_sign=1, shared_sign_flip=1, gained_by_fusion=2, lost_by_fusion=1,
               gained_prior=1, lost_prior=0, gained_nonprior=1, lost_nonprior=1, gained_in_other_single=1, gained_in_no_other_single=1,
               lost_in_other_single=0, gained_same_sign_in_single_pcor=1)
    for k, v in exp.items():
        assert r[k] == v, (k, r[k], v)
    assert r.jaccard_any_sign == pytest.approx(2 / 5) and r.gained_other_singles_median == 0.5 and bool(r.applicable)
    assert r.gained_median_abs_pcor_single == pytest.approx(np.median([0.05, 0.01]))
    assert r.gained_median_abs_pcor_fused == pytest.approx(np.median([0.20, 0.15]))
    assert (r.lambda_fusion, r.fusion_cv_loss, r.lambda_ridge_raw, r.ridge_cv_min_mean_nll) == (42.0, 1234.5, 1.5, 51.5)
    assert pd.isna(r.heldout_fusion_gain) and "no fusion_cv_per_sample.tsv" in r.note      # no file (a run in older versions)
    # cut-free distances over every pair, recomputed here
    fus = np.array([_pc(FUSED["S1"], key(a, b)) for a, b in pairs()]); sing = np.array([_pc(SINGLE["S1"], key(a, b)) for a, b in pairs()])
    d = fus - sing
    assert r.pcor_rel_frobenius == pytest.approx(np.sqrt((d ** 2).sum()) / np.sqrt((sing ** 2).sum()))
    assert r.pcor_r == pytest.approx(np.corrcoef(fus, sing)[0, 1]) and r.pcor_max_abs_diff == pytest.approx(np.abs(d).max())
    r2 = _row(s, sample="S2", edge_set="full")
    assert (r2.edges_single, r2.edges_fused, r2.shared_same_sign, r2.gained_by_fusion, r2.lost_by_fusion, r2.lost_in_other_single) == (2, 1, 1, 0, 1, 0)
    st = _row(s, sample="S1", edge_set="strict")          # strict: single {TF1-E1}, fused {TF1-E1, E1-G1}
    assert (st.edges_single, st.edges_fused, st.gained_by_fusion, st.gained_prior) == (1, 2, 1, 1)


def test_value_of_fusion_recurrence_and_edges(world):
    _, _, _, (_, _, o) = world
    rec = pd.read_csv(o["recurrence"], sep="\t")
    f = rec[rec.edge_set == "full"].set_index("k")
    assert f.loc[1, ["edges_single_ge_k", "edges_fused_ge_k", "shared_ge_k", "gained_ge_k", "lost_ge_k"]].tolist() == [5, 4, 4, 0, 1]
    assert f.loc[2, ["edges_single_ge_k", "edges_fused_ge_k", "gained_ge_k", "lost_ge_k"]].tolist() == [0, 1, 1, 0]
    assert f.loc[1, "edges_average"] == 5 and f.loc[1, "edges_consensus"] == 0
    e = read_table(o["edges"])
    e1 = e[e["sample"] == "S1"].assign(k=lambda d: [key(a, c) for a, c in zip(d.node_1, d.node_2)]).set_index("k")
    assert e1.loc["E1|G1", "class"] == "gained" and e1.loc["E1|G1", "n_other_single_same_sign"] == 1
    assert e1.loc["E2|E3", "n_other_single_same_sign"] == 0 and e1.loc["G2|G3", "class"] == "lost"
    assert e1.loc["G1|G2", "class"] == "shared_sign_flip" and bool(e1.loc["E1|G1", "prior_pair"])


def test_one_sample_group(world, tmp_path):
    R = world[0]
    rc, log, o = run_vof(R, str(tmp_path), g="C", nets=["ridge_C1"], sources=("group",), samples=("C1",))
    assert rc == 0, log[-2000:]
    s = pd.read_csv(o["summary"], sep="\t")
    assert len(s) == 2 and not s.applicable.any() and s.edges_single.isna().all() and (s.lambda_ridge_raw == 3.0).all()
    assert "not applicable" in s.note.iloc[0]
    for k in ("recurrence", "edges"):
        first = (open(o[k]).readline() if k == "recurrence" else __import__("gzip").open(o[k], "rt").readline())
        assert first.startswith("# CLEO: this step ran; 0 rows passed") and "1-sample group" in first
        assert len(read_table(o[k])) == 0
    rc, log, o = run_vop(R, str(tmp_path), g="C", nets=["ridge_C1"], sources=("group",), samples=("C1",))
    assert rc == 0, log[-2000:]
    r = _row(pd.read_csv(o["summary"], sep="\t"), network="ridge_C1", edge_set="full")
    assert (r.edges_real, r.edges_identity, r.identity_only, r.fit) == (1, 2, 1, "ridge_only")


def test_local_p_reads_the_strict_filter(tmp_path):
    """local_p calls have no strict_called column: the strict network is the strict filter (as module 05 reads it)."""
    R = make_world(str(tmp_path / "w"), local_p=True)
    rc, log, o = run_vop(R, str(tmp_path / "o"), call="p0.5")
    assert rc == 0, log[-2000:]
    r = _row(pd.read_csv(o["summary"], sep="\t"), network="average", edge_set="strict")
    assert (r.edges_real, r.edges_identity) == (3, 2) and r["mode"] == "local_p"     # E2-G2 is strict type -> in


def test_mismatched_tables_stop_with_e557(tmp_path):
    R = make_world(str(tmp_path / "w"))
    f = os.path.join(R, "group", "A", "real", "called", CALL, "average", "called_edges.tsv.gz")
    d = read_table(f)
    d.loc[0, "pcor"] = 0.9                                         # not the saved pcor
    d.to_csv(f, sep="\t", index=False, compression="gzip")
    rc, log, _ = run_vop(R, str(tmp_path / "o"))
    assert rc == 1 and "CLEO-E557" in log and "called pcor differs" in log
    R = make_world(str(tmp_path / "w2"))
    rc, log, _ = run_vof(R, str(tmp_path / "o2"), nets=[n for n in NETS_A if n != "single_S2"])
    assert rc == 1 and "CLEO-E557" in log and "single_S2" in log


def test_collect_and_readme(world, tmp_path):
    R, out, (_, _, ov), (_, _, of) = world
    rc, log, o2 = run_vof(R, str(tmp_path), prior="identity")
    assert rc == 0, log[-2000:]
    o = {k: str(tmp_path / f"{k}.tsv") for k in ("vop_summary", "vop_breakdown", "vof_summary", "vof_recurrence")}
    o["readme"] = str(tmp_path / "README_columns.tsv")
    rc, log = run_ns_rule("collect_values.R", str(tmp_path / "c"), "ns_collect_values",
                          dict(vop_summary=[ov["summary"]], vop_breakdown=[ov["breakdown"]], vof_summary=[of["summary"], o2["summary"]],
                               vof_recurrence=[of["recurrence"], o2["recurrence"]]), o, dict(vop_on=True))
    assert rc == 0, log[-2000:]
    vs = pd.read_csv(o["vof_summary"], sep="\t")
    assert len(vs) == 2 * len(pd.read_csv(of["summary"], sep="\t")) and set(vs.prior) == {"real", "identity"}
    assert list(pd.read_csv(o["vop_summary"], sep="\t").columns) == list(pd.read_csv(ov["summary"], sep="\t").columns)
    rd = pd.read_csv(o["readme"], sep="\t")
    cols = pd.read_csv(os.path.join(os.path.dirname(__file__), "..", "..", "workflow", "scripts", "12_network_summary", "columns.tsv"), sep="\t")
    assert len(rd) == len(cols) and list(rd.columns) == ["table", "files", "column", "description"] and rd.description.str.len().min() > 3
    # no value-of-prior input (one prior arm): written empty, with the reason
    o3 = {k: str(tmp_path / f"e_{k}.tsv") for k in o}
    rc, log = run_ns_rule("collect_values.R", str(tmp_path / "c2"), "ns_collect_values",
                          dict(vop_summary=[], vop_breakdown=[], vof_summary=[of["summary"]], vof_recurrence=[of["recurrence"]]), o3, dict(vop_on=False))
    assert rc == 0, log[-2000:]
    assert open(o3["vop_summary"]).readline().startswith("# CLEO: this step ran; 0 rows passed (the value of the prior needs both")


def test_every_written_column_is_described(world):
    """columns.tsv is the one source of truth: each table's written columns are exactly its entries (the writers check
    it too, E901); every description is non-empty and no column is listed twice in a table."""
    _, _, (_, _, ov), (_, _, of) = world
    cols = pd.read_csv(os.path.join(os.path.dirname(__file__), "..", "..", "workflow", "scripts", "12_network_summary", "columns.tsv"), sep="\t")
    assert not cols.duplicated(["table", "column"]).any() and cols.description.str.len().min() > 3
    for tab, f in (("value_of_prior_summary", ov["summary"]), ("value_of_prior_breakdown", ov["breakdown"]), ("value_of_prior_edges", ov["edges"]),
                   ("value_of_fusion_summary", of["summary"]), ("value_of_fusion_recurrence", of["recurrence"]), ("value_of_fusion_edges", of["edges"])):
        c = cols[(cols.table == tab) & ~cols.description.str.startswith("[perm_noprior only]")]   # this world: global_fdr calls
        assert list(read_table(f).columns) == c.column.tolist(), tab


# ── per-donor held-out fusion gain (final-boot): read from module 05's fusion_cv_per_sample.tsv ─────────────
def _gain_file(path, lf=42.0):
    rows = []
    for s, n, lfu, lno in (("S1", 100, [10.0, 12.0], [11.0, 12.5]), ("S2", 100, [20.0, 21.0], [19.0, 20.5])):
        for f in (1, 2):
            rows.append(dict(sample=s, fold=str(f), n_heldout_metacells=n // 2, loss_fused=lfu[f - 1], loss_no_fusion=lno[f - 1]))
        rows.append(dict(sample=s, fold="all", n_heldout_metacells=n, loss_fused=sum(lfu), loss_no_fusion=sum(lno)))
    d = pd.DataFrame(rows)
    d["gain"] = d.loss_no_fusion - d.loss_fused
    d["gain_per_metacell"] = d.gain / d.n_heldout_metacells
    d["lambda_fusion"] = lf
    d["n_failed_folds_fused"] = 0
    d["n_failed_folds_no_fusion"] = 0
    d.to_csv(path, sep="\t", index=False)


def test_heldout_fusion_gain_filled_from_module05(world, tmp_path):
    """S1: no fusion 23.5 - fused 22.0 = gain 1.5 (0.015 per metacell); S2: 39.5 - 41.0 = -1.5 (fusion worse)."""
    R = world[0]
    gf = str(tmp_path / "fusion_cv_per_sample.tsv"); _gain_file(gf)
    rc, log, o = run_vof(R, str(tmp_path), gain_file=gf)
    assert rc == 0, log[-2000:]
    s = pd.read_csv(o["summary"], sep="\t")
    for smp, exp in (("S1", (100, 22.0, 23.5, 1.5, 0.015)), ("S2", (100, 41.0, 39.5, -1.5, -0.015))):
        for es in ("full", "strict"):
            r = _row(s, sample=smp, edge_set=es)
            got = (r.heldout_n_metacells, r.heldout_loss_fused, r.heldout_loss_no_fusion, r.heldout_fusion_gain, r.heldout_fusion_gain_per_metacell)
            assert got == pytest.approx(exp) and pd.isna(r.note), (smp, es, got)
    # module 07 set without the file: labelled NA
    rc, log, o = run_vof(R, str(tmp_path / "v"), gain_file=str(tmp_path / "absent.tsv"), network_set="variants/X")
    assert rc == 0, log[-2000:]
    s = pd.read_csv(o["summary"], sep="\t")
    assert s.heldout_fusion_gain.isna().all() and s.note.str.contains("not available for this network set").all()
    # a file from another run (other fusion penalty) is refused (E557)
    _gain_file(gf, lf=7.0)
    rc, log, _ = run_vof(R, str(tmp_path / "bad"), gain_file=gf)
    assert rc != 0 and "[CLEO-E557]" in log and "another fusion penalty" in log


# ---- strict B required, consensus sign, NOT-BUILT stubs, labels -------------------------------------------------------
def test_global_fdr_without_strict_called_stops_with_e562(tmp_path):
    """a global_fdr (call fdr*) called file without strict_called (an old call) stops the run, never falls back to the
    strict filter; a local_p (p*) file WITH strict_called is a mode mismatch, also E562."""
    R = make_world(str(tmp_path / "w"))
    f = os.path.join(R, "group", "A", "real", "called", CALL, "average", "called_edges.tsv.gz")
    d = read_table(f).drop(columns=["strict_called"])
    d.to_csv(f, sep="\t", index=False, compression="gzip")
    rc, log, _ = run_vop(R, str(tmp_path / "o"))
    assert rc == 1 and "CLEO-E562" in log and "no strict_called" in log
    rc, log, _ = run_vof(R, str(tmp_path / "o2"))
    assert rc == 1 and "CLEO-E562" in log                   # value of fusion reads the average too (its size, recurrence)
    R2 = make_world(str(tmp_path / "w2"), local_p=True)
    f2 = os.path.join(R2, "group", "A", "real", "called", "p0.5", "average", "called_edges.tsv.gz")
    d2 = read_table(f2); d2.insert(7, "strict_called", d2["strict"])
    d2.to_csv(f2, sep="\t", index=False, compression="gzip")
    rc, log, _ = run_vop(R2, str(tmp_path / "o3"), call="p0.5")
    assert rc == 1 and "CLEO-E562" in log and "local_p" in log


def test_consensus_sign_is_the_members_sign_not_the_average_sign(tmp_path):
    """T2D-like majority: the consensus edge E2-G2 is called + by its members (consensus_sign +1) although the
    average pcor is negative (-0.20, real arm); in the identity arm the members agree on - (-0.15). With consensus_sign
    it is a SIGN FLIP between the arms (with sign(pcor_average) it would wrongly be 'same sign'). The log counts it."""
    R = make_world(str(tmp_path / "w"))
    for arm, cs in (("real", [1]), ("identity", [-1])):
        C = os.path.join(R, "group", "A", arm, "called", CALL, "consensus")
        write_called(os.path.join(C, "called_edges.tsv.gz"), [(*_nodes("E2|G2"), AVG[arm]["E2|G2"], True, 0.05)], "consensus",
                     consensus_signs=cs)
    rc, log, o = run_vop(R, str(tmp_path / "o"))
    assert rc == 0, log[-2000:]
    r = _row(pd.read_csv(o["summary"], sep="\t"), network="consensus", edge_set="full")
    assert (r.edges_real, r.edges_identity, r.shared_same_sign, r.shared_sign_flip) == (1, 1, 0, 1)
    assert "CONSENSUS SIGN" in log and "1 of 1 called edge(s) have sign(pcor_average) != consensus_sign" in log
    assert "0 of 1 called edge(s) have sign(pcor_average) != consensus_sign" in log
    e = read_table(o["edges"])
    assert e[(e.network == "consensus")]["class"].tolist() == ["shared_sign_flip"]
    # a consensus file without consensus_sign: E563
    C = os.path.join(R, "group", "A", "real", "called", CALL, "consensus", "called_edges.tsv.gz")
    d = read_table(C).drop(columns=["consensus_sign"]); d.to_csv(C, sep="\t", index=False, compression="gzip")
    rc, log, _ = run_vop(R, str(tmp_path / "o2"))
    assert rc == 1 and "CLEO-E563" in log


def _stub_single(R, arm, s):
    """Replace sample s's single-sample network of one arm by a W561 stub (its edge table + its call), as module 05 writes it."""
    from ns_helpers import STUB_LINE, write_stub
    line = STUB_LINE.format(s=s, a=arm, g="A")
    G = os.path.join(R, "group", "A", arm)
    os.remove(os.path.join(G, "sample_network", s, "edges.tsv.gz"))
    write_stub(os.path.join(G, "sample_network", s, "edges.tsv.gz"), ["node_1", "node_2", "pcor", "p_nonnull"], line)
    C = os.path.join(G, "called", CALL, f"single_{s}")
    for f in os.listdir(C):
        os.remove(os.path.join(C, f))
    write_stub(os.path.join(C, "called_edges.tsv.gz"), ["network", "node_1", "node_2", "type_1", "type_2", "edge_type", "strict",
                                                         "strict_called", "prior", "pcor", "p_nonnull", "lfdr", "qval"], line)
    write_stub(os.path.join(C, "summary.tsv"), ["group", "prior", "call", "network", "status"], line,
               [("A", arm, CALL, f"single_{s}", "not_built_prior_floor")])
    return line


def test_not_built_single_network_is_excluded_and_labelled(tmp_path):
    """single_S2 of the real arm NOT BUILT (W561 stub). Value of the prior: single_S2 rows labelled (network_status,
    note), every count NA, no breakdown / edge rows; the other networks unchanged. Value of fusion (real): S2 rows
    labelled, S1's 'borrowed' counts and the recurrence over the built donor S1 only (donors_not_built = S2), never as an
    empty network."""
    R = make_world(str(tmp_path / "w"))
    R0 = make_world(str(tmp_path / "w0"))
    _stub_single(R, "real", "S2")
    rc, log, o = run_vop(R, str(tmp_path / "o"))
    assert rc == 0, log[-2000:]
    rc0, log0, o0 = run_vop(R0, str(tmp_path / "o0"))
    s = pd.read_csv(o["summary"], sep="\t"); s0 = pd.read_csv(o0["summary"], sep="\t")
    st = s[s.network == "single_S2"]
    assert len(st) == 2 and (st.network_status == "real arm not_built_prior_floor").all() and st.edges_real.isna().all()
    assert st.note.str.contains("NOT BUILT").all() and st.note.str.contains("0.0400").all() and st.jaccard_any_sign.isna().all()
    ok = s[s.network != "single_S2"].reset_index(drop=True); ok0 = s0[s0.network != "single_S2"].reset_index(drop=True)
    pd.testing.assert_frame_equal(ok, ok0, check_dtype=False)      # NA rows make some int columns float
    assert (ok.network_status == "built").all()
    b = pd.read_csv(o["breakdown"], sep="\t"); e = read_table(o["edges"])
    assert not (b.network == "single_S2").any() and not (e.network == "single_S2").any()
    assert "### CLEO WARNING W561" in log
    rc, log, f = run_vof(R, str(tmp_path / "f"))
    assert rc == 0, log[-2000:]
    v = pd.read_csv(f["summary"], sep="\t")
    s2 = v[v["sample"] == "S2"]
    assert len(s2) == 2 and (s2.network_status == "not_built_prior_floor").all() and s2.edges_single.isna().all()
    assert s2.note.str.contains("NOT BUILT").all() and (~s2.applicable.astype(bool)).all()
    s1 = v[(v["sample"] == "S1") & (v.edge_set == "full")].iloc[0]
    assert s1.network_status == "built" and s1.gained_in_other_single == 0 and "borrowed counts over the built donors only" in s1.note
    rec = pd.read_csv(f["recurrence"], sep="\t")
    assert rec.k.max() == 1 and (rec.donors_not_built == "S2").all()
    full1 = rec[(rec.edge_set == "full") & (rec.k == 1)].iloc[0]
    assert full1.edges_single_ge_k == len(SINGLE_CALLED["S1"]) and full1.edges_fused_ge_k == len(FUSED_CALLED["S1"])
    # a stub sample network whose CALL is not a stub: E561 (never read as empty)
    R3 = make_world(str(tmp_path / "w3"))
    from ns_helpers import STUB_LINE, write_stub
    G = os.path.join(R3, "group", "A", "real", "sample_network", "S2", "edges.tsv.gz"); os.remove(G)
    write_stub(G, ["node_1", "node_2", "pcor", "p_nonnull"], STUB_LINE.format(s="S2", a="real", g="A"))
    rc, log, _ = run_vof(R3, str(tmp_path / "f3"))
    assert rc == 1 and "CLEO-E561" in log


def test_enrichment_note_and_empty_network_note(world, tmp_path):
    """F4 (a, b): Inf / NaN enrichment get enrichment_note; a donor whose network is empty (0 edges called, W512) is
    labelled in note; built networks say network_status built."""
    R, out, (_, _, ov), (_, _, of) = world
    s = pd.read_csv(ov["summary"], sep="\t")
    c = _row(s, network="consensus", edge_set="full")            # empty in both arms: 0 / 0
    assert "enrichment_real = NaN" in c.enrichment_note and "enrichment_identity = NaN" in c.enrichment_note
    fin = s[np.isfinite(s.enrichment_real) & np.isfinite(s.enrichment_identity)]
    assert fin.enrichment_note.isna().all() or (fin.enrichment_note.fillna("") == "").all()
    R2 = make_world(str(tmp_path / "w"))
    C = os.path.join(R2, "group", "A", "real", "called", CALL, "single_S2", "called_edges.tsv.gz")
    write_called(C, [], "single_S2")
    rc, log, f = run_vof(R2, str(tmp_path / "f"))
    assert rc == 0, log[-2000:]
    v = pd.read_csv(f["summary"], sep="\t")
    r = v[(v["sample"] == "S2") & (v.edge_set == "full")].iloc[0]
    assert "single-sample full network EMPTY: 0 edges called" in r.note and r.network_status == "built" and r.edges_single == 0
