"""The 2 x 2 arms of module 05 on small synthetic data: prior arm {real, identity} x fit {single, fused},
the new per-sample network rule, replication reading it, the per-donor fusion effect, the per-group 2 x 2 table,
the comparisons summary, and fold-parallel fusion. Group A = 3 samples (fused), group B = 1 sample (ridge only).
Every step runs the REAL workflow/scripts/05_cleo script with a Snakemake-made object, in pipeline order.
the downstream steps (replication, fusion effect, compare_arms, compare_groups) read the CALLED networks of
call_network.R. The main run calls every network in local_p at P > 0.5 / 0.9 (= the old P-cut sets), so the old
numbers must come back (test_local_p_downstream_equals_old_p_cut_scripts); a second run uses global_fdr (fdr0.15)."""
import hashlib
import os
import subprocess

import numpy as np
import pandas as pd
import pytest
import yaml

from cleo_helpers import (RSCRIPT, REPO, call_group, called_in, cnet, compare_outputs, design_for, groups_called_in, networks_of, read_parquet,
                          read_table, run_r_rule, spec_of, write_parquet)

FEATS = ["TF1", "TF2", "TF3", "GA", "GB", "GC", "GD", "chr1_101_600", "chr1_2001_2500", "chr2_11_510"]
TYPES = ["TF"] * 3 + ["HVG"] * 4 + ["Enhancer"] * 3
GROUPS = {"A": ["A1", "A2", "A3"], "B": ["B1"]}
LABELS = {"A": ("A", 0), "B": ("B", 16)}           # A = the Timepoint-0 reference: the pair stays "A vs B"
CUTS = [0.5, 0.9]
GRID = dict(min=0.01, max=1e4, n=15)
# the OLD replicate_edges.R (git 0230c65, it fitted the samples itself), kept byte-identical as a test fixture
OLD_REPLICATE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fixtures", "replicate_edges_0230c65.R")
OLD_REPLICATE_MD5 = "11e196fedf2b9c4ca380ef6809bfc0c0"
CALLS_LP = [("p0.5", "local_p", 0.5), ("p0.9", "local_p", 0.9)]
CALLS_FDR = [("fdr0.15", "global_fdr", 0.15)]
BASE_DOWN = "6cbd97b"      # paper-final before the downstream switch (the P-cut scripts)


def downstream(R, T, pe, calls, tag=""):
    """replication, fusion effect, compare_arms, compare_groups on the called networks (output names + tag)."""
    ids = [c for c, _, _ in calls]
    logs = {}
    arms = ["real", "identity"]
    for g, smps in GROUPS.items():
        for pr in arms:
            G = os.path.join(R, "group", g, pr)
            sn = [os.path.join(G, f"sample_network/{s}/edges.tsv.gz") for s in smps]
            if len(smps) >= 2:
                f, k = called_in(R, [(g, pr, cnet("single", s, smps)) for s in smps], calls)
                rc, log = run_r_rule("replicate_edges.R", T, "cleo_replicate_edges", dict(sample_edges=sn, called=f),
                                     dict(table=os.path.join(G, f"network/replication{tag}.tsv"), ridge_edges=os.path.join(G, f"network/ridge_edges{tag}.tsv.gz")),
                                     dict(calls=ids, called_keys=k, samples=smps), dict(group=g, prior=pr))
                assert rc == 0, log
            f, k = called_in(R, [(g, pr, cnet(fit, s, smps)) for s in smps for fit in ("fused", "single")], calls)
            rc, log = run_r_rule("fusion_effect.R", T, "cleo_fusion_effect",
                dict(group_edges=os.path.join(G, "network/edges.tsv.gz"), group_summary=os.path.join(G, "network/network_summary.tsv"), sample_edges=sn,
                     real_prior=pe["real"], called=f),
                [os.path.join(G, f"comparison/fusion_effect{tag}.tsv")], dict(calls=ids, called_keys=k, samples=smps), dict(group=g, prior=pr))
            assert rc == 0, log
            logs[f"fe_{g}_{pr}"] = log
        GG = os.path.join(R, "group", g)
        nets = [cnet("fused", s, smps) for s in smps] + [cnet(n, smps[0], smps) for n in ("average", "consensus")] + [cnet("single", s, smps) for s in smps]
        f1, k1 = called_in(R, [(g, p, n) for p in arms for n in nets], calls)
        f2, k2 = called_in(R, [(g, p, cnet(n, smps[0], smps)) for p in arms for n in ("average", "consensus")], calls, ("summary.tsv",))
        ins = dict(group_edges=[f"{GG}/{p}/network/edges.tsv.gz" for p in arms], strengths=[f"{GG}/{p}/calibration/prior_strength.yaml" for p in arms],
                   real_prior=pe["real"], replication=[f"{GG}/{p}/network/replication{tag}.tsv" for p in arms] if len(smps) >= 2 else [],
                   fusion_effect=[f"{GG}/{p}/comparison/fusion_effect{tag}.tsv" for p in arms],
                   sample_edges=[f"{GG}/{p}/sample_network/{s}/edges.tsv.gz" for p in arms for s in smps], called=f1 + f2)
        rc, log = run_r_rule("compare_arms.R", T, "cleo_compare_arms", ins, [f"{GG}/comparison/arms_summary{tag}.tsv"],
                             dict(priors=arms, samples=smps, single_sample=True, calls=ids, called_keys=k1 + k2), dict(group=g))
        assert rc == 0, log
        logs[f"arms_{g}"] = log
    f, k = groups_called_in(R, GROUPS, arms, calls)
    ins = dict(group_edges=[os.path.join(R, "group", g, p, "network/edges.tsv.gz") for g in GROUPS for p in arms],
               strengths=[os.path.join(R, "group", g, p, "calibration/prior_strength.yaml") for g in GROUPS for p in arms],
               sample_edges=[os.path.join(R, "group", g, p, f"sample_network/{s}/edges.tsv.gz") for g in GROUPS for p in arms for s in GROUPS[g]],
               arms=[os.path.join(R, "group", g, f"comparison/arms_summary{tag}.tsv") for g in GROUPS], real_prior=pe["real"], called=f)
    rc, log = run_r_rule("compare_groups.R", T, "cleo_compare_groups", ins, compare_outputs(os.path.join(R, "global/comparison"), tag),
                         dict(groups=list(GROUPS), priors=arms, group_samples=GROUPS, single_sample=True, calls=ids, called_keys=k,
                              design=design_for(GROUPS, LABELS, columns=("Condition",), level="condition")[0]))
    assert rc == 0, log
    logs["groups"] = log
    return logs


def simulate(d):
    rng = np.random.default_rng(42)
    p = len(FEATS)
    om = np.eye(p)
    true = [(0, 3), (0, 7), (1, 4), (2, 5), (3, 7), (4, 8), (5, 9), (1, 6)]
    for i, j in true:
        om[i, j] = om[j, i] = 0.35
    cov = np.linalg.inv(om)
    files = {}
    for g, smps in GROUPS.items():
        for s in smps:
            y = rng.multivariate_normal(np.zeros(p), cov, size=60)
            y = (y - y.mean(0)) / y.std(0, ddof=1)
            df = pd.DataFrame(y, columns=FEATS); df.insert(0, "metacell", [f"{s}_mc{i}" for i in range(60)])
            files[s] = os.path.join(d, f"{s}.feature_matrix.parquet"); write_parquet(df, files[s])
    pd.DataFrame({"feature": FEATS, "type": TYPES}).to_csv(os.path.join(d, "selected_features.tsv"), sep="\t", index=False)
    pr = pd.DataFrame([(FEATS[i], FEATS[j], "PCHi-C_high_confidence") for i, j in true[:5]] + [(FEATS[0], FEATS[9], "JASPAR2024_CORE")],
                      columns=["node_1", "node_2", "method"])
    pr.to_csv(os.path.join(d, "prior.tsv.gz"), sep="\t", index=False, compression="gzip")
    return files


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    d = str(tmp_path_factory.mktemp("arms"))
    mats = simulate(d)
    R = os.path.join(d, "results"); T = os.path.join(d, "tmp")
    sf = os.path.join(d, "selected_features.tsv")

    def ok(rc_log):
        rc, log = rc_log
        assert rc == 0, log
        return log

    pe = {"real": os.path.join(R, "global/prior/real/prior_edges.tsv"), "identity": os.path.join(R, "global/prior/identity/prior_edges.tsv")}
    ok(run_r_rule("prepare_real_prior.R", T, "cleo_prepare_real_prior", dict(prior=os.path.join(d, "prior.tsv.gz"), features=sf), [pe["real"]], {}))
    os.makedirs(os.path.dirname(pe["identity"]), exist_ok=True)
    open(pe["identity"], "w").write("node_1\tnode_2\tsources\tn_sources\n")      # = rule cleo_make_noprior_marker
    logs = {}
    for g, smps in GROUPS.items():
        for pr in ("real", "identity"):
            G = os.path.join(R, "group", g, pr)
            st = os.path.join(G, "calibration/prior_strength.yaml")
            if pr == "real":       # calibration is unchanged code (keratinocyte reproduction); a fixed safe a here
                os.makedirs(os.path.dirname(st), exist_ok=True)
                yaml.safe_dump(dict(group=g, prior="real", target_type="prior", a=0.02, b=0.98, choice_rule="best"), open(st, "w"))
            else:
                logs[f"choose_{g}"] = ok(run_r_rule("choose_prior_strength.R", T, "cleo_choose_prior_strength", dict(tables=[pe[pr]]),
                                                    dict(strength=st, summary=os.path.join(G, "calibration/calibration_summary.tsv")),
                                                    dict(choice_rule="best"), dict(group=g, prior=pr)))
            for s in smps:
                ok(run_r_rule("tune_ridge.R", T, "cleo_tune_ridge", dict(matrix=mats[s], prior=pe[pr], strength=st),
                              dict(lam=os.path.join(G, f"ridge/{s}.ridge.tsv"), folds=os.path.join(G, f"ridge/{s}.folds.tsv")),
                              dict(k_fold=5, lambda_grid=GRID), dict(group=g, prior=pr, sample=s)))
            ridge = [os.path.join(G, f"ridge/{s}.ridge.tsv") for s in smps]
            fit = []
            if len(smps) >= 2:
                fit = [os.path.join(G, "fusion/fusion_fit.rds")]
                for th, tag in ((1, ""), (3, "_t3")):
                    logs[f"fusion_{g}_{pr}{tag}"] = ok(run_r_rule("fit_fusion.R", T, "cleo_fit_fusion",
                        dict(matrices=[mats[s] for s in smps], ridge=ridge, folds=[os.path.join(G, f"ridge/{s}.folds.tsv") for s in smps],
                             prior=pe[pr], strength=st),
                        dict(fit=os.path.join(G, f"fusion{tag}/fusion_fit.rds"), cv=os.path.join(G, f"fusion{tag}/fusion_cv.tsv")),
                        dict(lambda_fusion_range=dict(min=0.1, max=1000), maxit=200, samples=smps), dict(group=g, prior=pr), threads=th))
            ok(run_r_rule("build_network.R", T, "cleo_build_network",
                          dict(fit=fit, matrices=[mats[s] for s in smps], ridge=ridge, prior=pe[pr], strength=st, features=sf),
                          dict(edges=os.path.join(G, "network/edges.tsv.gz"), summary=os.path.join(G, "network/network_summary.tsv"),
                               graph=os.path.join(G, "network/network.graphml")),
                          dict(p_cuts=CUTS, samples=smps, consensus_min_samples="all"), dict(group=g, prior=pr)))
            sn = []
            for s in smps:
                o = os.path.join(G, f"sample_network/{s}")
                logs[f"sn_{g}_{pr}_{s}"] = ok(run_r_rule("build_sample_network.R", T, "cleo_build_sample_network",
                    dict(matrix=mats[s], ridge=os.path.join(G, f"ridge/{s}.ridge.tsv"), prior=pe[pr], strength=st, features=sf),
                    dict(edges=f"{o}/edges.tsv.gz", summary=f"{o}/network_summary.tsv", graph=f"{o}/network.graphml"),
                    dict(p_cuts=CUTS, group_samples=smps), dict(group=g, prior=pr, sample=s)))
                sn.append(f"{o}/edges.tsv.gz")
            for calls in (CALLS_LP, CALLS_FDR):
                call_group(T, G, g, pr, smps, sf, pe[pr], st, calls)
            if len(smps) >= 2:
                # the OLD replicate_edges.R (it fitted the samples itself), same inputs: must give the same files
                old = open(OLD_REPLICATE).read()      # vendored copy: no git needed, works in the squashed repo
                assert old.strip()
                ok(run_r_rule("replicate_edges.R", T, "cleo_replicate_edges_old",
                              dict(ridge=ridge, matrices=[mats[s] for s in smps], prior=pe[pr], strength=st),
                              dict(table=os.path.join(G, "old/replication.tsv"), ridge_edges=os.path.join(G, "old/ridge_edges.tsv.gz")),
                              dict(p_cuts=CUTS, samples=smps), dict(group=g, prior=pr), src=old))
    logs.update(downstream(R, T, pe, CALLS_LP))
    logs.update({f"fdr_{k}": v for k, v in downstream(R, T, pe, CALLS_FDR, "_fdr").items()})
    return dict(R=R, logs=logs, mats=mats, d=d, T=T, sf=sf, pe=pe)


def tsv(path):
    return pd.read_csv(path, sep="\t")


def test_identity_arm_is_a0(run):
    for g in GROUPS:
        st = yaml.safe_load(open(os.path.join(run["R"], "group", g, "identity/calibration/prior_strength.yaml")))
        assert st["a"] == 0 and st["target_type"] == "identity"
        e = tsv(os.path.join(run["R"], "group", g, "identity/network/edges.tsv.gz"))
        assert not e.prior.any()                                     # the data-only arm has no prior pairs


def test_sample_networks_equal_old_replication_fits(run):
    for pr in ("real", "identity"):
        G = os.path.join(run["R"], "group/A", pr)
        new, old = tsv(f"{G}/network/ridge_edges.tsv.gz"), tsv(f"{G}/old/ridge_edges.tsv.gz")
        assert list(new.columns) == list(old.columns) and (new.node_1 == old.node_1).all() and (new.node_2 == old.node_2).all()
        assert np.max(np.abs(new.iloc[:, 2:].values - old.iloc[:, 2:].values)) == 0
        # replication reads the called networks; in local_p (P > cut) the numbers are the old ones exactly
        nr = tsv(f"{G}/network/replication.tsv")
        nr = nr[nr.edge_set == "full"].drop(columns="edge_set").rename(columns={"call": "cut"})
        nr["cut"] = nr.cut.str[1:].astype(float)
        od = tsv(f"{G}/old/replication.tsv")
        pd.testing.assert_frame_equal(nr.sort_values(["cut", "comparison"]).reset_index(drop=True)[list(od.columns)],
                                      od.sort_values(["cut", "comparison"]).reset_index(drop=True))
        for s in GROUPS["A"]:
            sn = tsv(f"{G}/sample_network/{s}/edges.tsv.gz")
            assert np.array_equal(sn.pcor.values, new[f"pcor_{s}"].values)
            sm = tsv(f"{G}/sample_network/{s}/network_summary.tsv")
            assert list(sm.cut) == CUTS and (sm.n_metacells == 60).all() and (sm.n_features == len(FEATS)).all()
            assert "SAFETY" in run["logs"][f"sn_A_{pr}_{s}"]


def test_single_sample_group_equals_group_network(run):
    for pr in ("real", "identity"):
        G = os.path.join(run["R"], "group/B", pr)
        ge, sn = tsv(f"{G}/network/edges.tsv.gz"), tsv(f"{G}/sample_network/B1/edges.tsv.gz")
        m = ge.set_index(["node_1", "node_2"]).loc[list(zip(sn.node_1, sn.node_2))]
        assert np.max(np.abs(m.pcor_B1.values - sn.pcor.values)) < 1e-12
        fe = tsv(f"{G}/comparison/fusion_effect.tsv")
        assert (fe.gained_by_fusion == 0).all() and (fe.lost_by_fusion == 0).all() and (fe.pcor_max_abs_diff < 1e-10).all()
        assert fe.note.str.contains("1-sample group").all()
        assert "NOTE   1-sample group" in run["logs"][f"sn_B_{pr}_B1"]


def test_fusion_effect_per_donor(run):
    fe = tsv(os.path.join(run["R"], "group/A/real/comparison/fusion_effect.tsv"))
    assert sorted(fe["sample"].unique()) == GROUPS["A"] and sorted(fe.call.unique()) == ["p0.5", "p0.9"]
    assert set(fe.edge_set) == {"full", "strict"} and (fe[fe.edge_set == "strict"].edges_single.values <= fe[fe.edge_set == "full"].edges_single.values).all()
    assert (fe.edges_fused - fe.edges_single == fe.gained_by_fusion - fe.lost_by_fusion).all()
    assert (fe.pcor_rel_frobenius > 0).all() and fe.pcor_r.between(-1, 1).all()


def test_old_replicate_fixture_unchanged():
    assert hashlib.md5(open(OLD_REPLICATE, "rb").read()).hexdigest() == OLD_REPLICATE_MD5


def test_fusion_effect_prior_uses_real_prior(run):
    # gained_prior / lost_prior count the REAL prior's pairs in every arm (the identity arm's own flag is all FALSE)
    rp = tsv(os.path.join(run["R"], "global/prior/real/prior_edges.tsv"))
    keys = set(zip(rp.node_1, rp.node_2)) | set(zip(rp.node_2, rp.node_1))
    n_nonzero = {}
    for pr in ("real", "identity"):
        G = os.path.join(run["R"], "group/A", pr)
        ge = tsv(f"{G}/network/edges.tsv.gz").set_index(["node_1", "node_2"])
        fe = tsv(f"{G}/comparison/fusion_effect.tsv")
        for s in GROUPS["A"]:
            sn = tsv(f"{G}/sample_network/{s}/edges.tsv.gz")
            isr = np.array([k in keys for k in zip(sn.node_1, sn.node_2)])
            if pr == "real":
                assert (isr == sn.prior.values.astype(bool)).all()      # real arm: the same pairs as its own flag
            pf = ge.loc[list(zip(sn.node_1, sn.node_2)), f"p_nonnull_{s}"].values
            for cc in CUTS:
                ks, kf = sn.p_nonnull.values > cc, pf > cc
                row = fe[(fe["sample"] == s) & (fe.call == f"p{cc}") & (fe.edge_set == "full")].iloc[0]
                assert row.gained_prior == (kf & ~ks & isr).sum() and row.lost_prior == (ks & ~kf & isr).sum()
                n_nonzero[pr] = n_nonzero.get(pr, 0) + row.gained_prior + row.lost_prior
    assert n_nonzero["identity"] > 0 and n_nonzero["real"] > 0           # informative in the identity arm (was always 0)


def test_fusion_threads_identical(run):
    for pr in ("real", "identity"):
        G = os.path.join(run["R"], "group/A", pr)
        a, b = tsv(f"{G}/fusion/fusion_cv.tsv"), tsv(f"{G}/fusion_t3/fusion_cv.tsv")
        pd.testing.assert_frame_equal(a, b)
        code = (f'a <- readRDS("{G}/fusion/fusion_fit.rds"); b <- readRDS("{G}/fusion_t3/fusion_fit.rds"); '
                f'cat(identical(a$Plist, b$Plist), identical(a$cv_trace, b$cv_trace))')
        out = subprocess.run([RSCRIPT, "-e", code], capture_output=True, text=True).stdout
        assert out.strip() == "TRUE TRUE", out
        assert "3 worker(s) for 5 folds" in run["logs"][f"fusion_A_{pr}_t3"]


def test_arms_summary_sections(run):
    a = tsv(os.path.join(run["R"], "group/A/comparison/arms_summary.tsv"))
    assert {"arm_settings", "edges_2x2", "fusion_gain_loss", "fusion_effect", "arm_overlap", "prior_enrichment", "replication"} <= set(a.section)
    e = a[(a.section == "edges_2x2") & (a.call == "p0.9")]
    assert set(e.edge_set) == {"full", "strict"}
    assert set(e.fit) == {"single", "fused"} and set(e.prior) == {"real", "identity"}
    assert {"average", "consensus", "median", "min", "max", "A1"} <= set(e.network)
    ov = a[a.section == "arm_overlap"]
    assert set(ov.prior) == {"real vs identity"} and {"jaccard", "shared_same_sign"} <= set(ov.metric)
    # the data-only arm's enrichment for REAL prior pairs is computed with the real prior's pairs
    pe = a[(a.section == "prior_enrichment") & (a.prior == "identity") & (a.metric == "real_prior_edges")]
    assert len(pe) and pe.value.notna().all()
    b = tsv(os.path.join(run["R"], "group/B/comparison/arms_summary.tsv"))
    assert (b[(b.section == "replication")].detail.str.contains("1-sample group")).all()


def test_prior_floor(run):
    # W510: floored average/consensus edges have P = 0 and keep their raw P; no kept average edge is
    # weaker than a floored one; arms_summary reports the floor and the real-only check
    for pr in ("real", "identity"):
        ge = tsv(os.path.join(run["R"], "group/A", pr, "network/edges.tsv.gz"))
        assert {"prior_floor", "prior_floor_average", "prior_floor_consensus", "p_nonnull_average_raw", "p_nonnull_consensus_raw"} <= set(ge.columns)
        fl = ge.prior_floor.astype(bool)
        assert (ge.loc[fl, "p_nonnull_average"] == 0).all() and (ge.loc[fl, "p_nonnull_consensus"] == 0).all()
        assert np.allclose(ge.loc[~fl, "p_nonnull_average"], ge.loc[~fl, "p_nonnull_average_raw"])
        assert np.allclose(ge.loc[~fl, "p_nonnull_consensus"], ge.loc[~fl, "p_nonnull_consensus_raw"])
        if fl.any():
            kept = ge.p_nonnull_average > min(CUTS)
            assert ge.loc[kept, "pcor_average"].abs().min() > ge.loc[fl, "pcor_average"].abs().max()
    a = tsv(os.path.join(run["R"], "group/A/comparison/arms_summary.tsv"))
    pf = a[a.section == "prior_floor"]
    assert {"removed_by_floor", "builtin_prior_pcor", "real_only_edges", "real_only_prior_edges", "real_all_median_abs_pcor"} <= set(pf.metric)
    assert pf[pf.metric == "removed_by_floor"].value.notna().all()
    assert set(pf[pf.metric == "real_only_edges"].prior) == {"real vs identity"}
    # identity arm: the built-in prior pcor is 0, so only exact zeros could be floored
    gi = tsv(os.path.join(run["R"], "group/A/identity/network/edges.tsv.gz"))
    assert (gi.loc[gi.prior_floor.astype(bool), "pcor_average"] == 0).all()


def test_arms_summary_builtin_prior_pcor(run):
    # arms_summary gives each arm's built-in prior pcor (the floor threshold); real arm a = 0.02 here.
    # The formula is checked against build_network.R's own value in test_prior_floor.py.
    from test_prior_floor import builtin_pcor
    for g in GROUPS:
        a = tsv(os.path.join(run["R"], "group", g, "comparison/arms_summary.tsv"))
        b = a[(a.section == "prior_floor") & (a.metric == "builtin_prior_pcor")].set_index("prior")
        assert abs(b.value["real"] - builtin_pcor(0.02, run["pe"]["real"], FEATS)) < 1e-12 and b.value["identity"] == 0
        assert b.detail["real"].startswith("real = prior-informed") and b.detail["identity"].startswith("identity = data-only")


def test_comparisons_summary_between_groups(run):
    c = tsv(os.path.join(run["R"], "global/comparison/comparisons_summary.tsv"))
    assert {"group_sizes", "between_groups", "within_group", "edges_2x2"} <= set(c.section)
    bg = c[c.section == "between_groups"]
    assert set(bg.group) == {"A vs B"} and set(bg.prior) == {"real", "identity"}
    assert {"single_per_donor", "single_k1", "fused_average", "fused_consensus"} <= set(bg.network)
    assert set(bg.call) == {"p0.5", "p0.9"} and set(bg.edge_set) == {"full", "strict"}
    assert {"edges_A_real_prior", "edges_A_other", "shared_same_sign_real_prior", "jaccard_median_real_prior"} <= set(bg.metric)
    assert bg.detail.str.contains("n A = 3, n B = 1; a A = 0.02").any()
    gs = c[c.section == "group_sizes"].set_index("group").value
    assert gs["A"] == 3 and gs["B"] == 1
    ed = read_table(os.path.join(run["R"], "global/comparison/between_group_edges.tsv.gz"))   # may be written empty
    assert {"level", "prior_arm", "call", "node_1", "node_2", "real_prior", "view", "group", "group_order", "timepoint", "called", "strict_A",
            "strict_B", "pcor", "lfdr", "lfdr_source", "qval", "below_prior_floor", "n_members_pos", "pattern", "sign_flip"} <= set(ed.columns)
    assert set(ed.view) == {"fused_average", "fused_consensus", "single_k1"} and list(ed.group.drop_duplicates()) == ["A", "B"]
    assert not c.network.astype(str).str.contains("size_matched").any()


# ── downstream on the CALLED networks ─────────────────────────────────────────────────────────────────────────────
def _git_show(path):
    r = subprocess.run(["git", "-C", REPO, "show", f"{BASE_DOWN}:{path}"], capture_output=True, text=True)
    if r.returncode != 0:
        pytest.skip(f"git history with {BASE_DOWN} not available (squashed repo)")
    return r.stdout


def _old_src(run, name):
    lib = os.path.join(run["d"], "old_compare_lib.R")
    open(lib, "w").write(_git_show("workflow/scripts/05_cleo/compare_lib.R"))
    src = _git_show(f"workflow/scripts/05_cleo/{name}")
    return src.replace('source(file.path(snakemake@scriptdir, "compare_lib.R"))', f'source("{lib}")')


def _long(df, extra_drop=()):
    """old long table (cut) / new (call + edge_set, full only) -> comparable frames"""
    if "edge_set" in df.columns:
        df = df[df.edge_set == "full"].drop(columns="edge_set")
        df = df.assign(cut=df.call.map(lambda c: float(c[1:]) if isinstance(c, str) else np.nan)).drop(columns="call")
    for c in extra_drop:
        df = df[~c(df)]
    keys = ["group", "section", "prior", "fit", "network", "cut", "metric"]
    df = df[keys + ["value", "detail"]].copy()
    df["cut"] = df.cut.fillna(-1)
    df["detail"] = df.detail.fillna("")
    return df.sort_values(keys).reset_index(drop=True)


def test_local_p_downstream_equals_old_p_cut_scripts(run):
    """REGRESSION: local_p (called sets = P > cut) through the NEW downstream scripts = the OLD P-cut scripts of
    paper-final 6cbd97b, number for number, for every full-network row (strict rows and the new fused_consensus view
    are additions)."""
    R, T, pe = run["R"], run["T"], run["pe"]
    arms = ["real", "identity"]
    for g, smps in GROUPS.items():
        for pr in arms:
            G = os.path.join(R, "group", g, pr)
            sn = [os.path.join(G, f"sample_network/{s}/edges.tsv.gz") for s in smps]
            rc, log = run_r_rule("x", T, "cleo_fusion_effect_old",
                dict(group_edges=os.path.join(G, "network/edges.tsv.gz"), group_summary=os.path.join(G, "network/network_summary.tsv"),
                     sample_edges=sn, real_prior=pe["real"]),
                [os.path.join(G, "old/fusion_effect.tsv")], dict(p_cuts=CUTS, samples=smps), dict(group=g, prior=pr),
                src=_old_src(run, "fusion_effect.R"))
            assert rc == 0, log
            new = tsv(os.path.join(G, "comparison/fusion_effect.tsv"))
            new = new[new.edge_set == "full"].drop(columns="edge_set").rename(columns={"call": "cut"})
            new["cut"] = new.cut.str[1:].astype(float)
            old = tsv(os.path.join(G, "old/fusion_effect.tsv"))
            pd.testing.assert_frame_equal(new[list(old.columns)].sort_values(["sample", "cut"]).reset_index(drop=True),
                                          old.sort_values(["sample", "cut"]).reset_index(drop=True))
            if len(smps) >= 2:
                rc, log = run_r_rule("x", T, "cleo_replicate_edges_old6", dict(sample_edges=sn),
                                     dict(table=os.path.join(G, "old/replication6.tsv"), ridge_edges=os.path.join(G, "old/ridge_edges6.tsv.gz")),
                                     dict(p_cuts=CUTS, samples=smps), dict(group=g, prior=pr), src=_git_show("workflow/scripts/05_cleo/replicate_edges.R"))
                assert rc == 0, log
                assert open(os.path.join(G, "old/ridge_edges6.tsv.gz"), "rb").read() is not None
                a, b = tsv(os.path.join(G, "old/ridge_edges6.tsv.gz")), tsv(os.path.join(G, "network/ridge_edges.tsv.gz"))
                pd.testing.assert_frame_equal(a, b)                                # ridge_edges.tsv.gz unchanged
        GG = os.path.join(R, "group", g)
        ins = dict(group_edges=[f"{GG}/{p}/network/edges.tsv.gz" for p in arms], strengths=[f"{GG}/{p}/calibration/prior_strength.yaml" for p in arms],
                   real_prior=pe["real"], replication=[f"{GG}/{p}/network/replication.tsv" for p in arms] if len(smps) >= 2 else [],
                   fusion_effect=[f"{GG}/{p}/old/fusion_effect.tsv" for p in arms],
                   sample_edges=[f"{GG}/{p}/sample_network/{s}/edges.tsv.gz" for p in arms for s in smps])
        if len(smps) >= 2:      # the old script reads the OLD replication format
            ins["replication"] = [f"{GG}/{p}/old/replication6.tsv" for p in arms]
        rc, log = run_r_rule("x", T, "cleo_compare_arms_old", ins, [f"{GG}/old/arms_summary.tsv"],
                             dict(priors=arms, samples=smps, single_sample=True, p_cuts=CUTS), dict(group=g), src=_old_src(run, "compare_arms.R"))
        assert rc == 0, log
        a = _long(tsv(f"{GG}/comparison/arms_summary.tsv"))
        b = _long(tsv(f"{GG}/old/arms_summary.tsv"))
        pd.testing.assert_frame_equal(a, b)
    ins = dict(group_edges=[os.path.join(R, "group", g, p, "network/edges.tsv.gz") for g in GROUPS for p in arms],
               strengths=[os.path.join(R, "group", g, p, "calibration/prior_strength.yaml") for g in GROUPS for p in arms],
               sample_edges=[os.path.join(R, "group", g, p, f"sample_network/{s}/edges.tsv.gz") for g in GROUPS for p in arms for s in GROUPS[g]],
               arms=[os.path.join(R, "group", g, "old/arms_summary.tsv") for g in GROUPS], real_prior=pe["real"])
    rc, log = run_r_rule("x", T, "cleo_compare_groups_old", ins,
                         dict(summary=os.path.join(R, "global/old/comparisons_summary.tsv"), edges=os.path.join(R, "global/old/between_group_edges.tsv.gz")),
                         dict(groups=list(GROUPS), priors=arms, group_samples=GROUPS, single_sample=True, p_cuts=CUTS, seed=42),
                         src=_old_src(run, "compare_groups.R"))
    assert rc == 0, log
    # the new summary adds group_order / pairs rows and the Timepoint in the detail; the old one had the
    # size-matched view (removed) -> drop those, every other row is the old number
    new = tsv(os.path.join(R, "global/comparison/comparisons_summary.tsv"))
    new = new[~new.section.isin(["group_order", "pairs"])].copy()
    new["detail"] = new.detail.astype(str).str.replace(r"; Timepoint A = 0, B = 16$", "", regex=True).replace("nan", np.nan)
    a = _long(new, (lambda d: d.network == "fused_consensus",))
    b = _long(tsv(os.path.join(R, "global/old/comparisons_summary.tsv")), (lambda d: d.network.astype(str).str.startswith("single_size_matched"),))
    pd.testing.assert_frame_equal(a, b)
    # between_group_edges: the new LONG table pivoted back to the old wide columns (full network, p0.9)
    ne, oe = read_table(os.path.join(R, "global/comparison/between_group_edges.tsv.gz")), read_table(os.path.join(R, "global/old/between_group_edges.tsv.gz"))
    ne = ne[ne.call == "p0.9"]
    wide = {}
    for (v, g), x in ne.groupby(["view", "group"]):
        col = {"fused_average": "in_average_", "fused_consensus": "in_consensus_", "single_k1": "in_single_k1_"}[v] + g
        wide[col] = x.set_index(["prior_arm", "node_1", "node_2"]).called
        if v == "fused_average":
            wide[f"pcor_average_{g}"] = x.set_index(["prior_arm", "node_1", "node_2"]).pcor
    wide["real_prior"] = ne.drop_duplicates(["prior_arm", "node_1", "node_2"]).set_index(["prior_arm", "node_1", "node_2"]).real_prior
    nw = pd.DataFrame(wide)
    oe = oe.set_index(["prior_arm", "node_1", "node_2"])
    assert set(oe.index) <= set(nw.index)                  # + pairs only in a consensus network (new view)
    cols = [c for c in oe.columns if c in nw.columns]
    assert len(cols) == 1 + 2 * 2 + 2                      # real_prior, in_average / in_single_k1 x 2 groups, pcor x 2 (6cbd97b had no consensus view)
    pd.testing.assert_frame_equal(nw.loc[oe.index, cols], oe[cols], check_dtype=False)


def test_global_fdr_downstream_counts_are_the_called_networks(run):
    """fdr0.15 run: every edges_2x2 count = n_called (full) / n_strict (strict) of that network's call summary;
    replication overlap = Python set overlap of the called single-sample networks; strict rows use the strict call."""
    R = run["R"]
    for g, smps in GROUPS.items():
        a = tsv(os.path.join(R, "group", g, "comparison/arms_summary_fdr.tsv"))
        assert set(a.call.dropna()) == {"fdr0.15"}
        for pr in ("real", "identity"):
            for _, row in a[(a.section == "edges_2x2") & (a.prior == pr) & a.network.isin(smps + ["average", "consensus"])].iterrows():
                net = cnet(row.fit if row.network in smps else row.network, row.network, smps)
                sm = tsv(os.path.join(R, "group", g, pr, "called/fdr0.15", net, "summary.tsv")).iloc[0]
                assert row.value == (sm.n_called if row.edge_set == "full" else sm.n_strict), (g, pr, row.network, row.edge_set)
            if len(smps) >= 2:
                rt = tsv(os.path.join(R, "group", g, pr, "network/replication_fdr.tsv"))
                sets = {}
                for s in smps:
                    c = read_table(os.path.join(R, "group", g, pr, "called/fdr0.15", f"single_{s}", "called_edges.tsv.gz"))
                    sets[s] = {"full": dict(zip(zip(c.node_1, c.node_2), np.sign(c.pcor))),
                               "strict": dict(zip(zip(c.node_1[c.strict_called], c.node_2[c.strict_called]), np.sign(c.pcor[c.strict_called])))}
                for _, r in rt[rt.n_samples == 2].iterrows():
                    x, y = r.comparison.split(" vs ")
                    A, B = sets[x][r.edge_set], sets[y][r.edge_set]
                    sh = set(A) & set(B)
                    assert r.overlap == len(sh) and r.same_sign == sum(A[k] == B[k] for k in sh)
                    assert r.edges == f"{len(A)} / {len(B)}"
    c = tsv(os.path.join(R, "global/comparison/comparisons_summary_fdr.tsv"))
    assert set(c[c.section == "between_groups"].call) == {"fdr0.15"}
