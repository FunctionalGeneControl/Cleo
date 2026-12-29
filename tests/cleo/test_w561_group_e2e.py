"""CLEO-W561 for the networks of cleo_build_network, end to end through the REAL Snakefile.
Before this, only a single-sample network that failed the prior floor (the CLEO-E510 condition)
was written as a labelled stub; a FUSED per-sample network or a 1-sample group's ridge-only network stopped the run.

Synthetic run folder (laptop, no conda), group_by Condition, 4 groups:
  Ctrl = a1, a2, a3 (Timepoint 0)  -> real arm: a2's FUSED network planted to fail the floor (a fused-donor stub in a
                                      group of 3: a2 must be EXCLUDED from the average and the consensus, labelled)
  Trt  = b1, b2     (Timepoint 16) -> real arm: BOTH fused networks planted (every donor a stub: the average and the
                                      consensus become stubs; the group's three outputs are stubs)
  Late = d1, d2     (Timepoint 48) -> untouched (so k-vs-rest still has 2 built groups in the real arm)
  Solo = c1         (Timepoint 24) -> real arm: c1's ridge lambda planted at 1e6 (the 1-sample group's ridge-only
                                      network ridge_c1 fails the floor, and so does its single-sample network)
How: as test_w561_e2e.py. Pass 1 runs cleo_tune_ridge + cleo_fit_fusion; then the plants (the fusion fit's precision
matrix of a donor replaced by its ridge fit at lambda 1e6 with the group's target: cleo_helpers.plant_fused_at_target;
mtimes put back); pass 2 runs everything from cleo_build_network down, module 12 included. The identity arm is
untouched everywhere. Runtime: a few minutes.
"""
import gzip
import os
import re
import time

import numpy as np
import pandas as pd
import pytest
import yaml

from cleo_helpers import plant_fused_at_target, read_table
from test_grouping import dry, make_run
from test_w561_e2e import FEATS, O, PASS1, PASS2, PRIOR, _first, _smk

ROWS = [("a1", "Ctrl", "0"), ("a2", "Ctrl", "0"), ("a3", "Ctrl", "0"), ("b1", "Trt", "16"), ("b2", "Trt", "16"),
        ("d1", "Late", "48"), ("d2", "Late", "48"), ("c1", "Solo", "24")]
GROUPS = {"Ctrl": ["a1", "a2", "a3"], "Trt": ["b1", "b2"], "Late": ["d1", "d2"], "Solo": ["c1"]}
FUSED = ["Ctrl", "Trt", "Late"]
MARK = "# CLEO WARNING W561: NETWORK NOT BUILT - prior floor (E510): "
NB = "not_built_prior_floor"


def _seed(run):
    R = os.path.join(run, O, "05_cleo")
    os.makedirs(f"{R}/global/features", exist_ok=True)
    pd.DataFrame(FEATS, columns=["feature", "type"]).to_csv(f"{R}/global/features/selected_features.tsv", sep="\t", index=False)
    for pr in ("real", "identity"):
        os.makedirs(f"{R}/global/prior/{pr}", exist_ok=True)
        pe = pd.DataFrame(PRIOR if pr == "real" else [], columns=["node_1", "node_2"]).assign(sources="x", n_sources=1)
        pe.to_csv(f"{R}/global/prior/{pr}/prior_edges.tsv", sep="\t", index=False)
    rng = np.random.default_rng(7)
    shared = rng.normal(size=(80, len(FEATS)))
    for s, cond, _ in ROWS:
        Z = 0.6 * shared + rng.normal(size=shared.shape)
        Z[:, 6] += 0.8 * Z[:, 0]; Z[:, 3] += 0.7 * Z[:, 6]; Z[:, 7] += 0.6 * Z[:, 1]; Z[:, 4] += 0.5 * Z[:, 7]
        if cond != "Ctrl":
            Z[:, 8] += 0.7 * Z[:, 2]
        Z = (Z - Z.mean(0)) / Z.std(0, ddof=1)
        df = pd.DataFrame(Z, columns=[f for f, _ in FEATS]); df.insert(0, "metacell", [f"{s}_m{i}" for i in range(len(Z))])
        os.makedirs(f"{R}/sample/{s}", exist_ok=True)
        from cleo_helpers import write_parquet
        write_parquet(df, f"{R}/sample/{s}/{s}.feature_matrix.parquet")
    for g in GROUPS:
        for pr in ("real", "identity"):
            os.makedirs(f"{R}/group/{g}/{pr}/calibration", exist_ok=True)
            st = (dict(group=g, prior=pr, target_type="prior", a=0.02, b=0.98, choice_rule="best") if pr == "real" else
                  dict(group=g, prior=pr, target_type="identity", a=0, b=1, choice_rule="no_prior"))
            yaml.safe_dump(st, open(f"{R}/group/{g}/{pr}/calibration/prior_strength.yaml", "w"))


@pytest.fixture(scope="module")
def e2e(tmp_path_factory):
    run = make_run(str(tmp_path_factory.mktemp("w561g") / "run"), ROWS, "Condition")
    p = f"{run}/config/config.yaml"
    c = yaml.safe_load(open(p))
    c["network_summary"].update(dict(enabled=True, tf_annotation=False,
                                     prior_effect_sample=dict(enabled=True, n_boot=20)))
    c["cleo"]["k_fold"] = 5
    c["cleo"]["ridge"]["lambda_grid"]["n"] = 25
    c["cleo"]["fusion"].update(dict(maxit=60, threads=1))
    c["cleo"]["calling"]["mode"] = "global_fdr"   # these W561 e2e tests pin the global_fdr call (perm_noprior is the default)
    yaml.safe_dump(c, open(p, "w"), sort_keys=False)
    targets = ["cleo_all", f"{O}/12_network_summary/global/value_of_prior_summary.tsv",
               f"{O}/12_network_summary/global/prior_effect_sample_summary.tsv"]
    rc, out = dry(run, *targets)
    assert rc == 0, out[-3000:]
    allowed = set(PASS1 + PASS2)
    for blk in re.split(r"\n(?=(?:local)?rule \S+:\n)", out):
        m = re.match(r"(?:local)?rule (\S+):\n", blk)
        if not m or m.group(1) in allowed:
            continue
        o = re.search(r"^    output: (.*)$", blk, re.M)
        for f in (o.group(1).split(", ") if o else []):
            f = os.path.join(run, f)
            os.makedirs(os.path.dirname(f), exist_ok=True)
            if not os.path.exists(f):
                open(f, "w").close()
    _seed(run)
    t0 = time.time() - 86400
    for d, _, fs in os.walk(run):
        for f in fs:
            os.utime(os.path.join(d, f), (t0, t0))
    R5 = os.path.join(run, O, "05_cleo")
    pass1 = ([f"{O}/05_cleo/group/{g}/{pr}/fusion/fusion_fit.rds" for g in FUSED for pr in ("real", "identity")] +
             [f"{O}/05_cleo/group/Solo/{pr}/ridge/c1.ridge.tsv" for pr in ("real", "identity")])
    rc, log1 = _smk(run, "--allowed-rules", *PASS1, "--", *pass1)
    assert rc == 0, log1[-4000:]
    # PLANTS (real arm only): Ctrl a2 fused; Trt b1 + b2 fused; Solo c1 ridge-only (lambda 1e6)
    for g, donors in (("Ctrl", ["a2"]), ("Trt", ["b1", "b2"])):
        G = f"{R5}/group/{g}/real"
        plant_fused_at_target(f"{G}/fusion/fusion_fit.rds", donors, [f"{R5}/sample/{s}/{s}.feature_matrix.parquet" for s in donors],
                              f"{R5}/global/prior/real/prior_edges.tsv", f"{G}/calibration/prior_strength.yaml")
        os.utime(f"{G}/fusion/fusion_fit.rds", (t0 + 3600, t0 + 3600))
    rf = f"{R5}/group/Solo/real/ridge/c1.ridge.tsv"
    r = pd.read_csv(rf, sep="\t"); r["lambda_min"] = 1e6; r.to_csv(rf, sep="\t", index=False)
    os.utime(rf, (t0 + 3600, t0 + 3600))
    rc, log2 = _smk(run, "--allowed-rules", *PASS2, "--", *targets)
    assert rc == 0, log2[-6000:]
    return run, log2


def _g(run, g, pr="real"):
    return os.path.join(run, O, "05_cleo/group", g, pr)


def _gz_rows(path):
    with gzip.open(path, "rt") as fh:
        lines = fh.read().splitlines()
    return lines


# ---- (a) a fused donor NOT BUILT in a group of 3: excluded from the average and consensus, labelled ----------------
def test_fused_donor_stub_is_excluded_from_average_and_consensus(e2e):
    run, _ = e2e
    G = _g(run, "Ctrl")
    ns = pd.read_csv(f"{G}/network/network_summary.tsv", sep="\t")
    st = ns.groupby("network").status.first().to_dict()
    assert st == {"a1": "ok", "a2": NB, "a3": "ok", "average": "ok", "consensus": "ok"}, st
    assert (ns[ns.network.isin(["average", "consensus"])].members_excluded == f"a2:{NB}_excluded").all()
    assert (~ns[ns.network == "a2"].prior_floor_ok).any() and ns[ns.network == "a2"].not_built_reason.str.startswith(
        "fused_a2 (the fused per-sample network of a2), prior arm real (group Ctrl): P > ").all()
    e = pd.read_csv(f"{G}/network/edges.tsv.gz", sep="\t")
    assert not _first(f"{G}/network/edges.tsv.gz").startswith("#") and len(e) == 45
    assert e.pcor_a2.isna().all() and e.p_nonnull_a2.isna().all() and e.in_a2.isna().all()
    # THE EXCLUSION: the average is the mean of the BUILT donors only
    assert np.allclose(e.pcor_average, (e.pcor_a1 + e.pcor_a3) / 2, atol=1e-12)
    assert (e.consensus_same_sign == (np.sign(e.pcor_a1) == np.sign(e.pcor_a3))).all()
    # the identity arm is untouched: no status column, every donor in the average
    ei = pd.read_csv(f"{_g(run, 'Ctrl', 'identity')}/network/edges.tsv.gz", sep="\t")
    assert np.allclose(ei.pcor_average, (ei.pcor_a1 + ei.pcor_a2 + ei.pcor_a3) / 3, atol=1e-12)
    assert "status" not in pd.read_csv(f"{_g(run, 'Ctrl', 'identity')}/network/network_summary.tsv", sep="\t").columns
    # calling: fused_a2 is a stub; the consensus lists a2 as excluded, k over the built donors
    C = f"{G}/called/fdr0.15"
    for f in ("called_edges.tsv.gz", "pagerank.tsv", "summary.tsv"):
        assert _first(f"{C}/fused_a2/{f}").startswith(MARK + "fused_a2 (the fused per-sample network of a2), prior arm real (group Ctrl)"), f
    assert 'This is NOT "0 edges called".' in _first(f"{C}/fused_a2/called_edges.tsv.gz")
    cs = pd.read_csv(f"{C}/consensus/summary.tsv", sep="\t")
    assert cs.member_realised_fdr.iloc[0].endswith(f"a2:{NB}_excluded") and "a1:" in cs.member_realised_fdr.iloc[0]
    assert cs.member_realised_fdr_strict.iloc[0].endswith(f"a2:{NB}_excluded")
    assert int(cs.n_samples.iloc[0]) == 2 and int(cs.k.iloc[0]) == 2
    assert int(pd.read_csv(f"{C}/average/summary.tsv", sep="\t").n_samples.iloc[0]) == 2
    lg = open(os.path.join(run, "output/logs/05_cleo/group/Ctrl/real/called/fdr0.15/consensus/cleo_call_network.log")).read()
    assert "MEMBER EXCLUDED" in lg and "member a2 NOT BUILT" in lg
    cal = pd.read_csv(f"{C}/calling_summary.tsv", sep="\t").set_index("network")
    assert cal.status["fused_a2"] == NB and (cal.drop("fused_a2").status == "ok").all() and pd.isna(cal.n_called["fused_a2"])
    pr = read_table(f"{C}/pagerank_all.tsv.gz", sep="\t")
    assert "fused_a2" not in set(pr.network) and "fused_a1" in set(pr.network)
    blog = open(os.path.join(run, "output/logs/05_cleo/group/Ctrl/real/network/cleo_build_network.log")).read()
    assert "###  CLEO WARNING W561: NETWORK NOT BUILT - prior floor (CLEO-E510 condition): fused_a2" in blog
    assert "EXCLUDED from the group's average and consensus (built from 2 of 3 samples: a1, a3)" in blog


def test_fused_donor_stub_downstream_labels(e2e):
    run, _ = e2e
    G = _g(run, "Ctrl")
    fe = pd.read_csv(f"{G}/comparison/fusion_effect.tsv", sep="\t")
    a2 = fe[fe["sample"] == "a2"]
    assert len(a2) and a2.edges_fused.isna().all() and a2.pcor_rms_diff.isna().all()
    assert a2.note.str.contains("fused_a2 (the fused per-sample network of a2)", regex=False).all() and a2.note.str.startswith(NB).all()
    assert fe[fe["sample"] != "a2"].edges_fused.notna().all()
    arms = pd.read_csv(os.path.join(run, O, "05_cleo/group/Ctrl/comparison/arms_summary.tsv"), sep="\t")
    x = arms[(arms.section == "edges_2x2") & (arms.prior == "real") & (arms.fit == "fused")]
    assert x[x.network == "a2"].value.isna().all() and x[x.network == "a2"].detail.str.startswith(NB).all()
    assert x[x.network.isin(["average", "consensus"])].detail.str.contains("built from 2 of 3 donors: a2 NOT BUILT, EXCLUDED").all()
    assert x[x.network.isin(["average", "consensus", "a1", "a3"])].value.notna().all()
    fg = arms[(arms.section == "fusion_gain_loss") & (arms.prior == "real")]
    assert fg.value.notna().all() and fg.detail.str.contains("a2 NOT BUILT, EXCLUDED").all()
    C = os.path.join(run, O, "05_cleo/global/comparison")
    cs = pd.read_csv(f"{C}/comparisons_summary.tsv", sep="\t")
    b = cs[(cs.section == "between_groups") & (cs.prior == "real") & (cs.network == "fused_average") & (cs.group == "Ctrl vs Late")]
    assert len(b) and b.value.notna().all() and b.detail.str.contains("Ctrl: fused donor(s) NOT BUILT, EXCLUDED from the average and consensus", regex=False).all()
    be = read_table(f"{C}/between_group_edges.tsv.gz", sep="\t")
    c = be[(be.group == "Ctrl") & (be.prior_arm == "real") & (be.view == "fused_consensus")]
    assert len(c) and (c.network == "consensus (NOT BUILT, excluded, W561: a2)").all() and (c.n_members == 2).all()
    assert c.called.notna().all()
    ci = be[(be.group == "Ctrl") & (be.prior_arm == "identity") & (be.view == "fused_consensus")]
    assert (ci.network == "consensus").all() and (ci.n_members == 3).all()
    N = os.path.join(run, O, "12_network_summary")
    vf = pd.read_csv(f"{N}/global/value_of_fusion_summary.tsv", sep="\t")
    v = vf[(vf.group == "Ctrl") & (vf.prior == "real") & (vf["sample"] == "a2")]
    assert len(v) == 2 and (v.network_status == NB).all() and v.edges_fused.isna().all() and (v.applicable.astype(str) == "False").all()
    assert v.note.str.contains("fused network NOT BUILT").all()
    assert (vf[(vf.group == "Ctrl") & (vf.prior == "real") & (vf["sample"] != "a2")].network_status == "built").all()
    rc = pd.read_csv(f"{N}/global/value_of_fusion_recurrence.tsv", sep="\t")
    r = rc[(rc.group == "Ctrl") & (rc.prior == "real")]
    assert (r.donors_not_built == "a2").all() and r.k.max() == 2
    vp = pd.read_csv(f"{N}/global/value_of_prior_summary.tsv", sep="\t")
    s = vp[(vp.group == "Ctrl") & (vp.network == "fused_a2")]
    assert len(s) == 2 and (s.network_status == f"real arm {NB}").all() and s.edges_real.isna().all()
    assert (vp[(vp.group == "Ctrl") & (vp.network == "average")].network_status == "built").all()


# ---- every donor of a group NOT BUILT: the average and consensus become stubs too ----------------------------------
def test_all_donors_stub_makes_average_and_consensus_stubs(e2e):
    run, _ = e2e
    G = _g(run, "Trt")
    for f in ("edges.tsv.gz", "network_summary.tsv"):
        assert _first(f"{G}/network/{f}").startswith(MARK + "every network of group Trt (fused_b1, fused_b2, average, consensus), prior arm real"), f
    assert len(_gz_rows(f"{G}/network/edges.tsv.gz")) == 2                              # the stub line + the header: 0 edge rows
    assert "CLEO WARNING W561: NETWORK NOT BUILT" in open(f"{G}/network/network.graphml").read()
    C = f"{G}/called/fdr0.15"
    for n in ("fused_b1", "fused_b2", "average", "consensus"):
        assert _first(f"{C}/{n}/called_edges.tsv.gz").startswith(MARK), n
    assert _first(f"{C}/average/called_edges.tsv.gz").startswith(MARK + "average of group Trt, prior arm real: NOT BUILT because EVERY member")
    for s in ("b1", "b2"):
        assert not _first(f"{C}/single_{s}/called_edges.tsv.gz").startswith("# CLEO WARNING")   # their single-sample networks are built (maybe empty)
    cal = pd.read_csv(f"{C}/calling_summary.tsv", sep="\t").set_index("network")
    assert (cal.loc[["fused_b1", "fused_b2", "average", "consensus"]].status == NB).all() and (cal.loc[["single_b1", "single_b2"]].status == "ok").all()
    arms = pd.read_csv(os.path.join(run, O, "05_cleo/group/Trt/comparison/arms_summary.tsv"), sep="\t")
    av = arms[(arms.prior == "real") & (arms.section == "edges_2x2") & (arms.fit == "fused")]
    assert av.value.isna().all() and av.detail.str.startswith(NB).all()
    fg = arms[(arms.prior == "real") & (arms.section == "fusion_gain_loss")]
    assert len(fg) and fg.value.isna().all() and fg.detail.str.startswith(NB).all()
    pf = arms[(arms.prior == "real") & (arms.section == "prior_floor") & (arms.metric == "builtin_prior_pcor")]
    assert pf.value.notna().all() and pf.detail.str.contains("NOT BUILT").all()
    fe = pd.read_csv(f"{G}/comparison/fusion_effect.tsv", sep="\t")
    assert fe.edges_fused.isna().all() and fe.note.str.startswith(NB).all()
    C2 = os.path.join(run, O, "05_cleo/global/comparison")
    cs = pd.read_csv(f"{C2}/comparisons_summary.tsv", sep="\t")
    b = cs[(cs.section == "between_groups") & (cs.prior == "real") & (cs.network.isin(["fused_average", "fused_consensus"])) & (cs.group == "Ctrl vs Trt")]
    assert len(b) and b.value.isna().all() and b.detail.str.startswith(NB).all()
    be = read_table(f"{C2}/between_group_edges.tsv.gz", sep="\t")
    t = be[(be.group == "Trt") & (be.prior_arm == "real") & be.view.isin(["fused_average", "fused_consensus"])]
    assert len(t) and t.called.isna().all() and t.network.str.contains("NOT BUILT, called = NA").all() and t.pattern.str.contains("Trt:NB").all()
    kv = read_table(f"{C2}/k_vs_rest_summary.tsv", sep="\t")
    kr = kv[kv.prior_arm == "real"]
    assert len(kr) and (kr.groups_not_built == f"{NB}: Trt,Solo").all() and not kr.subset.str.contains("Trt|Solo").any()
    assert kv[kv.prior_arm == "identity"].groups_not_built.isna().all()
    N = os.path.join(run, O, "12_network_summary")
    vf = pd.read_csv(f"{N}/global/value_of_fusion_summary.tsv", sep="\t")
    v = vf[(vf.group == "Trt") & (vf.prior == "real")]
    assert len(v) == 4 and (v.network_status == NB).all() and v.note.str.contains("fused network NOT BUILT").all()
    rc = pd.read_csv(f"{N}/global/value_of_fusion_recurrence.tsv", sep="\t")
    assert not len(rc[(rc.group == "Trt") & (rc.prior == "real")])                       # no donor with both networks built


# ---- (b) a 1-sample group's ridge-only network NOT BUILT -------------------------------------------------------------
def test_one_sample_group_stub(e2e):
    run, _ = e2e
    G = _g(run, "Solo")
    line = MARK + "ridge_c1 (the ridge-only network of this 1-sample group), prior arm real (group Solo): P > "
    for f in ("edges.tsv.gz", "network_summary.tsv"):
        assert _first(f"{G}/network/{f}").startswith(line), f
    assert len(_gz_rows(f"{G}/network/edges.tsv.gz")) == 2
    for f in ("called_edges.tsv.gz", "pagerank.tsv", "summary.tsv"):
        assert _first(f"{G}/called/fdr0.15/ridge_c1/{f}").startswith(line), f
    assert _first(f"{G}/sample_network/c1/edges.tsv.gz").startswith(MARK)                   # the same fit: its single-sample network too
    assert not _first(f"{_g(run, 'Solo', 'identity')}/network/edges.tsv.gz").startswith("#")
    fe = pd.read_csv(f"{G}/comparison/fusion_effect.tsv", sep="\t")
    assert fe.edges_fused.isna().all() and fe.note.str.startswith(NB).all()
    N = os.path.join(run, O, "12_network_summary")
    pe = pd.read_csv(f"{N}/global/prior_effect_sample_summary.tsv", sep="\t")
    c1 = pe[pe["sample"] == "c1"]
    assert (c1.status == NB).all() and c1.note.str.contains("ridge_c1").all() and c1.note.str.contains("1-sample group's ridge-only network").all()
    st = pe.drop_duplicates(["group", "sample"]).set_index("sample").status.to_dict()
    assert all(v == "ok" for k, v in st.items() if k != "c1"), st          # prior effect uses SINGLE-sample networks: a2, b1, b2 built
    vf = pd.read_csv(f"{N}/global/value_of_fusion_summary.tsv", sep="\t")
    v = vf[(vf.group == "Solo") & (vf.prior == "real")]
    assert len(v) == 2 and (v.network_status == NB).all() and v.note.str.contains("ridge network NOT BUILT").all()
    assert (vf[(vf.group == "Solo") & (vf.prior == "identity")].network_status == "built").all()
    vp = pd.read_csv(f"{N}/global/value_of_prior_summary.tsv", sep="\t")
    s = vp[(vp.group == "Solo") & (vp.network == "ridge_c1")]
    assert len(s) == 2 and (s.network_status == f"real arm {NB}").all() and s.edges_real.isna().all()
    C = os.path.join(run, O, "05_cleo/global/comparison")
    be = read_table(f"{C}/between_group_edges.tsv.gz", sep="\t")
    x = be[(be.group == "Solo") & (be.prior_arm == "real")]
    assert len(x) and x.called.isna().all()
    cs = pd.read_csv(f"{C}/comparisons_summary.tsv", sep="\t")
    b = cs[(cs.section == "between_groups") & (cs.prior == "real") & (cs.fit == "fused") & cs.group.str.contains("Solo")]
    assert len(b) and b.value.isna().all()


# ---- the run-level list -----------------------------------------------------------------------------------------------
def test_warnings_lists_every_network_type(e2e):
    run, _ = e2e
    w = pd.read_csv(os.path.join(run, O, "05_cleo/global/WARNINGS_prior_floor.tsv"), sep="\t")
    got = set(zip(w.network_type, w.group, w.network))
    want = {("fused", "Ctrl", "fused_a2"), ("fused", "Trt", "fused_b1"), ("fused", "Trt", "fused_b2"), ("average", "Trt", "average"),
            ("consensus", "Trt", "consensus"), ("one_sample_group", "Solo", "ridge_c1"), ("single", "Solo", "ridge_c1")}
    assert got == want, got
    assert (w.prior_arm == "real").all() and (w.status == NB).all() and w.message.str.startswith("CLEO WARNING W561: NETWORK NOT BUILT").all()
    f = w[w.network_type.isin(["fused", "one_sample_group"])]
    assert f.cut.notna().all() and (f.builtin_prior_pcor >= f.weakest_kept_abs_pcor).all() and (f.n_failing_cuts >= 1).all()
    agg = w[w.network_type.isin(["average", "consensus"])]
    assert agg.cut.isna().all() and agg.message.str.contains("EVERY member").all()
    lg = open(os.path.join(run, "output/logs/05_cleo/global/cleo_prior_floor_warnings.log")).read()
    assert "NETWORK(S) NOT BUILT" in lg
