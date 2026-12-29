"""CLEO-W561 end to end through the REAL Snakefile: a single-sample network
that fails the prior floor (the old hard stop CLEO-E510) is written as a labelled STUB, passed through the calling step
and PageRank, and every downstream table (module 05 comparisons, module 12 value of the prior / fusion / prior effect
per sample, the collectors, WARNINGS_prior_floor.tsv) EXCLUDES and LABELS it; never "0 edges called".

How the run is made (laptop, SYNTHETIC data, no conda): a 4-sample run folder (group A = a1, a2 at Timepoint 0; group
B = b1, b2 at Timepoint 16; group_by Condition). A dry run lists every job; the jobs upstream of module 05's ridge step
get EMPTY placeholder outputs (never read), except the files module 05 reads, which are seeded with real synthetic data
(selected features, feature matrices, real / identity priors, prior strengths). Pass 1 runs cleo_tune_ridge +
cleo_fit_fusion. Then the E510 condition is PLANTED: sample a2's real-arm ridge lambda is set to 1e6 (its single-sample
fit then equals the prior target, so the prior alone passes edges); its mtime is put back so the fusion fit (made with
the normal lambda) stays up to date. Pass 2 runs everything from cleo_build_network down (Snakemake, --allowed-rules,
--rerun-triggers mtime). Runtime: a few minutes.
"""
import gzip
import os
import re
import subprocess
import sys
import time

import numpy as np
import pandas as pd
import pytest
import yaml

from cleo_helpers import COMMON, REPO, RSCRIPT, read_table, run_r_rule, write_parquet
from test_grouping import dry, jobs, make_run

ROWS = [("a1", "Ctrl", "0"), ("a2", "Ctrl", "0"), ("b1", "Trt", "16"), ("b2", "Trt", "16")]
FEATS = [("TF1", "TF"), ("TF2", "TF"), ("TF3", "TF"), ("G1", "HVG"), ("G2", "HVG"), ("G3", "HVG"),
         ("E1", "Enhancer"), ("E2", "Enhancer"), ("E3", "Enhancer"), ("E4", "Enhancer")]
PRIOR = [("TF1", "E1"), ("E1", "G1"), ("TF2", "E2"), ("E2", "G2"), ("TF1", "E3"), ("E3", "G3"), ("TF3", "E4")]
STUB = "# CLEO WARNING W561: NETWORK NOT BUILT - prior floor (E510): a2, prior arm real (group Ctrl)"
PASS1 = ["cleo_tune_ridge", "cleo_fit_fusion"]
PASS2 = ["cleo_build_network", "cleo_build_sample_network", "cleo_call_network", "cleo_collect_calls", "cleo_replicate_edges",
         "cleo_fusion_effect", "cleo_compare_arms", "cleo_compare_groups", "cleo_grouping_table", "cleo_prior_floor_warnings",
         "cleo_all", "ns_value_of_prior", "ns_value_of_fusion", "ns_prior_effect_sample", "ns_collect_prior_effect",
         "ns_collect_values"]
O = "output/results"


def _smk(run, *args):
    env = dict(os.environ)
    if os.path.sep in RSCRIPT:                             # the R with rags2ridges 2.2.9 must be the one Snakemake calls
        env["PATH"] = os.path.dirname(RSCRIPT) + os.pathsep + env["PATH"]
    p = subprocess.run([sys.executable, "-m", "snakemake", "-s", os.path.join(REPO, "workflow", "Snakefile"), "-d", run, "-c2",
                        "--rerun-triggers", "mtime", *args], capture_output=True, text=True, env=env)
    return p.returncode, p.stdout + p.stderr


def _seed(run):
    """the real files module 05 reads (everything else upstream is an empty placeholder)"""
    R = os.path.join(run, O, "05_cleo")
    os.makedirs(f"{R}/global/features", exist_ok=True)
    pd.DataFrame(FEATS, columns=["feature", "type"]).to_csv(f"{R}/global/features/selected_features.tsv", sep="\t", index=False)
    for pr in ("real", "identity"):
        os.makedirs(f"{R}/global/prior/{pr}", exist_ok=True)
        pe = pd.DataFrame(PRIOR if pr == "real" else [], columns=["node_1", "node_2"]).assign(sources="x", n_sources=1)
        pe.to_csv(f"{R}/global/prior/{pr}/prior_edges.tsv", sep="\t", index=False)
    rng = np.random.default_rng(42)
    shared = rng.normal(size=(80, len(FEATS)))
    for s, cond, _ in ROWS:
        Z = 0.6 * shared + rng.normal(size=shared.shape)
        Z[:, 6] += 0.8 * Z[:, 0]; Z[:, 3] += 0.7 * Z[:, 6]; Z[:, 7] += 0.6 * Z[:, 1]; Z[:, 4] += 0.5 * Z[:, 7]
        if cond == "Trt":
            Z[:, 8] += 0.7 * Z[:, 2]
        Z = (Z - Z.mean(0)) / Z.std(0, ddof=1)
        df = pd.DataFrame(Z, columns=[f for f, _ in FEATS]); df.insert(0, "metacell", [f"{s}_m{i}" for i in range(len(Z))])
        os.makedirs(f"{R}/sample/{s}", exist_ok=True)
        write_parquet(df, f"{R}/sample/{s}/{s}.feature_matrix.parquet")
    for g in ("Ctrl", "Trt"):
        for pr in ("real", "identity"):
            os.makedirs(f"{R}/group/{g}/{pr}/calibration", exist_ok=True)
            st = (dict(group=g, prior=pr, target_type="prior", a=0.02, b=0.98, choice_rule="best") if pr == "real" else
                  dict(group=g, prior=pr, target_type="identity", a=0, b=1, choice_rule="no_prior"))
            yaml.safe_dump(st, open(f"{R}/group/{g}/{pr}/calibration/prior_strength.yaml", "w"))


@pytest.fixture(scope="module")
def e2e(tmp_path_factory):
    run = make_run(str(tmp_path_factory.mktemp("w561") / "run"), ROWS, "Condition")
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
    # empty placeholders for every job upstream of the two passes (their outputs are never read), then the seeded files
    allowed = set(PASS1 + PASS2)
    made = []
    for blk in re.split(r"\n(?=(?:local)?rule \S+:\n)", out):
        m = re.match(r"(?:local)?rule (\S+):\n", blk)
        if not m or m.group(1) in allowed:
            continue
        o = re.search(r"^    output: (.*)$", blk, re.M)
        for f in (o.group(1).split(", ") if o else []):
            f = os.path.join(run, f)
            os.makedirs(os.path.dirname(f), exist_ok=True)
            if not os.path.exists(f):
                open(f, "w").close(); made.append(f)
    _seed(run)
    t0 = time.time() - 86400
    for d, _, fs in os.walk(run):
        for f in fs:
            os.utime(os.path.join(d, f), (t0, t0))
    rc, log1 = _smk(run, "--allowed-rules", *PASS1, "--", *[f"{O}/05_cleo/group/{g}/{pr}/fusion/fusion_fit.rds"
                                                                for g in ("Ctrl", "Trt") for pr in ("real", "identity")])
    assert rc == 0, log1[-4000:]
    # PLANT the E510 condition in a2's real-arm single-sample network (only that one; the fusion fit is already made)
    rf = os.path.join(run, O, "05_cleo/group/Ctrl/real/ridge/a2.ridge.tsv")
    r = pd.read_csv(rf, sep="\t"); r["lambda_min"] = 1e6; r.to_csv(rf, sep="\t", index=False)
    os.utime(rf, (t0, t0))
    rc, log2 = _smk(run, "--allowed-rules", *PASS2, "--", *targets)
    assert rc == 0, log2[-6000:]
    return run, log2


def _first(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        return fh.readline().rstrip("\n")


def test_stub_is_written_and_called_as_a_stub(e2e):
    run, log = e2e
    G = os.path.join(run, O, "05_cleo/group/Ctrl/real")
    for f in ("edges.tsv.gz", "network_summary.tsv"):
        assert _first(f"{G}/sample_network/a2/{f}").startswith(STUB), f
    assert 'This is NOT "0 edges called".' in _first(f"{G}/sample_network/a2/edges.tsv.gz")
    assert STUB[2:] in open(f"{G}/sample_network/a2/network.graphml").read()
    assert len(pd.read_csv(f"{G}/sample_network/a2/edges.tsv.gz", sep="\t", skiprows=1)) == 0          # 0 edge rows
    for f in ("called_edges.tsv.gz", "pagerank.tsv", "summary.tsv"):
        assert _first(f"{G}/called/fdr0.15/single_a2/{f}").startswith(STUB), f
    lg = open(os.path.join(run, "output/logs/05_cleo/group/Ctrl/real/sample_network/a2/cleo_build_sample_network.log")).read()
    assert "###  CLEO WARNING W561: NETWORK NOT BUILT" in lg and "built-in prior pcor 0.0200 >=" in lg
    # every other single-sample network is built normally (identity arm of a2 included)
    for arm, s in (("identity", "a2"), ("real", "a1"), ("real", "b1")):
        g = "Ctrl" if s.startswith("a") else "Trt"
        assert not _first(os.path.join(run, O, f"05_cleo/group/{g}/{arm}/sample_network/{s}/edges.tsv.gz")).startswith("#")
    cs = pd.read_csv(f"{G}/called/fdr0.15/calling_summary.tsv", sep="\t")
    assert cs.set_index("network").status.to_dict()["single_a2"] == "not_built_prior_floor"
    assert (cs[cs.network != "single_a2"].status == "ok").all() and pd.isna(cs.set_index("network").n_called["single_a2"])
    pr = pd.read_csv(f"{G}/called/fdr0.15/pagerank_all.tsv.gz", sep="\t")
    assert "single_a2" not in set(pr.network) and "single_a1" in set(pr.network)
    w = pd.read_csv(os.path.join(run, O, "05_cleo/global/WARNINGS_prior_floor.tsv"), sep="\t")
    assert len(w) == 2 and set(w.cut) == {0.5, 0.9} and (w["sample"] == "a2").all() and (w.prior_arm == "real").all()
    assert (w.group == "Ctrl").all() and (w.network == "single_a2").all() and (w.builtin_prior_pcor >= w.weakest_kept_abs_pcor).all()
    assert w.message.str.contains("NOT BUILT").all()


def test_module05_comparisons_exclude_and_label(e2e):
    run, _ = e2e
    G = os.path.join(run, O, "05_cleo/group/Ctrl")
    rep = pd.read_csv(f"{G}/real/network/replication.tsv", sep="\t")
    assert rep.p_method.str.contains("NOT BUILT").all() and rep.overlap.isna().all()
    assert not pd.read_csv(f"{G}/identity/network/replication.tsv", sep="\t").p_method.str.contains("NOT BUILT").any()
    fe = pd.read_csv(f"{G}/real/comparison/fusion_effect.tsv", sep="\t")
    a2 = fe[fe["sample"] == "a2"]
    assert len(a2) and a2.note.str.startswith("not_built_prior_floor").all() and a2.edges_single.isna().all()
    assert fe[fe["sample"] == "a1"].edges_single.notna().all()
    arms = pd.read_csv(f"{G}/comparison/arms_summary.tsv", sep="\t")
    nb = arms[(arms.metric == "network_not_built")]
    assert len(nb) == 1 and nb.network.iloc[0] == "a2" and nb.prior.iloc[0] == "real"
    e2 = arms[(arms.section == "edges_2x2") & (arms.prior == "real") & (arms.fit == "single") & (arms.network == "a2")]
    assert len(e2) and e2.value.isna().all() and e2.detail.str.contains("NOT BUILT").all()
    med = arms[(arms.section == "edges_2x2") & (arms.prior == "real") & (arms.fit == "single") & (arms.network == "median")]
    assert med.detail.str.contains("over the 1 BUILT samples").all()
    ao = arms[(arms.section == "arm_overlap") & (arms.network == "a2")]
    assert ao.value.isna().all() and ao.detail.str.contains("NOT BUILT").all()
    C = os.path.join(run, O, "05_cleo/global/comparison")
    cs = pd.read_csv(f"{C}/comparisons_summary.tsv", sep="\t")
    wg = cs[(cs.section == "within_group") & (cs.group == "Ctrl") & (cs.prior == "real")]
    assert wg.value.isna().all() and wg.detail.str.contains("NOT BUILT, EXCLUDED").all()
    hd = cs[(cs.section == "between_groups_headline") & (cs.prior == "real") & cs.metric.str.startswith("jaccard_")]
    assert len(hd) and hd.value.notna().all() and hd.detail.str.contains("a2").all()
    dm = pd.read_csv(f"{C}/donor_matrix.tsv", sep="\t")
    bad = dm[(dm.prior_arm == "real") & ((dm.sample_i == "a2") | (dm.sample_j == "a2"))]
    assert len(bad) and bad.status.str.startswith("not_built_prior_floor").all() and bad.jaccard.isna().all()
    assert (dm[~dm.index.isin(bad.index)].status == "ok").all()
    dr = read_table(f"{C}/donor_recurrence.tsv.gz", sep="\t")
    x = dr[(dr.group == "Ctrl") & (dr.prior_arm == "real")]
    assert len(x) and (x.donors_not_built == "a2").all() and (x.n_donors_built == 1).all()
    be = read_table(f"{C}/between_group_edges.tsv.gz", sep="\t")
    sv = be[(be.group == "Ctrl") & (be.prior_arm == "real") & be.view.str.startswith("single_k")]
    assert len(sv) and sv.network.str.contains("NOT BUILT").all() and (sv.n_members == 1).all()
    assert (be.view.str.startswith("single_k")).any() and set(be[be.view.str.startswith("single_k")].k) == {1}


def test_module12_excludes_and_labels(e2e):
    run, _ = e2e
    N = os.path.join(run, O, "12_network_summary")
    vp = pd.read_csv(f"{N}/global/value_of_prior_summary.tsv", sep="\t")
    s = vp[(vp.group == "Ctrl") & (vp.network == "single_a2")]
    assert len(s) == 2 and (s.network_status == "real arm not_built_prior_floor").all() and s.edges_real.isna().all()
    assert (vp[vp.network != "single_a2"].network_status == "built").all()
    vf = pd.read_csv(f"{N}/global/value_of_fusion_summary.tsv", sep="\t")
    a2 = vf[(vf.group == "Ctrl") & (vf.prior == "real") & (vf["sample"] == "a2")]
    assert len(a2) == 2 and (a2.network_status == "not_built_prior_floor").all() and a2.edges_single.isna().all()
    assert a2.heldout_fusion_gain.notna().all()           # the fusion fit used a2: its held-out gain is still shown
    rc = pd.read_csv(f"{N}/global/value_of_fusion_recurrence.tsv", sep="\t")
    x = rc[(rc.group == "Ctrl") & (rc.prior == "real")]
    assert (x.donors_not_built == "a2").all() and x.k.max() == 1
    y = rc[(rc.group == "Ctrl") & (rc.prior == "identity")]
    assert y.donors_not_built.isna().all() and y.k.max() == 2
    pe = pd.read_csv(f"{N}/global/prior_effect_sample_summary.tsv", sep="\t")
    st = pe.drop_duplicates(["group", "sample"]).set_index("sample").status.to_dict()
    assert st == {"a1": "ok", "a2": "not_built_prior_floor", "b1": "ok", "b2": "ok"}
    note = pe[pe["sample"] == "a2"].note.iloc[0]
    assert "real arm" in note and "NOT BUILT" in note
    assert _first(f"{N}/group/Ctrl/prior_effect_sample/a2/edges.tsv.gz").startswith("# CLEO: this step ran; 0 rows passed")


def test_warnings_table_always_written_with_zero_rows(tmp_path):
    """No network affected: WARNINGS_prior_floor.tsv still exists, with the '# CLEO: this step ran; 0 rows passed' line."""
    d = str(tmp_path)
    fs = []
    for s in ("x1", "x2"):
        f = f"{d}/{s}/network_summary.tsv"; os.makedirs(os.path.dirname(f))
        pd.DataFrame([dict(network=s, cut=0.5, mode="single_sample", edges=3)]).to_csv(f, sep="\t", index=False); fs.append(f)
    out = f"{d}/WARNINGS_prior_floor.tsv"
    rc, log = run_r_rule("prior_floor_warnings.R", f"{d}/t", "cleo_prior_floor_warnings", dict(summaries=fs), [out],
                         dict(sample_keys=["G|real|x1", "G|real|x2"], networks=["single_x1", "single_x2"], network_set="cleo"))
    assert rc == 0, log
    first = open(out).readline()
    assert first.startswith("# CLEO: this step ran; 0 rows passed (CLEO-W561 never raised: all 2 single-sample networks")
    assert len(read_table(out, sep="\t")) == 0 and "network_set" in open(out).read().splitlines()[1]
