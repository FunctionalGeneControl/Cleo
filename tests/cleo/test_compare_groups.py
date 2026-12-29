"""cleo_compare_groups on hand-made CALLED networks: the comparison DESIGN
(Timepoint-0 reference, order, pair rule), the per-donor Jaccard HEADLINE (size-fair), size-dependent views labelled,
NO size-matched view (removed), the long between_group_edges table (calls, strict A / B, lfdr incl. near-misses,
q, prior floor, consensus member counts), k groups vs the rest, the donor x donor matrix and recurrence; every number is
checked against an independent Python count.
Groups (level replicate = [Condition, Timepoint]): D = 1 sample (Ctrl, 0: the reference), A = 3 (X, 16), B = 2 (Y, 16),
C = 8 (X, 65). Pair rule: D vs every group; A vs B (same Timepoint); A vs C (same Condition); B vs C DROPPED.
The called files are written in the global_fdr form (lfdr, qval, strict, strict_called) from P > cut (calls fdr0.5,
fdr0.9: the call name carries the mode now, CLEO-E562; consensus files carry consensus_sign);
strict_called is a hand-made strict call (strict and P > cut + 0.04), so strict A and strict B differ."""
import gzip
import itertools
import os
import statistics
import subprocess

import numpy as np
import pandas as pd
import pytest
import yaml

from cleo_helpers import RSCRIPT, SCRIPTS, compare_outputs, design_for, read_table, run_r_rule

GROUPS = {"A": [f"A{i}" for i in range(1, 4)], "B": ["B1", "B2"], "C": [f"C{i}" for i in range(1, 9)], "D": ["D1"]}
LABELS = {"A": ("X", 16), "B": ("Y", 16), "C": ("X", 65), "D": ("Ctrl", 0)}
FEATS = [f"F{i:02d}" for i in range(12)]
TYPES = {f: ("Enhancer" if i < 4 else "TF" if i < 8 else "HVG") for i, f in enumerate(FEATS)}
PAIRS = list(itertools.combinations(FEATS, 2))
CUTS = [0.5, 0.9]
PRIOR = PAIRS[:10]
BI = 0.05                                                     # built-in prior pcor written in the call summaries


def edge_type(a, b):
    ta, tb = TYPES[a], TYPES[b]
    if (ta == "Enhancer") == (tb == "Enhancer"):
        return "other"
    o = tb if ta == "Enhancer" else ta
    return "TF-enhancer" if o == "TF" else "enhancer-gene"


def make_inputs(d, groups=GROUPS):
    rng = np.random.default_rng(42)
    base = rng.normal(0, 2, len(PAIRS))                       # a shared signal, so donors overlap
    files = {"group_edges": [], "strengths": [], "sample_edges": [], "arms": []}
    n1 = [a for a, _ in PAIRS]; n2 = [b for _, b in PAIRS]
    for g, smps in groups.items():
        G = os.path.join(d, g)
        os.makedirs(G, exist_ok=True)
        w = base + rng.normal(0, 0.5, len(PAIRS))
        ge = pd.DataFrame({"node_1": n1, "node_2": n2, "type_1": [TYPES[a] for a in n1], "type_2": [TYPES[b] for b in n2],
                           "prior": [p in PRIOR for p in PAIRS], "pcor_average": w / 10,
                           "p_nonnull_average": 1 / (1 + np.exp(-2 * np.abs(w) + 1.5))})
        ge["p_nonnull_average_raw"] = ge.p_nonnull_average
        for s in smps:
            ws = base + rng.normal(0, 0.6, len(PAIRS))
            se = pd.DataFrame({"node_1": n1, "node_2": n2, "type_1": ge.type_1, "type_2": ge.type_2, "pcor": ws / 10,
                               "p_nonnull": 1 / (1 + np.exp(-2 * np.abs(ws) + 1.5))})
            se.to_csv(f"{G}/{s}.edges.tsv.gz", sep="\t", index=False, compression="gzip")
            files["sample_edges"].append(f"{G}/{s}.edges.tsv.gz")
            ge[f"pcor_{s}"] = se.pcor                          # the fused per-sample columns (= the single tables here)
            ge[f"p_nonnull_{s}"] = se.p_nonnull
        ge.to_csv(f"{G}/edges.tsv.gz", sep="\t", index=False, compression="gzip")
        files["group_edges"].append(f"{G}/edges.tsv.gz")
        yaml.safe_dump(dict(group=g, prior="real", target_type="prior", a=0.02, b=0.98, choice_rule="best"), open(f"{G}/st.yaml", "w"))
        files["strengths"].append(f"{G}/st.yaml")
        pd.DataFrame([dict(group=g, section="edges_2x2", prior="real", fit="single", network="median", call="fdr0.9", edge_set="full", metric="edges",
                           value=1, detail="")]).to_csv(f"{G}/arms.tsv", sep="\t", index=False)
        files["arms"].append(f"{G}/arms.tsv")
    pd.DataFrame({"node_1": [a for a, _ in PRIOR], "node_2": [b for _, b in PRIOR], "sources": "x", "n_sources": 1}).to_csv(
        f"{d}/prior_edges.tsv", sep="\t", index=False)
    files["real_prior"] = f"{d}/prior_edges.tsv"
    write_called(d, files, groups)
    return files


def write_called(d, files, groups=GROUPS):
    """called networks in the global_fdr file form from P > cut: average, consensus (= the average here), fused_<s>
    (consensus members) and single_<s>; a 1-sample group has one network, ridge_<s> (its single-sample table); summaries
    of the average / consensus (builtin_prior_pcor, k)."""
    called, keys = [], []
    for g, smps in groups.items():
        G = os.path.join(d, g)
        ge = pd.read_csv(f"{G}/edges.tsv.gz", sep="\t")
        tabs = {"average": (ge.pcor_average, ge.p_nonnull_average), "consensus": (ge.pcor_average, ge.p_nonnull_average)}
        for s in smps:
            se = pd.read_csv(f"{G}/{s}.edges.tsv.gz", sep="\t")
            tabs[f"single_{s}"] = (se.pcor, se.p_nonnull)
            tabs[f"fused_{s}"] = (ge[f"pcor_{s}"], ge[f"p_nonnull_{s}"])
        if len(smps) == 1:
            tabs = {f"ridge_{smps[0]}": tabs[f"single_{smps[0]}"]}
        for net, (w, pp) in tabs.items():
            for cc in CUTS:
                k = pp > cc
                o = os.path.join(G, "called", f"fdr{cc}", net)
                os.makedirs(o, exist_ok=True)
                a, b = ge.node_1[k], ge.node_2[k]
                st = np.array([edge_type(x, y) != "other" for x, y in zip(a, b)], dtype=bool)
                pd.DataFrame({"network": net, "node_1": a, "node_2": b, "type_1": ge.type_1[k], "type_2": ge.type_2[k],
                              "edge_type": [edge_type(x, y) for x, y in zip(a, b)], "strict": st,
                              "strict_called": st & (pp[k].values > cc + 0.04), "prior": ge.prior[k], "pcor": w[k], "p_nonnull": pp[k],
                              "lfdr": 1 - pp[k], "qval": (1 - pp[k]) / 2,
                              **({"consensus_sign": np.sign(w[k]).astype(int)} if net == "consensus" else {})}).to_csv(
                    f"{o}/called_edges.tsv.gz", sep="\t", index=False, compression="gzip")
                called.append(f"{o}/called_edges.tsv.gz"); keys.append(f"{g}|real|{net}|fdr{cc}|called_edges.tsv.gz")
                if net in ("average", "consensus") or net.startswith("ridge_"):
                    pd.DataFrame([dict(network=net, k=len(smps) if net == "consensus" else np.nan, builtin_prior_pcor=BI)]).to_csv(
                        f"{o}/summary.tsv", sep="\t", index=False)
                    called.append(f"{o}/summary.tsv"); keys.append(f"{g}|real|{net}|fdr{cc}|summary.tsv")
    files["called"] = called
    files["_keys"] = keys


def ins(files):
    return {k: v for k, v in files.items() if k != "_keys"}


def pars(files, groups=GROUPS, labels=LABELS, **kw):
    dp, _ = design_for(groups, labels, **kw)
    return dict(groups=dp["group"], priors=["real"], group_samples={g: groups[g] for g in dp["group"]}, single_sample=True,
                calls=[f"fdr{cc}" for cc in CUTS], called_keys=files["_keys"], design=dp)


def order_inputs(files, groups=GROUPS, labels=LABELS, **kw):
    """the rule gives the group-major inputs in the DESIGN order (COMPARE_LEVELS is reordered in metadata.smk)"""
    dp, _ = design_for(groups, labels, **kw)
    o = dp["group"]
    gi = {g: i for i, g in enumerate(groups)}
    f = dict(files)
    for k in ("group_edges", "strengths", "arms"):
        f[k] = [files[k][gi[g]] for g in o]
    off = np.cumsum([0] + [len(groups[g]) for g in groups])
    f["sample_edges"] = [x for g in o for x in files["sample_edges"][off[gi[g]]:off[gi[g] + 1]]]
    return f


def run_groups(d, files, tag, **kw):
    out = compare_outputs(os.path.join(d, tag))
    rc, log = run_r_rule("compare_groups.R", os.path.join(d, tag, "run"), "cleo_compare_groups", ins(order_inputs(files, **kw)), out, pars(files, **kw))
    assert rc == 0, log
    return out, log


@pytest.fixture(scope="module")
def res(tmp_path_factory):
    d = str(tmp_path_factory.mktemp("groups"))
    files = make_inputs(d)
    out, log = run_groups(d, files, "r1")
    out2, _ = run_groups(d, files, "r2")
    return dict(d=d, out=out, c=pd.read_csv(out["summary"], sep="\t"), c2=pd.read_csv(out2["summary"], sep="\t"), log=log, files=files)


def called(d, g, net, cc, strict=False):
    e = pd.read_csv(os.path.join(d, g, "called", f"fdr{cc}", net, "called_edges.tsv.gz"), sep="\t")
    if strict:
        e = e[e.strict_called]
    return dict(zip(zip(e.node_1, e.node_2), np.sign(e.pcor)))


def single(d, g, s, cc, strict=False):
    return called(d, g, f"ridge_{s}" if len(GROUPS[g]) == 1 else f"single_{s}", cc, strict)


def jac(a, b):
    un = set(a) | set(b)
    return sum(a[k] == b[k] for k in set(a) & set(b)) / len(un) if un else float("nan")


def row(c, lab, net, cc, metric):
    return c[(c.group == lab) & (c.network == net) & (c.call == f"fdr{cc}") & (c.edge_set == "full") & (c.metric == metric) & (c.section.str.startswith("between"))]


KEPT = {"D vs A", "D vs B", "D vs C", "A vs B", "A vs C"}


def test_design_order_reference_and_pairs(res):
    g = pd.read_csv(res["out"]["groups"], sep="\t")
    assert list(g.group) == ["D", "A", "B", "C"] and list(g.order) == [1, 2, 3, 4]       # reference, then Timepoint, then Condition
    assert list(g.is_reference) == [True, False, False, False] and list(g.timepoint.astype(str)) == ["0", "16", "16", "65"]
    p = pd.read_csv(res["out"]["pairs"], sep="\t")
    assert len(p) == 6 and set(p.pair_rule) == {"rule"}
    lab = {f"{a} vs {b}": (k, r) for a, b, k, r in zip(p.A, p.B, p.kept, p.reason)}
    assert {k for k, (kept, _) in lab.items() if kept} == KEPT
    assert lab["B vs C"] == (False, "differ in every column of the level (Condition Y vs X, Timepoint 16 vs 65)")
    assert "Timepoint-0 reference" in lab["D vs C"][1] and lab["A vs B"][1] == "same Timepoint (16)" and lab["A vs C"][1] == "same Condition (X)"
    c = res["c"]
    assert set(c[c.section.str.startswith("between")].group) == KEPT                      # only kept pairs, reference first
    assert "PAIR   DROPPED B vs C" in res["log"] and "REFERENCE" in res["log"]
    o = c[c.section == "group_order"].set_index("group")
    assert o.value["D"] == 1 and o.detail["D"].startswith("Timepoint 0; Condition=Ctrl;Timepoint=0; reference yes")


def test_headline_is_per_donor_jaccard(res):
    d, c = res["d"], res["c"]
    h = c[c.section == "between_groups_headline"]
    assert set(h.group) == KEPT and h[h.metric.str.startswith("jaccard_")].detail.str.startswith("HEADLINE (size-fair)").all()
    for cc in CUTS:
        js = [jac(single(d, "A", a, cc), single(d, "C", b, cc)) for a in GROUPS["A"] for b in GROUPS["C"]]
        r = h[(h.group == "A vs C") & (h.call == f"fdr{cc}") & (h.edge_set == "full")].set_index("metric").value
        assert abs(r["jaccard_median"] - statistics.median(js)) < 1e-12 and abs(r["jaccard_min"] - min(js)) < 1e-12
        wa = [jac(single(d, "A", a, cc), single(d, "A", b, cc)) for a, b in itertools.combinations(GROUPS["A"], 2)]
        assert abs(r["within_A_jaccard_median"] - statistics.median(wa)) < 1e-12
        js = [jac(single(d, "A", a, cc, True), single(d, "C", b, cc, True)) for a in GROUPS["A"] for b in GROUPS["C"]]
        r = h[(h.group == "A vs C") & (h.call == f"fdr{cc}") & (h.edge_set == "strict")].set_index("metric").value
        assert abs(r["jaccard_median"] - statistics.median(js)) < 1e-12                  # strict = strict_called (strict B)
    w = h[(h.group == "D vs A") & (h.metric == "within_A_jaccard_median")]
    assert w.value.isna().all() and w.detail.str.contains("D has 1 sample").all()


def test_no_size_matched_view_and_labels(res):
    c = res["c"]
    assert not c.network.astype(str).str.contains("size_matched").any() and not c.metric.astype(str).str.endswith(("_mean", "_sd")).any()
    assert not c.detail.astype(str).str.contains("draw").any() and "size-matched" not in res["log"].lower().replace("no size-matched", "")
    pd.testing.assert_frame_equal(res["c"], res["c2"])                                 # deterministic (no random draws left)
    bg = c[c.section == "between_groups"]
    assert bg[bg.network.isin(["single_k1", "fused_average", "fused_consensus"])].detail.str.startswith("SIZE-DEPENDENT").all()
    assert bg[bg.network == "single_per_donor"].detail.str.startswith("size-fair (the headline)").all()
    assert bg[bg.group == "A vs C"].detail.str.contains("n A = 3, n C = 8").all()      # group sizes printed everywhere
    assert bg[bg.group == "A vs C"].detail.str.contains("Timepoint A = 16, C = 65").all()
    for cc in CUTS:                                                                     # fused average counts on ALL donors
        A, C = called(res["d"], "A", "average", cc), called(res["d"], "C", "average", cc)
        r = bg[(bg.group == "A vs C") & (bg.network == "fused_average") & (bg.call == f"fdr{cc}") & (bg.edge_set == "full")].set_index("metric").value
        sh = set(A) & set(C)
        assert r["shared_same_sign"] == sum(A[k] == C[k] for k in sh) and r["shared_opposite_sign"] == sum(A[k] != C[k] for k in sh)
        assert r["A_only"] == len(set(A) - set(C)) and r["B_only"] == len(set(C) - set(A))


def test_between_group_edges_long_table(res):
    d = res["d"]
    e = read_table(res["out"]["edges"])
    assert set(e.view) == {"fused_average", "fused_consensus", "single_k1"} and set(e.group) == set(GROUPS)
    for cc in CUTS:
        x = e[e.call == f"fdr{cc}"]
        univ = set()
        for g, smps in GROUPS.items():
            for net in (["average", "consensus"] if len(smps) > 1 else [f"ridge_{smps[0]}"]):
                univ |= set(called(d, g, net, cc))
            for s in smps:
                univ |= set(single(d, g, s, cc))                                       # single_k1 = the union of the donors
        assert set(zip(x.node_1, x.node_2)) == univ
        assert len(x) == len(univ) * len(GROUPS) * 3
        for g, smps in GROUPS.items():
            net = "average" if len(smps) > 1 else f"ridge_{smps[0]}"
            av = pd.read_csv(os.path.join(d, g, "called", f"fdr{cc}", net, "called_edges.tsv.gz"), sep="\t")
            avk = {(a, b): r for a, b, r in zip(av.node_1, av.node_2, av.itertuples())}
            ge = pd.read_csv(os.path.join(d, g, "edges.tsv.gz"), sep="\t").set_index(["node_1", "node_2"])
            pcol = "p_nonnull_average_raw" if len(smps) > 1 else f"p_nonnull_{smps[0]}"
            y = x[(x.group == g) & (x.view == "fused_average")]
            assert (y.network == net).all()
            for r in y.itertuples():
                k = (r.node_1, r.node_2)
                if k in avk:
                    a = avk[k]
                    assert r.called == np.sign(a.pcor) and r.lfdr_source == "call" and abs(r.lfdr - a.lfdr) < 1e-12 and abs(r.qval - a.qval) < 1e-12
                    assert r.strict_A == a.strict and r.strict_B == a.strict_called
                else:                                                                  # near-miss / absent: lfdr from the saved P
                    assert r.called == 0 and r.lfdr_source == "saved_P" and np.isnan(r.qval) and not r.strict_A and not r.strict_B
                    assert abs(r.lfdr - (1 - ge.loc[k, pcol])) < 1e-12
                assert r.below_prior_floor == (abs(r.pcor) <= BI) if len(smps) > 1 else pd.isna(r.below_prior_floor)
            # consensus members (fused_<s>): counts per sign, full and strict
            y = x[(x.group == g) & (x.view == "fused_consensus")]
            mem = [called(d, g, f"fused_{s}" if len(smps) > 1 else f"ridge_{s}", cc) for s in smps]
            mems = [called(d, g, f"fused_{s}" if len(smps) > 1 else f"ridge_{s}", cc, True) for s in smps]
            for r in y.itertuples():
                k = (r.node_1, r.node_2)
                assert r.n_members == len(smps) and r.n_members_pos == sum(m.get(k) == 1 for m in mem) and r.n_members_neg == sum(m.get(k) == -1 for m in mem)
                assert r.n_members_strict_pos == sum(m.get(k) == 1 for m in mems) and r.k == len(smps)
            y = x[(x.group == g) & (x.view == "single_k1")]
            sg = [single(d, g, s, cc) for s in smps]
            for r in y.itertuples():
                k = (r.node_1, r.node_2)
                assert r.n_members_pos == sum(m.get(k) == 1 for m in sg) and r.n_members_neg == sum(m.get(k) == -1 for m in sg) and np.isnan(r.pcor)
        # near-misses are visible: some pair is strict A but not strict B, with the call's lfdr shown
        nm = x[x.strict_A & ~x.strict_B & (x.view == "fused_average")]
        assert len(nm) > 0 and (nm.lfdr_source == "call").all()
        # pattern / sign flip across groups, in the design order
        z = x[x.view == "fused_average"]
        for (a, b), q in z.groupby(["node_1", "node_2"]):
            q = q.sort_values("group_order")
            assert q.pattern.iloc[0] == "|".join(f"{g}:{'+' if v > 0 else '-' if v < 0 else '0'}" for g, v in zip(q.group, q.called))
            assert q.sign_flip.iloc[0] == ((q.called > 0).any() and (q.called < 0).any())


def kvr_python(sets, groups):
    """independent k-vs-rest: sets = {g: {key: sign}} -> {key: (subset tuple, class, sign)}"""
    out = {}
    for k in set().union(*[set(s) for s in sets.values()]):
        S = tuple(g for g in groups if k in sets[g])
        sg = {sets[g][k] for g in S}
        cls = ("all_groups_" if len(S) == len(groups) else "specific_") + ("same_sign" if len(sg) == 1 else "sign_flip")
        out[k] = (S, cls, next(iter(sg)) if len(sg) == 1 else None)
    return out


def test_k_vs_rest_end_to_end(res):
    d = res["d"]
    ke, ks = read_table(res["out"]["kvr_edges"]), pd.read_csv(res["out"]["kvr_summary"], sep="\t")
    order = ["D", "A", "B", "C"]
    for cc in CUTS:
        for es in ("full", "strict"):
            sets = {g: called(d, g, "average" if len(GROUPS[g]) > 1 else f"ridge_{GROUPS[g][0]}", cc, es == "strict") for g in order}
            exp = kvr_python(sets, order)
            x = ke[(ke.call == f"fdr{cc}") & (ke.edge_set == es) & (ke.view == "fused_average")]
            got = {(a, b): (tuple(s.split(",")), c, None if pd.isna(sg) else sg) for a, b, s, c, sg in zip(x.node_1, x.node_2, x.subset, x["class"], x.sign)}
            assert got == exp
            y = ks[(ks.call == f"fdr{cc}") & (ks.edge_set == es) & (ks.view == "fused_average")]
            sub = y[y.row_type == "subset"]
            assert len(sub) == 2 ** 4 - 2 and set(sub.k) == {1, 2, 3}                    # every subset of size 1..n-1, zeros included
            for S in itertools.chain.from_iterable(itertools.combinations(order, r) for r in (1, 2, 3)):
                r = sub[sub.subset == ",".join(S)].iloc[0]
                assert r.n_same_sign == sum(v[0] == S and v[1] == "specific_same_sign" for v in exp.values())
                assert r.n_sign_flip == sum(v[0] == S and v[1] == "specific_sign_flip" for v in exp.values())
                assert r.rest == ",".join(g for g in order if g not in S)
            fl = y[y.row_type == "sign_flip_pattern"]
            assert fl.n_edges.sum() == sum(v[1].endswith("sign_flip") for v in exp.values())


def test_donor_matrix_and_recurrence(res):
    d = res["d"]
    m, rc = pd.read_csv(res["out"]["donor_matrix"], sep="\t"), read_table(res["out"]["donor_recurrence"])
    for cc in CUTS:
        x = m[(m.group == "C") & (m.call == f"fdr{cc}") & (m.edge_set == "full")]
        assert len(x) == 64 and set(x.timepoint.astype(str)) == {"65"}                  # every ordered pair incl. the diagonal
        for r in x.itertuples():
            a, b = single(d, "C", r.sample_i, cc), single(d, "C", r.sample_j, cc)
            sh = set(a) & set(b)
            assert r.shared == len(sh) and r.shared_same_sign == sum(a[k] == b[k] for k in sh) and r.sign_flips == sum(a[k] != b[k] for k in sh)
            assert (np.isnan(r.jaccard) and not (set(a) | set(b))) or abs(r.jaccard - jac(a, b)) < 1e-12
        assert len(m[(m.group == "D") & (m.call == f"fdr{cc}") & (m.edge_set == "full")]) == 1      # 1-sample group: the diagonal
        y = rc[(rc.group == "C") & (rc.call == f"fdr{cc}") & (rc.edge_set == "full")]
        sg = {s: single(d, "C", s, cc) for s in GROUPS["C"]}
        assert set(zip(y.node_1, y.node_2)) == set().union(*[set(v) for v in sg.values()])
        for r in y.itertuples():
            k = (r.node_1, r.node_2)
            pos = [s for s in GROUPS["C"] if sg[s].get(k) == 1]; neg = [s for s in GROUPS["C"] if sg[s].get(k) == -1]
            assert (r.n_pos, r.n_neg, r.recurrence) == (len(pos), len(neg), max(len(pos), len(neg)))
            assert (r.samples_pos if isinstance(r.samples_pos, str) else "") == ",".join(pos)


def test_readme_lists_every_file(res):
    t = open(res["out"]["readme"]).read()
    for f in ("comparison_groups.tsv", "comparison_pairs.tsv", "comparisons_summary.tsv", "between_group_edges.tsv.gz", "k_vs_rest_edges.tsv.gz",
              "k_vs_rest_summary.tsv", "donor_matrix.tsv", "donor_recurrence.tsv.gz", "strict_A", "strict_B", "lfdr_source", "below_prior_floor"):
        assert f in t, f
    e = read_table(res["out"]["edges"])
    for col in e.columns:
        assert col in t, col


def test_pairs_all_and_k_vs_rest_off(tmp_path):
    d = str(tmp_path)
    files = make_inputs(d)
    out, log = run_groups(d, files, "o", pairs="all", k_vs_rest=False)
    p = pd.read_csv(out["pairs"], sep="\t")
    assert p.kept.all() and len(p) == 6
    c = pd.read_csv(out["summary"], sep="\t")
    assert "B vs C" in set(c[c.section == "between_groups"].group)
    for k in ("kvr_edges", "kvr_summary"):
        first = (gzip.open if out[k].endswith(".gz") else open)(out[k], "rt").readline()
        assert first.startswith("# CLEO: this step ran; 0 rows passed (k-vs-rest is switched off for level replicate")


def kvr_r(M, groups):
    """compare_views.R kvr_tables() on a hand-made sign matrix (rows = pairs)."""
    code = f"""
suppressPackageStartupMessages(library(data.table)); source("{SCRIPTS}/compare_views.R")
M <- matrix(c({",".join(str(v) for row in M for v in row)}), nrow = {len(M)}, byrow = TRUE, dimnames = list(paste0("k", seq_len({len(M)})), c({",".join(repr(g) for g in groups)})))
groups <- colnames(M); tp <- setNames(as.character(seq_along(groups) - 1), groups)
kv <- kvr_tables(M, groups, tp, data.table(level = "L"), data.table(pair = rownames(M)))
fwrite(kv$edges, "", sep = "\\t"); cat("====\\n"); fwrite(kv$summary, "", sep = "\\t")
"""
    p = subprocess.run([RSCRIPT, "-e", code], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    a, b = p.stdout.split("====\n")
    import io
    return pd.read_csv(io.StringIO(a), sep="\t"), pd.read_csv(io.StringIO(b), sep="\t")


@pytest.mark.parametrize("n", [3, 5])
def test_k_vs_rest_scales_3_and_5_groups(n):
    groups = [f"G{i}" for i in range(n)]
    rng = np.random.default_rng(n)
    M = rng.choice([-1, 0, 0, 1], size=(60, n)).tolist()
    M += [[1] * n, [1] + [-1] * (n - 1), [0] * (n - 1) + [-1], [1, -1] + [0] * (n - 2)]       # all same, all flip, 1-vs-rest, a 2-subset flip
    e, s = kvr_r(M, groups)
    sets = {g: {f"k{i + 1}": row[j] for i, row in enumerate(M) if row[j] != 0} for j, g in enumerate(groups)}
    exp = kvr_python(sets, groups)
    got = {k: (tuple(sub.split(",")), c, None if pd.isna(sg) else sg) for k, sub, c, sg in zip(e.pair, e.subset, e["class"], e.sign)}
    assert got == exp
    assert {"all_groups_same_sign", "all_groups_sign_flip", "specific_same_sign", "specific_sign_flip"} <= set(e["class"])
    sub = s[s.row_type == "subset"]
    assert len(sub) == 2 ** n - 2 and sorted(set(sub.k)) == list(range(1, n))
    for r in sub.itertuples():
        S = tuple(r.subset.split(","))
        assert r.n_same_sign == sum(v == (S, "specific_same_sign", 1) or v == (S, "specific_same_sign", -1) for v in exp.values())
        assert r.n_same_sign_pos == sum(v == (S, "specific_same_sign", 1) for v in exp.values())
        assert r.n_sign_flip == sum(v[0] == S and v[1] == "specific_sign_flip" for v in exp.values())
    al = s[s.row_type == "all_groups"].iloc[0]
    assert al.k == n and al.n_same_sign == sum(v[1] == "all_groups_same_sign" for v in exp.values())
    fl = s[s.row_type == "sign_flip_pattern"]
    pats = {}
    for k, v in exp.items():
        if v[1].endswith("sign_flip"):
            i = int(k[1:]) - 1
            p = "|".join(f"{g}:{'+' if M[i][j] > 0 else '-' if M[i][j] < 0 else '0'}" for j, g in enumerate(groups))
            pats[p] = pats.get(p, 0) + 1
    assert dict(zip(fl.pattern, fl.n_edges)) == pats


def test_one_group_level_runs(tmp_path):
    """a level with ONE group (e.g. the Skin guard): no pair, k-vs-rest written empty with the reason; donors compared."""
    d = str(tmp_path)
    g1 = {"A": GROUPS["A"]}
    files = make_inputs(d, g1)
    out = compare_outputs(os.path.join(d, "o"))
    rc, log = run_r_rule("compare_groups.R", os.path.join(d, "o", "run"), "cleo_compare_groups", ins(files), out,
                         pars(files, groups=g1, labels={"A": ("X", 0)}))
    assert rc == 0, log
    assert len(pd.read_csv(out["pairs"], sep="\t")) == 0
    assert gzip.open(out["kvr_edges"], "rt").readline().startswith("# CLEO: this step ran; 0 rows passed (level replicate has 1 group")
    assert len(pd.read_csv(out["donor_matrix"], sep="\t")) == 9 * 2 * 2


def test_group_with_no_built_single_network_is_labelled_not_zero(tmp_path):
    """When EVERY single-sample network of a group is NOT BUILT (W561 stubs),
    the single-sample view of that group is labelled not built: comparisons_summary single_k rows NA with the
    not_built_prior_floor label, between_group_edges single rows called / strict_B NA (never 0) and 'NB' in the
    patterns; k of the single view is set by the groups that have built networks; the fused views are unchanged."""
    d = str(tmp_path)
    files = make_inputs(d)
    out_ok, _ = run_groups(d, files, "ok")
    stub = "# CLEO WARNING W561: NETWORK NOT BUILT - prior floor (E510): {s}, prior arm real (group B). This is NOT \"0 edges called\"."
    for s in GROUPS["B"]:
        for cc in CUTS:
            f = os.path.join(d, "B", "called", f"fdr{cc}", f"single_{s}", "called_edges.tsv.gz")
            cols = pd.read_csv(f, sep="\t", nrows=0).columns
            with gzip.open(f, "wt") as fh:
                fh.write(stub.format(s=s) + "\n" + "\t".join(cols) + "\n")
    out, log = run_groups(d, files, "nb")
    c = pd.read_csv(out["summary"], sep="\t", keep_default_na=False)
    cs = c[(c.section == "between_groups") & c.network.str.startswith("single_k") & c.group.isin(["D vs B", "A vs B"])]
    assert len(cs) and (cs.value == "NA").all(), cs
    assert cs.detail.str.startswith("not_built_prior_floor: every single-sample network of B (B1, B2) NOT BUILT").all()
    other = c[(c.section == "between_groups") & c.network.str.startswith("single_k") & (c.group == "A vs C")]
    assert len(other) and (other.value != "NA").all()
    # k of the single view = the smallest number of BUILT networks among A (3), C (8), D (1) = 1, not "0 -> 1" by accident
    assert set(c[c.network.str.startswith("single_k")].network) <= {"single_k1"}
    e = read_table(out["edges"])
    eb = e[(e.group == "B") & e.view.str.startswith("single_k")]
    assert len(eb) and eb.called.isna().all() and eb.strict_B.isna().all() and eb.network.str.contains("not_built_prior_floor").all()
    assert e[e.view.str.startswith("single_k")].pattern.str.contains(r"B:NB").all()
    ea = e[(e.group == "A") & e.view.str.startswith("single_k")]
    assert ea.called.notna().all()
    # the fused views do not change (pairs called only by B's single networks are gone from the long table, as they should)
    ok = read_table(out_ok["edges"])
    key = ["prior_arm", "call", "node_1", "node_2", "view", "group"]
    cols = key + ["called", "strict_A", "strict_B", "pcor", "lfdr", "qval", "n_members_pos", "n_members_neg"]
    f = lambda t: t[~t.view.str.startswith("single_k")][cols]
    m = f(e).merge(f(ok), on=key, how="left", suffixes=("", "_ok"), indicator=True)
    assert (m._merge == "both").all() and len(m) > 0
    for col in cols[len(key):]:
        a, b = m[col], m[col + "_ok"]
        assert ((a == b) | (a.isna() & b.isna())).all(), col
    assert "W561" in log


def test_group_with_no_built_single_network_k_at_least_2(tmp_path):
    """The rule "k of the single view = the smallest number of BUILT single-sample
    networks among the groups that have any" with k >= 2. Groups A (3), B (2), C (8), no 1-sample group; every network
    of B NOT BUILT -> k = 3 (A), not min(group sizes) = 2 and not 1. edges_A of 'A vs C' single_k3 must equal the pairs
    called with the same sign in all 3 of A's single-sample networks (counted here from the called files)."""
    d = str(tmp_path)
    groups = {g: GROUPS[g] for g in ("A", "B", "C")}
    files = make_inputs(d, groups)
    stub = "# CLEO WARNING W561: NETWORK NOT BUILT - prior floor (E510): {s}, prior arm real (group B). This is NOT \"0 edges called\"."
    for s in groups["B"]:
        for cc in CUTS:
            f = os.path.join(d, "B", "called", f"fdr{cc}", f"single_{s}", "called_edges.tsv.gz")
            cols = pd.read_csv(f, sep="\t", nrows=0).columns
            with gzip.open(f, "wt") as fh:
                fh.write(stub.format(s=s) + "\n" + "\t".join(cols) + "\n")
    out, log = run_groups(d, files, "nb2", groups=groups)
    assert "single_k view: k = 3" in log
    c = pd.read_csv(out["summary"], sep="\t", keep_default_na=False)
    sk = c[(c.section == "between_groups") & c.network.str.startswith("single_k")]
    assert set(sk.network) == {"single_k1", "single_k3"}, set(sk.network)
    ab = sk[sk.group.isin(["A vs B", "B vs C"]) | sk.group.str.contains("B")]
    assert len(ab) and (ab.value == "NA").all() and ab.detail.str.contains("every single-sample network of B (B1, B2) NOT BUILT", regex=False).all()
    ac = sk[(sk.group == "A vs C") & (sk.network == "single_k3")]
    assert len(ac) and (ac.value != "NA").all()
    for cc in CUTS:
        sets = []
        for s in groups["A"]:
            t = pd.read_csv(os.path.join(d, "A", "called", f"fdr{cc}", f"single_{s}", "called_edges.tsv.gz"), sep="\t")
            sets.append(dict(zip(t.node_1 + "|" + t.node_2, np.sign(t.pcor))))
        keys = set().union(*sets)
        want = sum(1 for k in keys if abs(sum(x.get(k, 0) for x in sets)) == 3)
        got = ac[(ac.call == f"fdr{cc}") & (ac.edge_set == "full") & (ac.metric == "edges_A")].value.astype(float)
        assert len(got) == 1 and int(got.iloc[0]) == want, (cc, got.tolist(), want)
    e = read_table(out["edges"])
    sv = e[e.view.str.startswith("single_k")]
    assert set(sv.view) == {"single_k3"} and set(sv.k) == {3}
    assert sv[sv.group == "B"].called.isna().all() and sv.pattern.str.contains("B:NB").all()
