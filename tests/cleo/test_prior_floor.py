"""The module 05 prior floor (W510) really triggering, on SYNTHETIC data.

The fusion fit is made by hand (3 samples, 60 features, precision matrices written directly; seed 42), so nothing is
fitted and the partial correlations are known: 30 strong shared edges, 120 weak shared edges (|pcor| 0.06) and
independent noise (sd 0.03) per sample. Averaging three samples shrinks the noise, so the AVERAGE keeps weak edges
that no single sample keeps: its weakest kept |pcor| sits below every per-sample minimum. A prior strength whose
built-in prior pcor falls in that window floors the average, while the per-sample networks pass (W510, exit 0); one
above a per-sample minimum makes that per-sample network NOT BUILT (W561 stub, was the stop E510). Runs the REAL build_network.R (cleo env Rscript)."""
import os
import re
import subprocess

import numpy as np
import pandas as pd
import pytest
import yaml

from cleo_helpers import RSCRIPT, run_r_rule

SMPS = ["S1", "S2", "S3"]
P = 60
FEATS = [f"F{i:02d}" for i in range(P)]
CUTS = [0.5, 0.9]


def builtin_pcor(a, prior_file, feats):
    """Built-in prior pcor of target a (D - A) + (1 - a) I on a binary prior: max over prior pairs of
    a / sqrt((a d_i + b)(a d_j + b)) (= builtin_prior_pcor() in cleo_common.R; checked against its log line below)."""
    pr = pd.read_csv(prior_file, sep="\t")
    pr = pr[pr.node_1.isin(feats) & pr.node_2.isin(feats) & (pr.node_1 != pr.node_2)]
    pairs = {tuple(sorted(x)) for x in zip(pr.node_1, pr.node_2)}
    deg = pd.Series([n for pq in pairs for n in pq]).value_counts()
    b = 1 - a
    return max(a / np.sqrt((a * deg[i] + b) * (a * deg[j] + b)) for i, j in pairs)


def a_for(target, prior_file, feats):
    lo, hi = 0.0, 0.99            # the built-in pcor rises with a on these priors: bisection
    for _ in range(100):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if builtin_pcor(mid, prior_file, feats) < target else (lo, mid)
    return (lo + hi) / 2


def tsv(path):
    return pd.read_csv(path, sep="\t")


@pytest.fixture(scope="module")
def syn(tmp_path_factory):
    d = str(tmp_path_factory.mktemp("floor"))
    rng = np.random.default_rng(42)
    iu = np.triu_indices(P, 1)
    n = len(iu[0])
    sig = rng.choice(n, 150, replace=False)
    base = np.zeros(n)
    base[sig[:30]] = rng.uniform(0.2, 0.3, 30) * rng.choice([-1, 1], 30)
    base[sig[30:]] = 0.06 * rng.choice([-1, 1], 120)
    for s in SMPS:
        w = base + rng.normal(0, 0.03, n)
        m = np.eye(P)
        m[iu] = -w
        m[(iu[1], iu[0])] = -w           # to_pcor(P) = -cov2cor(P): off-diagonal pcor = w exactly
        pd.DataFrame(m).to_csv(os.path.join(d, f"{s}.P.tsv"), sep="\t", index=False, header=False)
    code = (f'smps <- c({", ".join(repr(s) for s in SMPS)}); feats <- sprintf("F%02d", 0:{P - 1}); '
            f'Pl <- setNames(lapply(smps, function(s) {{ m <- as.matrix(read.table(file.path("{d}", paste0(s, ".P.tsv")))); '
            f'dimnames(m) <- list(feats, feats); m }}), smps); '
            f'saveRDS(list(samples = smps, features = feats, Plist = Pl), file.path("{d}", "fusion_fit.rds"))')
    r = subprocess.run([RSCRIPT, "-e", code], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    pd.DataFrame({"feature": FEATS, "type": ["TF"] * 5 + ["HVG"] * 55}).to_csv(os.path.join(d, "features.tsv"), sep="\t", index=False)
    prior = [(FEATS[iu[0][k]], FEATS[iu[1][k]]) for k in list(sig[:20]) + list(sig[30:40])]   # 20 strong + 10 weak pairs
    pd.DataFrame(prior, columns=["node_1", "node_2"]).to_csv(os.path.join(d, "prior_edges.tsv"), sep="\t", index=False)
    s = dict(d=d, prior=os.path.join(d, "prior_edges.tsv"))
    rc, log, O = build(s, "base", 0.0)            # a = 0: built-in prior pcor 0, nothing floored
    assert rc == 0, log
    sm = tsv(os.path.join(O, "network_summary.tsv"))
    s["lo"] = sm[(sm.network == "average") & (sm.cut == min(CUTS))].min_abs_pcor.iloc[0]
    s["hi"] = sm[sm.network.isin(SMPS)].min_abs_pcor.min()      # weakest kept per-sample edge over all cuts
    s["base"] = O
    return s


def build(s, tag, a, k="all"):
    O = os.path.join(s["d"], tag)
    st = os.path.join(O, "prior_strength.yaml")
    os.makedirs(O, exist_ok=True)
    yaml.safe_dump(dict(group="A", prior="real", target_type="prior", a=float(a), b=float(1 - a), choice_rule="best"), open(st, "w"))
    rc, log = run_r_rule("build_network.R", os.path.join(s["d"], "tmp"), "cleo_build_network",
                         dict(fit=[os.path.join(s["d"], "fusion_fit.rds")], matrices=[], ridge=[], prior=s["prior"], strength=st,
                              features=os.path.join(s["d"], "features.tsv")),
                         dict(edges=os.path.join(O, "edges.tsv.gz"), summary=os.path.join(O, "network_summary.tsv"),
                              graph=os.path.join(O, "network.graphml")),
                         dict(p_cuts=CUTS, samples=SMPS, consensus_min_samples=k), dict(group="A", prior="real"))
    return rc, log, O


def test_window_exists(syn):
    assert syn["lo"] < syn["hi"], (syn["lo"], syn["hi"])


def test_floor_triggers(syn):
    # per-sample networks pass, the average is floored, W510 is logged, exit 0
    a = a_for((syn["lo"] + syn["hi"]) / 2, syn["prior"], FEATS)
    bi = builtin_pcor(a, syn["prior"], FEATS)
    assert syn["lo"] < bi < syn["hi"]
    rc, log, O = build(syn, "trigger", a)
    assert rc == 0, log
    assert "[CLEO-W510]" in log and "CLEO-E510" not in log
    assert f"built-in prior pcor {bi:.4f}" in log                 # the Python formula = cleo_common.R's
    base, ge = tsv(os.path.join(syn["base"], "edges.tsv.gz")), tsv(os.path.join(O, "edges.tsv.gz"))
    same = ["node_1", "node_2", "pcor_average", "consensus_same_sign"] + [f"{c}_{s}" for s in SMPS for c in ("pcor", "p_nonnull", "in")]
    pd.testing.assert_frame_equal(ge[same], base[same])           # sample-level columns untouched
    fa, fc = ge.prior_floor_average.astype(bool), ge.prior_floor_consensus.astype(bool)
    assert fa.sum() > 0
    assert (ge.prior_floor.astype(bool) == (fa | fc)).all()
    assert (ge.loc[fa, "p_nonnull_average"] == 0).all() and (ge.loc[fa, "p_nonnull_average_raw"] > min(CUTS)).all()
    assert (ge.loc[fa, "pcor_average"].abs() <= bi).all()
    assert np.array_equal(ge.loc[~fa, "p_nonnull_average"].values, ge.loc[~fa, "p_nonnull_average_raw"].values)
    # the consensus is floored on its own; a consensus P that no cut keeps is never zeroed because of the average
    assert fc.sum() == 0          # consensus_min_samples = all: a kept consensus edge is above bi in every sample
    assert np.array_equal(ge.p_nonnull_consensus.values, ge.p_nonnull_consensus_raw.values)
    assert np.allclose(ge.p_nonnull_average_raw, base.p_nonnull_average)
    m = re.search(r"\[CLEO-W510\][^\n]*\n\s*Detail : [^\n]*average (\d+), consensus (\d+)", log)
    assert m and int(m.group(1)) == fa.sum() and int(m.group(2)) == 0
    # network_summary: the average at each cut drops by exactly the floored edges kept there; per-sample rows unchanged
    sm0, sm = tsv(os.path.join(syn["base"], "network_summary.tsv")), tsv(os.path.join(O, "network_summary.tsv"))
    for cc in CUTS:
        n0 = sm0[(sm0.network == "average") & (sm0.cut == cc)].edges.iloc[0]
        n1 = sm[(sm.network == "average") & (sm.cut == cc)].edges.iloc[0]
        assert n0 - n1 == (fa & (ge.p_nonnull_average_raw > cc)).sum()
    assert (sm[sm.network == "average"].min_abs_pcor > bi).all()
    pd.testing.assert_frame_equal(sm[sm.network.isin(SMPS)].drop(columns="prior_enrichment").reset_index(drop=True),
                                  sm0[sm0.network.isin(SMPS)].drop(columns="prior_enrichment").reset_index(drop=True))
    assert len(re.findall(r"SAFETY \[[^\]]+\]: .* -> OK", log)) == len(CUTS) * (len(SMPS) + 2)


def test_floor_consensus_k1(syn):
    # consensus_min_samples = 1: each network is floored only on the edges it would keep
    a = a_for((syn["lo"] + syn["hi"]) / 2, syn["prior"], FEATS)
    bi = builtin_pcor(a, syn["prior"], FEATS)
    rc, log, O = build(syn, "k1", a, k=1)
    assert rc == 0, log
    ge = tsv(os.path.join(O, "edges.tsv.gz"))
    for nm in ("average", "consensus"):
        f = ge[f"prior_floor_{nm}"].astype(bool)
        assert (ge.loc[f, f"p_nonnull_{nm}"] == 0).all()
        assert np.array_equal(ge.loc[~f, f"p_nonnull_{nm}"].values, ge.loc[~f, f"p_nonnull_{nm}_raw"].values)
        assert (f == ((ge.pcor_average.abs() <= bi) & (ge[f"p_nonnull_{nm}_raw"] > min(CUTS)))).all()


def test_per_sample_failure_is_not_built_not_a_stop(syn):
    # Fix round 3 ("sure upgrade it"): a per-sample (fused) network that fails the prior floor (the old
    # hard stop E510) is NOT BUILT (CLEO-W561), EXCLUDED from the average / consensus and labelled; the run goes on.
    # (Was test_per_sample_still_stops: rc != 0 and [CLEO-E510].)
    a = a_for(syn["hi"] * 1.1, syn["prior"], FEATS)
    rc, log, O = build(syn, "e510", a)
    assert rc == 0, log[-3000:]
    assert "[CLEO-E510]" not in log and "CLEO WARNING W561" in log
    bad = set(re.findall(r"SAFETY \[([^,\]]+), P > [0-9.]+\]: .* -> UNSAFE -> NOT BUILT", log))
    assert bad and bad <= set(SMPS), bad
    first = os.popen(f"gzip -dc {O}/edges.tsv.gz | head -1").read()
    if bad == set(SMPS):                     # every donor: the group's outputs are stubs, average / consensus not built
        assert first.startswith("# CLEO WARNING W561: NETWORK NOT BUILT - prior floor (E510): every network of group A")
        ns = pd.read_csv(os.path.join(O, "network_summary.tsv"), sep="\t", skiprows=1)
        assert set(ns.status) == {"not_built_prior_floor"}
    else:                                    # some donors: excluded from the average, labelled
        ns = pd.read_csv(os.path.join(O, "network_summary.tsv"), sep="\t")
        assert set(ns[ns.network.isin(bad)].status) == {"not_built_prior_floor"}
        ge = pd.read_csv(os.path.join(O, "edges.tsv.gz"), sep="\t")
        ok = [s for s in SMPS if s not in bad]
        assert all(ge[f"pcor_{s}"].isna().all() for s in bad)
        assert np.allclose(ge.pcor_average, ge[[f"pcor_{s}" for s in ok]].mean(axis=1), atol=1e-12)
