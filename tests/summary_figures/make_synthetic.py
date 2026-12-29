"""Build a tiny SYNTHETIC finished run (05_cleo layout) for smoke tests of every summary figure, without private data.

    python make_synthetic.py <out folder>      -> <out>/05_cleo/{group,global}/..., <out>/modules.tsv, <out>/module_names.tsv

20 features (4 TFs, 8 genes, 8 enhancers); groups GA (3 samples), GB (3), GD (2) and GC (1 sample: ridge-only network,
no fusion); arms real (with a 12-pair prior) and identity. Every table the summary figures read is written with the
columns module 05 writes and is internally consistent (chosen alpha = the safe minimum, lambda_min = curve minimum,
n_called = edge rows, prior flag = prior pairs, ...). The numbers are made up: this run only tests that the figures
run and stop on broken inputs; it says nothing about biology. Deterministic (seed 7). Needs Rscript (fusion_fit.rds).
"""
import gzip
import itertools
import os
import subprocess
import sys

import numpy as np
import pandas as pd

OUT = os.path.abspath(sys.argv[1])
R = os.path.join(OUT, "05_cleo")
rng = np.random.default_rng(7)
TF = [f"TF{i}" for i in range(1, 5)]
GENE = [f"GENE{i}" for i in range(1, 9)]
ENH = [f"chr1_{1000 * i}_{1000 * i + 500}" for i in range(1, 9)]
TYPE = {**{x: "TF" for x in TF}, **{x: "HVG" for x in GENE}, **{x: "Enhancer" for x in ENH}}
FEAT = TF + GENE + ENH
GROUPS = {"GA": ["ga_s1", "ga_s2", "ga_s3"], "GB": ["gb_s1", "gb_s2", "gb_s3"], "GD": ["gd_s1", "gd_s2"], "GC": ["gc_s1"]}
A_GRID = [0.0, 0.005, 0.01, 0.02, 0.05]
CHOSEN = {"GA": 0.01, "GB": 0.01, "GD": 0.005, "GC": 0.01}
L_GRID = 10 ** np.linspace(-3, 4, 29)
N_MC = 40
K = 5
CALL = "perm0.15"


def w(path, df, gz=False):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    if gz:
        with gzip.open(path, "wt") as fh:
            df.to_csv(fh, sep="\t", index=False)
    else:
        df.to_csv(path, sep="\t", index=False)


def edge_class(a, b):
    ta, tb = TYPE[a], TYPE[b]
    if ta == "Enhancer" and tb == "Enhancer":
        return "enh-enh", "conditional_coaccessibility"
    if "Enhancer" in (ta, tb):
        return ("enh-TF" if "TF" in (ta, tb) else "enh-gene"), "direct_regulatory"
    return ("TF-TF" if ta == tb == "TF" else "TF-gene" if "TF" in (ta, tb) else "gene-gene"), "indirect_regulatory"


PAIRS = [tuple(sorted(p)) for p in itertools.combinations(FEAT, 2)]
PRIOR = [p for p in PAIRS if ("Enhancer" in (TYPE[p[0]], TYPE[p[1]])) and ("TF" in (TYPE[p[0]], TYPE[p[1]]))][:12]

# ── global ──
w(f"{R}/global/features/selected_features.tsv",
  pd.DataFrame(dict(feature=FEAT, type=[TYPE[f] for f in FEAT], order=range(1, len(FEAT) + 1))))
w(f"{R}/global/prior/real/prior_edges.tsv",
  pd.DataFrame(dict(node_1=[p[0] for p in PRIOR], node_2=[p[1] for p in PRIOR], sources="JASPAR", n_sources=1)))
w(f"{R}/global/prior/identity/prior_edges.tsv", pd.DataFrame(columns=["node_1", "node_2", "sources", "n_sources"]))

BASE = {PAIRS[i]: float(rng.choice([-1, 1]) * rng.uniform(0.05, 0.3)) for i in rng.permutation(len(PAIRS))[:45]}


def network_edges(gi, salt, arm):
    """Edges of one network: shared core (60 % of BASE) + a group- and network-specific part; prior pairs kept more
    often in the real arm."""
    r = np.random.default_rng(1000 * gi + salt + (0 if arm == "real" else 17))
    keys = list(BASE)
    core = keys[:27]
    extra = [keys[i] for i in r.choice(range(27, len(keys)), 8, replace=False)]
    pri = [p for p in PRIOR if r.random() < (0.6 if arm == "real" else 0.15)]
    out = {}
    for p in core + extra + pri:
        v = BASE.get(p, r.uniform(0.05, 0.2))
        out[p] = v * (1 + 0.1 * r.standard_normal())
    if gi == 2 and core:                                   # one sign flip in GD for the sign-differs rows
        out[core[0]] = -out[core[0]]
    return out


def pagerank(E):
    idx = {f: i for i, f in enumerate(FEAT)}
    W = np.zeros((len(FEAT), len(FEAT)))
    for (a, b), v in E.items():
        W[idx[a], idx[b]] = W[idx[b], idx[a]] = abs(v)
    deg = W.sum(1)
    P = np.where(deg[:, None] > 0, W / np.where(deg[:, None] > 0, deg[:, None], 1), 1 / len(FEAT))
    x = np.full(len(FEAT), 1 / len(FEAT))
    for _ in range(200):
        x = 0.15 / len(FEAT) + 0.85 * x @ P
    x = x / x.sum()
    return pd.DataFrame(dict(network="", node=FEAT, node_type=[TYPE[f] for f in FEAT], pagerank=x,
                             degree=(W > 0).sum(1), strength=deg))


def write_called(g, arm, net, E):
    d = f"{R}/group/{g}/{arm}/called/{CALL}/{net}"
    rows = []
    for (a, b), v in sorted(E.items()):
        et, ec = edge_class(a, b)
        rows.append(dict(network=net, node_1=a, node_2=b, type_1=TYPE[a], type_2=TYPE[b], edge_type=et, edge_class=ec,
                         prior="TRUE" if (arm == "real" and (a, b) in PRIOR) else "FALSE", pcor=v, q_perm=0.01, null_exp=0.1))
    e = pd.DataFrame(rows)
    w(f"{d}/called_edges.tsv.gz", e, gz=True)
    w(f"{d}/summary.tsv", pd.DataFrame([dict(group=g, prior=arm, call=CALL, mode="perm_noprior", network=net,
                                             n_called=len(e), n_prior_called=int((e.prior == "TRUE").sum()),
                                             cutoff_abs_pcor=float(e.pcor.abs().min()))]))
    pr = pagerank(E); pr["network"] = net
    w(f"{d}/pagerank.tsv", pr)


rscript = ["Sys.setenv(OMP_NUM_THREADS='1')"]
for gi, (g, smp) in enumerate(GROUPS.items()):
    for arm in ("real", "identity"):
        a_g = CHOSEN[g] if arm == "real" else 0.0
        gd = f"{R}/group/{g}/{arm}"
        cal, ridge_l = [], {}
        for si, s in enumerate(smp):
            lmin_i = 12 + si * 2 + gi                      # curve minimum index
            curve = 50 + 5 * (np.log10(L_GRID) - np.log10(L_GRID[lmin_i])) ** 2 + si
            lmin = float(L_GRID[lmin_i]); nmin = float(curve[lmin_i]); se = 0.5
            i1 = int(np.max(np.where(curve <= (nmin + se) * (1 + 1e-10))[0]))
            w(f"{gd}/ridge/{s}.ridge.tsv", pd.DataFrame([dict(
                sample=s, lambda_min=lmin, lambda_1se=float(L_GRID[i1]), pinned_1se=i1 == len(L_GRID) - 1,
                min_mean_nll=nmin, se_nll=se, target_type="prior" if arm == "real" else "identity", a=a_g,
                n_failed_fits=0, n_lambda_excluded=0, curve_lambda=",".join(repr(float(x)) for x in L_GRID),
                curve_mean_nll=",".join(repr(float(x)) for x in curve))]))
            w(f"{gd}/ridge/{s}.folds.tsv", pd.DataFrame(dict(metacell=[f"mc{i}" for i in range(N_MC)],
                                                             sample_row=range(1, N_MC + 1), fold_id=[i % K + 1 for i in range(N_MC)])))
            ridge_l[s] = lmin
            nll0 = 100.0 + 3 * si
            for a in A_GRID:
                m = nll0 + 400 * (a - CHOSEN[g]) ** 2 - 400 * CHOSEN[g] ** 2 + (0.3 * si * a)
                folds = [m - 1, m + 1, m, m - 0.5, m + 0.5]
                cut = 0.03 + 0.002 * si
                cal.append(dict(sample=s, a=a, b=1 - a, best_lambda=lmin, min_mean_nll=float(np.mean(folds)),
                                builtin_prior_pcor_max=a, edge_cut=cut, safety_margin=0.9, safe=a < 0.9 * cut,
                                n_failed_fits=0, per_fold_nll=",".join(repr(float(x)) for x in folds),
                                safety_mode="perm", edge_cut_perm=cut, safe_perm=a < 0.9 * cut))
        C = pd.DataFrame(cal)
        C["delta_nll_vs_noprior"] = C.min_mean_nll - C.groupby("sample").min_mean_nll.transform(lambda v: v.iloc[0])
        if arm == "real":
            for s in smp:
                w(f"{gd}/calibration/{s}.calibration.tsv", C[C["sample"] == s])
            agg = C.groupby("a").agg(mean_delta_nll_vs_noprior=("delta_nll_vs_noprior", "mean"),
                                     safe_all_samples=("safe", "all")).reset_index()
            a_best = float(agg[agg.safe_all_samples].sort_values("mean_delta_nll_vs_noprior").a.iloc[0])
            assert a_best == CHOSEN[g], (g, a_best)
            agg["recommended"] = agg.a == a_best
            w(f"{gd}/calibration/calibration_summary.tsv", agg)
            with open(f"{gd}/calibration/prior_strength.yaml", "w") as fh:
                fh.write(f"group: {g}\nprior: real\ntarget_type: prior\na: {a_best}\nb: {1 - a_best}\nchoice_rule: best\n"
                         f"a_cv: {a_best}\nsafe_a:\n" + "".join(f"- {x}\n" for x in agg.a[agg.safe_all_samples])
                         + "samples:\n" + "".join(f"- {s}\n" for s in smp) + "safety_mode: perm\n")
        fused = len(smp) > 1
        w(f"{gd}/network/network_summary.tsv", pd.DataFrame(
            [dict(network=n, calling_mode="perm_noprior", mode="fused" if fused else "ridge_only", n_pairs=len(PAIRS),
                  n_prior_pairs=len(PRIOR), n_members=1 if n in smp else len(smp), builtin_prior_pcor=a_g)
             for n in smp + ["average", "consensus"]]))
        if fused:
            lf = 120.0 + 10 * gi
            tr_l = [2.0, 50.0, 300.0, 1200.0, 150.0, lf * 0.9, lf, lf]
            tr = [float(1000 + 0.02 * (np.log(x) - np.log(lf)) ** 2 * 1000) for x in tr_l]
            w(f"{gd}/fusion/fusion_cv.tsv", pd.DataFrame(
                [dict(sample=s, lambda_ridge_raw=ridge_l[s], lambda_ridge_scaled=ridge_l[s] * N_MC, lambda_fusion=lf,
                      cv_loss=min(tr), n_evaluations=len(tr), n_failed_evaluations=0) for s in smp]))
            rs = ", ".join(f"'{s}' = {float(ridge_l[s] * N_MC)!r}" for s in smp)
            rscript.append(
                f"lr <- c({rs}); L <- matrix({lf!r}, {len(smp)}, {len(smp)}); diag(L) <- lr; "
                f"saveRDS(list(lambda = L, lambda_ridge = lr, lambda_fusion = {lf!r}, cv.loss = {min(tr)!r}, "
                f"samples = names(lr), strength = list(a = {a_g!r}, prior = '{arm}'), "
                f"cv_trace = data.frame(iter = 1:{len(tr)}, lambda_fusion = c({', '.join(repr(x) for x in tr_l)}), "
                f"cv_loss = c({', '.join(repr(float(x)) for x in tr)}), failed = FALSE)), '{gd}/fusion/fusion_fit.rds')")
            os.makedirs(f"{gd}/fusion", exist_ok=True)
        # called networks
        nets = {}
        if fused:
            for si, s in enumerate(smp):
                nets[f"single_{s}"] = network_edges(gi, 10 + si, arm)
            nets["average"] = network_edges(gi, 0, arm)
        else:
            nets[f"ridge_{smp[0]}"] = network_edges(gi, 0, arm)
        for n, E in nets.items():
            write_called(g, arm, n, E)

r = subprocess.run(["Rscript", "-e", "; ".join(rscript)])
if r.returncode != 0:
    sys.exit("Rscript failed writing fusion_fit.rds")
mods = {**{x: "S1" for x in TF[:2] + GENE[:3] + ENH[:2]}, **{x: "S2" for x in TF[2:] + GENE[3:6] + ENH[2:5]},
        **{x: "S3" for x in GENE[6:] + ENH[5:7]}, ENH[7]: "unassigned"}
pd.DataFrame(dict(node=list(mods), module=list(mods.values()))).to_csv(f"{OUT}/modules.tsv", sep="\t", index=False)
pd.DataFrame(dict(module=["S1", "S2", "S3"], name=["Alpha core", "Beta response", "Gamma"],
                  colour=["#1F77B4", "#2CA02C", "#9467BD"])).to_csv(f"{OUT}/module_names.tsv", sep="\t", index=False)
print(f"synthetic run written: {R}")

# ── broken copies for the fail-hard tests ──
import shutil  # noqa: E402
for tag in ("missing", "ncalled"):
    b = os.path.join(OUT, f"broken_{tag}", "05_cleo")
    shutil.rmtree(os.path.dirname(b), ignore_errors=True)
    shutil.copytree(R, b)
avg = f"group/GA/real/called/{CALL}/average"
os.remove(os.path.join(OUT, "broken_missing", "05_cleo", avg, "called_edges.tsv.gz"))        # -> CLEO-E590
p = os.path.join(OUT, "broken_ncalled", "05_cleo", avg, "summary.tsv")                      # -> CLEO-E591
sm = pd.read_csv(p, sep="\t"); sm["n_called"] += 1; sm.to_csv(p, sep="\t", index=False)
pd.DataFrame(dict(node=FEAT, cluster="S1")).to_csv(f"{OUT}/bad_modules.tsv", sep="\t", index=False)  # -> CLEO-E593
print("broken copies written")
