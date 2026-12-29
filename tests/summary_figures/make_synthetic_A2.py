"""Synthetic inputs for the link-strength figure (run by the harness after make_synthetic.py; argv[1] = synthetic folder).

Adds to <folder>/05_cleo, real arm, every group with > 1 sample (GA, GB, GD), call perm0.15, consistently with the files
make_synthetic.py wrote:
  called/perm0.15/average/pairs_q.tsv.gz      every feature pair; called pairs = the pcor of average/called_edges.tsv.gz,
                                               other pairs |pcor| < the cut-off; the average pcor = the mean of the fused
  called/perm0.15/fused_<s>/pairs_q.tsv.gz    every pair: average pcor + a per-sample deviation (deviations sum to 0)
  called/perm0.15/calling_summary.tsv         network, cutoff_abs_pcor (average + every fused_<s>)
  called/perm0.15/average/summary.tsv         cutoff_abs_pcor rewritten to the calling_summary value (only that column)
The per-sample feature matrices come from make_synthetic_metacells.py. No private data.
"""
import os
import sys

import numpy as np
import pandas as pd

OUT = os.path.abspath(sys.argv[1])
R = os.path.join(OUT, "05_cleo")
CALL = "perm0.15"
feat = pd.read_csv(f"{R}/global/features/selected_features.tsv", sep="\t")
FEAT = list(feat.feature)
TYPE = dict(zip(feat.feature, feat.type))
prior = pd.read_csv(f"{R}/global/prior/real/prior_edges.tsv", sep="\t")
PRIOR = set(frozenset(p) for p in zip(prior.node_1, prior.node_2))
PAIRS = [tuple(sorted((FEAT[i], FEAT[j]))) for i in range(len(FEAT)) for j in range(i + 1, len(FEAT))]
SHORT = {"TF": "TF", "HVG": "gene", "Enhancer": "enh"}


def edge_type(a, b):
    t = sorted([SHORT[TYPE[a]], SHORT[TYPE[b]]], key=lambda x: {"enh": 0, "TF": 1, "gene": 2}[x])
    return f"{t[0]}-{t[1]}"


def write(path, df):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    df.to_csv(path, sep="\t", index=False, compression="gzip" if path.endswith(".gz") else None)


for g in sorted(os.listdir(f"{R}/group")):
    cdir = f"{R}/group/{g}/real/called/{CALL}"
    smp = sorted(f[: -len(".calibration.tsv")] for f in os.listdir(f"{R}/group/{g}/real/calibration")
                 if f.endswith(".calibration.tsv"))
    if len(smp) < 2:
        continue
    rng = np.random.default_rng(sum(map(ord, g)))
    ce = pd.read_csv(f"{cdir}/average/called_edges.tsv.gz", sep="\t", comment="#")
    called = {tuple(sorted(p)): float(v) for p, v in zip(zip(ce.node_1, ce.node_2), ce.pcor)}
    cut = 0.95 * min(abs(v) for v in called.values())
    avg = {p: called.get(p, float(rng.uniform(-0.9, 0.9) * cut)) for p in PAIRS}
    dev = rng.normal(0, 0.03, size=(len(smp), len(PAIRS)))
    dev -= dev.mean(0, keepdims=True)                        # the average stays the mean of the fused networks
    cuts = {"average": cut}
    for si, s in enumerate(smp):
        fc = 0.12 + 0.01 * si
        cuts[f"fused_{s}"] = fc
        rows = []
        for j, (a, b) in enumerate(PAIRS):
            v = avg[(a, b)] + dev[si, j]
            rows.append(dict(network=f"fused_{s}", node_1=a, node_2=b, type_1=TYPE[a], type_2=TYPE[b],
                             edge_type=edge_type(a, b), prior=frozenset((a, b)) in PRIOR, pcor=v,
                             q_perm=0.01 if abs(v) > fc else 0.5, called=abs(v) > fc))
        write(f"{cdir}/fused_{s}/pairs_q.tsv.gz", pd.DataFrame(rows))
    # average = mean of the fused values written above (recomputed from them, so it is exact to float precision)
    fz = [pd.read_csv(f"{cdir}/fused_{s}/pairs_q.tsv.gz", sep="\t").pcor.to_numpy() for s in smp]
    mean = np.mean(fz, axis=0)
    rows = [dict(network="average", node_1=a, node_2=b, type_1=TYPE[a], type_2=TYPE[b], edge_type=edge_type(a, b),
                 prior=frozenset((a, b)) in PRIOR, pcor=float(mean[j]), q_perm=0.01 if (a, b) in called else 0.5,
                 called=abs(float(mean[j])) > cut)
            for j, (a, b) in enumerate(PAIRS)]
    write(f"{cdir}/average/pairs_q.tsv.gz", pd.DataFrame(rows))
    write(f"{cdir}/calling_summary.tsv", pd.DataFrame([dict(group=g, prior="real", call=CALL, network=n,
                                                            cutoff_abs_pcor=c) for n, c in cuts.items()]))
    sm = pd.read_csv(f"{cdir}/average/summary.tsv", sep="\t")
    sm["cutoff_abs_pcor"] = cut
    sm.to_csv(f"{cdir}/average/summary.tsv", sep="\t", index=False)
print("synthetic link-strength inputs written")
