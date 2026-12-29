"""Build a tiny SYNTHETIC finished run for the report tests, without private data:

    python make_synthetic_report_run.py <out>   -> <out>/results/{01_preprocessing,02_metacells,03_features,05_cleo,
                                                   12_network_summary}/..., <out>/logs/... (+ <out>/metadata.csv)

Module 05 comes from the summary-figure generator (tests/summary_figures/make_synthetic.py: groups GA 3 samples, GB 3,
GD 2, GC 1; arms real + identity; call perm0.15). Added here, with the columns the pipeline writes: every group / arm's
calling_summary.tsv and pagerank_all.tsv.gz (= the networks' summary.tsv / pagerank.tsv stacked, as cleo_collect_calls
does), the data-only arm's prior_strength.yaml where missing, grouping_levels.tsv, the empty prior-floor list,
fusion_effect.tsv, a module 12 value_of_prior summary for group GA, and per sample the module 01 QC metrics, module 02
metacell assignments and module 03 rankings. Logs: tests/run_summary/synthetic_logs.py (one sample in two with the
"small sample" numbers, so flags and a coded warning appear). The numbers are made up: the run only tests that the
reports are built from the files and copy their numbers correctly. Deterministic (seed 11). Needs Rscript (the
summary-figure generator writes fusion_fit.rds).
"""
import glob
import gzip
import os
import subprocess
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
TESTS = os.path.dirname(HERE)
OUT = os.path.abspath(sys.argv[1])
RES = os.path.join(OUT, "results")
C5 = os.path.join(RES, "05_cleo")
GROUPS = {"GA": ["ga_s1", "ga_s2", "ga_s3"], "GB": ["gb_s1", "gb_s2", "gb_s3"], "GD": ["gd_s1", "gd_s2"], "GC": ["gc_s1"]}
ARMS = ["real", "identity"]
CALL = "perm0.15"
rng = np.random.default_rng(11)


def w(path, df):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    df.to_csv(path, sep="\t", index=False, compression="gzip" if path.endswith(".gz") else None)


r = subprocess.run([sys.executable, "-I", os.path.join(TESTS, "summary_figures", "make_synthetic.py"), RES])
if r.returncode != 0:
    sys.exit("make_synthetic.py failed")

# ── module 05 tables the summary-figure run does not need ────────────────────────────────────────────────────────────
for g, smp in GROUPS.items():
    for arm in ARMS:
        gd = f"{C5}/group/{g}/{arm}"
        cd = f"{gd}/called/{CALL}"
        sums, prs = [], []
        for net in sorted(os.listdir(cd)):
            if not os.path.isdir(os.path.join(cd, net)):
                continue
            s = pd.read_csv(f"{cd}/{net}/summary.tsv", sep="\t")
            kind = "sample" if net.startswith(("single_", "fused_", "ridge_")) else net
            e = pd.read_csv(f"{cd}/{net}/called_edges.tsv.gz", sep="\t")
            s = s.assign(kind=kind, n_samples=1 if kind == "sample" else len(smp), realised_fdr=0.12,
                         n_direct_regulatory=int((e.edge_class == "direct_regulatory").sum()),
                         n_indirect_regulatory=int((e.edge_class == "indirect_regulatory").sum()),
                         n_conditional_coaccessibility=int((e.edge_class == "conditional_coaccessibility").sum()),
                         **{f"n_{t.replace('-', '_')}": int((e.edge_type == t).sum())
                            for t in ("enh-gene", "enh-TF", "enh-enh", "TF-gene", "gene-gene", "TF-TF")}, status="ok")
            sums.append(s)
            prs.append(pd.read_csv(f"{cd}/{net}/pagerank.tsv", sep="\t"))
        w(f"{cd}/calling_summary.tsv", pd.concat(sums, ignore_index=True))
        w(f"{cd}/pagerank_all.tsv.gz", pd.concat(prs, ignore_index=True))
        ps = f"{gd}/calibration/prior_strength.yaml"
        if not os.path.isfile(ps):
            os.makedirs(os.path.dirname(ps), exist_ok=True)
            with open(ps, "w") as fh:
                fh.write(f"group: {g}\nprior: {arm}\ntarget_type: identity\na: 0.0\nb: 1.0\nchoice_rule: data_only\n"
                         f"samples:\n" + "".join(f"- {x}\n" for x in smp))
        if len(smp) > 1 and arm == "real":
            rows = []
            n_called = pd.concat(sums).set_index("network")["n_called"]
            for x in smp:
                single = int(n_called[f"single_{x}"])
                fused = int(n_called.get(f"fused_{x}", single))
                rows.append(dict(group=g, prior=arm, sample=x, group_size=len(smp), group_mode="fused", call=CALL,
                                 edge_set="full", edges_single=single, edges_fused=fused, kept=min(single, fused) - 2,
                                 gained_by_fusion=fused - min(single, fused) + 2, lost_by_fusion=single - min(single, fused) + 2,
                                 gained_prior=1, lost_prior=0, jaccard=0.5, note=""))
            w(f"{gd}/comparison/fusion_effect.tsv", pd.DataFrame(rows))

lv = [dict(level="condition", group=g, samples=",".join(s), n=len(s), fit="fused" if len(s) > 1 else "single_sample",
           columns="Condition", labels=f"Condition={g}", reused_from_earlier_level=False) for g, s in GROUPS.items()]
w(f"{C5}/global/grouping/grouping_levels.tsv", pd.DataFrame(lv))
os.makedirs(f"{C5}/global", exist_ok=True)
with open(f"{C5}/global/WARNINGS_prior_floor.tsv", "w") as fh:
    fh.write("# CLEO: this step ran; 0 rows passed (synthetic run: every network built)\n"
             "network_set\tnetwork_type\tgroup\tprior_arm\tsample\tnetwork\tstatus\tmessage\n")

# ── module 12: value of the prior for group GA ──────────────────────────────────────────────────────────────────────
vop = []
for net in ("average", "fused_ga_s1"):
    vop.append(dict(network_set="cleo", group="GA", call=CALL, network=net, edge_set="full", edges_real=30,
                    edges_identity=25, shared=20, real_only=10, identity_only=5, jaccard_any_sign=0.571,
                    real_prior_edges=6, identity_prior_edges=2, enrichment_real=3.5, fisher_p_real=0.001))
w(f"{RES}/12_network_summary/group/GA/value_of_prior/summary.tsv", pd.DataFrame(vop))

# ── per sample: modules 01, 02, 03 ──────────────────────────────────────────────────────────────────────────────────
samples = [s for v in GROUPS.values() for s in v]
for i, s in enumerate(samples):
    n_cells = 300 + 10 * i
    w(f"{RES}/01_preprocessing/sample/{s}/rna/{s}.qc_metrics.tsv", pd.DataFrame([dict(
        sample=s, cells_before=n_cells + 50, cells_after=n_cells, mito_cut=12.5, n_mito_genes=13)]))
    mc = rng.integers(0, 40, n_cells)
    w(f"{RES}/02_metacells/sample/{s}/{s}.metacell_assignments.tsv", pd.DataFrame(dict(
        barcode=[f"BC{j}-1" for j in range(n_cells)], Sample_ID=s, SEACell=[f"SEACell-{k}" for k in mc])))
    for what, n in (("gene", 60), ("peak", 80)):
        pct = rng.uniform(0, 1, n)
        w(f"{RES}/03_features/sample/{s}/{s}.{what}_ranks.tsv", pd.DataFrame(dict(
            feature=[f"{what.upper()}{j}" for j in range(n)], n_detected=rng.integers(1, 40, n),
            pct_detected=rng.uniform(0, 1, n).round(3), passed_detection=np.where(pct > 0.1, "TRUE", "FALSE"),
            mean=rng.uniform(0, 2, n).round(3), variance=1.0, variance_expected=1.0,
            variance_standardized=rng.uniform(0.5, 2, n).round(3), percentile=pct.round(4),
            selected_in_sample=np.where(pct > 0.8, "TRUE", "FALSE"))))

# ── logs (run summary's synthetic logs; every second sample has the small-sample numbers) ───────────────────────────
sys.path.insert(0, os.path.join(TESTS, "run_summary"))
import synthetic_logs as SL  # noqa: E402

SL.NUMBERS = {s: SL.NUMBERS["S1" if i % 2 == 0 else "S2"] for i, s in enumerate(samples)}
SL.write_run(OUT, samples, upto="combine")

with open(os.path.join(OUT, "metadata.csv"), "w") as fh:
    fh.write("Sample_ID,Condition,Donor,Batch,Timepoint,Expected_Cells\n")
    for g, smp in GROUPS.items():
        for j, s in enumerate(smp):
            fh.write(f"{s},{g},D{j + 1},1,{0 if g == 'GA' else 16},NA\n")
print(f"synthetic report run: {OUT} ({len(glob.glob(RES + '/**', recursive=True))} paths)")
