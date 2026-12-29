"""Identity TFs end to end through the WIRED Snakefile, on synthetic metacells with REAL TF names and
the REAL resources (Lambert v_1.01, JASPAR 2024 CORE PWMs, ENCODE cCREs): the test-only metacell route (CLEO_TEST_METACELL_DIR), targets features_all +
04_prior/global/tfs.tsv (prior_identify_tfs reads only Lambert + CORE + variable_genes.tsv). Laptop only, no conda
(system R with Seurat, rhdf5, GenomicRanges, TFBSTools; the test venv with Snakemake 8.20.5 + mudata).

Usage:  <venv>/bin/python tests/features/e2e/identity_tfs_e2e.py make <run_dir> <cCRE .bed.gz> <Lambert csv> <CORE .rds>
        SMK=<venv bin>; $SMK/snakemake -s workflow/Snakefile -d <run_dir> --cores 2 features_all output/results/04_prior/global/tfs.tsv
        <venv>/bin/python tests/features/e2e/identity_tfs_e2e.py check <run_dir>
3 samples x 40 metacells; every metacell has the same RNA total (a FILLER gene), so a constant count is a constant
log1p CP10k. Planted: PDX1 MAFA ISL1 NKX6-1 NEUROD1 high + mildly variable everywhere (identity TFs); HNF4A high in S1/S2,
absent in S3 (W404, one sample); PAX6 high but the same count in every S2 metacell (W404, variability guard); FOS JUND
bursty (top n_hvg TFs); SP1 low; INS high (not a TF). Expected answers recomputed here in numpy.
"""
import gzip
import os
import shutil
import sys

import numpy as np
import pandas as pd
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
CLEO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
SAMPLES = ["S1", "S2", "S3"]
N_MC = 40
TFS = ["PDX1", "MAFA", "ISL1", "NKX6-1", "NEUROD1", "HNF4A", "PAX6", "FOS", "JUND", "SP1"]


def counts_for(rng, s, genes):
    bg = [g for g in genes if g.startswith("BG")]
    mus = np.random.default_rng(7).lognormal(0.3, 1.0, len(bg))       # same baseline in every sample
    c = np.zeros((N_MC, len(genes)))
    ix = {g: i for i, g in enumerate(genes)}
    c[:, [ix[g] for g in bg]] = rng.poisson(np.tile(mus, (N_MC, 1)))
    mild = lambda base: rng.poisson(base * rng.uniform(0.8, 1.25, N_MC)).astype(float)
    bursty = lambda base: rng.poisson(base, N_MC) * np.where(rng.random(N_MC) < 0.3, 6, 1).astype(float)
    for g in ["PDX1", "MAFA", "ISL1", "NKX6-1", "NEUROD1"]:
        c[:, ix[g]] = mild(80)
    c[:, ix["HNF4A"]] = 0 if s == "S3" else mild(80)
    c[:, ix["PAX6"]] = 90 if s == "S2" else mild(80)
    c[:, ix["FOS"]] = bursty(15); c[:, ix["JUND"]] = bursty(12)
    c[:, ix["SP1"]] = rng.poisson(0.4, N_MC) + (np.arange(N_MC) % 4 == 0)
    c[:, ix["INS"]] = mild(300)
    tot = c[:, :-1].sum(axis=1)
    c[:, -1] = tot.max() - tot + 100                                     # FILLER: equal totals
    return c


def make(run, ccre, lambert, core):
    import anndata as ad
    import mudata as md
    import scipy.sparse as sp

    rng = np.random.default_rng(42)
    genes = TFS + ["INS"] + [f"BG{i:03d}" for i in range(400)] + ["FILLER"]
    # peaks = 300 real ENCODE dELS cCREs on chr1 (so the ELS filter keeps peaks), as BED with Cleo names
    rows = []
    with gzip.open(ccre, "rt") as fh:
        for line in fh:
            f = line.split("\t")
            if f[0] == "chr1" and f[5].strip() == "dELS":
                rows.append((f[0], int(f[1]), int(f[2])))
            if len(rows) == 300:
                break
    bed = pd.DataFrame(rows, columns=["chr", "start0", "end"])
    bed["name"] = [f"{c}_{s + 1}_{e}" for c, s, e in rows]
    os.makedirs(os.path.join(run, "h5mu"), exist_ok=True); os.makedirs(os.path.join(run, "config"), exist_ok=True)
    os.makedirs(os.path.join(run, "resources_cache"), exist_ok=True)
    bed.to_csv(os.path.join(run, "peaks.bed"), sep="\t", header=False, index=False)
    for s in SAMPLES:
        c = counts_for(rng, s, genes)
        pc = rng.poisson(rng.gamma(1.5, 0.8, len(bed)) + 0.3, (N_MC, len(bed))) * np.where(rng.random((N_MC, len(bed))) < 0.2, 5, 1)
        mods = {}
        for name, cnt, feats, dt in (("rna", c, genes, np.float64), ("atac", pc, list(bed["name"]), np.int64)):
            m = sp.csr_matrix(np.asarray(cnt, dtype=np.float64))
            t = np.asarray(m.sum(axis=1)).ravel(); t[t == 0] = 1
            a = ad.AnnData(X=sp.csr_matrix(sp.diags(1e4 / t) @ m).log1p().astype(np.float32),
                           obs=pd.DataFrame(index=[f"SEACell-{i}" for i in range(N_MC)]), var=pd.DataFrame(index=feats))
            a.layers["counts"] = m.astype(dt)
            mods[name] = a
        md.MuData(mods).write(os.path.join(run, "h5mu", f"{s}.h5mu"))
        np.save(os.path.join(run, f"{s}.rna_counts.npy"), c)
    pd.Series(genes).to_csv(os.path.join(run, "genes.txt"), index=False, header=False)
    shutil.copy(ccre, os.path.join(run, "resources_cache", "GRCh38-cCREs.bed.gz"))
    shutil.copy(lambert, os.path.join(run, "resources_cache", "DatabaseExtract_v_1.01.csv"))
    shutil.copy(core, os.path.join(run, "resources_cache", "JASPAR2024_CORE_pwm.rds"))
    with open(os.path.join(run, "config", "metadata.csv"), "w") as fh:
        fh.write("Sample_ID,Condition,Donor,Batch,Timepoint,Expected_Cells\n")
        for i, s in enumerate(SAMPLES):
            fh.write(f"{s},Control,D{i + 1},1,0,NA\n")
    c = yaml.safe_load(open(os.path.join(CLEO, ".test", "config", "config.yaml")))
    c.update({"run_name": "identity_tfs_e2e", "output_dir": "output", "metadata": "config/metadata.csv", "entry_point": "raw"})
    os.environ["CLEO_TEST_METACELL_DIR"] = os.path.join(run, "h5mu")    # test-only metacell route
    c["peaks"]["source"] = "user"; c["peaks"]["user_bed"] = os.path.join(run, "peaks.bed")
    c["features"].update({"n_hvg": 30, "force_include": ["INS"], "identity_tfs": {"enabled": True, "mean_expression_top_fraction": 0.10}})
    c["resources"]["cache_dir"] = "resources_cache"
    yaml.safe_dump(c, open(os.path.join(run, "config", "config.yaml"), "w"), sort_keys=False)
    print("made", run)


def check(run):
    R = os.path.join(run, "output", "results")
    F = os.path.join(R, "03_features")
    rd = lambda p: pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False, na_filter=False)
    genes = [g.strip() for g in open(os.path.join(run, "genes.txt"))]
    tfc = rd(os.path.join(F, "global", "tf_candidates.tsv"))
    core_up = set(tfc.loc[tfc["has_core_motif"] == "TRUE", "up"])
    n_ok = 0

    def ok(cond, msg):
        nonlocal n_ok
        print(("PASS  " if cond else "FAIL  ") + msg)
        if not cond:
            raise SystemExit(1)
        n_ok += 1

    ok(set(TFS) <= core_up and "INS" not in core_up, "the planted TFs are Lambert TFs with a CORE motif (real resources)")
    good = None
    for s in SAMPLES:
        c = np.load(os.path.join(run, f"{s}.rna_counts.npy"))
        x = np.log1p(c / c.sum(axis=1, keepdims=True) * 1e4)
        e = rd(os.path.join(F, "sample", s, f"{s}.gene_expression.tsv")).set_index("feature")
        ok(np.allclose(e.loc[genes, "mean_log1p_cp10k"].astype(float).values, x.mean(axis=0), rtol=0, atol=1e-12), f"{s}: mean log1p CP10k = numpy")
        t = rd(os.path.join(F, "sample", s, f"{s}.gene_ranks.tsv")).set_index("feature")
        passed = t.loc[genes, "passed_detection"].values == "TRUE"
        m = pd.Series(x.mean(axis=0), index=genes)[passed]
        r = m.rank(ascending=False, method="min")
        k = min(k for k in range(len(m) + 1) if k / len(m) >= 0.10)
        const = pd.Series(np.ptp(x, axis=0) == 0, index=genes)
        okg = {g for g in r.index[r <= k] if float(t.at[g, "percentile"]) > 0 and float(t.at[g, "variance"]) > 0 and not const[g]}
        good = okg if good is None else good & okg
    exp = {g for g in good if g.upper() in core_up}
    it = rd(os.path.join(F, "global", "identity_tfs.tsv")).set_index("feature")
    got = set(it.index[it["identity_tf"] == "TRUE"])
    ok(got == exp, f"identity TFs = numpy recomputation: {sorted(got)}")
    ok({"PDX1", "MAFA", "ISL1", "NKX6-1", "NEUROD1"} <= got and not got & {"HNF4A", "PAX6", "SP1", "INS"}, "planted identity TFs found; HNF4A / PAX6 / SP1 / INS not")
    vg = rd(os.path.join(F, "global", "variable_genes.tsv")).set_index("feature")
    base = vg[(vg["forced"] == "FALSE") & (vg["identity_tf"] == "FALSE")]
    ok(len(base) == 30 and vg.loc["INS", "forced"] == "TRUE", "n_hvg 30 not changed by the identity TFs; INS forced")
    ok(set(vg.index[vg["identity_tf"] == "TRUE"]) == got - set(base.index), "identity_tf flag = identity TFs not already variable")
    log = open(os.path.join(run, "output", "logs", "03_features", "global", "feat_combine_genes.log")).read()
    ok("HNF4A (all samples but S3: does not pass detection there)" in log and "PAX6 (top in every sample; not variable in S2)" in log,
       "W404 for HNF4A (one sample) and PAX6 (variability guard)")
    tfs = rd(os.path.join(R, "04_prior", "global", "tfs.tsv")).set_index("feature")
    ok(got <= set(tfs.index) and set(tfs.index[tfs["identity_tf"] == "TRUE"]) == set(vg.index[vg["identity_tf"] == "TRUE"]),
       "module 04: every identity TF is a TF; identity_tf column = module 03's flag")
    sel = rd(os.path.join(R, "04_prior", "global", "tf_selection.tsv")).set_index("feature")
    ok(all(sel.loc[g, "reason"].startswith("identity_tf") for g in vg.index[vg["identity_tf"] == "TRUE"]), "tf_selection.tsv reason identity_tf")
    for s in SAMPLES:
        import mudata as md
        v = md.read_h5mu(os.path.join(F, "sample", s, f"{s}.variable.h5mu"))
        ok(set(vg.index) == set(v.mod["rna"].var_names), f"{s}: variable.h5mu holds every variable gene incl. the identity TFs")
    print(f"ALL {n_ok} CHECKS PASSED")


if __name__ == "__main__":
    if sys.argv[1] == "make":
        make(*sys.argv[2:6])
    else:
        check(sys.argv[2])
