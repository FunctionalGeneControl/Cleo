"""Module 12 wiring: dry runs of the REAL Snakefile on synthetic run folders (as tests/cleo/test_grouping.py): the
network_summary_all target plans only ns_* jobs on top of module 05, one value-of-prior job per group and one
value-of-fusion job per group x prior arm, nothing when disabled, and the removed
module 11's config section stops with CLEO-E558."""
import re

import yaml

from ns_helpers import REPO  # noqa: F401  (puts tests/cleo on sys.path)
from test_grouping import dry, jobs, make_run

ROWS = [("a1", "Ctrl", "0"), ("a2", "Ctrl", "0"), ("b1", "Trt", "16"), ("b2", "Trt", "65"), ("c1", "Solo", "0")]
LEVELS = {"condition": ["Condition"], "replicate": ["Condition", "Timepoint"]}
GROUPS = ["Ctrl", "Trt", "Solo", "Trt_16", "Trt_65"]           # Ctrl_0 = Ctrl and Solo_0 = Solo are reused, not refitted


def _set(run, **kw):
    p = f"{run}/config/config.yaml"
    c = yaml.safe_load(open(p))
    for k, v in kw.items():
        sec, key = k.split("__")
        c[sec][key] = v
    yaml.safe_dump(c, open(p, "w"), sort_keys=False)


def _wc(out, rule, name):
    return sorted(re.search(rf"{name}=([^,\s]+)", w).group(1) for w, _, _ in jobs(out, rule))


def test_network_summary_jobs(tmp_path):
    run = make_run(str(tmp_path / "run"), ROWS, LEVELS)
    rc, out = dry(run, "network_summary_all")
    assert rc == 0, out[-3000:]
    assert _wc(out, "ns_value_of_prior", "group") == sorted(GROUPS)
    vof = jobs(out, "ns_value_of_fusion")
    assert len(vof) == 2 * len(GROUPS) and {re.search(r"prior=(\w+)", w).group(1) for w, _, _ in vof} == {"real", "identity"}
    assert len(jobs(out, "ns_summarise_sample_features")) == 5 and len(jobs(out, "ns_summarise_group_features")) == 1
    assert len(jobs(out, "ns_annotate_tfs")) == 1 and len(jobs(out, "ns_collect_values")) == 1
    assert not jobs(out, "ns_var_value_of_prior") and not jobs(out, "ns_var_value_of_fusion")
    # value of the prior reads BOTH arms' called networks of every network of the group (Trt: fused + single per sample)
    trt = [inp for w, inp, _ in jobs(out, "ns_value_of_prior") if "group=Trt," in w + "," and "group=Trt_" not in w][0]
    for arm in ("real", "identity"):
        for n in ("fused_b1", "fused_b2", "average", "consensus", "single_b1", "single_b2"):
            assert f"05_cleo/group/Trt/{arm}/called/perm0.15/{n}/called_edges.tsv.gz" in trt, (arm, n)
    solo = [inp for w, inp, _ in jobs(out, "ns_value_of_fusion") if "group=Solo" in w and "prior=real" in w][0]
    assert "called/perm0.15/ridge_c1/called_edges.tsv.gz" in solo and "fusion_cv.tsv" not in solo
    # only module 12 rules are new: everything else the target plans belongs to modules 00-05
    ns_rules = {r for r in re.findall(r"^(?:local)?rule (\S+):", out, re.M) if r.startswith("ns_") or r == "network_summary_all"}
    assert ns_rules == {"ns_annotate_tfs", "ns_summarise_sample_features", "ns_summarise_group_features", "ns_value_of_prior",
                        "ns_value_of_fusion", "ns_collect_values", "network_summary_all",
                        "ns_prior_effect_sample", "ns_collect_prior_effect",      # (final-boot: paired bootstrap)
                        "ns_communities", "ns_match_modules", "ns_collect_communities"}   # (network modules)
    # network modules: one job per group x prior arm; matching reads the groups of the kept comparison pairs
    assert sorted(_wc(out, "ns_communities", "group")) == sorted(GROUPS * 2)
    trt = [inp for w, inp, _ in jobs(out, "ns_communities") if "group=Trt," in w + "," and "prior=real" in w][0]
    for n in ("fused_b1", "average", "consensus", "single_b2"):
        for f in ("called_edges.tsv.gz", "pagerank.tsv"):
            assert f"05_cleo/group/Trt/real/called/perm0.15/{n}/{f}" in trt, (n, f)
    assert "tss_knownGene_hg38.tsv.gz" in trt and "05_cleo/global/prior/real/prior_edges.tsv" in trt


def test_network_summary_switches(tmp_path):
    run = make_run(str(tmp_path / "run"), ROWS, LEVELS)
    rc, out = dry(run, "network_summary_all")
    assert rc == 0 and jobs(out, "ns_annotate_tfs"), out[-3000:]
    _set(run, network_summary__tf_annotation=False)
    rc, out = dry(run, "network_summary_all")
    assert rc == 0 and not jobs(out, "ns_annotate_tfs")
    c = yaml.safe_load(open(f"{run}/config/config.yaml"))
    c["network_summary"]["communities"]["enabled"] = False
    yaml.safe_dump(c, open(f"{run}/config/config.yaml", "w"), sort_keys=False)
    rc, out = dry(run, "network_summary_all")
    assert rc == 0 and not jobs(out, "ns_communities") and not jobs(out, "ns_match_modules") and jobs(out, "ns_value_of_prior")
    _set(run, network_summary__enabled=False)
    rc, out = dry(run, "network_summary_all")
    assert rc == 0 and not [r for r in re.findall(r"^(?:local)?rule (\S+):", out, re.M) if r.startswith("ns_")]


def test_one_prior_arm_skips_value_of_prior(tmp_path):
    run = make_run(str(tmp_path / "run"), ROWS, LEVELS)
    c = yaml.safe_load(open(f"{run}/config/config.yaml"))
    c["cleo"]["arms"]["priors"] = ["real"]
    yaml.safe_dump(c, open(f"{run}/config/config.yaml", "w"), sort_keys=False)
    rc, out = dry(run, "network_summary_all")
    assert rc == 0, out[-3000:]
    assert not jobs(out, "ns_value_of_prior") and len(jobs(out, "ns_value_of_fusion")) == len(GROUPS)
    assert "the value of the prior needs both prior arms" in out


def test_removed_module11_section_stops_with_e558(tmp_path):
    run = make_run(str(tmp_path / "run"), ROWS, LEVELS)
    c = yaml.safe_load(open(f"{run}/config/config.yaml"))
    c["network_analysis"] = {"enabled": False, "p_min": 0.5}
    yaml.safe_dump(c, open(f"{run}/config/config.yaml", "w"), sort_keys=False)
    rc, out = dry(run, "cleo_all")
    assert rc != 0 and "[CLEO-E558]" in out and "network_summary" in out


# ── the REAL module 12 rules run by Snakemake (not a dry run) on the synthetic world of test_values.py ──────────────────
STUB = '''
import os, sys
import pandas as pd
configfile: "config.yaml"
def RES(r): return os.path.join("output", "results", r)
def LOG(r): return os.path.join("output", "logs", r)
RESOURCE_MANIFEST = {{"tf_annotation": {{"file": "tf_table.tsv"}}, "tss_annotation_hg38": {{"file": "tss.tsv.gz", "md5_unzipped": "{tss_md5}"}}}}
COMPARISON_DESIGN = {{"Condition": {{"pairs": [{{"A": "A", "B": "C", "kept": True}}]}}}}
def resource(rid): return os.path.join("cache", RESOURCE_MANIFEST[rid]["file"])
def metacell_multiome(s): return RES(f"02_metacells/sample/{{s}}/{{s}}.metacells.h5mu")
SAMPLES = ["S1", "S2", "C1"]; GROUPS = ["A", "C"]; SAMPLES_IN_GROUP = {{"A": ["S1", "S2"], "C": ["C1"]}}
LEVEL_GROUPS = {{"Condition": ["A", "C"]}}
META = pd.DataFrame({{"Sample_ID": SAMPLES, "Condition": ["A", "A", "C"], "Timepoint": ["0", "16", "0"], "Donor": ["D1", "D2", "D1"],
                     "Batch": ["1", "1", "2"]}}).set_index("Sample_ID", drop=False)
ARMS = ["real", "identity"]; CALLS = {{"fdr0.15": ("global_fdr", 0.15)}}; 
def called_networks(g):   # = 05_cleo.smk called_networks()
    s = SAMPLES_IN_GROUP[g]
    return [f"ridge_{{s[0]}}"] if len(s) == 1 else [f"fused_{{x}}" for x in s] + ["average", "consensus"] + [f"single_{{x}}" for x in s]
wildcard_constraints:
    group="A|C", sample="S1|S2|C1", prior="real|identity"
include: "{rules}"
'''


def test_rules_run_under_snakemake(tmp_path):
    import os
    import subprocess
    import sys

    import pandas as pd
    from test_features import write_h5mu, GENES  # noqa: F401
    from test_values import FEATS, make_world

    run = tmp_path / "run"
    R = make_world(str(run / "output"))                          # output/results/05_cleo/...
    import anndata as ad
    import mudata as md
    import numpy as np
    import scipy.sparse as sp
    genes = [f for f, t in FEATS if t != "Enhancer"]; peaks = [f for f, t in FEATS if t == "Enhancer"]
    rng = np.random.default_rng(42)
    for s in ("S1", "S2", "C1"):
        d = run / "output" / "results" / "02_metacells" / "sample" / s
        d.mkdir(parents=True)
        mods = {}
        for mod, names in (("rna", genes), ("atac", peaks)):
            c = rng.integers(0, 6, size=(4, len(names))).astype(float) + 1
            x = np.log1p(c / c.sum(1, keepdims=True) * 1e4)
            a = ad.AnnData(X=sp.csr_matrix(x.astype(np.float32)), obs=pd.DataFrame(index=[f"mc{i}" for i in range(4)]), var=pd.DataFrame(index=names))
            a.layers["counts"] = sp.csr_matrix(c)
            mods[mod] = a
        md.MuData(mods).write(str(d / f"{s}.metacells.h5mu"))
    (run / "cache").mkdir()
    pd.DataFrame({"gene": ["TF1"], "is_tf_lambert": ["Yes"], "dbd_family_lambert": ["bZIP"]}).to_csv(run / "cache" / "tf_table.tsv", sep="\t", index=False)
    (run / "config.yaml").write_text("network_summary: {enabled: true, tf_annotation: true, "
                                     "prior_effect_sample: {enabled: false, n_boot: 10}, communities: {enabled: true, resolution: 1.0, "
                                     "min_module_size: 50, stability: {n_seeds: 3, resolutions: [0.8, 1.0, 1.2]}, name_min_stability: 0.7}}\nseed: 42\n"
                                     "cleo: {calling: {pagerank_damping: 0.85}}\n")   # bootstrap: test_prior_effect.py
    # network modules: a pagerank.tsv next to every called network, the TSS table in the cache
    from comm_helpers import write_tss
    for d, _, fs in os.walk(run / "output" / "results" / "05_cleo"):
        if "called_edges.tsv.gz" in fs:
            from cleo_helpers import read_table as _rt
            e = _rt(os.path.join(d, "called_edges.tsv.gz"))
            ns = sorted(set(e.node_1) | set(e.node_2)) if len(e) else ["G1"]
            ty = dict(zip(e.node_1, e.type_1)) | dict(zip(e.node_2, e.type_2)) if len(e) else {"G1": "HVG"}
            pd.DataFrame(dict(network=os.path.basename(d), node=ns, node_type=[ty[n] for n in ns], pagerank=1.0 / len(ns), degree=1,
                              strength=0.1)).to_csv(os.path.join(d, "pagerank.tsv"), sep="\t", index=False)
    md5 = write_tss(str(run / "cache" / "tss.tsv.gz"), [("chr1", 100, "G1")])
    (run / "Snakefile").write_text(STUB.format(rules=os.path.join(REPO, "workflow", "rules", "12_network_summary.smk"), tss_md5=md5))
    p = subprocess.run([sys.executable, "-m", "snakemake", "-s", str(run / "Snakefile"), "-d", str(run), "network_summary_all", "--cores", "2",
                        "--rerun-triggers", "mtime"], capture_output=True, text=True)
    assert p.returncode == 0, (p.stdout + p.stderr)[-4000:]
    out = run / "output" / "results" / "12_network_summary"
    vs = pd.read_csv(out / "global" / "value_of_prior_summary.tsv", sep="\t")
    assert set(vs.group) == {"A", "C"} and len(vs) == (6 + 1) * 2 and set(vs.network_set) == {"cleo"}
    vf = pd.read_csv(out / "global" / "value_of_fusion_summary.tsv", sep="\t")
    assert len(vf) == 2 * (2 * 2 + 2) and vf[vf.group == "C"].applicable.eq(False).all()
    av = vs[(vs.group == "A") & (vs.network == "average") & (vs.edge_set == "full")].iloc[0]
    assert (av.edges_real, av.edges_identity, av.shared_same_sign, av.real_only) == (5, 4, 2, 2)      # = test_values
    bg = pd.read_csv(out / "global" / "feature_summary_by_group.tsv.gz", sep="\t")
    assert len(bg) == 2 * len(FEATS) and set(bg.level) == {"Condition"}
    tf = pd.read_csv(out / "global" / "tf_annotation.tsv", sep="\t")
    assert tf.gene.tolist() == ["TF1", "TF2"] and tf.is_tf_lambert.tolist() == ["Yes", "not_in_table"]
    rd = pd.read_csv(out / "README_columns.tsv", sep="\t")
    assert len(rd) == len(pd.read_csv(os.path.join(REPO, "workflow", "scripts", "12_network_summary", "columns.tsv"), sep="\t"))
    cs = pd.read_csv(out / "global" / "communities_summary.tsv", sep="\t")          # network modules: one row per network x arm
    assert len(cs) == 2 * (6 + 1) and set(cs.status) <= {"empty", "no_module"}   # min_module_size 50: this world's ids E1.. are not genomic (E564 in a module)
    assert (out / "global" / "communities_matching.tsv").exists() and (out / "group" / "A" / "real" / "communities" / "communities_module_enhancers.tsv").exists()
    # a second run plans nothing (rerun-triggers mtime)
    p = subprocess.run([sys.executable, "-m", "snakemake", "-s", str(run / "Snakefile"), "-d", str(run), "network_summary_all", "--cores", "1", "-n",
                        "--rerun-triggers", "mtime"], capture_output=True, text=True)
    assert p.returncode == 0 and "Nothing to be done" in p.stdout + p.stderr


# ── prior effect per sample (paired bootstrap, final-boot) ─────────────────────────────────────────────────
def test_prior_effect_jobs_and_inputs(tmp_path):
    """One ns_prior_effect_sample job per group x sample, inputs = module 05 outputs only (both arms' ridge, strength,
    prior, single-sample network and its called files), seed = 42 + the sample's sorted index; only ns_* jobs are added.
    The inputs never depend on module 05's logs (a not-built network is a W561 stub file). Switched off: no
    jobs."""
    import os
    run = make_run(str(tmp_path / "run"), ROWS, LEVELS)
    rc, out = dry(run, "network_summary_all")
    assert rc == 0, out[-3000:]
    pe = jobs(out, "ns_prior_effect_sample")
    pairs = sorted((re.search(r"group=([^,\s]+)", w).group(1), re.search(r"sample=([^,\s]+)", w).group(1)) for w, _, _ in pe)
    assert pairs == sorted([("Ctrl", "a1"), ("Ctrl", "a2"), ("Trt", "b1"), ("Trt", "b2"), ("Solo", "c1"), ("Trt_16", "b1"), ("Trt_65", "b2")])
    assert len(jobs(out, "ns_collect_prior_effect")) == 1
    trt_b2 = [inp for w, inp, _ in pe if "group=Trt," in w + "," and "sample=b2" in w][0]
    for arm in ("real", "identity"):
        for f in (f"05_cleo/group/Trt/{arm}/ridge/b2.ridge.tsv", f"05_cleo/group/Trt/{arm}/calibration/prior_strength.yaml",
                  f"05_cleo/global/prior/{arm}/prior_edges.tsv", f"05_cleo/group/Trt/{arm}/sample_network/b2/edges.tsv.gz",
                  f"05_cleo/group/Trt/{arm}/called/perm0.15/single_b2/called_edges.tsv.gz"):
            assert f in trt_b2, f
    assert "05_cleo/sample/b2/b2.feature_matrix.parquet" in trt_b2 and "fusion" not in trt_b2
    solo = [inp for w, inp, _ in pe if "group=Solo" in w][0]           # 1-sample group: ridge_<s> from the group network
    assert "05_cleo/group/Solo/real/network/edges.tsv.gz" in solo and "called/perm0.15/ridge_c1/called_edges.tsv.gz" in solo
    # a NOT-BUILT single-sample network is a W561 STUB file, an ordinary input; the old log-based
    # "module 05 stopped" check is gone, so a log naming a code never changes the job's inputs
    lg = os.path.join(run, "output", "logs", "05_cleo", "group", "Trt", "real", "sample_network", "b2", "cleo_build_sample_network.log")
    os.makedirs(os.path.dirname(lg))
    open(lg, "w").write("...\n[CLEO-E510] The prior strength is unsafe: the prior alone could create edges.\n  Detail : b2, P > 0.9\n")
    rc, out = dry(run, "network_summary_all")
    assert rc == 0, out[-3000:]
    trt_b2 = [inp for w, inp, _ in jobs(out, "ns_prior_effect_sample") if "group=Trt," in w + "," and "sample=b2" in w][0]
    assert "05_cleo/group/Trt/real/sample_network/b2/edges.tsv.gz" in trt_b2 and "Trt/real/called/perm0.15/single_b2" in trt_b2
    assert len(jobs(out, "ns_prior_effect_sample")) == 7
    c = yaml.safe_load(open(f"{run}/config/config.yaml"))
    c["network_summary"]["prior_effect_sample"]["enabled"] = False
    yaml.safe_dump(c, open(f"{run}/config/config.yaml", "w"), sort_keys=False)
    rc, out = dry(run, "network_summary_all")
    assert rc == 0 and not jobs(out, "ns_prior_effect_sample") and not jobs(out, "ns_collect_prior_effect")
