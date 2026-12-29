"""entry_point h5mu_qc through the REAL Snakefile (dry runs; Snakemake 8.x in the python that runs pytest).
  * metacells_all plans: the one global check, one split per sample, Cleo's embedding + SEACells + summing + multiome,
    and NOTHING of CellBender / RNA QC / SOLO / ArchR / peak calling / peak counting;
  * modules 03 / 04 read the object's peak set (00_inputs/global/h5mu_qc/peaks.bed) through peak_set();
  * start-up errors: E010 (no inputs.h5mu_qc.file), E013 (peaks.source user, cell-type selection, metacells.rna_cells,
    metacell fragment files).
"""
import os
import re
import subprocess
import sys

import yaml

from conftest import REPO

FORBIDDEN = {"input_check_raw_sample", "prep_remove_ambient_rna", "prep_convert_rna_to_h5ad", "prep_rna_qc1_cells",
             "prep_remove_rna_doublets", "prep_rna_qc2_genes", "prep_build_atac_arrow", "prep_combine_doublet_calls",
             "mc_call_peaks", "mc_count_peaks", "prep_summarise_rna_clusters", "prep_select_celltypes",
             "prep_embed_rna_selected", "mc_make_metacell_fragments", "mc_make_metacell_bigwigs"}


def make_run(run, **over):
    os.makedirs(os.path.join(run, "config"), exist_ok=True)
    with open(os.path.join(run, "config", "metadata.csv"), "w") as fh:
        fh.write("Sample_ID,Condition,Timepoint,Batch,Donor,Expected_Cells\nKerS1,Healthy,0,1,1,NA\nKerS2,Healthy,0,1,2,NA\n")
    h5 = os.path.join(run, "skin.h5mu")
    open(h5, "w").close()                                   # placeholder: dry runs only
    c = yaml.safe_load(open(os.path.join(REPO, ".test", "config", "config.yaml")))
    c.update({"run_name": "h5q_test", "output_dir": "output", "metadata": "config/metadata.csv", "entry_point": "h5mu_qc"})
    c["inputs"]["h5mu_qc"] = {"file": h5, "sample_column": "batch", "sample_map": {"S1": "KerS1", "S2": "KerS2"},
                              "rna_layer": "counts", "atac_layer": "counts", "atac_features": "precounted_peaks"}
    c["resources"]["cache_dir"] = "resources_cache"
    for path, v in over.items():
        d = c
        keys = path.split(".")
        for k in keys[:-1]:
            d = d[k]
        d[keys[-1]] = v
    yaml.safe_dump(c, open(os.path.join(run, "config", "config.yaml"), "w"), sort_keys=False)
    return run


def smk(run, *args):
    p = subprocess.run([sys.executable, "-m", "snakemake", "-s", os.path.join(REPO, "workflow", "Snakefile"), "-d", run,
                        "-c1", *args, "--configfile", os.path.join(run, "config", "config.yaml")],
                       capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def rule_counts(out):
    c = {}
    for m in re.finditer(r"^(?:localrule|rule) (\S+):$", out, re.M):
        c[m.group(1)] = c.get(m.group(1), 0) + 1
    return c


def rule_inputs(out, rule):
    blocks = re.split(r"\n(?=(?:localrule|rule) \S+:\n)", out)
    return [re.search(r"^    input: (.*)$", b, re.M).group(1) for b in blocks if re.match(rf"(?:localrule|rule) {rule}:\n", b)]


def test_metacells_all_plans_only_the_h5mu_qc_route(tmp_path):
    run = make_run(str(tmp_path / "r"))
    rc, out = smk(run, "-n", "metacells_all")
    assert rc == 0, out
    c = rule_counts(out)
    assert c == {"input_check_h5mu_qc": 1, "prep_split_h5mu_qc": 2, "prep_embed_rna": 2, "mc_assign_metacells": 2,
                 "mc_aggregate_rna": 2, "mc_embed_metacells_rna": 2, "mc_aggregate_atac": 2, "mc_build_multiome": 2,
                 "metacells_all": 1}, c
    assert not FORBIDDEN & set(c)
    ins = rule_inputs(out, "mc_aggregate_atac")
    assert all("01_preprocessing/sample/KerS" in i and "00_inputs/global/h5mu_qc/peaks.tsv" in i for i in ins), ins
    spl = rule_inputs(out, "prep_split_h5mu_qc")
    assert all("workflow/resources/ribosomal_genes_KEGG_RIBOSOME.txt" in i for i in spl), spl   # raw route's list
    emb = rule_inputs(out, "prep_embed_rna")
    assert all(".h5mu_qc_cells.h5ad" in i for i in emb), emb


def test_features_and_prior_read_the_objects_peak_set(tmp_path):
    run = make_run(str(tmp_path / "r"))
    rc, out = smk(run, "-n", "features_all", "prior_all")
    assert rc == 0, out
    assert not FORBIDDEN & set(rule_counts(out))
    ins = rule_inputs(out, "feat_combine_peaks")
    assert len(ins) == 1 and "output/results/00_inputs/global/h5mu_qc/peaks.bed" in ins[0], ins
    assert "02_metacells/global/atac/peaks.bed" not in out


def test_default_target_starts_with_the_h5mu_check(tmp_path):
    run = make_run(str(tmp_path / "r"))
    rc, out = smk(run, "-n", "cleo_all")
    assert rc == 0, out
    c = rule_counts(out)
    assert c.get("input_check_h5mu_qc") == 1 and not FORBIDDEN & set(c)


def test_startup_errors(tmp_path):
    cases = [({"inputs.h5mu_qc": None}, "E010"),
             ({"inputs.h5mu_qc.file": None}, "E010"),
             ({"peaks.source": "user", "peaks.user_bed": "x.bed"}, "E013"),
             ({"preprocessing.celltype_selection.enabled": True}, "E013"),
             ({"metacells.rna_cells": "paired_only"}, "E013")]
    for i, (over, code) in enumerate(cases):
        run = make_run(str(tmp_path / f"r{i}"), **over)
        rc, out = smk(run, "-n", "metacells_all")
        assert rc != 0 and f"[CLEO-{code}]" in out, (over, out[-2000:])


def test_metacell_fragments_are_refused(tmp_path):
    run = make_run(str(tmp_path / "r"))
    rc, out = smk(run, "-n", "metacell_fragments_all")
    assert rc != 0 and "[CLEO-E013]" in out and "no fragments" in out, out[-2000:]


def _raw_run(run, with_block):
    """entry_point raw on placeholder raw files (KerS1 / KerS2), with or without an (unused) inputs.h5mu_qc block."""
    data = os.path.join(run, "rawdata")
    os.makedirs(data, exist_ok=True)
    for s in ("KerS1", "KerS2"):
        for f in ("_raw_feature_bc_matrix.h5", "_filtered_feature_bc_matrix.h5", "_atac_fragments.tsv.gz",
                  "_atac_fragments.tsv.gz.tbi"):
            open(os.path.join(data, s + f), "w").close()
    over = {"entry_point": "raw", "inputs.raw": {"matrix_h5_dir": data, "fragments_dir": data}}
    if not with_block:
        over["inputs.h5mu_qc"] = None
    return make_run(run, **over)


def rule_jobs(out, run):
    blocks = re.split(r"\n(?=(?:localrule|rule) \S+:\n)", out.replace(run, "<RUN>"))
    res = []
    for b in blocks:
        m = re.match(r"(?:localrule|rule) (\S+):\n", b)
        if m:
            g = lambda k: (re.search(rf"^    {k}: (.*)$", b, re.M) or [None, ""])[1]
            res.append((m.group(1), ", ".join(sorted(g("input").split(", "))), ", ".join(sorted(g("output").split(", ")))))
    return sorted(res)


def test_raw_entry_ignores_an_h5mu_qc_block_with_a_note(tmp_path):
    """the raw plan is IDENTICAL with and without an unused h5mu_qc block, and only a NOTE is printed."""
    with_b = _raw_run(str(tmp_path / "with"), True)
    without = _raw_run(str(tmp_path / "without"), False)
    rc1, out1 = smk(with_b, "-n", "metacells_all")
    rc2, out2 = smk(without, "-n", "metacells_all")
    assert rc1 == 0 and rc2 == 0, (out1[-2000:], out2[-2000:])
    assert "inputs.h5mu_qc.file is set but entry_point is 'raw'" in out1
    assert "inputs.h5mu_qc.file is set" not in out2
    j1, j2 = rule_jobs(out1, with_b), rule_jobs(out2, without)
    assert j1 == j2 and len(j1) > 20
    c = rule_counts(out1)
    assert "input_check_h5mu_qc" not in c and "prep_split_h5mu_qc" not in c and c.get("mc_call_peaks") == 1


def test_ribosomal_list_missing_or_changed_stops_like_raw(tmp_path):
    run = make_run(str(tmp_path / "r"), **{"preprocessing.rna_qc.ribosomal_genes_file": str(tmp_path / "none.txt")})
    rc, out = smk(run, "-n", "metacells_all")
    assert rc != 0 and "[CLEO-E206]" in out, out[-2000:]
