"""Run summary through the REAL Snakefile (the Python running pytest must have Snakemake 8.x). Synthetic run
folders in tmp_path with logs written by synthetic_logs.py; nothing is run on real data, no conda env is built.

1. On a partly finished run, `snakemake run_summary_all -n` plans ONLY report_run_summary (+ the target rule), while a stage
   target in the same folder does plan upstream jobs (so the folder really is partial).
2. The job runs (no conda) and writes the HTML + 2 TSVs; the numbers, flags, 'not run yet' cells, the settings check
   and the notes are right; a broken or unfinished log never makes it fail; the page loads nothing from outside.
3. --forcerun report_run_summary refreshes it after a new stage.
4. Binary / corrupt tables: "not available" + a note, never a failure.

Run:  python -m pytest tests/run_summary -q
"""
import csv
import os
import re
import subprocess
import sys

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import synthetic_logs as S  # noqa: E402

REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
SAMPLES = ["S1", "S2"]
RS = ("results", "10_reports", "run_summary")              # output folder of rule report_run_summary (CONVENTIONS §3)
OWN_LOG = ("logs", "10_reports", "run_summary", "report_run_summary.log")


def make_run(run, ambient=True):
    """2-sample raw-entry run folder from the committed .test config (empty placeholder Cell Ranger files)."""
    os.makedirs(os.path.join(run, "config"))
    data = os.path.join(run, "data")
    os.makedirs(data)
    with open(os.path.join(run, "config", "metadata.csv"), "w") as fh:
        fh.write("Sample_ID,Condition,Donor,Batch,Timepoint,Expected_Cells\n")
        for i, s in enumerate(SAMPLES):
            fh.write(f"{s},{'Control' if i == 0 else 'Case'},D{i + 1},1,0,NA\n")
    for s in SAMPLES:
        for suf in ("_raw_feature_bc_matrix.h5", "_filtered_feature_bc_matrix.h5", "_atac_fragments.tsv.gz",
                    "_atac_fragments.tsv.gz.tbi"):
            open(os.path.join(data, s + suf), "w").close()
    c = yaml.safe_load(open(os.path.join(REPO, ".test", "config", "config.yaml")))
    c.update({"run_name": "summary_test", "output_dir": "output", "metadata": "config/metadata.csv", "entry_point": "raw"})
    c["inputs"]["raw"] = {"matrix_h5_dir": data, "fragments_dir": data}
    c["preprocessing"]["ambient_rna_removal"] = ambient
    c["preprocessing"]["celltype_selection"].update({"enabled": False, "clusters_file": None})
    c["metacells"]["atac"]["min_atac_cells"] = None       # the synthetic logs say 3: the settings check must see it
    c["resources"]["cache_dir"] = "resources_cache"
    yaml.safe_dump(c, open(os.path.join(run, "config", "config.yaml"), "w"), sort_keys=False)
    return run


def smk(run, *args):
    p = subprocess.run([sys.executable, "-m", "snakemake", "-s", os.path.join(REPO, "workflow", "Snakefile"),
                        "-d", run, "-c1", *args], capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def planned_jobs(out):
    return re.findall(r"^(?:localrule|rule) (\S+):$", out, re.M)


def read_tsv(path):
    with open(path, newline="") as fh:
        return {r["sample"]: r for r in csv.DictReader(fh, delimiter="\t")}


def partial_run(tmp_path, upto):
    run = make_run(str(tmp_path / "run"))
    out = os.path.join(run, "output")
    S.write_run(out, SAMPLES, upto=upto)
    # some results of the finished steps exist, as in a real partial run (empty files; nothing reads them here)
    for s in SAMPLES:
        d = os.path.join(out, "results", "00_inputs", "sample", s)
        os.makedirs(d, exist_ok=True)
        open(os.path.join(d, f"{s}.input_check.tsv"), "w").close()
    return run, out


def test_dry_run_plans_only_the_summary(tmp_path):
    run, out = partial_run(tmp_path, "solo")
    rc, txt = smk(run, "run_summary_all", "-n")
    assert rc == 0, txt
    assert sorted(planned_jobs(txt)) == ["report_run_summary", "run_summary_all"], txt
    rc, txt = smk(run, "run_summary_all", "-n", "--forcerun", "report_run_summary")
    assert rc == 0 and sorted(planned_jobs(txt)) == ["report_run_summary", "run_summary_all"], txt
    rc, txt = smk(run, "rna_qc_all", "-n")                       # the same folder is partial: a stage target plans work
    assert rc == 0 and "prep_remove_ambient_rna" in planned_jobs(txt), txt
    rc, txt = smk(run, "-n")                                     # and the default target does not include the summary
    assert "report_run_summary" not in planned_jobs(txt), txt


def test_partial_run_summary(tmp_path):
    run, out = partial_run(tmp_path, "solo")
    rc, txt = smk(run, "run_summary_all")
    assert rc == 0, txt
    rows = read_tsv(os.path.join(out, *RS, "run_summary.tsv"))
    assert rows["S1"]["qc1_cells"] == "4500" and rows["S1"]["solo_doublets"] == "500" and rows["S1"]["mc_cells_in"] == "NA"
    stages = list(csv.DictReader(open(os.path.join(out, *RS, "run_summary_stages.tsv")), delimiter="\t"))
    st = {(x["sample"], x["rule"]): x["status"] for x in stages}
    assert st[("S1", "prep_remove_rna_doublets")] == "finished" and st[("S1", "mc_assign_metacells")] == "not run yet"
    assert st[("S1", "prep_select_celltypes")].startswith("off")
    html = open(os.path.join(out, *RS, "run_summary.html")).read()
    assert "not run yet" in html and "SOLO called 40.0 % of cells doublets" in html


def test_full_run_summary_numbers_flags_and_robustness(tmp_path):
    run, out = partial_run(tmp_path, "combine")
    lg = lambda *p: os.path.join(out, "logs", *p)  # noqa: E731
    with open(lg("03_features", "sample", "S2", "feat_subset_metacells.log"), "wb") as fh:   # garbage
        fh.write(b"\x00\xff COUNT  S2: genes: x -> y\n")
    with open(lg("02_metacells", "sample", "S1", "mc_aggregate_rna.log"), "w") as fh:        # cut short
        fh.write("======== CLEO | rule mc_aggregate_rna | {'sample': 'S1'} ========\nPARAM  seed: 42\n")
    rc, txt = smk(run, "run_summary_all")
    assert rc == 0, txt
    rows = read_tsv(os.path.join(out, *RS, "run_summary.tsv"))
    s1, s2 = rows["S1"], rows["S2"]
    assert (s1["found_cells"], s1["qc1_cells"], s1["singlets"], s1["atac_qc_pass"], s1["mc_final"]) == ("5000", "4500", "4000", "4000", "100")
    assert (s1["usable_atac_cells"], s1["frip_median"], s1["peaks_detected_pct"], s1["genes_selected_in_own"]) == ("3600", "0.4", "90", "40")
    assert (s2["archr_refused"], s2["archr_r"], s2["mc_dropped_atac"], s2["atac_per_mc_median"]) == ("TRUE", "0.853", "20", "6")
    f2 = s2["flags"]
    for want in ("small sample (480 cells into metacells)", "median 4 cells per metacell",
                 "CellBender found 1.50x the expected cells (900 vs 600)", "SOLO called 40.0 % of cells doublets",
                 "ArchR doublet scoring refused (r = 0.853 < 0.9; doublets from SOLO only)",
                 "20 of 100 metacells lost to the ATAC minimum (20 n_atac_cells < 3)", "low FRiP (median 0.15)",
                 "detects only 10.0 % of the peak set (others 90-90 %)"):
        assert want in f2, (want, f2)
    assert s1["flags"] == "RNA summed per metacell log is incomplete (no FINISHED line: still running or stopped)"
    html = open(os.path.join(out, *RS, "run_summary.html")).read()
    assert "<script" not in html and not re.search(r"""(src|href)=["']?https?:""", html)   # self-contained
    assert "<svg" in html and "Cleo run summary: summary_test" in html
    assert "metacells: min_atac_cells" in html and "DIFFERS" in html                     # config null vs logs 3
    assert "INS (combined percentile 0.050; added)" in html
    assert "ELS make-up of the 8 kept peaks" in html and "CLEO-W223" in html and "CLEO-W320" in html
    stages = {(x["sample"], x["rule"]): x["status"]
              for x in csv.DictReader(open(os.path.join(out, *RS, "run_summary_stages.tsv")), delimiter="\t")}
    assert stages[("S1", "mc_aggregate_rna")] == "incomplete" and stages[("S2", "feat_subset_metacells")] == "incomplete"
    log = open(os.path.join(out, *OWN_LOG)).read()
    assert "FINISHED" in log and "FLAG   S2: small sample" in log


def test_forcerun_refreshes_after_a_new_stage(tmp_path):
    run, out = partial_run(tmp_path, "solo")
    assert smk(run, "run_summary_all")[0] == 0
    S.write_run(out, SAMPLES, upto="assign")                     # a new stage finished
    rc, txt = smk(run, "run_summary_all", "-n")
    assert rc == 0 and planned_jobs(txt) == [], txt               # not out of date by itself (no inputs): use --forcerun
    rc, txt = smk(run, "run_summary_all", "--forcerun", "report_run_summary")
    assert rc == 0, txt
    assert read_tsv(os.path.join(out, *RS, "run_summary.tsv"))["S1"]["mc_cells_in"] == "4000"


def test_config_without_the_block_gets_the_defaults(tmp_path):
    """Old configs (no run_summary block) still validate; the schema fills the default thresholds."""
    run, out = partial_run(tmp_path, "solo")
    cfg = os.path.join(run, "config", "config.yaml")
    c = yaml.safe_load(open(cfg))
    c.pop("run_summary", None)
    yaml.safe_dump(c, open(cfg, "w"), sort_keys=False)
    rc, txt = smk(run, "run_summary_all")
    assert rc == 0, txt
    html = open(os.path.join(out, *RS, "run_summary.html")).read()
    assert "<code>max_solo_doublet_percent</code>: 30" in html and "<code>min_median_frip</code>: 0.2" in html
    c["run_summary"] = {"flags": {"max_solo_doublet_percent": "thirty"}}                  # a typo fails loudly
    yaml.safe_dump(c, open(cfg, "w"), sort_keys=False)
    rc, txt = smk(run, "run_summary_all", "-n")
    assert rc != 0 and "max_solo_doublet_percent" in txt, txt


def test_binary_tables_give_not_available_and_a_note(tmp_path):
    """the 3 tables the summary reads, made binary. The rule still finishes; the cells they
    feed say 'not available' (FRiP falls back to the mc_call_peaks log) and each file gets a note."""
    run, out = partial_run(tmp_path, "combine")
    binary = b"\x00\xff\xfe\x80\x81 not text\n\x9c"
    cb_log = os.path.join(out, "logs", "01_preprocessing", "sample", "S1", "prep_remove_ambient_rna.log")
    text = open(cb_log).read()
    open(cb_log, "w").write(text.split("OUTPUT metrics")[0] + "======== FINISHED in 1 s ========\n")   # no metrics block
    paths = [os.path.join(out, "results", "01_preprocessing", "sample", "S1", "rna", "ambient", "S1.ambient_removed_metrics.csv"),
             os.path.join(out, "results", "01_preprocessing", "sample", "S1", "atac", "S1.atac_qc_cells.tsv"),
             os.path.join(out, "results", "02_metacells", "global", "atac", "atac_cells_final_qc.tsv")]
    for p in paths:
        os.makedirs(os.path.dirname(p), exist_ok=True)
        open(p, "wb").write(binary)
    rc, txt = smk(run, "run_summary_all")
    assert rc == 0, txt
    s1 = read_tsv(os.path.join(out, *RS, "run_summary.tsv"))["S1"]
    assert s1["found_cells"] == "NA" and s1["archr_refused"] == "NA" and s1["frip_median"] == "0.4", s1   # FRiP from the log
    html = open(os.path.join(out, *RS, "run_summary.html")).read()
    log = open(os.path.join(out, *OWN_LOG)).read()
    for p in paths:
        rel = os.path.relpath(p, run)                                    # output_dir is relative ("output")
        assert f"could not read {rel}" in html and f"could not read {rel}" in log, rel
    assert "S1: CellBender metrics: could not read" in log and "S1: ArchR doublets (refusal check" in log
    assert "FRiP per sample: could not read" in log


def test_own_log_folder_is_not_listed(tmp_path):
    """The summary's own log (and the pre-fix-up name logs/10_reports/run_summary.log) is not one of the 'other logs'."""
    run, out = partial_run(tmp_path, "solo")
    old = os.path.join(out, "logs", "10_reports", "run_summary.log")
    os.makedirs(os.path.dirname(old), exist_ok=True)
    open(old, "w").write("======== CLEO | rule run_summary ========\n======== FINISHED in 1 s ========\n")
    assert smk(run, "run_summary_all")[0] == 0
    rc, txt = smk(run, "run_summary_all", "--forcerun", "report_run_summary")      # second run: its own log now exists
    assert rc == 0, txt
    assert os.path.isfile(os.path.join(out, *OWN_LOG))
    html = open(os.path.join(out, *RS, "run_summary.html")).read()
    assert "report_run_summary.log" not in html and "10_reports/run_summary.log" not in html
    assert not os.path.isdir(os.path.join(out, "reports"))                           # nothing left at the old place
