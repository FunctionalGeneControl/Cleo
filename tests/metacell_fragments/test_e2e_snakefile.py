"""The metacell fragment rules through the REAL Snakefile. Synthetic 2-sample run folder in tmp_path;
the module 02 outputs the rules read (cell_to_metacell.tsv, atac_cell_barcodes.txt, metacell_atac_coverage.tsv) are
written by the fixture of test_metacell_fragments.py, as if metacells_all had run.

Checks: the stage target plans ONLY the new jobs (2 per sample + the target) when module 02 is done, guarded with
--allowed-rules exactly as on the cluster; the run makes every output; a second dry run has nothing to do; a fresh copy
of the code (new timestamp on the shipped chrom sizes) has nothing to do either (ancient); a changed chrom sizes file
stops with CLEO-E806; metacell_fragments.bigwig false plans no bigWig job.
The scripts run with the python that runs pytest (no --use-conda here); gawk / bgzip / tabix from CLEO_FRAGMENTS_BIN
or PATH. Run:  CLEO_FRAGMENTS_BIN=<env>/bin python -m pytest tests/metacell_fragments -q
"""
import os
import re
import shutil
import subprocess
import sys

import pytest
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
pytest.importorskip("snakemake")
import test_metacell_fragments as T  # noqa: E402

SAMPLES = ["S1", "S2"]
NEW_RULES = ["mc_make_metacell_fragments", "mc_make_metacell_bigwigs", "metacell_fragments_all"]


def make_run(run, bigwig=True):
    os.makedirs(os.path.join(run, "config"))
    data = os.path.join(run, "data")
    with open(os.path.join(run, "config", "metadata.csv"), "w") as fh:
        fh.write("Sample_ID,Condition,Donor,Batch,Timepoint,Expected_Cells\n")
        for i, s in enumerate(SAMPLES):
            fh.write(f"{s},Control,D{i + 1},1,0,NA\n")
    for s in SAMPLES:  # module 02 outputs where the rules expect them; the fragments in the raw data folder
        res = os.path.join(run, "output", "results", "02_metacells", "sample", s)
        inp, fr, cov = T.write_inputs(os.path.join(run, "tmp", s), sample=s, chroms=("1", "2", "MT"), ncol=6)
        os.makedirs(os.path.join(res, "atac"), exist_ok=True)
        os.makedirs(data, exist_ok=True)
        shutil.move(inp["cell_map"], os.path.join(res, f"{s}.cell_to_metacell.tsv"))
        shutil.move(inp["coverage"], os.path.join(res, f"{s}.metacell_atac_coverage.tsv"))
        shutil.move(inp["atac_barcodes"], os.path.join(res, "atac", f"{s}.atac_cell_barcodes.txt"))
        for suf in ("", ".tbi"):
            shutil.move(inp["fragments"] + suf, os.path.join(data, f"{s}_atac_fragments.tsv.gz{suf}"))
    c = yaml.safe_load(open(os.path.join(REPO, ".test", "config", "config.yaml")))
    c.update({"run_name": "mcfrag_test", "output_dir": "output", "metadata": "config/metadata.csv"})
    c["inputs"]["raw"] = {"matrix_h5_dir": data, "fragments_dir": data}
    c["resources"]["cache_dir"] = "resources_cache"
    c["metacell_fragments"] = {"chrom_names": "input", "bigwig": bigwig, "bigwig_coverage": "insertions",
                               "bigwig_normalisation": "cpm", "bigwig_bin_bp": 1}
    yaml.safe_dump(c, open(os.path.join(run, "config", "config.yaml"), "w"), sort_keys=False)
    return run


def smk(run, *args, code=REPO):
    env = dict(os.environ)
    if os.environ.get("CLEO_FRAGMENTS_BIN"):
        env["PATH"] = os.environ["CLEO_FRAGMENTS_BIN"] + os.pathsep + env["PATH"]
    p = subprocess.run([sys.executable, "-m", "snakemake", "-s", os.path.join(code, "workflow", "Snakefile"), "-d", run,
                        "-c2", "metacell_fragments_all", *args, "--rerun-triggers", "mtime", "--allowed-rules",
                        *NEW_RULES], capture_output=True, text=True, env=env)
    return p.returncode, p.stdout + p.stderr


def planned(out):
    return re.findall(r"^(?:localrule|rule) (\S+):$", out, re.M)


def test_stage_target_runs_only_the_new_rules(tmp_path):
    run = make_run(str(tmp_path / "run"))
    rc, out = smk(run, "-n")
    assert rc == 0, out
    assert sorted(planned(out)) == sorted(["mc_make_metacell_fragments"] * 2 + ["mc_make_metacell_bigwigs"] * 2
                                          + ["metacell_fragments_all"])
    rc, out = smk(run)
    assert rc == 0, out
    for s in SAMPLES:
        d = os.path.join(run, "output", "results", "02_metacells", "sample", s, "fragments")
        bws = sorted(f for f in os.listdir(os.path.join(d, "bigwig")) if f != ".snakemake_timestamp")  # directory() marker
        assert bws == [f"{s}.SEACell-0.bw", f"{s}.SEACell-1.bw", f"{s}.SEACell-3.bw"]
        head, body = T.read_out(os.path.join(d, f"{s}.metacell_fragments.tsv.gz"))
        assert {r[3] for r in body} == {f"{s}#SEACell-0", f"{s}#SEACell-1", f"{s}#SEACell-3"}
        assert {r[0] for r in body} == {"1", "2", "MT"} and {len(r) for r in body} == {6}
        log = open(os.path.join(run, "output", "logs", "02_metacells", "sample", s, "mc_make_metacell_bigwigs.log")).read()
        assert "FINISHED" in log and "1 .. Y" in log
    rc, out = smk(run, "-n")
    assert rc == 0 and "Nothing to be done" in out, out
    # a fresh copy of the code: the shipped chrom sizes file gets a new timestamp -> still nothing to do (ancient)
    code2 = str(tmp_path / "code2")
    shutil.copytree(REPO, code2, ignore=shutil.ignore_patterns(".git", ".snakemake", ".test", "tests"))
    shutil.copytree(os.path.join(REPO, ".test"), os.path.join(code2, ".test"), ignore=shutil.ignore_patterns("output", "data"))
    rc, out = smk(run, "-n", code=code2)
    assert rc == 0 and "Nothing to be done" in out, out
    # its content changed -> E806 when a bigWig job is built (forced here)
    with open(os.path.join(code2, "workflow", "resources", "hg38_primary.chrom.sizes"), "a") as fh:
        fh.write("chrM\t16569\n")
    rc, out = smk(run, "-n", "-R", "mc_make_metacell_bigwigs", code=code2)
    assert rc != 0 and "CLEO-E806" in out and "hg38_primary.chrom.sizes" in out


def test_bigwig_off_plans_no_bigwig_job(tmp_path):
    run = make_run(str(tmp_path / "run"), bigwig=False)
    rc, out = smk(run, "-n")
    assert rc == 0, out
    assert sorted(planned(out)) == sorted(["mc_make_metacell_fragments"] * 2 + ["metacell_fragments_all"])
