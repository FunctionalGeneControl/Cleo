"""The seed-sensitivity side target prior_seed_sensitivity_all must never plan
a MAIN job, whatever the command line. The side rules take their main-run files as params (seed_side_inputs.R), so the
side DAG holds no main file. The reproduction on .test, WITHOUT --allowed-rules:
  1. every main output of `all` present (empty placeholders, in plan order);
  2. touch one metacell .h5mu (a main file now newer than everything after it);
  3. snakemake prior_seed_sensitivity_all -n --rerun-triggers mtime  -> only prior_seed_* jobs (before the checkpoint);
  4. the same after the checkpoint with a refit (refit_plan.tsv: seed 1 refit = yes) -> only prior_seed_* jobs, and the
     refit rules are planned;
  5. the main target `all` plans no prior_seed_* job.
With the old rule file (main files as inputs) step 3 planned 10 main jobs (prior_scan_motifs, cleo_select_features, ...).
Run: <venv>/bin/python -m pytest tests/prior/test_seed_isolation.py -q
"""
import os
import re
import shutil
import subprocess
import sys

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
SMK = [sys.executable, "-m", "snakemake"]
CFG = ["--configfile", ".test/config/config.yaml"]
SS = ".test/output/results/04_prior/seed_sensitivity"
H5MU = ".test/output/results/02_metacells/sample/S2_ctrl/S2_ctrl.metacells.h5mu"
REFIT_RULES = {"prior_seed_tune_ridge", "prior_seed_build_sample_network", "prior_seed_call_network"}


def _world(tmp):
    run = os.path.join(tmp, "run")
    os.makedirs(os.path.join(run, "config"))
    for d in ("workflow", ".test", "resources"):
        shutil.copytree(os.path.join(REPO, d), os.path.join(run, d), symlinks=True)
    for d in (".test/output", ".test/.snakemake", ".snakemake"):       # a clean world (a dry run elsewhere may have left these)
        shutil.rmtree(os.path.join(run, d), ignore_errors=True)
    for f in os.listdir(os.path.join(REPO, "config")):
        if os.path.isfile(os.path.join(REPO, "config", f)):          # files only (config/demo/ is a folder)
            shutil.copy(os.path.join(REPO, "config", f), os.path.join(run, "config", f))
    subprocess.run(["bash", ".test/make_dryrun_inputs.sh"], cwd=run, check=True, capture_output=True)
    # global_fdr: the world with the network refit (under perm_noprior a refit stops with E580,
    # tests/prior/test_seed_sensitivity.py test_perm_*); this world pins it
    cp = os.path.join(run, ".test", "config", "config.yaml")
    txt = open(cp).read()
    assert "mode: perm_noprior" in txt
    open(cp, "w").write(txt.replace("mode: perm_noprior", "mode: global_fdr", 1))
    return run


def _smk(run, *args):
    p = subprocess.run(SMK + list(args) + CFG, cwd=run, capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def _planned(out):
    return [m.group(2) for m in re.finditer(r"^(rule|checkpoint|localrule) (\S+):$", out, re.M)]


def _touch_plan(run, out):
    """Create every planned output (empty placeholder), in plan order (= increasing mtimes)."""
    for m in re.finditer(r"^    output: (.*)$", out, re.M):
        for f in m.group(1).split(", "):
            p = os.path.join(run, f.strip())
            os.makedirs(os.path.dirname(p), exist_ok=True)
            if not os.path.exists(p):
                open(p, "w").close()


def test_side_target_plans_no_main_job_with_a_stale_main_file(tmp_path):
    run = _world(str(tmp_path))
    rc, out = _smk(run, "all", "-n")
    assert rc == 0, out[-3000:]
    assert not [r for r in _planned(out) if r.startswith("prior_seed_")], "a main target planned a side job"
    _touch_plan(run, out)
    rc, out = _smk(run, "all", "-n", "--rerun-triggers", "mtime")
    assert rc == 0 and "Nothing to be done" in out, out[-3000:]

    # before the checkpoint: a stale main file must not pull any main job into the side DAG
    os.utime(os.path.join(run, H5MU))
    rc, side = _smk(run, "prior_seed_sensitivity_all", "-n", "--rerun-triggers", "mtime")
    assert rc == 0, side[-3000:]
    planned = _planned(side)
    assert planned and all(r.startswith("prior_seed_") for r in planned), sorted(set(planned))
    assert "prior_seed_compare_priors" in planned and "prior_seed_scan_motifs" in planned

    # after the checkpoint, with a refit: the network branch must not pull in module 05 jobs either
    _touch_plan(run, side)
    for f in ("network_comparison.tsv", "seed_sensitivity_summary.txt"):
        os.remove(os.path.join(run, SS, f))
    with open(os.path.join(run, SS, "refit_plan.tsv"), "w") as fh:
        fh.write("seed\tref_seed\tprior_pairs_ref\tprior_pairs_seed\tpairs_added\tpairs_dropped\tfeatures_changed\trefit\treason\n"
                 "1\t42\t5\t5\t1\t1\tFALSE\tyes\tx\n2\t42\t5\t5\t0\t0\tFALSE\tno\ty\n3\t42\t5\t5\t0\t0\tFALSE\tno\ty\n")
    os.utime(os.path.join(run, H5MU))
    rc, side = _smk(run, "prior_seed_sensitivity_all", "-n", "--rerun-triggers", "mtime")
    assert rc == 0, side[-3000:]
    planned = _planned(side)
    assert all(r.startswith("prior_seed_") for r in planned), sorted(set(planned))
    assert REFIT_RULES <= set(planned) and "prior_seed_compare_priors" not in planned, sorted(set(planned))

    # the main target still plans no side job (and the main run reruns from the touched file, as it should)
    rc, out = _smk(run, "all", "-n", "--rerun-triggers", "mtime")
    assert rc == 0 and not [r for r in _planned(out) if r.startswith("prior_seed_")]
