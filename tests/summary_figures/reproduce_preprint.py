"""Reproduce the approved preprint figures with the generic summary-figure scripts and compare the plotted values.

For every case in tests/summary_figures/cases/cases_*.py: run the figure script on a test run (a finished monocyte run,
or a T2D run that has the 05_cleo layout under another root; both private), or on the synthetic run made by
make_synthetic.py, then compare each produced plotted-values TSV with the approved preprint TSV:
  * same columns (after the case's documented column renames, expected -> produced name),
  * same number of rows, rows matched after sorting by the case's key columns,
  * integer columns EXACTLY equal, float columns |diff| <= 1e-9 (NaN = NaN), text / bool columns exactly equal.
Nothing is loosened per case. Prints a PASS / FAIL table and writes it to tests/summary_figures/out/RESULTS.tsv.

Run (repository root):  nice -n 20 <python> -I tests/summary_figures/reproduce_preprint.py [--snakemake] [case_id | prefix* ...]
  --snakemake  also runs the cases through the RULES of the release Snakefile (workflow/Snakefile, targets under
               results/13_figures/summary/), one run folder per dataset.
Private data: tests/summary_figures/local_paths.yaml (copy local_paths.example.yaml; gitignored): the two test-run roots
and the truth files by key. Without it the preprint cases are SKIPPED and the synthetic + fail-hard cases still run.
"""
import glob
import importlib.util
import os
import re
import shutil
import subprocess
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
SCRIPTS = os.path.join(REPO, "workflow", "scripts", "13_figures", "summary")
OUT = os.path.join(HERE, "out")


def _local_paths():
    """Private data locations from tests/summary_figures/local_paths.yaml (gitignored; see local_paths.example.yaml).
    Nothing private is in the repository: without the file the preprint cases are SKIPPED."""
    import yaml
    f = os.environ.get("CLEO_TEST_LOCAL_PATHS") or os.path.join(HERE, "local_paths.yaml")
    lp = (yaml.safe_load(open(f)) or {}) if os.path.isfile(f) else {}
    ex = lambda v: os.path.expanduser(str(v)) if v else None   # noqa: E731
    return dict(roots={k: ex(v) for k, v in (lp.get("roots") or {}).items()},
                private={k: ex(v) for k, v in (lp.get("private") or {}).items()},
                python=ex(os.environ.get("CLEO_TEST_PYTHON") or lp.get("python")),
                python_networkx=ex(os.environ.get("CLEO_TEST_PYTHON_NX") or lp.get("python_networkx")),
                python_full=ex(os.environ.get("CLEO_TEST_PYTHON_FULL") or lp.get("python_full")),
                places={k: ex(v) for k, v in (lp.get("places") or {}).items()},
                private_tests_dir=ex(os.environ.get("CLEO_TEST_PRIVATE_TESTS") or lp.get("private_tests_dir")),
                snakemake=ex(os.environ.get("CLEO_TEST_SNAKEMAKE") or lp.get("snakemake")),
                rscript=ex(os.environ.get("CLEO_TEST_RSCRIPT") or lp.get("rscript")))


LP = _local_paths()
# The private preprint cases (their configs, data and truth tables) live OUTSIDE the repository, in
# <private_tests_dir>/tests/summary_figures/{cases,configs,data,truth}/; without it only the public cases run.
PRIV = os.path.join(LP["private_tests_dir"], "tests", "summary_figures") if LP["private_tests_dir"] else None
if PRIV and not os.path.isdir(PRIV):
    sys.exit(f"private_tests_dir is set but {PRIV} does not exist")
PY = LP["python"] or sys.executable
PLACE = {"{repo}": REPO, "{tests}": HERE, "{private_tests}": PRIV, "{python_networkx}": LP["python_networkx"] or PY,
         "{python_full}": LP["python_full"] or PY}
# optional private folders used by some test configs (local_paths.yaml places:); unset = those cases are SKIPPED
PLACE_NAMES = ("cleo_publish", "t2d_atac_h5ad_dir")
PLACE.update({"{" + k + "}": LP["places"].get(k) for k in PLACE_NAMES})


def expand(x):
    """Expand the placeholders ({repo}, {tests}, {python_networkx}, {private:<key>}) in a string; None if a needed
    private location is not set."""
    if not isinstance(x, str):
        return x
    for key in re.findall(r"\{private:([^}]+)\}", x):
        v = LP["private"].get(key)
        if v is None:
            return None
        x = x.replace("{private:" + key + "}", v)
    for k, v in PLACE.items():
        if k in x:
            if v is None:
                return None
            x = x.replace(k, v)
    return os.path.expanduser(x)


RSCRIPT = LP["rscript"] or "Rscript"
ROOTS = {"mono": LP["roots"].get("mono"), "t2d": LP["roots"].get("t2d"), "synthetic": os.path.join(HERE, "out", "synthetic", "05_cleo")}
TOL = 1e-9


def load_cases():
    """The public cases (tests/summary_figures/cases/) + the private ones (<private_tests_dir>/.../cases/) when set."""
    cases = []
    files = glob.glob(os.path.join(HERE, "cases", "cases_*.py")) + (glob.glob(os.path.join(PRIV, "cases", "cases_*.py")) if PRIV else [])
    for f in sorted(files, key=os.path.basename):
        spec = importlib.util.spec_from_file_location(os.path.basename(f)[:-3], f)
        m = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(m)
        cases += m.CASES
    return cases


def compare(prod_path, exp_path, rename=None, keys=None, drop_expected=(), drop_produced=()):
    """'' if equal, else a short reason."""
    if not os.path.isfile(prod_path):
        return f"produced file missing: {os.path.basename(prod_path)}"
    if not os.path.isfile(exp_path):
        return f"expected file missing: {exp_path}"
    p = pd.read_csv(prod_path, sep="\t", keep_default_na=True)
    e = pd.read_csv(exp_path, sep="\t", keep_default_na=True).rename(columns=rename or {})
    e = e.drop(columns=list(drop_expected))
    p = p.drop(columns=list(drop_produced))
    if list(p.columns) != list(e.columns):
        if set(p.columns) == set(e.columns):
            p = p[list(e.columns)]
        else:
            return f"columns differ: only produced {sorted(set(p.columns) - set(e.columns))}, only expected {sorted(set(e.columns) - set(p.columns))}"
    if len(p) != len(e):
        return f"rows differ: produced {len(p)}, expected {len(e)}"
    if keys:
        p = p.sort_values(list(keys), kind="mergesort").reset_index(drop=True)
        e = e.sort_values(list(keys), kind="mergesort").reset_index(drop=True)
    bad = []
    for c in e.columns:
        a, b = p[c], e[c]
        num_a, num_b = pd.api.types.is_numeric_dtype(a) and not pd.api.types.is_bool_dtype(a), \
            pd.api.types.is_numeric_dtype(b) and not pd.api.types.is_bool_dtype(b)
        if num_a and num_b:
            av, bv = a.to_numpy(float), b.to_numpy(float)
            both_nan = np.isnan(av) & np.isnan(bv)
            if pd.api.types.is_integer_dtype(a) and pd.api.types.is_integer_dtype(b):
                ok = (a.to_numpy() == b.to_numpy())
            else:
                ok = both_nan | (np.abs(av - bv) <= TOL)
            if not ok.all():
                i = int(np.argmin(ok))
                bad.append(f"{c}: {int((~ok).sum())} rows differ (row {i}: {a.iloc[i]!r} vs {b.iloc[i]!r}; max |d| "
                           f"{np.nanmax(np.abs(av - bv)):.3g})")
        else:
            sa, sb = a.astype(str), b.astype(str)
            ok = (sa == sb).to_numpy()
            if not ok.all():
                i = int(np.argmin(ok))
                bad.append(f"{c}: {int((~ok).sum())} rows differ (row {i}: {sa.iloc[i]!r} vs {sb.iloc[i]!r})")
    return "; ".join(bad)


def md5(path):
    import hashlib
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def expected_path(spec):
    """The truth file of a comparison: spec['expected'] if present; else spec['expected_fallback'] (a copy kept in
    tests/), which must have spec['expected_md5'] (the md5 of the original). None = not available."""
    exp = expand(spec["expected"])
    if exp and os.path.isfile(exp):
        if spec.get("expected_md5") and md5(exp) != spec["expected_md5"]:
            return exp, f"the original truth file changed (md5 != {spec['expected_md5']})"
        return exp, ""
    fb = expand(spec.get("expected_fallback"))
    if fb and os.path.isfile(fb):
        if spec.get("expected_md5") and md5(fb) != spec["expected_md5"]:
            return fb, f"fallback copy md5 != {spec['expected_md5']}"
        return fb, ""
    return None, ""


def config_files(c, out):
    """The case's config files with the placeholders expanded (written to <out>/_configs/); None if a private
    location they need is not set."""
    os.makedirs(os.path.join(out, "_configs"), exist_ok=True)
    paths = []
    for cf in c["configs"]:
        cpath = os.path.join(HERE, "configs", cf)
        if not os.path.isfile(cpath) and PRIV:
            cpath = os.path.join(PRIV, "configs", cf)
        txt = open(cpath).read()
        for k, v in PLACE.items():
            if k in txt:
                if v is None:
                    return None
                txt = txt.replace(k, v)
        q = os.path.join(out, "_configs", cf)
        open(q, "w").write(txt)
        paths.append(q)
    return paths


def skip_reason(c):
    root = expand(c.get("root", ROOTS[c["dataset"]]))
    if root is None or (c["dataset"] != "synthetic" and not os.path.isdir(root)):
        return "private test run not found (set roots in tests/summary_figures/local_paths.yaml)"
    for spec in c.get("compare", {}).values():
        if expected_path(spec)[0] is None:
            return f"private truth file not found ({spec['expected']})"
    return ""


def run_case(c):
    if c.get("command"):                          # a plain check command: PASS = exit 0
        cmd = [expand(x.replace("{py}", PY)) for x in c["command"]]
        r = subprocess.run(["nice", "-n", "20"] + cmd, capture_output=True, text=True)
        bad = [l for l in r.stdout.splitlines() if l.startswith("FAIL")]
        return [(c["id"], c["dataset"], c["figure"], "-", "PASS" if r.returncode == 0 else "FAIL",
                 f"{len(r.stdout.splitlines())} checks, exit {r.returncode}" + (f": {bad[0]}" if bad else ""))]
    why = skip_reason(c)
    if why:
        return [(c["id"], c["dataset"], c["figure"], "-", "SKIP", why)]
    out = os.path.join(OUT, c["id"])
    os.makedirs(out, exist_ok=True)
    root = expand(c.get("root", ROOTS[c["dataset"]]))
    logp = os.path.join(out, "run.log")
    t0 = time.time()
    cfgs = config_files(c, out)
    if cfgs is None:
        return [(c["id"], c["dataset"], c["figure"], "-", "SKIP", "a config needs a private location that is not set")]
    with open(logp, "w") as log:
        for step in c.get("steps", []):          # e.g. the R cv-trace extraction before F9
            cmd = [expand(x.format(root=root, out=out, scripts=SCRIPTS, py=PY, rscript=RSCRIPT)) for x in step]
            r = subprocess.run(["nice", "-n", "20"] + cmd, stdout=log, stderr=subprocess.STDOUT)
            if r.returncode != 0:
                return [(c["id"], c["dataset"], c["figure"], "-", "FAIL", f"step {os.path.basename(cmd[1])} exit {r.returncode} (see {logp})")]
        py = expand(c.get("python")) or PY       # a case may name its env (e.g. networkx for the wheels)
        cmd = [py, "-I", os.path.join(SCRIPTS, c["script"]), "--root", root, "--out", out]
        for q in cfgs:
            cmd += ["--config", q]
        cmd += [expand(x.format(root=root, out=out)) for x in c.get("args", [])]
        r = subprocess.run(["nice", "-n", "20"] + cmd, stdout=log, stderr=subprocess.STDOUT)
    logtxt = open(logp).read()
    if c.get("expect_warn"):                      # warning test: must finish, name the code and write the outputs
        ok = r.returncode == 0 and f"[CLEO-{c['expect_warn']}]" in logtxt and all(
            os.path.isfile(os.path.join(out, f)) and os.path.getsize(os.path.join(out, f)) > 0 for f in c.get("outputs", []))
        return [(c["id"], c["dataset"], c["figure"], "-", "PASS" if ok else "FAIL",
                 f"finishes with CLEO-{c['expect_warn']}" if ok else f"expected CLEO-{c['expect_warn']} and outputs, got exit {r.returncode}")]
    if c.get("expect_fail"):                      # fail-hard test: must stop with this code
        ok = r.returncode != 0 and f"[CLEO-{c['expect_fail']}]" in logtxt
        return [(c["id"], c["dataset"], c["figure"], "-", "PASS" if ok else "FAIL",
                 f"stops with CLEO-{c['expect_fail']}" if ok else f"expected CLEO-{c['expect_fail']}, got exit {r.returncode}")]
    if r.returncode != 0:
        tail = logtxt.strip().splitlines()[-3:]
        return [(c["id"], c["dataset"], c["figure"], "-", "FAIL", f"script exit {r.returncode}: {' | '.join(tail)}")]
    rows = []
    for f in c.get("outputs", []):                # smoke test: these files must exist and be non-empty
        p = os.path.join(out, f)
        ok = os.path.isfile(p) and os.path.getsize(p) > 0
        rows.append((c["id"], c["dataset"], c["figure"], f, "PASS" if ok else "FAIL", "written" if ok else "missing or empty"))
    for prod, spec in c.get("compare", {}).items():
        exp, bad = expected_path(spec)
        why = bad or compare(os.path.join(out, prod), exp, spec.get("rename"), spec.get("keys"),
                             spec.get("drop_expected", ()), spec.get("drop_produced", ()))
        rows.append((c["id"], c["dataset"], c["figure"], prod, "PASS" if not why else "FAIL",
                     why or f"= {os.path.basename(exp)} ({time.time() - t0:.0f} s)"))
    return rows


SNAKEMAKE = LP["snakemake"] or shutil.which("snakemake")


def metadata_rows(cfg):
    """A sample sheet for the release Snakefile: one row per sample of figures.summary.groups (Condition = group id)."""
    rows = []
    for g in cfg.get("groups") or []:
        if not g.get("samples"):
            sys.exit(f"--snakemake: group {g['id']} has no samples in the test config")
        rows += [f"{x},{g['id']},{x},1,0,NA" for x in g["samples"]]
    return "Sample_ID,Condition,Donor,Batch,Timepoint,Expected_Cells\n" + "\n".join(rows) + "\n"


def snakemake_mode(cases):
    """Run the summary-figure RULES through the release Snakefile (workflow/Snakefile) once per dataset: a run folder
    with the default config/config.yaml, an overlay (figures on, the union of the cases' figures.summary settings,
    network_root = the test run, a sample sheet made from the groups' samples, cleo.group_by Condition with one comparison level) and the
    targets results/13_figures/summary/<rule_out>; then compare every case that names its rule output (rule_out)."""
    import yaml
    sys.path.insert(0, SCRIPTS)
    from sf_common import deep_merge
    rows = []
    if not SNAKEMAKE or not os.path.isfile(SNAKEMAKE):
        return [("(rules)", "-", "-", "-", "SKIP", "snakemake not found (local_paths.yaml snakemake / CLEO_TEST_SNAKEMAKE)")]
    for ds in sorted({c["dataset"] for c in cases if c.get("rule_out")}):
        cs = [c for c in cases if c["dataset"] == ds and c.get("rule_out") and not c.get("expect_fail") and not skip_reason(c)]
        if not cs:
            continue
        base = os.path.join(OUT, f"snakemake_{ds}")
        shutil.rmtree(base, ignore_errors=True)
        os.makedirs(os.path.join(base, "config"))
        cfg = {}
        for c in cs:
            for q in config_files(c, base):
                cfg = deep_merge(cfg, yaml.safe_load(open(q))["summary"])
        cfg.update(enabled=True, network_root=expand(ROOTS[ds]))
        shutil.copy(os.path.join(REPO, "config", "config.yaml"), os.path.join(base, "config", "config.yaml"))
        open(os.path.join(base, "config", "metadata.csv"), "w").write(metadata_rows(cfg))
        overlay = dict(run_name=f"summary_figures_{ds}", output_dir="output", metadata="config/metadata.csv",
                       cleo={"group_by": "Condition", "comparisons": {"pairs": "rule", "k_vs_rest": True}}, figures=dict(enabled=True, summary=cfg))
        cpath = os.path.join(base, "config", "overlay.yaml")
        yaml.safe_dump(overlay, open(cpath, "w"), sort_keys=False)
        res = os.path.join(base, "output", "results", "13_figures", "summary")
        targets = sorted({f"output/results/13_figures/summary/{c['rule_out']}" for c in cs})
        with open(os.path.join(base, "snakemake.log"), "w") as log:
            r = subprocess.run(["nice", "-n", "20", SNAKEMAKE, "-s", os.path.join(REPO, "workflow", "Snakefile"), "-d", base,
                                "--configfile", cpath, "-c1", "--forceall", "--"] + targets,
                               stdout=log, stderr=subprocess.STDOUT, cwd=base)
        for c in cs:
            od = f"{res}/{c['rule_out']}"
            items = [(f, None) for f in c.get("outputs", [])] + list(c.get("compare", {}).items())
            for prod, spec in items:
                tag = (c["id"] + " [rule]", ds, c["figure"], prod)
                if r.returncode != 0:
                    rows.append(tag + ("FAIL", f"snakemake exit {r.returncode} ({base}/snakemake.log)"))
                    continue
                pp = os.path.join(od, prod) if os.path.isfile(os.path.join(od, prod)) else \
                    os.path.join(f"{res}/{c.get('rule_out_extra', {}).get(prod, c['rule_out'])}", prod)
                if spec is None:
                    ok = os.path.isfile(pp) and os.path.getsize(pp) > 0
                    rows.append(tag + ("PASS" if ok else "FAIL", "written via snakemake rule" if ok else "missing"))
                    continue
                exp, bad = expected_path(spec)
                why = bad or compare(pp, exp, spec.get("rename"), spec.get("keys"),
                                     spec.get("drop_expected", ()), spec.get("drop_produced", ()))
                rows.append(tag + ("PASS" if not why else "FAIL", why or "via snakemake rule"))
    return rows


def main():
    want = set(a for a in sys.argv[1:] if not a.startswith("--"))
    via_rules = "--snakemake" in sys.argv
    if any(c["dataset"] == "synthetic" for c in load_cases()):   # the synthetic run is (re)built first
        gens = ["make_synthetic.py"] + sorted(os.path.basename(f) for f in glob.glob(os.path.join(HERE, "make_synthetic_*.py")))
        for gscript in gens:                      # the base run first, then every add-on generator (alphabetical)
            py = sys.executable if gscript == "make_synthetic.py" else (LP["python_full"] or sys.executable)   # anndata
            r = subprocess.run([py, "-I", os.path.join(HERE, gscript), os.path.join(OUT, "synthetic")])
            if r.returncode != 0:
                sys.exit(f"{gscript} failed")
    cases = [c for c in load_cases() if not want or c["id"] in want or c["figure"] in want
             or any(w.endswith("*") and c["id"].startswith(w[:-1]) for w in want)]
    allrows = []
    if not PRIV:
        allrows.append(("(private cases)", "-", "-", "-", "SKIP", "private_tests_dir not set in local_paths.yaml: the preprint "
                        "reproduction cases are not available here (only the public synthetic + env cases run)"))
        print(f"SKIP  {'(private cases)':<34} {'-':<55} {allrows[-1][5]}", flush=True)
    for c in cases:
        rows = run_case(c)
        for r in rows:
            print(f"{r[4]:4}  {r[0]:<34} {r[3]:<55} {r[5]}", flush=True)
        allrows += rows
    if via_rules:
        for r in snakemake_mode(cases):
            print(f"{r[4]:4}  {r[0]:<34} {r[3]:<55} {r[5]}", flush=True)
            allrows.append(r)
    df = pd.DataFrame(allrows, columns=["case", "dataset", "figure", "table", "result", "detail"])
    os.makedirs(OUT, exist_ok=True)
    name = ("RESULTS.tsv" if not want else "RESULTS_subset.tsv").replace(".tsv", "_with_rules.tsv" if via_rules else ".tsv")
    df.to_csv(os.path.join(OUT, name), sep="\t", index=False)
    n = df.result.value_counts().to_dict()
    print(f"\n{n.get('PASS', 0)} PASS, {n.get('FAIL', 0)} FAIL, {n.get('SKIP', 0)} SKIP ({len(cases)} cases) -> tests/summary_figures/out/{name}")
    if n.get("SKIP"):
        print("SKIP = private preprint data not available here: only the synthetic and fail-hard cases are meaningful.")
    sys.exit(1 if n.get("FAIL") else 0)


if __name__ == "__main__":
    main()
