"""Env check of the summary-figure rules (no conda needed): for every sfig_* rule of workflow/rules/13_figures.smk, the
Python / R packages its script (and the sf_* helper modules it imports) needs must be pinned in the rule's conda env
file. Prints one line per rule; exit 1 if a package is missing. Optional: --import <python> also imports every needed
Python module in that interpreter (e.g. an env built from the yaml).

    python check_rule_envs.py [--import /path/to/env/bin/python]
"""
import ast
import os
import re
import subprocess
import sys

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
WF = os.path.join(os.path.dirname(os.path.dirname(HERE)), "workflow")
RULES = sys.argv[sys.argv.index("--rules") + 1] if "--rules" in sys.argv else os.path.join(WF, "rules", "13_figures.smk")
SCRIPTS = os.path.join(WF, "scripts", "13_figures", "summary")
# import name -> conda package name
PKG = {"yaml": "pyyaml", "sklearn": "scikit-learn", "matplotlib": "matplotlib", "numpy": "numpy", "pandas": "pandas",
       "scipy": "scipy", "anndata": "anndata", "networkx": "networkx", "pyarrow": "pyarrow", "h5py": "h5py",
       "igraph": "python-igraph", "seaborn": "seaborn"}
STDLIB = set(sys.stdlib_module_names)
R_PKG = {"data.table": "r-data.table"}


def py_modules(path, seen=None):
    """Top-level modules a script needs: its imports, require("x") calls, pd.read_parquet (-> pyarrow), and the same for
    the sf_* helper modules it imports (recursively)."""
    seen = seen if seen is not None else set()
    if path in seen:
        return set()
    seen.add(path)
    src = open(path).read()
    tree = ast.parse(src)
    mods = set()
    for n in ast.walk(tree):
        if isinstance(n, ast.Import):
            mods |= {a.name.split(".")[0] for a in n.names}
        elif isinstance(n, ast.ImportFrom) and n.module and n.level == 0:
            mods.add(n.module.split(".")[0])
        elif isinstance(n, ast.Call) and getattr(n.func, "id", getattr(n.func, "attr", None)) in ("require", "import_module") \
                and n.args and isinstance(n.args[0], ast.Constant):
            mods.add(str(n.args[0].value).split(".")[0])
    if "read_parquet(" in src:
        mods.add("pyarrow")
    out = set()
    for m in mods:
        local = os.path.join(SCRIPTS, f"{m}.py")
        if os.path.isfile(local):
            out |= py_modules(local, seen)
        elif m not in STDLIB and m != "snakemake":
            out.add(m)
    return out


def env_packages(env):
    y = yaml.safe_load(open(env))
    names = set()
    for d in y.get("dependencies", []):
        if isinstance(d, str):
            names.add(re.split(r"[=<>! ]", d.strip())[0].lower())
    return names


def rules():
    """(rule, env file, script) of every sfig_* rule, read from the assembled rule file."""
    txt = open(RULES).read()
    header = re.search(r'^SF_ENV = "([^"]+)"', txt, re.M)
    sf_env = header.group(1) if header else None
    for m in re.finditer(r"^\s*rule (sfig_\w+):(.*?)(?=^\s*rule |\Z)", txt, re.M | re.S):
        body = m.group(2)
        env = re.search(r"conda:\s*\n\s*(\S+)", body)
        scr = re.search(r'script:\s*\n\s*f?"\{SF_DIR\}/([^"]+)"', body)
        if not env or not scr:
            continue
        e = env.group(1).strip()
        e = sf_env if e == "SF_ENV" else e.strip('"')
        yield m.group(1), os.path.normpath(os.path.join(WF, "rules", e)), os.path.join(SCRIPTS, scr.group(1))


def main():
    py_import = sys.argv[sys.argv.index("--import") + 1] if "--import" in sys.argv else None
    bad = 0
    for rule, env, script in rules():
        if not os.path.isfile(env):
            print(f"FAIL {rule}: env file {env} missing"); bad += 1; continue
        have = env_packages(env)
        if script.endswith(".py"):
            need = sorted(py_modules(script))
            missing = [m for m in need if PKG.get(m, m).lower() not in have]
        else:
            libs = set(re.findall(r"library\(([\w.]+)\)", open(script).read()))
            need = sorted(libs)
            missing = [m for m in need if R_PKG.get(m, f"r-{m.lower()}") not in have]
        status = "PASS" if not missing else "FAIL"
        bad += bool(missing)
        print(f"{status} {rule}: {os.path.basename(env)} needs {', '.join(need) or '-'}"
              + (f"; MISSING {', '.join(missing)}" if missing else ""))
        if py_import and script.endswith(".py") and need:
            r = subprocess.run([py_import, "-c", "import " + ", ".join(need)], capture_output=True, text=True)
            if r.returncode:
                print(f"FAIL {rule}: import in {py_import}: {r.stderr.strip().splitlines()[-1]}"); bad += 1
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
