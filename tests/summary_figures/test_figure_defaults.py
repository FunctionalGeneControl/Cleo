"""Module 13 defaults (pytest; no private data):
1. A group of figures.summary.groups without a colour gets the next Okabe-Ito colour, in group order; given colours
   are kept.
2. Without figures.summary.modules.table the module table is built from the run's module 12 communities of one
   network (sf_module_table.py): every feature listed, 'none' -> 'unassigned', the chosen network / call only; a
   network that is not in the table stops with CLEO-E593.
3. Through the Snakefile (dry run of the bundled .test config with the figures on and no module table): the rule
   sfig_module_table is planned and the module figures read its table.

Run:  python -m pytest tests/summary_figures/test_figure_defaults.py -q
"""
import os
import re
import runpy
import shutil
import subprocess
import sys
import types

import pandas as pd
import pytest
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
SF = os.path.join(REPO, "workflow", "scripts", "13_figures", "summary")
sys.path.insert(0, SF)


def test_groups_without_colour_get_okabe_ito(tmp_path):
    import sf_common
    root = tmp_path / "05_cleo"
    for g in ("A", "B", "C"):
        (root / "group" / g).mkdir(parents=True)
    cfg = {"groups": [{"id": "A"}, {"id": "B", "colour": "#123456"}, {"id": "C"}]}
    ctx = sf_common.Ctx(cfg, str(root), str(tmp_path / "out"))
    assert [ctx.colour(g) for g in ("A", "B", "C")] == ["#E69F00", "#123456", "#56B4E9"]
    assert ctx.text_colour("C") == "#56B4E9"


def run_module_table(tmp_path, network="average", call="perm0.15"):
    d = tmp_path / "in"
    d.mkdir(exist_ok=True)
    rows = [("perm0.15", "average", "TF1", "M1"), ("perm0.15", "average", "G1", "M1"), ("perm0.15", "average", "G2", "M2"),
            ("perm0.15", "average", "chr1_1_2", "none"), ("perm0.15", "fused_s1", "TF1", "M9")]
    pd.DataFrame(rows, columns=["call", "network", "node", "module"]).assign(group="GA", prior="real") \
        .to_csv(d / "communities_membership.tsv", sep="\t", index=False)
    pd.DataFrame({"feature": ["TF1", "G1", "G2", "G3", "chr1_1_2"], "type": ["TF", "HVG", "HVG", "HVG", "Enhancer"]}) \
        .to_csv(d / "selected_features.tsv", sep="\t", index=False)
    out = tmp_path / "out"
    sm = types.SimpleNamespace(
        input=types.SimpleNamespace(membership=str(d / "communities_membership.tsv"), features=str(d / "selected_features.tsv")),
        output=types.SimpleNamespace(table=str(out / "module_table.tsv"), caption=str(out / "module_table_caption.txt")),
        params=types.SimpleNamespace(group="GA", network=network, arm="real", call=call),
        log=[str(tmp_path / "log.txt")])
    stderr = sys.stderr
    try:
        runpy.run_path(os.path.join(SF, "sf_module_table.py"), init_globals={"snakemake": sm})
    finally:
        sys.stderr = stderr
    return out


def test_module_table_from_module_12_communities(tmp_path):
    out = run_module_table(tmp_path)
    t = pd.read_csv(out / "module_table.tsv", sep="\t")
    assert dict(zip(t.node, t.module)) == {"TF1": "M1", "G1": "M1", "G2": "M2", "G3": "unassigned", "chr1_1_2": "unassigned"}
    cap = open(out / "module_table_caption.txt").read()
    assert "module 12 communities" in cap and "average network of GA" in cap and "2 modules" in cap


def test_module_table_unknown_network_is_e593(tmp_path):
    with pytest.raises(SystemExit):
        run_module_table(tmp_path, network="consensus")
    assert "[CLEO-E593]" in open(tmp_path / "log.txt").read()


def test_snakefile_plans_the_module_table_without_a_user_table(tmp_path):
    run = str(tmp_path / "run")
    shutil.copytree(os.path.join(REPO, ".test"), os.path.join(run, ".test"))
    shutil.copytree(os.path.join(REPO, "config"), os.path.join(run, "config"))
    subprocess.run(["bash", os.path.join(run, ".test", "make_dryrun_inputs.sh")], cwd=run, capture_output=True)
    ov = {"figures": {"enabled": True, "summary": {"enabled": True}}}
    yaml.safe_dump(ov, open(os.path.join(run, "overlay.yaml"), "w"))
    p = subprocess.run([sys.executable, "-m", "snakemake", "-s", os.path.join(REPO, "workflow", "Snakefile"), "-d", run,
                        "--configfile", ".test/config/config.yaml", "overlay.yaml", "-n", "-c1", "summary_figures_all"],
                       capture_output=True, text=True, cwd=run)
    out = p.stdout + p.stderr
    assert p.returncode == 0, out[-3000:]
    rules = re.findall(r"^(?:localrule|rule) (\S+):$", out, re.M)
    assert "sfig_module_table" in rules and "sfig_module_edges" in rules, sorted(set(rules))
    assert re.search(r"13_figures/summary/modules/module_table\.tsv", out)
