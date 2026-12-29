"""Named grouping levels for fusion (cleo.group_by): workflow/scripts/common/grouping.py and the
Snakefile wiring (rules/common/metadata.smk, 05_cleo.smk compare_groups per level). Synthetic metadata only (made-up
sample IDs shaped like the monocyte and T2D designs; no real data). The dry-run tests need snakemake 8.x in the venv."""
import os
import re
import subprocess
import sys

import pandas as pd
import pytest
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "workflow", "scripts", "common"))
import grouping as G  # noqa: E402

LEVELS = {"condition": ["Condition"], "replicate": ["Condition", "Timepoint"]}
# monocyte-like: Control at one timepoint only (1 sample), two treatments at two timepoints
MONO = [("c0", "Ctrl", "0"), ("a16x", "TrtA", "16"), ("b16x", "TrtB", "16"), ("a65", "TrtA", "65"), ("b65", "TrtB", "65"),
        ("a16y", "TrtA", "16"), ("b16y", "TrtB", "16")]
# T2D-like: Timepoint is 1:1 with Condition
T2D = [("n1", "ND", "0"), ("n2", "ND", "0"), ("p1", "Pre", "1"), ("p2", "Pre", "1"), ("t1", "T2D", "2"), ("t2", "T2D", "2")]


def meta(rows, extra=None):
    m = pd.DataFrame(rows, columns=["Sample_ID", "Condition", "Timepoint"]).astype(str)
    if extra:
        for k, v in extra.items():
            m[k] = v
    return m.set_index("Sample_ID", drop=False)


def test_string_form_is_the_old_grouping():
    m = meta(MONO)
    r = G.build_groups(m, "Condition")
    assert r["is_string"] and r["levels"] == {"Condition": ["Condition"]}
    old = sorted(m["Condition"].unique().tolist())                                   # the old metadata.smk:58-59
    assert r["groups"] == old
    assert r["samples_in_group"] == {g: m.index[m["Condition"] == g].tolist() for g in old}
    assert r["level_groups"] == {"Condition": old} and r["notes"] == []


def test_mapping_form_names_and_dedupe_monocyte_like():
    r = G.build_groups(meta(MONO), LEVELS)
    assert not r["is_string"]
    assert r["level_groups"]["condition"] == ["Ctrl", "TrtA", "TrtB"]                 # unchanged names
    # Timepoint splits TrtA / TrtB (added to the name) but not Ctrl (one timepoint): Ctrl is the SAME group, reused
    assert r["level_groups"]["replicate"] == ["Ctrl", "TrtA_16", "TrtA_65", "TrtB_16", "TrtB_65"]
    assert r["groups"] == ["Ctrl", "TrtA", "TrtB", "TrtA_16", "TrtA_65", "TrtB_16", "TrtB_65"]
    assert r["samples_in_group"]["TrtA_16"] == ["a16x", "a16y"] and r["samples_in_group"]["TrtA"] == ["a16x", "a65", "a16y"]
    assert any("'Ctrl' has the same samples as group 'Ctrl'" in n for n in r["notes"])
    assert G.groups_of_sample(r["samples_in_group"], "a16x") == ["TrtA", "TrtA_16"]
    assert G.groups_of_sample(r["samples_in_group"], "c0") == ["Ctrl"]


def test_t2d_like_replicate_level_is_fully_deduped():
    rs, rm = G.build_groups(meta(T2D), "Condition"), G.build_groups(meta(T2D), LEVELS)
    assert rm["groups"] == rs["groups"] == ["ND", "Pre", "T2D"]                       # nothing new to fit
    assert rm["samples_in_group"] == rs["samples_in_group"]
    assert rm["level_groups"]["replicate"] == ["ND", "Pre", "T2D"]
    cl, notes = G.comparison_levels(rm["level_groups"])
    assert cl == {"condition": ["ND", "Pre", "T2D"]} and "same groups as level 'condition'" in notes[0]


def test_dedupe_across_different_names():
    # a later level whose group has the same samples under ANOTHER name: reused under the first name
    m = meta(T2D, extra={"Status": ["healthy", "healthy", "pre", "pre", "sick", "sick"]})
    r = G.build_groups(m, {"condition": ["Condition"], "status": ["Status"]})
    assert r["groups"] == ["ND", "Pre", "T2D"] and r["level_groups"]["status"] == ["ND", "Pre", "T2D"]
    assert any("group 'healthy' has the same samples as group 'ND'" in n for n in r["notes"])


def test_naming_rule_column_added_only_where_it_splits():
    rows = [("s1", "A", "0", "x"), ("s2", "A", "0", "y"), ("s3", "B", "1", "x"), ("s4", "B", "2", "x")]
    m = pd.DataFrame(rows, columns=["Sample_ID", "Condition", "Timepoint", "Batch"]).set_index("Sample_ID", drop=False)
    names = [n for n, _ in G.level_groups(m, ["Condition", "Timepoint", "Batch"])]
    # A: Timepoint does not split (only 0), Batch does -> A_x, A_y; B: Timepoint splits, Batch then does not -> B_1, B_2
    assert names == ["A_x", "A_y", "B_1", "B_2"]


def test_name_clash_is_e006():
    # two different sample sets named "A_B": Condition "A_B" (one timepoint) vs Condition "A" split by Timepoint "B"
    rows = [("s1", "A_B", "0"), ("s2", "A", "B"), ("s3", "A", "C")]
    with pytest.raises(G.GroupingError) as e:
        G.build_groups(meta(rows), LEVELS)
    assert e.value.code == "E006" and "'A_B'" in e.value.detail


def test_name_clash_within_one_level_is_e006():
    # A_B split by Sub -> A_B_C, A_B_D; A split by Sub -> A_B_C, A_E: two different sample sets named A_B_C
    m2 = pd.DataFrame([("s1", "A_B", "C"), ("s2", "A_B", "D"), ("s3", "A", "B_C"), ("s4", "A", "E")],
                      columns=["Sample_ID", "Condition", "Sub"]).set_index("Sample_ID", drop=False)
    with pytest.raises(G.GroupingError) as e:
        G.level_groups(m2, ["Condition", "Sub"])
    assert e.value.code == "E006"


@pytest.mark.parametrize("gb, msg", [
    ("Nope", "not in the metadata"),
    ({"replicate": ["Condition", "Nope"]}, "not in the metadata"),
    ({"bad/name": ["Condition"]}, "level name"),
    ({"x": []}, "non-empty list"),
    ({"x": ["Condition", "Condition"]}, "twice"),
    ({}, "mapping"),
])
def test_bad_group_by_is_e005(gb, msg):
    with pytest.raises(G.GroupingError) as e:
        G.build_groups(meta(MONO), gb)
    assert e.value.code == "E005" and msg in e.value.detail


def test_comparison_levels_monocyte_like():
    r = G.build_groups(meta(MONO), LEVELS)
    cl, notes = G.comparison_levels(r["level_groups"])
    assert cl == {"condition": ["Ctrl", "TrtA", "TrtB"], "replicate": ["Ctrl", "TrtA_16", "TrtA_65", "TrtB_16", "TrtB_65"]}
    assert notes == []


def test_registry_has_the_codes():
    reg = yaml.safe_load(open(os.path.join(REPO, "workflow", "scripts", "common", "error_registry.yaml")))
    assert {"E005", "E006", "E008", "E009"} <= set(reg)


# ── Snakefile wiring: dry runs on a synthetic run folder ────────────────────────────────────────────────────────────
# ── comparison design (pair rule, Timepoint-0 reference) ──────
def design(rows, group_by, pairs="rule", k_vs_rest=True):
    m = meta(rows)
    r = G.build_groups(m, group_by)
    cl, _ = G.comparison_levels(r["level_groups"])
    return G.comparison_design(m, r["levels"], cl, r["samples_in_group"], pairs, k_vs_rest)


def kept(d):
    return {(p["A"], p["B"]) for p in d["pairs"] if p["kept"]}, {(p["A"], p["B"]) for p in d["pairs"] if not p["kept"]}


def test_pair_rule_monocyte_like():
    """replicate = [Condition, Timepoint]: the reference vs every group; same Condition OR same Timepoint; never the
    'diagonal' pairs that differ in both (TrtA_16 vs TrtB_65, TrtB_16 vs TrtA_65)."""
    ds, notes = design(MONO, LEVELS)
    rep = ds["replicate"]
    assert rep["groups"] == ["Ctrl", "TrtA_16", "TrtB_16", "TrtA_65", "TrtB_65"] and rep["reference"] == ["Ctrl"]
    k, d = kept(rep)
    assert k == {("Ctrl", "TrtA_16"), ("Ctrl", "TrtB_16"), ("Ctrl", "TrtA_65"), ("Ctrl", "TrtB_65"),
                 ("TrtA_16", "TrtA_65"), ("TrtB_16", "TrtB_65"), ("TrtA_16", "TrtB_16"), ("TrtA_65", "TrtB_65")}
    assert d == {("TrtA_16", "TrtB_65"), ("TrtB_16", "TrtA_65")}
    why = {(p["A"], p["B"]): p["reason"] for p in rep["pairs"]}
    assert why[("TrtA_16", "TrtB_65")] == "differ in every column of the level (Condition TrtA vs TrtB, Timepoint 16 vs 65)"
    assert why[("TrtA_16", "TrtA_65")] == "same Condition (TrtA)" and why[("TrtA_65", "TrtB_65")] == "same Timepoint (65)"
    assert why[("Ctrl", "TrtB_65")] == "Ctrl is a Timepoint-0 reference: compared with every group"
    rows = {r["group"]: r for r in rep["group_rows"]}
    assert rows["Ctrl"]["is_reference"] and rows["TrtA_65"]["timepoint"] == "65" and rows["Ctrl"]["order"] == 1
    con = ds["condition"]                                            # one column: every pair, reference first, mixed timepoints
    assert con["groups"] == ["Ctrl", "TrtA", "TrtB"] and kept(con)[0] == {("Ctrl", "TrtA"), ("Ctrl", "TrtB"), ("TrtA", "TrtB")}
    assert {r["group"]: r["timepoint"] for r in con["group_rows"]} == {"Ctrl": "0", "TrtA": "16,65", "TrtB": "16,65"}
    assert {(p["A"], p["B"]): p["reason"] for p in con["pairs"]}[("TrtA", "TrtB")] == "one-column level (Condition): every pair"
    assert notes == [] and con["k_vs_rest"] and rep["k_vs_rest"]


def test_pairs_all_keeps_every_pair_and_orients_by_reference():
    rep = design(MONO, LEVELS, pairs="all")[0]["replicate"]
    k, d = kept(rep)
    assert len(k) == 10 and not d and all(a == "Ctrl" for a, b in k if "Ctrl" in (a, b))


def test_t2d_like_order_reference_and_k_vs_rest_per_level():
    ds = design([("t1", "T2D", "2"), ("n1", "ND", "0"), ("p1", "Pre", "1"), ("n2", "ND", "0")], "Condition", k_vs_rest={"Condition": False})[0]
    d = ds["Condition"]
    assert d["groups"] == ["ND", "Pre", "T2D"] and d["reference"] == ["ND"] and not d["k_vs_rest"]
    assert [(p["A"], p["B"]) for p in d["pairs"]] == [("ND", "Pre"), ("ND", "T2D"), ("Pre", "T2D")] and all(p["kept"] for p in d["pairs"])
    pr = G.design_param(d)
    assert pr["group"] == ["ND", "Pre", "T2D"] and pr["group_is_reference"] == [True, False, False] and pr["pair_kept"] == [True] * 3
    assert G.k_vs_rest_levels({"replicate": False}, ["condition", "replicate"]) == {"condition": True, "replicate": False}


def test_no_reference_is_a_note():
    ds, notes = design([("a", "X", "16"), ("b", "Y", "16"), ("c", "X", "65")], LEVELS)
    assert ds["replicate"]["reference"] == [] and any("no group has Timepoint 0" in n for n in notes)
    assert ds["replicate"]["groups"] == ["X_16", "Y", "X_65"]
    assert kept(ds["replicate"]) == ({("X_16", "Y"), ("X_16", "X_65")}, {("Y", "X_65")})   # no reference: differ in both -> dropped


@pytest.mark.parametrize("rows,kw,code,msg", [
    ([("a", "X", "zero"), ("b", "Y", "1")], {}, "E008", "is not a number"),
    (MONO, dict(k_vs_rest={"nope": True}), "E009", "names level(s) ['nope']"),
    (MONO, dict(k_vs_rest={"condition": "yes"}), "E009", "true or false"),
    (MONO, dict(pairs="some"), "E009", "pairs must be one of"),
])
def test_design_errors(rows, kw, code, msg):
    with pytest.raises(G.GroupingError) as e:
        design(rows, LEVELS, **kw)
    assert e.value.code == code and msg in e.value.detail


def test_design_needs_the_timepoint_column():
    m = meta(MONO).drop(columns="Timepoint")
    r = G.build_groups(m, "Condition")
    with pytest.raises(G.GroupingError) as e:
        G.comparison_design(m, r["levels"], r["level_groups"], r["samples_in_group"])
    assert e.value.code == "E008" and "no Timepoint column" in e.value.detail


def make_run(run, rows, group_by):
    os.makedirs(os.path.join(run, "config"))
    data = os.path.join(run, "data")
    os.makedirs(data)
    with open(os.path.join(run, "config", "metadata.csv"), "w") as fh:
        fh.write("Sample_ID,Condition,Donor,Batch,Timepoint,Expected_Cells\n")
        for i, (s, c, t) in enumerate(rows):
            fh.write(f"{s},{c},D{i + 1},1,{t},NA\n")
    for s, _, _ in rows:
        for suf in ("_raw_feature_bc_matrix.h5", "_filtered_feature_bc_matrix.h5", "_atac_fragments.tsv.gz", "_atac_fragments.tsv.gz.tbi"):
            open(os.path.join(data, s + suf), "w").close()
    c = yaml.safe_load(open(os.path.join(REPO, ".test", "config", "config.yaml")))
    c.update({"run_name": "grouping_test", "output_dir": "output", "metadata": "config/metadata.csv", "entry_point": "raw"})
    c["inputs"]["raw"] = {"matrix_h5_dir": data, "fragments_dir": data}
    c["preprocessing"]["ambient_rna_removal"] = False
    c["preprocessing"]["celltype_selection"].update({"enabled": False, "clusters_file": None})
    c["resources"]["cache_dir"] = "resources_cache"
    c["cleo"]["group_by"] = group_by
    if isinstance(group_by, str):            # one level, named after the column: the .test mapping names condition / replicate
        c["cleo"]["comparisons"]["k_vs_rest"] = True
    yaml.safe_dump(c, open(os.path.join(run, "config", "config.yaml"), "w"), sort_keys=False)
    return run


def dry(run, *targets):
    p = subprocess.run([sys.executable, "-m", "snakemake", "-s", os.path.join(REPO, "workflow", "Snakefile"), "-d", run,
                        "-c1", "-n", *targets], capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def jobs(out, rule):
    """[(wildcards, input, output)] of the planned jobs of one rule."""
    res = []
    for blk in re.split(r"\n(?=(?:local)?rule \S+:\n)", out):
        if re.match(rf"(?:local)?rule {rule}:\n", blk):
            get = lambda k: (re.search(rf"^    {k}: (.*)$", blk, re.M) or [None, ""])[1]
            res.append((get("wildcards"), get("input"), get("output")))
    return res


def test_dry_run_compares_within_levels(tmp_path):
    run = make_run(str(tmp_path / "run"), MONO, LEVELS)
    rc, out = dry(run, "cleo_all")
    assert rc == 0, out[-3000:]
    cg = jobs(out, "cleo_compare_groups")
    by_level = {}
    for wc, inp, outp in cg:
        lvl = re.search(r"level=(\S+)", wc).group(1)
        by_level[lvl] = sorted(set(re.findall(r"05_cleo/group/([^/]+)/comparison/arms_summary\.tsv", inp)))
        assert f"05_cleo/global/comparison/{lvl}/comparisons_summary.tsv" in outp
    assert by_level == {"condition": ["Ctrl", "TrtA", "TrtB"], "replicate": ["Ctrl", "TrtA_16", "TrtA_65", "TrtB_16", "TrtB_65"]}
    assert "[CLEO]     DROPPED TrtA_16 vs TrtB_65: differ in every column" in out and "[CLEO]     kept    Ctrl vs TrtB_65" in out
    for wc, inp, outp in cg:                                         # every output of the level (README included)
        for f in ("between_group_edges.tsv.gz", "comparison_pairs.tsv", "k_vs_rest_summary.tsv", "donor_matrix.tsv", "README_comparisons.txt"):
            assert f in outp, f
    nets = sorted(re.search(r"group=([^,\s]+)", wc).group(1) for wc, _, _ in jobs(out, "cleo_build_network") if "prior=real" in wc)
    assert nets == sorted(["Ctrl", "TrtA", "TrtB", "TrtA_16", "TrtA_65", "TrtB_16", "TrtB_65"])     # Ctrl fitted once
    sn = [wc for wc, _, _ in jobs(out, "cleo_build_sample_network") if "sample=a16x" in wc and "prior=real" in wc]
    assert sorted(re.search(r"group=([^,\s]+)", w).group(1) for w in sn) == ["TrtA", "TrtA_16"]    # one per group


def test_dry_run_string_form_keeps_old_comparison_path(tmp_path):
    run = make_run(str(tmp_path / "run"), MONO, "Condition")
    rc, out = dry(run, "cleo_all")
    assert rc == 0, out[-3000:]
    cg = jobs(out, "cleo_compare_groups")
    assert len(cg) == 1 and cg[0][0] == "" and "05_cleo/global/comparison/comparisons_summary.tsv" in cg[0][2]
    assert "/comparison/Condition/" not in out


def test_dry_run_unknown_k_vs_rest_level_stops_with_e009(tmp_path):
    run = make_run(str(tmp_path / "run"), MONO, "Condition")
    p = os.path.join(run, "config", "config.yaml")
    c = yaml.safe_load(open(p)); c["cleo"]["comparisons"]["k_vs_rest"] = {"replicate": True}
    yaml.safe_dump(c, open(p, "w"), sort_keys=False)
    rc, out = dry(run, "cleo_all")
    assert rc != 0 and "[CLEO-E009]" in out and "['replicate']" in out


def test_dry_run_name_clash_stops_with_e006(tmp_path):
    run = make_run(str(tmp_path / "run"), [("s1", "A_1", "0"), ("s2", "A", "1"), ("s3", "A", "2")], LEVELS)   # A_1 twice
    rc, out = dry(run, "cleo_all")
    assert rc != 0 and "[CLEO-E006]" in out
