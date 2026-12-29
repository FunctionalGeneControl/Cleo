"""Module 10 reports through the REAL Snakefile on a synthetic finished run (make_synthetic_report_run.py), no real data,
no conda (the Python running pytest must have Snakemake 8.x, pandas, pyyaml; Rscript for the synthetic generator).

1. With reports.results_root, `snakemake reports_all -n` plans ONLY the report jobs (nothing upstream).
2. The reports are built: one run report, one per group, one per sample; self-contained (no script, no external
   resource), Arial / Helvetica font stack; the numbers equal the source tables (calling summary, prior strength, ridge,
   fusion penalty, PageRank, metacells, prior by source, QC trace from the logs); notes for what is not there.
3. A missing required file stops with CLEO-E015, a table without a needed column with CLEO-E016; a missing optional
   table gives a note, not a failure.
4. The default target of a raw-entry run plans the three report rules and no placeholder (stub) rule for them.
5. Module 13 figures: drawn by the figure rules and then reported on through results_root, the tuning figures are
   embedded as PNG; with results_root and figures on only the report jobs are planned, the finished run's own figures
   are shown and a PNG above reports.max_embed_mb is linked instead of embedded.
6. A one-sample group's 2 x 2 table has no fused rows / columns; sample networks are matched by exact name.

Run:  python -m pytest tests/reports -q
"""
import glob
import html
import os
import re
import shutil
import subprocess
import sys

import pandas as pd
import pytest
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
GROUPS = {"GA": ["ga_s1", "ga_s2", "ga_s3"], "GB": ["gb_s1", "gb_s2", "gb_s3"], "GD": ["gd_s1", "gd_s2"], "GC": ["gc_s1"]}
SAMPLES = [s for v in GROUPS.values() for s in v]
CALL = "perm0.15"
FORBIDDEN = re.compile(r"\bAI\b|language model|assistant", re.I)


@pytest.fixture(scope="module")
def synth(tmp_path_factory):
    d = str(tmp_path_factory.mktemp("synth"))
    r = subprocess.run([sys.executable, "-I", os.path.join(HERE, "make_synthetic_report_run.py"), d],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    return d


def make_run(run, root, extra=None):
    os.makedirs(os.path.join(run, "config"), exist_ok=True)
    shutil.copy(os.path.join(REPO, "config", "config.yaml"), os.path.join(run, "config", "config.yaml"))
    shutil.copy(os.path.join(os.path.dirname(root), "metadata.csv"), os.path.join(run, "config", "metadata.csv"))
    ov = dict(run_name="report_test", output_dir="output", metadata="config/metadata.csv",
              cleo={"group_by": "Condition", "comparisons": {"pairs": "rule", "k_vs_rest": True}},
              reports={"enabled": True, "results_root": root})
    for k, v in (extra or {}).items():
        ov[k] = v
    yaml.safe_dump(ov, open(os.path.join(run, "config", "overlay.yaml"), "w"), sort_keys=False)
    return run


def smk(run, *args):
    p = subprocess.run([sys.executable, "-m", "snakemake", "-s", os.path.join(REPO, "workflow", "Snakefile"), "-d", run,
                        "--configfile", os.path.join(run, "config", "config.yaml"), os.path.join(run, "config", "overlay.yaml"),
                        "-c1", *args], capture_output=True, text=True, cwd=run)
    return p.returncode, p.stdout + p.stderr


def planned(out):
    return re.findall(r"^(?:localrule|rule) (\S+):$", out, re.M)


def text(path):
    """The visible text of a page (tags removed, entities kept simple) for number checks."""
    t = open(path, encoding="utf-8").read()
    t = re.sub(r"<style>.*?</style>", "", t, flags=re.S)
    t = re.sub(r'src="data:[^"]*"', "", t)
    t = re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", t)))
    return t.replace(" :", ":")


def cells(path):
    """Every table cell's text, in order."""
    t = open(path, encoding="utf-8").read()
    return [re.sub(r"<[^>]+>", "", c).strip() for c in re.findall(r"<td[^>]*>(.*?)</td>", t, re.S)]


def fmt(v):
    """The report's display rounding (report_lib.fmt) for the spot checks."""
    x = float(v)
    if x.is_integer():
        return f"{int(x):,}"
    return f"{x:,.1f}" if abs(x) >= 1000 else f"{x:.4g}"


@pytest.fixture(scope="module")
def built(synth, tmp_path_factory):
    run = make_run(str(tmp_path_factory.mktemp("run")), os.path.join(synth, "results"))
    code, out = smk(run, "reports_all")
    assert code == 0, out[-4000:]
    return run, os.path.join(run, "output", "results", "10_reports"), os.path.join(synth, "results")


def test_results_root_plans_only_report_jobs(synth, tmp_path):
    run = make_run(str(tmp_path / "run"), os.path.join(synth, "results"))
    code, out = smk(run, "reports_all", "-n")
    assert code == 0, out[-3000:]
    jobs = planned(out)
    assert sorted(set(jobs)) == ["report_group", "report_run", "report_sample", "reports_all"], sorted(set(jobs))
    assert jobs.count("report_sample") == len(SAMPLES) and jobs.count("report_group") == len(GROUPS)


def test_every_page_is_written_and_self_contained(built):
    _, rep, _ = built
    pages = [os.path.join(rep, "index.html")] + [os.path.join(rep, "group", g, f"{g}_report.html") for g in GROUPS] + \
            [os.path.join(rep, "sample", s, f"{s}_report.html") for s in SAMPLES]
    for p in pages:
        assert os.path.getsize(p) > 2000, p
        t = open(p, encoding="utf-8").read()
        assert "<script" not in t.lower(), p
        assert not re.search(r"""(src|href)=["']?(https?:)?//""", t), p          # nothing loaded from outside
        assert "@import" not in t and "url(" not in t, p
        assert "font:14px/1.45 Arial,Helvetica,sans-serif" in t, p
        assert not FORBIDDEN.search(text(p)), (p, FORBIDDEN.search(text(p)).group(0))
        assert "How to read this report" in t, p
    for g in GROUPS:                                     # links from the run report
        assert f'href="group/{g}/{g}_report.html"' in open(pages[0]).read()


def test_group_report_numbers_equal_the_tables(built):
    _, rep, root = built
    for g, smp in GROUPS.items():
        page = os.path.join(rep, "group", g, f"{g}_report.html")
        c = cells(page)
        t = text(page)
        for arm in ("real", "identity"):
            cs = pd.read_csv(f"{root}/05_cleo/group/{g}/{arm}/called/{CALL}/calling_summary.tsv", sep="\t")
            for _, r in cs.iterrows():
                lab = {"average": "fused average"}.get(r["network"], r["network"])
                lab = re.sub(r"^single_", "single-sample: ", lab)
                lab = re.sub(r"^ridge_", "single-sample (1-sample group): ", lab)
                i = [k for k, x in enumerate(c) if x == lab]
                assert i, (g, arm, lab)
                prior_cell = "\u2014" if arm == "identity" else fmt(r["n_prior_called"])
                assert any(c[k + 3] == fmt(r["n_called"]) and c[k + 4] == fmt(r["cutoff_abs_pcor"])
                           and c[k + 5] == prior_cell for k in i), (g, arm, lab)
            ps = yaml.safe_load(open(f"{root}/05_cleo/group/{g}/{arm}/calibration/prior_strength.yaml"))
            assert any(c[k] == arm and c[k + 1] == fmt(ps["a"]) for k in range(len(c) - 1)), (g, arm)
            if len(smp) > 1:
                lf = pd.read_csv(f"{root}/05_cleo/group/{g}/{arm}/fusion/fusion_cv.tsv", sep="\t")["lambda_fusion"].iloc[0]
                assert fmt(lf) in c, (g, arm, lf)
            for s in smp:
                lr = pd.read_csv(f"{root}/05_cleo/group/{g}/{arm}/ridge/{s}.ridge.tsv", sep="\t")["lambda_min"].iloc[0]
                assert any(x == s and fmt(lr) in c[k + 1:k + 3] for k, x in enumerate(c)), (g, s, lr)
            pr = pd.read_csv(f"{root}/05_cleo/group/{g}/{arm}/called/{CALL}/pagerank_all.tsv.gz", sep="\t")
            net = "average" if len(smp) > 1 else f"ridge_{smp[0]}"
            top = pr[pr.network == net].sort_values("pagerank", ascending=False, kind="mergesort").node.iloc[0]
            assert top in c, (g, arm, top)
        assert "Data-only arm: it has no prior" in t       # identity rows: prior-supported shown as a dash
        if g == "GA":                                     # module 12 table present for GA only
            assert "Every network fitted with the real prior" in t and "3.5" in c
        else:
            assert "Not found under the results root" in t and "value of the prior (module 12)" in t
        assert "Not found under the results root" in t   # e.g. modules (module 12 communities) are not there


def test_run_report_numbers_equal_the_tables(built):
    _, rep, root = built
    page = os.path.join(rep, "index.html")
    t, c = text(page), cells(page)
    f = pd.read_csv(f"{root}/05_cleo/global/features/selected_features.tsv", sep="\t")
    assert f"{len(f)} network features" in t and f"{(f.type == 'TF').sum()} TFs" in t
    pe = pd.read_csv(f"{root}/05_cleo/global/prior/real/prior_edges.tsv", sep="\t")
    assert f"{len(pe)} prior pairs" in t
    k = c.index("JASPAR")
    assert c[k + 1] == str(len(pe))
    # QC trace from the logs (synthetic_logs NUMBERS: S1-like samples 4,500 cells after QC part 1, S2-like 800)
    assert any(x == "ga_s1" and "4,500" in c[k + 1:k + 6] for k, x in enumerate(c))
    assert any(x == "ga_s2" and "800" in c[k + 1:k + 6] for k, x in enumerate(c))
    assert "What to look at" in t and "small sample" in t
    # metacells per sample: logs first (mc_build_multiome: 100 / 80)
    assert re.search(r"ga_s1 GA 100 logs", t) and re.search(r"ga_s2 GA 80 logs", t)
    # the coded warnings of the logs (metacells dropped for ATAC in the S2-like samples) and the empty prior-floor list
    assert "CLEO-W320" in t and "Every network was built" in t
    # figures off, module 04 table not in the synthetic run
    assert "the module 13 summary figures" in t and "the tuning figures" in t and "module 04 prior table" in t
    assert "Cleo version 0.1.0" in t and "Snakemake" in t


def test_sample_report_numbers_equal_the_tables(built):
    _, rep, root = built
    for s in ("ga_s1", "gc_s1"):
        page = os.path.join(rep, "sample", s, f"{s}_report.html")
        t = text(page)
        mc = pd.read_csv(f"{root}/02_metacells/sample/{s}/{s}.metacell_assignments.tsv", sep="\t")
        assert f"{mc.SEACell.nunique():,} metacells" in t
        assert f"{mc.groupby('SEACell').size().median():g} median cells per metacell".replace(".0 ", " ") in t \
            or fmt(mc.groupby("SEACell").size().median()) + " median cells" in t
        gr = pd.read_csv(f"{root}/03_features/sample/{s}/{s}.gene_ranks.tsv", sep="\t")
        assert f"{(gr.selected_in_sample.astype(str).str.upper() == 'TRUE').sum():,} in this sample's own top list" in t
        assert "RNA QC part 1: 4,500" in t or "RNA QC part 1: 800" in t or "RNA QC part 1 4,500" in t
        g = next(k for k, v in GROUPS.items() if s in v)
        assert f'href="../../group/{g}/{g}_report.html"' in open(page).read()


def test_missing_required_file_fails_with_e015(synth, tmp_path):
    root = str(tmp_path / "copy" / "results")
    shutil.copytree(os.path.join(synth, "results"), root, symlinks=True)
    shutil.copy(os.path.join(synth, "metadata.csv"), str(tmp_path / "copy"))
    os.remove(f"{root}/05_cleo/group/GB/real/ridge/gb_s2.ridge.tsv")
    run = make_run(str(tmp_path / "run"), root)
    code, out = smk(run, "reports_all", "--keep-going")
    assert code != 0
    log = open(os.path.join(run, "output", "logs", "10_reports", "group", "GB", "report_group.log")).read()
    assert "[CLEO-E015]" in log and "gb_s2.ridge.tsv" in log
    assert not os.path.exists(os.path.join(run, "output", "results", "10_reports", "group", "GB", "GB_report.html"))
    assert os.path.exists(os.path.join(run, "output", "results", "10_reports", "group", "GA", "GA_report.html"))


def test_table_without_column_fails_with_e016(synth, tmp_path):
    root = str(tmp_path / "copy" / "results")
    shutil.copytree(os.path.join(synth, "results"), root, symlinks=True)
    shutil.copy(os.path.join(synth, "metadata.csv"), str(tmp_path / "copy"))
    p = f"{root}/05_cleo/group/GD/identity/called/{CALL}/calling_summary.tsv"
    pd.read_csv(p, sep="\t").drop(columns="n_called").to_csv(p, sep="\t", index=False)
    run = make_run(str(tmp_path / "run"), root)
    code, out = smk(run, "reports_all", "--keep-going")
    assert code != 0
    log = open(os.path.join(run, "output", "logs", "10_reports", "group", "GD", "report_group.log")).read()
    assert "[CLEO-E016]" in log and "n_called" in log


def test_missing_optional_tables_give_notes(synth, tmp_path):
    root = str(tmp_path / "copy" / "results")
    shutil.copytree(os.path.join(synth, "results"), root, symlinks=True)
    shutil.copy(os.path.join(synth, "metadata.csv"), str(tmp_path / "copy"))
    shutil.rmtree(f"{root}/03_features")
    shutil.rmtree(f"{root}/12_network_summary")
    run = make_run(str(tmp_path / "run"), root)
    code, out = smk(run, "reports_all")
    assert code == 0, out[-3000:]
    t = text(os.path.join(run, "output", "results", "10_reports", "sample", "ga_s1", "ga_s1_report.html"))
    assert "Not found under the results root: the gene ranking (module 03)" in t
    t = text(os.path.join(run, "output", "results", "10_reports", "group", "GA", "GA_report.html"))
    assert "Not found under the results root: the value of the prior (module 12)" in t


def test_default_target_plans_the_reports(tmp_path):
    """A raw-entry run (the .test settings, placeholder inputs): `all` plans the three report rules, and no stub rule
    (prep_build_qc_multiome, the placeholder the old per-sample stub asked for) is needed for them."""
    run = str(tmp_path / "run")
    os.makedirs(os.path.join(run, "config"))
    data = os.path.join(run, "data")
    os.makedirs(data)
    meta = "Sample_ID,Condition,Donor,Batch,Timepoint,Expected_Cells\nS1,Control,D1,1,0,NA\nS2,Control,D2,1,0,NA\nS3,Case,D3,1,16,NA\n"
    open(os.path.join(run, "config", "metadata.csv"), "w").write(meta)
    for s in ("S1", "S2", "S3"):
        for suf in ("_raw_feature_bc_matrix.h5", "_filtered_feature_bc_matrix.h5", "_atac_fragments.tsv.gz",
                    "_atac_fragments.tsv.gz.tbi"):
            open(os.path.join(data, s + suf), "w").close()
    c = yaml.safe_load(open(os.path.join(REPO, "config", "config.yaml")))
    assert c["reports"]["enabled"] is True and c["reports"]["results_root"] is None
    c.update(run_name="default_reports", output_dir="output", metadata="config/metadata.csv")
    c["inputs"]["raw"] = {"matrix_h5_dir": data, "fragments_dir": data}
    c["resources"]["cache_dir"] = os.path.join(run, "cache")
    assert c["prior"]["tissue_preset"] is None              # no default prior: the user chooses one (CLEO-E416)
    c["prior"]["tissue_preset"] = "monocyte"
    yaml.safe_dump(c, open(os.path.join(run, "config", "config.yaml"), "w"), sort_keys=False)
    p = subprocess.run([sys.executable, "-m", "snakemake", "-s", os.path.join(REPO, "workflow", "Snakefile"), "-d", run,
                        "--configfile", os.path.join(run, "config", "config.yaml"), "-n", "-c1"],
                       capture_output=True, text=True, cwd=run)
    out = p.stdout + p.stderr
    assert p.returncode == 0, out[-3000:]
    jobs = planned(out)
    assert jobs.count("report_run") == 1 and jobs.count("report_group") == 2 and jobs.count("report_sample") == 3
    assert "prep_build_qc_multiome" not in jobs
    assert {"sfig_tuning_alpha", "sfig_tuning_lambda_ridge", "sfig_tuning_lambda_fusion"} <= set(jobs)   # figures on by default


def _figures_possible():
    try:
        import matplotlib  # noqa: F401
        from matplotlib import font_manager
        font_manager.findfont("Arial", fallback_to_default=False)
    except Exception:  # noqa: BLE001
        return False
    return shutil.which("Rscript") is not None


@pytest.mark.skipif(not _figures_possible(), reason="needs matplotlib with Arial and Rscript (module 13 figures)")
def test_tuning_figures_are_embedded(synth, tmp_path):
    """Module 13 tuning figures drawn by the real figure rules (run 1, network_root = the synthetic run), then reported
    on through reports.results_root (run 2): embedded as PNG in the run report."""
    root = str(tmp_path / "copy" / "results")
    shutil.copytree(os.path.join(synth, "results"), root, symlinks=True)
    shutil.copy(os.path.join(synth, "metadata.csv"), str(tmp_path / "copy"))
    groups = [{"id": "GA", "label": "Group A", "samples": GROUPS["GA"]}, {"id": "GB", "label": "Group B", "samples": GROUPS["GB"]},
              {"id": "GD", "label": "Group D", "samples": GROUPS["GD"]}, {"id": "GC", "label": "Reference", "samples": GROUPS["GC"]}]
    figs = {"enabled": True, "summary": {"enabled": True, "network_root": os.path.join(root, "05_cleo"), "groups": groups,
                                         "tuning": {"lambda_ridge_xlim": [0.01, 10000]},
                                         "prior_with_without": {"enabled": False}, "venn": {"enabled": False},
                                         "table_s1": {"enabled": False}}}
    run1 = make_run(str(tmp_path / "run1"), root, {"figures": figs})
    code, out = smk(run1, "summary_figures_all")
    assert code == 0, out[-4000:]
    assert {"sfig_tuning_alpha", "sfig_tuning_lambda_ridge"} <= set(planned(out))
    os.symlink(os.path.join(run1, "output", "results", "13_figures"), os.path.join(root, "13_figures"))
    run2 = make_run(str(tmp_path / "run2"), root)
    code, out = smk(run2, "reports_all")
    assert code == 0, out[-4000:]
    page = open(os.path.join(run2, "output", "results", "10_reports", "index.html"), encoding="utf-8").read()
    pngs = glob.glob(os.path.join(root, "13_figures", "summary", "tuning_alpha", "*.png"))
    assert pngs and page.count("data:image/png;base64,") >= len(pngs)
    assert "</b>: the tuning figures" not in page


def test_one_sample_group_has_no_fused_rows_and_sample_match_is_exact(synth, tmp_path):
    """A one-sample group's 2 x 2 table has no fused rows or columns; a sample's networks are matched
    by exact name (single_ / fused_ / ridge_ + sample), never by a name suffix."""
    root = str(tmp_path / "copy" / "results")
    shutil.copytree(os.path.join(synth, "results"), root, symlinks=True)
    shutil.copy(os.path.join(synth, "metadata.csv"), str(tmp_path / "copy"))
    rows = [dict(group="GC", section="edges_2x2", prior=arm, fit=fit, network=net, call=CALL, edge_set="full",
                 metric="edges", value=v, detail="") for arm in ("real", "identity")
            for fit, net, v in (("single", "gc_s1", 21), ("fused", "gc_s1", 22), ("fused", "average", 23), ("fused", "consensus", 24))]
    pd.DataFrame(rows).to_csv(f"{root}/05_cleo/group/GC/comparison/arms_summary.tsv", sep="\t", index=False) \
        if os.path.isdir(f"{root}/05_cleo/group/GC/comparison") else (
        os.makedirs(f"{root}/05_cleo/group/GC/comparison"),
        pd.DataFrame(rows).to_csv(f"{root}/05_cleo/group/GC/comparison/arms_summary.tsv", sep="\t", index=False))
    p = f"{root}/05_cleo/group/GC/real/called/{CALL}/calling_summary.tsv"
    cs = pd.read_csv(p, sep="\t")
    extra = cs.iloc[[0]].assign(network="single_x_gc_s1", n_called=987654)
    pd.concat([cs, extra]).to_csv(p, sep="\t", index=False)
    run = make_run(str(tmp_path / "run"), root)
    code, out = smk(run, "reports_all")
    assert code == 0, out[-3000:]
    page = open(os.path.join(run, "output", "results", "10_reports", "group", "GC", "GC_report.html"), encoding="utf-8").read()
    arms = page.split('id="arms"')[1].split('id="fusion"')[0]
    c = [re.sub(r"<[^>]+>", "", x).strip() for x in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", arms, re.S)]
    assert "sample: gc_s1" in c and "21" in c and "One-sample group" in arms
    assert not {"22", "23", "24", "fused average", "fused consensus"} & set(c) and not [x for x in c if x.endswith("/ fused")]
    s = text(os.path.join(run, "output", "results", "10_reports", "sample", "gc_s1", "gc_s1_report.html"))
    assert "987,654" not in s and "x_gc_s1" not in s


def test_results_root_with_figures_on_plans_only_reports_and_reads_the_finished_runs_figures(synth, tmp_path):
    """with reports.results_root and module 13 on, `reports_all` plans only the report jobs; the figures
    shown are the finished run's own 13_figures/summary/; a PNG above reports.max_embed_mb is linked, not embedded."""
    root = str(tmp_path / "copy" / "results")
    shutil.copytree(os.path.join(synth, "results"), root, symlinks=True)
    shutil.copy(os.path.join(synth, "metadata.csv"), str(tmp_path / "copy"))
    fd = os.path.join(root, "13_figures", "summary", "tuning_alpha")
    os.makedirs(fd)
    small = b"\x89PNG\r\n\x1a\n" + b"0" * 1000
    open(os.path.join(fd, "alpha_selection.png"), "wb").write(small)
    open(os.path.join(fd, "alpha_selection_caption.txt"), "w").write("caption of the figure of the finished run")
    big = os.path.join(root, "13_figures", "summary", "network_wheels", "wheels")
    os.makedirs(big)
    open(os.path.join(big, "wheels_all.png"), "wb").write(b"\x89PNG\r\n\x1a\n" + b"0" * 300_000)
    figs = {"enabled": True, "summary": {"enabled": True, "network_root": os.path.join(root, "05_cleo")}}
    run = make_run(str(tmp_path / "run"), root, {"figures": figs, "reports": {"enabled": True, "results_root": root,
                                                                             "max_embed_mb": 0.1}})
    code, out = smk(run, "reports_all", "-n")
    assert code == 0, out[-3000:]
    assert sorted(set(planned(out))) == ["report_group", "report_run", "report_sample", "reports_all"], sorted(set(planned(out)))
    code, out = smk(run, "reports_all")
    assert code == 0, out[-3000:]
    page = open(os.path.join(run, "output", "results", "10_reports", "index.html"), encoding="utf-8").read()
    assert "caption of the figure of the finished run" in page and page.count("data:image/png;base64,") == 1
    assert "Not embedded" in page and "wheels_all.png" in page
    href = re.search(r'href="([^"]*wheels_all\.png)"', page).group(1)
    assert os.path.isfile(os.path.normpath(os.path.join(run, "output", "results", "10_reports", href)))
    assert not os.path.isdir(os.path.join(run, "output", "results", "13_figures"))


def test_captions_links_group_figures_and_display_names(synth, tmp_path):
    """Captions are matched by exact file name (ego_V1 never gets ego_V16's caption); a PNG above max_embed_mb is
    copied into 10_reports/linked_figures/ and linked relatively (the link still works after the 10_reports folder is
    moved); a group page shows that group's wheel only; sample display names (reports.sample_labels) are shown with
    the ID in grey."""
    root = str(tmp_path / "copy" / "results")
    shutil.copytree(os.path.join(synth, "results"), root, symlinks=True)
    shutil.copy(os.path.join(synth, "metadata.csv"), str(tmp_path / "copy"))
    png = b"\x89PNG\r\n\x1a\n" + b"0" * 1000
    ego = os.path.join(root, "13_figures", "summary", "ego_network")
    os.makedirs(ego)
    for stem, cap in (("ego_V1", "caption of V one"), ("ego_V16", "caption of V sixteen")):
        open(os.path.join(ego, f"{stem}.png"), "wb").write(png)
        open(os.path.join(ego, f"{stem}_caption.txt"), "w").write(cap)
    wh = os.path.join(root, "13_figures", "summary", "network_wheels", "network_wheels")
    os.makedirs(wh)
    for g in ("GA", "GB"):
        open(os.path.join(wh, f"wheel_{g}.png"), "wb").write(png)
    open(os.path.join(wh, "wheels_all.png"), "wb").write(b"\x89PNG\r\n\x1a\n" + b"0" * 300_000)
    figs = {"enabled": True, "summary": {"enabled": True, "network_root": os.path.join(root, "05_cleo")}}
    run = make_run(str(tmp_path / "run"), root, {"figures": figs, "reports": {
        "enabled": True, "results_root": root, "max_embed_mb": 0.1, "sample_labels": {"ga_s1": "Alpha one"}}})
    code, out = smk(run, "reports_all")
    assert code == 0, out[-3000:]
    rep = os.path.join(run, "output", "results", "10_reports")
    page = open(os.path.join(rep, "index.html"), encoding="utf-8").read()
    figs_html = re.findall(r"<figure>.*?</figure>", page, re.S)
    v1 = [f for f in figs_html if "ego_V1.png" in f][0]
    v16 = [f for f in figs_html if "ego_V16.png" in f][0]
    assert "caption of V one" in v1 and "sixteen" not in v1 and "caption of V sixteen" in v16
    href = re.search(r'href="([^"]*wheels_all\.png)"', page).group(1)
    assert not os.path.isabs(href) and href.startswith("linked_figures/"), href
    assert os.path.isfile(os.path.join(rep, href))
    moved = str(tmp_path / "moved" / "10_reports")
    shutil.copytree(rep, moved)
    assert os.path.isfile(os.path.join(moved, href))                    # the folder is complete on its own
    ga = open(os.path.join(rep, "group", "GA", "GA_report.html"), encoding="utf-8").read()
    gb = open(os.path.join(rep, "group", "GB", "GB_report.html"), encoding="utf-8").read()
    assert 'alt="wheel_GA"' in ga and 'alt="wheel_GB"' not in ga and 'alt="wheel_GB"' in gb
    assert 'id="figures"' in ga and 'alt="ego_V1"' in ga
    assert 'Alpha one <span class="sid">(ga_s1)</span>' in ga
    assert "\x00" not in ga and "\x01" not in ga
    s = open(os.path.join(rep, "sample", "ga_s1", "ga_s1_report.html"), encoding="utf-8").read()
    assert "<title>Cleo sample report: Alpha one (ga_s1)</title>" in s
