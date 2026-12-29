"""Safety fixes. Runs the REAL Snakefile with Snakemake (the venv that
runs pytest must have snakemake 8.x). Synthetic run folders in tmp_path only; nothing is run on real data.

Fix 1: a rule that is not ported yet (shell: STUB) stops with CLEO-E014 and leaves NO output (it used to touch EMPTY
       outputs that later looked finished).
Fix 2: a file shipped in the code folder (workflow/resources/ribosomal_genes_KEGG_RIBOSOME.txt) never makes finished
       steps rerun because of its timestamp (ancient), while a change of its CONTENT stops the run with CLEO-E806.

Run:  python -m pytest tests/safety -q
"""
import os
import re
import shutil
import subprocess
import sys

import pytest
import yaml

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
RIBO = os.path.join("workflow", "resources", "ribosomal_genes_KEGG_RIBOSOME.txt")
SAMPLES = ["S1", "S2"]


def make_run(run, entry="raw"):
    """A 2-sample run folder from the committed .test config (raw entry: empty placeholder Cell Ranger files)."""
    os.makedirs(os.path.join(run, "config"))
    data = os.path.join(run, "data")
    os.makedirs(data)
    with open(os.path.join(run, "config", "metadata.csv"), "w") as fh:
        fh.write("Sample_ID,Condition,Donor,Batch,Timepoint,Expected_Cells\n")
        for i, s in enumerate(SAMPLES):
            fh.write(f"{s},Control,D{i + 1},1,0,NA\n")
    for s in SAMPLES:
        for suf in ("_raw_feature_bc_matrix.h5", "_filtered_feature_bc_matrix.h5", "_atac_fragments.tsv.gz",
                    "_atac_fragments.tsv.gz.tbi", ".h5mu"):
            open(os.path.join(data, s + suf), "w").close()
    c = yaml.safe_load(open(os.path.join(REPO, ".test", "config", "config.yaml")))
    c.update({"run_name": "safety_test", "output_dir": "output", "metadata": "config/metadata.csv", "entry_point": entry})
    c["inputs"]["raw"] = {"matrix_h5_dir": data, "fragments_dir": data}
    if entry != "raw":            # the test-only metacell route: entry_point stays raw, CLEO_TEST_METACELL_DIR = data
        c["entry_point"] = "raw"
        c["peaks"]["source"] = "user"
        c["peaks"]["user_bed"] = os.path.join(data, "peaks.bed")
        open(c["peaks"]["user_bed"], "w").close()
    c["preprocessing"]["ambient_rna_removal"] = False
    c["preprocessing"]["celltype_selection"].update({"enabled": False, "clusters_file": None})
    c["resources"]["cache_dir"] = "resources_cache"
    yaml.safe_dump(c, open(os.path.join(run, "config", "config.yaml"), "w"), sort_keys=False)
    return run


def smk(run, *args, code=REPO):
    p = subprocess.run([sys.executable, "-m", "snakemake", "-s", os.path.join(code, "workflow", "Snakefile"),
                        "-d", run, "-c1", *args], capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def planned_jobs(out):
    return re.findall(r"^(?:localrule|rule) (\S+):$", out, re.M)


# ── Fix 1: stubs fail loudly, without outputs ────────────────────────────────────────────────────────────────────────
def check_stub_fails(run, rule, target, log):
    """target: relative to the run folder (as Snakemake prints it)."""
    rc, out = smk(run, target)
    assert rc != 0, out
    assert "[CLEO-E014]" in out and f"rule {rule} is a placeholder" in out, out   # on stderr (Snakemake's console)
    assert "features_all" in out                                                    # the fix names the ported stages
    assert not os.path.exists(os.path.join(run, target)), f"stub {rule} left an output: {target}"
    text = open(log).read()                                                         # and in the rule's own log
    assert text.startswith("[CLEO-E014] This step is not ported yet") and f"rule {rule} " in text, text
    assert target in text and "Docs   : docs/ERRORS.md#e014" in text, text
    rc, out = smk(run, target, "-n")                                                # nothing was left that looks done
    assert rc == 0 and rule in planned_jobs(out), out


def test_stub_without_inputs_fails_with_e014_and_leaves_no_output(tmp_path, monkeypatch):
    run = make_run(str(tmp_path / "run"), entry="metacell_test")
    monkeypatch.setenv("CLEO_TEST_METACELL_DIR", os.path.join(run, "data"))     # the test-only route of these placeholders
    target = "output/results/00_inputs/global/peaks_from_h5mu.bed"               # input_extract_peaks_from_h5mu
    check_stub_fails(run, "input_extract_peaks_from_h5mu", target,
                     os.path.join(run, "output", "logs", "00_inputs", "global", "input_extract_peaks_from_h5mu.log"))


# ── resources_download: fetch from <resources.base_url>/<file>, md5-checked ───────────────────────────────────────
def resource_code(tmp_path, payload, md5=None):
    """A code copy whose manifest gives tf_annotation the md5 of `payload` (or `md5`), and a file:// source folder."""
    import hashlib
    code = copy_code(str(tmp_path / "code"))
    man = os.path.join(code, "resources", "manifest.yaml")
    m = yaml.safe_load(open(man))
    m["resources"]["tf_annotation"]["md5"] = md5 or hashlib.md5(payload).hexdigest()
    yaml.safe_dump(m, open(man, "w"), sort_keys=False)
    src = tmp_path / "zenodo_copy"
    src.mkdir()
    (src / m["resources"]["tf_annotation"]["file"]).write_bytes(payload)
    return code, "file://" + str(src), m["resources"]["tf_annotation"]["file"]


def use_placeholder_record(code, key):
    """Put a placeholder (no digit) as the record id of `key` (zenodo | demo_record) in the code copy's manifest, as in
    a manifest whose Zenodo record is not set: the no-source stops (CLEO-E807 / CLEO-E809) are tested on it, and no
    test contacts Zenodo."""
    man = os.path.join(code, "resources", "manifest.yaml")
    m = yaml.safe_load(open(man))
    m[key]["record"] = "PLACEHOLDER"
    yaml.safe_dump(m, open(man, "w"), sort_keys=False)


def test_manifest_names_the_published_records():
    """The shipped manifest names the two Zenodo records (Cleo resources, Cleo demo data) with real ids."""
    m = yaml.safe_load(open(os.path.join(REPO, "resources", "manifest.yaml")))
    assert m["zenodo"] == {"record": "25751620", "base_url": "https://zenodo.org/records/{record}/files"}
    assert m["demo_record"]["record"] == "25754011"
    assert m["demo_record"]["base_url"] == "https://zenodo.org/records/{record}/files"


def set_base_url(run, url):
    cfg = os.path.join(run, "config", "config.yaml")
    c = yaml.safe_load(open(cfg))
    c["resources"]["base_url"] = url
    yaml.safe_dump(c, open(cfg, "w"), sort_keys=False)


def test_resources_download_fetches_and_checks_md5(tmp_path):
    payload = b"gene\tfamily\nTF1\tbZIP\n"
    code, url, name = resource_code(tmp_path, payload)
    run = make_run(str(tmp_path / "run"))
    set_base_url(run, url)
    target = f"resources_cache/{name}"
    rc, out = smk(run, target, code=code)
    assert rc == 0, out
    assert open(os.path.join(run, target), "rb").read() == payload
    log = open(os.path.join(run, "output", "logs", "00_inputs", "global", "resources", f"{name}.log")).read()
    assert "= manifest" in log and url in log, log


def test_resources_download_md5_mismatch_is_e801_and_keeps_nothing(tmp_path):
    code, url, name = resource_code(tmp_path, b"not the recorded file\n", md5="0" * 32)
    run = make_run(str(tmp_path / "run"))
    set_base_url(run, url)
    target = f"resources_cache/{name}"
    rc, out = smk(run, target, code=code)
    assert rc != 0 and "[CLEO-E801]" in out, out
    assert not os.path.exists(os.path.join(run, target)) and not os.path.exists(os.path.join(run, target + ".part"))


def test_resources_download_without_record_or_source_is_e807(tmp_path):
    code, url, name = resource_code(tmp_path, b"x\n")
    use_placeholder_record(code, "zenodo")
    run = make_run(str(tmp_path / "run"))                                          # base_url null, record placeholder
    rc, out = smk(run, f"resources_cache/{name}", code=code)
    assert rc != 0 and "[CLEO-E807]" in out and "placeholder" in out, out
    set_base_url(run, url + "_missing")                                             # a source without the file
    rc, out = smk(run, f"resources_cache/{name}", code=code)
    assert rc != 0 and "[CLEO-E807]" in out and "failed" in out, out
    assert not os.path.exists(os.path.join(run, "resources_cache", name))


def test_not_redistributable_resource_is_never_fetched_e808(tmp_path):
    """The skin general prior (GeneHancer layer) is marked redistributable: false: even with a source that HAS the
    file, resources_download stops with E808 and writes nothing."""
    code = copy_code(str(tmp_path / "code"))
    m = yaml.safe_load(open(os.path.join(code, "resources", "manifest.yaml")))
    e = m["resources"]["general_prior_skin"]
    assert e.get("redistributable") is False
    src = tmp_path / "mirror"
    src.mkdir()
    (src / e["file"]).write_bytes(b"would be the file\n")
    run = make_run(str(tmp_path / "run"))
    set_base_url(run, "file://" + str(src))
    rc, out = smk(run, f"resources_cache/{e['file']}", code=code)
    assert rc != 0 and "[CLEO-E808]" in out, out
    assert not os.path.exists(os.path.join(run, "resources_cache", e["file"]))
    assert not os.path.exists(os.path.join(run, "resources_cache", e["file"] + ".part"))


def test_no_genehancer_resource_is_downloadable():
    """Every manifest entry whose description mentions GeneHancer is marked redistributable: false."""
    m = yaml.safe_load(open(os.path.join(REPO, "resources", "manifest.yaml")))
    for k, e in m["resources"].items():
        if "genehancer" in str(e.get("version", "")).lower():
            assert e.get("redistributable") is False, k


def test_stub_with_input_fails_with_e014_and_leaves_no_output(tmp_path, monkeypatch):
    run = make_run(str(tmp_path / "run"), entry="metacell_test")
    monkeypatch.setenv("CLEO_TEST_METACELL_DIR", os.path.join(run, "data"))
    target = "output/results/00_inputs/sample/S1/S1.h5mu_check.tsv"
    check_stub_fails(run, "input_check_h5mu_sample", target,
                     os.path.join(run, "output", "logs", "00_inputs", "sample", "S1", "input_check_h5mu_sample.log"))


def test_every_stub_uses_the_failing_stub():
    """Every `shell: STUB` rule gets the same failing command; nothing in the rules touches outputs any more."""
    rules = os.path.join(REPO, "workflow", "rules")
    n = 0
    for root, _, files in os.walk(rules):
        for f in files:
            if f.endswith(".smk"):
                text = open(os.path.join(root, f)).read()
                n += len(re.findall(r"^\s+STUB\s*$", text, re.M))
                code = "\n".join(l for l in text.splitlines() if not l.lstrip().startswith("#"))
                assert "touch {output}" not in code, f
    assert n >= 3, n     # 42 stub rules in early development, then 22; v0.1.0: 8 (legacy.smk and the benched rule files, with their 14 stubs, are not in the release); 5 since the module 10 report rules are real (report_sample, report_group, report_run); 4 since the seurat entry point (input_convert_seurat_to_h5mu) was removed; 3 since resources_download is real
    paths = open(os.path.join(rules, "common", "paths.smk")).read()
    assert "exit 1" in paths and "E014" in paths


def test_removed_seurat_entry_point_is_rejected(tmp_path):
    """The seurat entry point and inputs.seurat_dir are not part of the config schema: a config using either stops at
    validation, before any rule is planned."""
    run = make_run(str(tmp_path / "run"))
    cfg = os.path.join(run, "config", "config.yaml")
    c = yaml.safe_load(open(cfg))
    c["entry_point"] = "seurat"
    yaml.safe_dump(c, open(cfg, "w"), sort_keys=False)
    rc, out = smk(run, "-n")
    assert rc != 0 and "seurat" in out, out
    c["entry_point"] = "raw"
    c["inputs"]["seurat_dir"] = None
    yaml.safe_dump(c, open(cfg, "w"), sort_keys=False)
    rc, out = smk(run, "-n")
    assert rc != 0 and "seurat_dir" in out, out


def test_metacell_entry_is_not_user_facing(tmp_path):
    """entry_point h5mu_metacell and inputs.h5mu_dir are not in the schema (rejected at validation); without the
    test-only variable CLEO_TEST_METACELL_DIR its placeholder rules do not exist, so no target can reach them."""
    assert "CLEO_TEST_METACELL_DIR" not in os.environ
    run = make_run(str(tmp_path / "run"))
    cfg = os.path.join(run, "config", "config.yaml")
    c = yaml.safe_load(open(cfg))
    for change in ({"entry_point": "h5mu_metacell"}, {"inputs": {**c["inputs"], "h5mu_dir": None}}):
        yaml.safe_dump({**c, **change}, open(cfg, "w"), sort_keys=False)
        rc, out = smk(run, "-n")
        assert rc != 0 and ("h5mu_metacell" in out or "h5mu_dir" in out), out
    yaml.safe_dump(c, open(cfg, "w"), sort_keys=False)
    for target in ("output/results/00_inputs/global/peaks_from_h5mu.bed", "output/results/00_inputs/sample/S1/S1.h5mu_check.tsv"):
        rc, out = smk(run, target, "-n")
        assert rc != 0 and ("MissingRuleException" in out or "No rule to produce" in out), out


# ── Fix 2: code-folder files: timestamps ignored, content checked ────────────────────────────────────────────────────
def copy_code(dst):
    """A fresh copy of the code (new timestamps, like a new git worktree on the cluster)."""
    for d in ("workflow", "resources"):
        shutil.copytree(os.path.join(REPO, d), os.path.join(dst, d))
    return dst


def fabricate_outputs_up_to_embedding(run, code):
    """Every output that rna_embed_all needs, as an OLD empty file (as if the steps ran long ago)."""
    rc, out = smk(run, "rna_embed_all", "-n", "--rerun-triggers", "mtime", code=code)
    assert rc == 0, out
    outs = [f.strip() for line in re.findall(r"^\s+output: (.*)$", out, re.M) for f in line.split(",")]
    assert any(f.endswith(".qc_genes.h5ad") for f in outs) and any(f.endswith(".embedded.h5ad") for f in outs)
    old = 1790812800
    for f in outs:
        f = os.path.join(run, f)
        if "/solo_models/" in f:
            os.makedirs(f, exist_ok=True)
        else:
            os.makedirs(os.path.dirname(f), exist_ok=True)
            open(f, "w").close()
    for root, dirs, files in os.walk(run):
        for x in dirs + files:
            os.utime(os.path.join(root, x), (old, old))


def test_fresh_code_copy_does_not_rerun_finished_steps(tmp_path):
    run = make_run(str(tmp_path / "run"))
    code1 = copy_code(str(tmp_path / "code1"))
    fabricate_outputs_up_to_embedding(run, code1)
    code2 = copy_code(str(tmp_path / "code2"))            # newer than every output, ribosomal list included
    os.utime(os.path.join(code2, RIBO))
    assert os.path.getmtime(os.path.join(code2, RIBO)) > os.path.getmtime(
        os.path.join(run, "output", "results", "01_preprocessing", "sample", "S1", "rna", "S1.qc_genes.h5ad"))
    rc, out = smk(run, "rna_embed_all", "-n", "--rerun-triggers", "mtime", code=code2)
    assert rc == 0 and "Nothing to be done" in out and not planned_jobs(out), out
    assert "built-in file ribosomal_genes_KEGG_RIBOSOME.txt: md5 570b4192fd68ef4d02e04f7292a832cb" in out


def test_changed_builtin_list_stops_with_e806(tmp_path):
    run = make_run(str(tmp_path / "run"))
    code = copy_code(str(tmp_path / "code"))
    rc, out = smk(run, "rna_qc1_all", "-n", code=code)
    assert rc == 0, out
    with open(os.path.join(code, RIBO), "a") as fh:
        fh.write("RPS4Y1\n")
    for target in ("rna_qc1_all", "rna_embed_all"):
        rc, out = smk(run, target, "-n", code=code)
        assert rc != 0 and "[CLEO-E806]" in out and "ribosomal_genes_KEGG_RIBOSOME.txt" in out, out
        assert "570b4192fd68ef4d02e04f7292a832cb" in out     # the recorded md5 is named


def test_md5sums_matches_the_committed_list():
    sums = {}
    for line in open(os.path.join(REPO, "workflow", "resources", "MD5SUMS")):
        if line.strip() and not line.startswith("#"):
            h, f = line.split(None, 1)
            sums[f.strip()] = h
    import hashlib
    for f, h in sums.items():
        assert hashlib.md5(open(os.path.join(REPO, "workflow", "resources", f), "rb").read()).hexdigest() == h, f
    shipped = {f for f in os.listdir(os.path.join(REPO, "workflow", "resources")) if f != "MD5SUMS" and not f.startswith(".")}
    assert shipped == set(sums), (shipped, set(sums))     # every file shipped there is recorded


def test_user_ribosomal_file_is_not_checked_or_ancient(tmp_path):
    """A user's own list (a path, not 'builtin') keeps normal behaviour: no E806, missing file = E206."""
    run = make_run(str(tmp_path / "run"))
    cfg = os.path.join(run, "config", "config.yaml")
    c = yaml.safe_load(open(cfg))
    c["preprocessing"]["rna_qc"]["ribosomal_genes_file"] = os.path.join(run, "my_ribo.txt")
    yaml.safe_dump(c, open(cfg, "w"), sort_keys=False)
    rc, out = smk(run, "rna_qc1_all", "-n")
    assert rc != 0 and "[CLEO-E206]" in out, out
    with open(os.path.join(run, "my_ribo.txt"), "w") as fh:
        fh.write("RPS3\n")
    rc, out = smk(run, "rna_qc1_all", "-n")
    assert rc == 0 and "E806" not in out and "built-in file" not in out, out


# ── Odd paths ───────────────────────────────
def test_stub_quotes_odd_paths(tmp_path):
    """a ', a $ or a space in an output or log path can neither break the E014 message nor make tee write a
    stray file. The stub still exits 1 and still makes no output."""
    d = str(tmp_path / "stubs")
    os.makedirs(d)
    registry = os.path.join(REPO, "workflow", "scripts", "common", "error_registry.yaml")
    with open(os.path.join(d, "Snakefile"), "w") as fh:
        fh.write(f'import os, yaml\nconfig["output_dir"] = "output"\n'
                 f'CLEO_ERRORS = yaml.safe_load(open({registry!r}))\n'
                 f'include: {os.path.join(REPO, "workflow", "rules", "common", "paths.smk")!r}\n'
                 'rule quote:\n    output: "out dir/a it\'s $HOME.txt"\n    log: "logs/quote.log"\n    shell: STUB\n'
                 'rule spacelog:\n    output: "sl/b.txt"\n    log: "my logs/b.log"\n    shell: STUB\n'
                 'rule nolog:\n    output: "nolog/c.txt"\n    shell: STUB\n')
    cases = [("quote", "out dir/a it's $HOME.txt", "logs/quote.log"),
             ("spacelog", "sl/b.txt", "my logs/b.log"),
             ("nolog", "nolog/c.txt", None)]
    for rule, target, log in cases:
        p = subprocess.run([sys.executable, "-m", "snakemake", "-s", os.path.join(d, "Snakefile"), "-d", d, "-c1",
                            target], capture_output=True, text=True)
        out = p.stdout + p.stderr
        assert p.returncode != 0 and "[CLEO-E014]" in out and "syntax error" not in out, out
        assert f"Its outputs would be: {target}\n" in out, out                      # the path, literally ($HOME not expanded)
        assert not os.path.exists(os.path.join(d, target)), target
        if log:
            text = open(os.path.join(d, log)).read()
            assert text.startswith("[CLEO-E014]") and f"rule {rule} " in text and target in text, text
            assert text.rstrip().endswith("Docs   : docs/ERRORS.md#e014"), text
    assert not os.path.exists(os.path.join(d, "my")), "tee wrote a stray file 'my'"
    assert sorted(os.listdir(d)) == sorted([".snakemake", "Snakefile", "logs", "my logs"]), os.listdir(d)


def write_md5sums(code, text):
    with open(os.path.join(code, "workflow", "resources", "MD5SUMS"), "w") as fh:
        fh.write(text)


def test_md5sums_missing_or_malformed_is_a_clean_e806(tmp_path):
    """no traceback, but CLEO-E806 naming the problem."""
    run = make_run(str(tmp_path / "run"))
    code = copy_code(str(tmp_path / "code"))
    os.remove(os.path.join(code, "workflow", "resources", "MD5SUMS"))
    rc, out = smk(run, "rna_qc1_all", "-n", code=code)
    assert rc != 0 and "[CLEO-E806]" in out and "MD5SUMS is missing" in out and "Traceback" not in out, out
    for bad in ("570b4192fd68ef4d02e04f7292a832cb\n", "not-an-md5  ribosomal_genes_KEGG_RIBOSOME.txt\n"):
        write_md5sums(code, "# comment\n" + bad)
        rc, out = smk(run, "rna_qc1_all", "-n", code=code)
        assert rc != 0 and "[CLEO-E806]" in out and "MD5SUMS:2: not a '<md5>  <file>' line" in out, out
        assert "Traceback" not in out and "ValueError" not in out, out


def test_md5sums_binary_mode_form_is_accepted(tmp_path):
    """`md5sum -b` writes `<md5> *<file>`; it is the same record."""
    run = make_run(str(tmp_path / "run"))
    code = copy_code(str(tmp_path / "code"))
    write_md5sums(code, "570b4192fd68ef4d02e04f7292a832cb *ribosomal_genes_KEGG_RIBOSOME.txt\n")
    rc, out = smk(run, "rna_qc1_all", "-n", code=code)
    assert rc == 0 and "built-in file ribosomal_genes_KEGG_RIBOSOME.txt: md5 570b4192fd68ef4d02e04f7292a832cb" in out, out


def test_newer_user_ribosomal_list_reruns_qc2(tmp_path):
    """a user's own list is NOT ancient(): with rerun-triggers mtime, a newer user list reruns QC2 (and after)."""
    run = make_run(str(tmp_path / "run"))
    user = os.path.join(run, "my_ribo.txt")
    with open(user, "w") as fh:
        fh.write("RPS3\n")
    cfg = os.path.join(run, "config", "config.yaml")
    c = yaml.safe_load(open(cfg))
    c["preprocessing"]["rna_qc"]["ribosomal_genes_file"] = user
    yaml.safe_dump(c, open(cfg, "w"), sort_keys=False)
    fabricate_outputs_up_to_embedding(run, REPO)                    # also makes the user list old (same time)
    rc, out = smk(run, "rna_embed_all", "-n", "--rerun-triggers", "mtime")
    assert rc == 0 and "Nothing to be done" in out, out
    os.utime(user)                                                  # the user list is now newer than the QC2 outputs
    rc, out = smk(run, "rna_embed_all", "-n", "--rerun-triggers", "mtime")
    jobs = planned_jobs(out)
    assert rc == 0 and jobs.count("prep_rna_qc2_genes") == len(SAMPLES), out
    assert "my_ribo.txt" in out, out                                # the reason names the list


# ── cleo.calling.seed_table: malformed table = E519, keys no null uses = W519 (listed) ────────────────────────────
def set_seed_table(run, text):
    p = os.path.join(run, "config", "seeds.tsv")
    open(p, "w").write(text)
    cfg = os.path.join(run, "config", "config.yaml")
    c = yaml.safe_load(open(cfg))
    c["cleo"]["calling"]["seed_table"] = p
    yaml.safe_dump(c, open(cfg, "w"), sort_keys=False)


@pytest.mark.parametrize("text", ["key\tseed_offset\n05_cleo|Control|real|sample_S1|main\n",          # no offset
                                  "key\tseed_offset\n05_cleo|Control|real|sample_S1|main\tabc\n",     # not an integer
                                  "key\toffset\n05_cleo|Control|real|sample_S1|main\t5\n",            # header
                                  "key\tseed_offset\nk\t1\nk\t2\n"])                                  # key twice
def test_malformed_seed_table_is_e519(tmp_path, text):
    run = make_run(str(tmp_path / "run"))
    set_seed_table(run, text)
    rc, out = smk(run, "-n")
    assert rc != 0 and "[CLEO-E519]" in out and "Traceback" not in out.split("[CLEO-E519]")[0][-2000:], out


def test_seed_table_lists_unused_keys_w519(tmp_path):
    run = make_run(str(tmp_path / "run"))
    set_seed_table(run, "key\tseed_offset\n05_cleo|Control|real|sample_S1|main\t17\n"
                        "05_cleo|Control|real|sample_RENAMED|main\t18\n")
    rc, out = smk(run, "-n")
    assert rc == 0, out
    assert "[CLEO-W519]" in out and "sample_RENAMED" in out and "1 of 2 keys used" in out, out
    assert "have no key in the table" in out and "may not match the paper exactly" in out, out


# ── no default prior: prior.source zenodo without prior.tissue_preset stops with E416 when module 04 is planned ─────
def test_no_tissue_preset_is_e416_in_a_dry_run(tmp_path):
    run = make_run(str(tmp_path / "run"))
    cfg = os.path.join(run, "config", "config.yaml")
    c = yaml.safe_load(open(cfg))
    c["prior"]["source"] = "zenodo"
    c["prior"]["tissue_preset"] = None
    yaml.safe_dump(c, open(cfg, "w"), sort_keys=False)
    rc, out = smk(run, "-n", "prior_all")
    assert rc != 0 and "[CLEO-E416]" in out and "Choose a prior" in out, out


def test_missing_raw_file_is_e101_at_dry_run(tmp_path):
    """A raw input that does not exist stops with CLEO-E101 when the DAG is built, not Snakemake's MissingInputException."""
    run = make_run(str(tmp_path / "run"))
    os.remove(os.path.join(run, "data", "S2_atac_fragments.tsv.gz"))
    rc, out = smk(run, "-n")
    assert rc != 0 and "[CLEO-E101]" in out and "S2_atac_fragments.tsv.gz" in out, out
    assert "MissingInputException" not in out, out


def test_raw_file_removed_after_input_check_does_not_stop_later_steps(tmp_path):
    """CellBender on, the input check and CellBender outputs exist, the raw .h5 was removed afterwards (e.g. a scratch
    purge), S1.raw.h5ad not made yet: the dry run plans prep_convert_rna_to_h5ad, no E101."""
    import time
    run = make_run(str(tmp_path / "run"))
    cfg = os.path.join(run, "config", "config.yaml")
    c = yaml.safe_load(open(cfg))
    c["preprocessing"]["ambient_rna_removal"] = True
    yaml.safe_dump(c, open(cfg, "w"), sort_keys=False)
    res = os.path.join(run, "output", "results")
    chk = os.path.join(res, "00_inputs", "sample", "S1", "S1.input_check.tsv")
    os.makedirs(os.path.dirname(chk))
    open(chk, "w").write("ok\n")
    time.sleep(1)
    amb = os.path.join(res, "01_preprocessing", "sample", "S1", "rna", "ambient")
    os.makedirs(amb)
    for f in ("S1.ambient_removed.h5", "S1.ambient_removed_filtered.h5", "S1.ambient_removed_metrics.csv",
              "S1.ambient_removed.pdf", "ckpt.tar.gz"):
        open(os.path.join(amb, f), "w").write("x")
    os.remove(os.path.join(run, "data", "S1_raw_feature_bc_matrix.h5"))
    rc, out = smk(run, "-n", "output/results/01_preprocessing/sample/S1/rna/S1.raw.h5ad")
    assert rc == 0 and "CLEO-E101" not in out, out
    assert "prep_convert_rna_to_h5ad" in planned_jobs(out), out


def test_shipped_config_has_no_default_preset():
    c = yaml.safe_load(open(os.path.join(REPO, "config", "config.yaml")))
    assert c["prior"]["tissue_preset"] is None


# ── demo data: fetched from the demo record (here a file:// mirror) when missing, md5-checked, never re-fetched ───────
def demo_code(tmp_path):
    """A code copy whose manifest records the md5 of a small synthetic cleo_demo_monocytes.zip in a file:// mirror."""
    import hashlib
    import zipfile
    code = copy_code(str(tmp_path / "code"))
    files = {"sample_sheet.csv": b"Sample_ID\nS1\n", "matrices/S1.txt": b"x\n"}
    sums = "".join(f"{hashlib.md5(b).hexdigest()}  {k}\n" for k, b in sorted(files.items()))
    mirror = tmp_path / "mirror"
    mirror.mkdir()
    z = mirror / "cleo_demo_monocytes.zip"
    with zipfile.ZipFile(z, "w") as zf:
        for k, b in list(files.items()) + [("MD5SUMS.txt", sums.encode())]:
            zf.writestr(f"monocytes/{k}", b)
    man = os.path.join(code, "resources", "manifest.yaml")
    m = yaml.safe_load(open(man))
    m["demo_record"]["files"]["monocytes"]["md5"] = hashlib.md5(z.read_bytes()).hexdigest()
    yaml.safe_dump(m, open(man, "w"), sort_keys=False)
    return code, "file://" + str(mirror)


def set_demo(run, base_url):
    cfg = os.path.join(run, "config", "config.yaml")
    c = yaml.safe_load(open(cfg))
    c["demo_data"] = {"dataset": "monocytes", "base_url": base_url}
    yaml.safe_dump(c, open(cfg, "w"), sort_keys=False)


def test_demo_data_fetched_checked_and_not_fetched_again(tmp_path):
    code, url = demo_code(tmp_path)
    run = make_run(str(tmp_path / "run"))
    set_demo(run, url)
    rc, out = smk(run, "-n", code=code)
    assert "unpacked and checked" in out, out
    assert open(os.path.join(run, "demo_data", "monocytes", "matrices", "S1.txt")).read() == "x\n"
    assert not [d for d in os.listdir(run) if d.startswith(".cleo_demo_")]           # no temporary folder left
    set_demo(run, url + "_gone")                                                      # present + OK: no download
    rc, out = smk(run, "-n", code=code)
    assert "downloading" not in out and "CLEO-E81" not in out, out
    open(os.path.join(run, "demo_data", "monocytes", "matrices", "S1.txt"), "w").write("changed\n")
    rc, out = smk(run, "-n", code=code)
    assert rc != 0 and "[CLEO-E811]" in out and "matrices/S1.txt" in out, out


def test_demo_run_without_resource_source_stops_at_dry_run_e807(tmp_path):
    """A demo / paper run whose resource files have no source (placeholder record, no resources.base_url) stops when
    the DAG is built (also in -n), not half-way through the run; with resources.base_url set the dry run plans."""
    code, url = demo_code(tmp_path)
    use_placeholder_record(code, "zenodo")
    run = make_run(str(tmp_path / "run"))
    set_demo(run, url)
    cfg = os.path.join(run, "config", "config.yaml")
    c = yaml.safe_load(open(cfg))
    c["prior"]["tissue_preset"] = "monocyte"            # the .test preset (skin) is not redistributed: E808, also early
    yaml.safe_dump(c, open(cfg, "w"), sort_keys=False)
    rc, out = smk(run, "-n", code=code)
    assert rc != 0 and "[CLEO-E807]" in out and "checked before the run starts" in out, out
    set_base_url(run, "file://" + str(tmp_path / "resources_mirror"))
    rc, out = smk(run, "-n", code=code)
    assert rc == 0 and "CLEO-E807" not in out and "resources_download" in planned_jobs(out), out


def test_demo_data_dir_is_a_coded_stop_e812(tmp_path):
    """demo_data.dir would move only the checked copy, not the demo config's metadata / inputs.matrices paths."""
    run = make_run(str(tmp_path / "run"))
    cfg = os.path.join(run, "config", "config.yaml")
    c = yaml.safe_load(open(cfg))
    c["demo_data"] = {"dataset": "monocytes", "dir": "elsewhere", "base_url": None}
    yaml.safe_dump(c, open(cfg, "w"), sort_keys=False)
    rc, out = smk(run, "-n")
    assert rc != 0 and "[CLEO-E812]" in out and "elsewhere" in out, out
    assert not os.path.exists(os.path.join(run, "elsewhere")) and not os.path.exists(os.path.join(run, "demo_data"))


def test_demo_data_no_record_offline_and_bad_zip(tmp_path):
    code, url = demo_code(tmp_path)
    use_placeholder_record(code, "demo_record")
    run = make_run(str(tmp_path / "run"))
    set_demo(run, None)                                                                # placeholder record
    rc, out = smk(run, "-n", code=code)
    assert rc != 0 and "[CLEO-E809]" in out, out
    set_demo(run, url + "_missing")                                                    # source without the file
    rc, out = smk(run, "-n", code=code)
    assert rc != 0 and "[CLEO-E810]" in out, out
    zpath = url[len("file://"):] + "/cleo_demo_monocytes.zip"
    open(zpath, "ab").write(b"tampered")                                               # zip md5 mismatch
    set_demo(run, url)
    rc, out = smk(run, "-n", code=code)
    assert rc != 0 and "[CLEO-E811]" in out, out
    assert not os.path.exists(os.path.join(run, "demo_data", "monocytes"))
