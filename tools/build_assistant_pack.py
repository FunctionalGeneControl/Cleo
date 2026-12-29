#!/usr/bin/env python3
"""Build the AI assistant pack of Cleo from the code and the docs, so that it never drifts from them.

Run from anywhere (Python 3 with PyYAML; nothing else):
    python tools/build_assistant_pack.py              write the pack (files below)
    python tools/build_assistant_pack.py --check      exit 1 when a committed file of the pack is out of date
    python tools/build_assistant_pack.py --split DIR --max-files N --max-mb M
                                                      also write the whole pack as at most N files of at most M MB
                                                      (for assistants that limit the number or size of uploads)
    python tools/build_assistant_pack.py --publish DIR
                                                      copy the pack into DIR (the docs workflow: site/downloads/assistant)

Written files:
    docs/llms.txt                         the llms.txt convention: what Cleo is, then links to every docs page
    docs/llms-full.txt                    every docs page in nav order, as one text file
    dist/assistant/CLEO_ASSISTANT_MANUAL.md   error / warning codes (registry + where each is raised), config keys (schema
                                          + default config), rules (rule files), output files (docs/OUTPUTS.md + the
                                          module 12 column table), methods (docs/METHODS.md), troubleshooting trees,
                                          worked questions and answers
    dist/assistant/ASSISTANT_INSTRUCTIONS.md  the instructions to give the assistant (system-prompt style)
    dist/assistant/README_claude_project.md, README_custom_gpt.md, README_gemini_gem.md   setup notes per platform

Sources: workflow/scripts/common/error_registry.yaml, workflow/schemas/config.schema.yaml, config/config.yaml,
workflow/rules/**/*.smk, workflow/Snakefile, workflow/scripts/** (where codes are raised),
workflow/scripts/12_network_summary/columns.tsv, mkdocs.yml (nav) and the docs pages. The output is deterministic
(no dates), so --check can compare byte for byte.
"""
import argparse
import os
import re
import shutil
import sys

import yaml

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REGISTRY = os.path.join(ROOT, "workflow", "scripts", "common", "error_registry.yaml")
SCHEMA = os.path.join(ROOT, "workflow", "schemas", "config.schema.yaml")
CONFIG = os.path.join(ROOT, "config", "config.yaml")
COLUMNS = os.path.join(ROOT, "workflow", "scripts", "12_network_summary", "columns.tsv")
PACK_DIR = os.path.join("dist", "assistant")
SITE_URL_DEFAULT = "https://functionalgenecontrol.github.io/Cleo/"
DEMO_PAGE = "tutorials/recreate_paper_figures.md"


# ── helpers ───────────────────────────────────────────────────────────────────────────────────────────────────────
class _Loader(yaml.SafeLoader):
    """SafeLoader that reads MkDocs' !!python/name: tags as plain strings."""


_Loader.add_multi_constructor("tag:yaml.org,2002:python/", lambda loader, suffix, node: f"python/{suffix}")
_Loader.add_multi_constructor("!", lambda loader, suffix, node: f"!{suffix}")


def read(path):
    with open(path, encoding="utf-8") as fh:
        return fh.read()


def rel(path):
    return os.path.relpath(path, ROOT).replace(os.sep, "/")


def md_cell(text):
    return str(text).replace("|", "\\|").replace("\n", " ").strip()


def version():
    m = re.search(r'^version:\s*"?([^"\n]+)"?', read(os.path.join(ROOT, "CITATION.cff")), re.M)
    return m.group(1) if m else "unknown"


def mkdocs_cfg():
    with open(os.path.join(ROOT, "mkdocs.yml")) as fh:
        return yaml.load(fh, Loader=_Loader)


def flatten_nav(nav, trail=()):
    out = []
    for item in nav:
        (title, val), = item.items()
        if isinstance(val, list):
            out += flatten_nav(val, trail + (title,))
        else:
            out.append((title, val, trail))
    return out


def page_text(path):
    """A docs page with its pymdownx.snippets includes (--8<-- "FILE") filled in from the repository root."""
    out = []
    for line in read(os.path.join(ROOT, "docs", path)).splitlines():
        m = re.match(r'^\s*--8<--\s+"([^"]+)"\s*$', line)
        out.append(read(os.path.join(ROOT, m.group(1))).rstrip("\n") if m else line)
    text = re.sub(r"<!--.*?-->\n?", "", "\n".join(out), flags=re.S)       # HTML comments are not page text
    return text.strip() + "\n"


# ── error and warning codes ───────────────────────────────────────────────────────────────────────────────────────
def rule_blocks():
    """[(file, rule name, first line, last line, text)] of every rule in workflow/ (rules may be indented in if-blocks)."""
    out = []
    files = [os.path.join(ROOT, "workflow", "Snakefile")]
    for d, _, fs in os.walk(os.path.join(ROOT, "workflow", "rules")):
        files += [os.path.join(d, f) for f in fs if f.endswith(".smk")]
    for f in sorted(files):
        lines = read(f).splitlines()
        i = 0
        while i < len(lines):
            m = re.match(r"^(\s*)rule (\w+):", lines[i])
            if not m:
                i += 1
                continue
            ind = len(m.group(1))
            j = i + 1
            while j < len(lines) and (not lines[j].strip() or len(lines[j]) - len(lines[j].lstrip()) > ind):
                j += 1
            out.append((f, m.group(2), i + 1, j, "\n".join(lines[i:j])))
            i = j
    return out


def directives(text):
    """{directive: raw text} of one rule block (input, output, params, log, conda, script, threads, resources, shell, run)."""
    lines = text.splitlines()
    ind = len(lines[0]) - len(lines[0].lstrip())
    out, cur = {}, None
    doc = re.search(r'^\s*(?:r?)"""(.*?)"""', "\n".join(lines[1:]), re.S)
    for line in lines[1:]:
        m = re.match(r"^(\s*)(\w+):\s*(.*)$", line)
        if m and len(m.group(1)) == ind + 4 and m.group(2) in (
                "input", "output", "params", "log", "conda", "script", "threads", "resources", "shell", "run",
                "localrule", "wildcard_constraints", "default_target", "benchmark", "message"):
            cur = m.group(2)
            out[cur] = [m.group(3)] if m.group(3) else []
        elif cur and line.strip():
            out[cur].append(line.strip())
    res = {k: " ".join(v).strip() for k, v in out.items()}
    res["doc"] = re.sub(r"\s+", " ", doc.group(1)).strip() if doc else ""
    return res


VAR_DIRS = {"REP_DIR": "10_reports", "NS_SCRIPTS": "12_network_summary", "SF_DIR": "13_figures/summary"}


def script_rules(blocks):
    """'<scripts folder>/<file>' (e.g. 05_cleo/build_network.R) -> [rule names]. Script paths written as f-strings
    with a folder variable are resolved through VAR_DIRS."""
    out = {}
    for _, name, _, _, text in blocks:
        sc = directives(text).get("script", "")
        m = re.search(r'scripts/([\w./-]+\.(?:py|R))"', sc)
        if not m:
            v = re.search(r'\{(\w+)\}/([\w.-]+\.(?:py|R))"', sc)
            key = f"{VAR_DIRS[v.group(1)]}/{v.group(2)}" if v and v.group(1) in VAR_DIRS else None
        else:
            key = m.group(1)
        if key:
            out.setdefault(key, []).append(name)
    return out


CODE_LIT = re.compile(r"""["']([EW]\d{3})["']""")


def raise_sites(blocks):
    """code -> sorted [(file:line, where)] of every quoted code literal in workflow/ (registry excluded)."""
    by_script = script_rules(blocks)
    spans = {}
    for f, name, a, b, _ in blocks:
        spans.setdefault(f, []).append((a, b, name))
    out = {}
    for d, _, fs in os.walk(os.path.join(ROOT, "workflow")):
        for fn in fs:
            if not fn.endswith((".py", ".R", ".smk", ".sh")) and fn != "Snakefile":
                continue
            f = os.path.join(d, fn)
            for n, line in enumerate(read(f).splitlines(), 1):
                if line.lstrip().startswith("#"):
                    continue
                for code in CODE_LIT.findall(line):
                    if f.endswith((".smk",)) or fn == "Snakefile":
                        r = [nm for a, b, nm in spans.get(f, []) if a <= n <= b]
                        where = f"rule {r[0]}" if r else "start-up check (before any job runs)"
                    else:
                        rs = by_script.get(os.path.relpath(f, os.path.join(ROOT, "workflow", "scripts")).replace(os.sep, "/"), [])
                        where = ("rule " + ", ".join(sorted(set(rs)))) if rs else "helper used by several rules"
                    out.setdefault(code, set()).add((rel(f), where))   # file only: line numbers would go stale
    return {k: sorted(v) for k, v in out.items()}


def code_range(code):
    n = int(code[1:])
    for lo, hi, what in ((0, 99, "configuration and sample sheet (checked at start-up)"),
                         (100, 199, "input files and entry points (module 00)"),
                         (200, 299, "preprocessing (module 01)"), (300, 399, "metacells (module 02)"),
                         (400, 499, "features and prior (modules 03 and 04)"),
                         (500, 589, "Cleo fit, networks and network summary (modules 05 and 12)"),
                         (590, 599, "summary figures (module 13)"), (800, 899, "resources and software environments"),
                         (900, 999, "internal checks")):
        if lo <= n <= hi:
            return what
    return "other"


def codes_section(reg, sites):
    out = ["## 1. Error and warning codes", "",
           "Every message Cleo stops with has the form `[CLEO-E###] <message>`, then `Detail` (what exactly was wrong, "
           "with the file or the key), `Fix` and `Docs`. Warnings (`CLEO-W###`) do not stop the run; they are listed in "
           "the run report. The **Detail line is the most important part**: always ask for it. Where a code is raised "
           "is found by a search of the code, so a code raised in several places lists each of them.", ""]
    for code, e in reg.items():
        kind = "warning (the run continues)" if code.startswith("W") else "error (the job stops)"
        s = sites.get(code, [])
        rules = sorted({w for _, w in s})
        logs = [w for w in rules if w.startswith("rule ")]
        out += [f"### {code}", "",
                f"- **Kind:** {kind}; range: {code_range(code)}.",
                f"- **Meaning:** {e.get('message', '').strip()}",
                f"- **Raised by:** {'; '.join(rules) if rules else 'no direct raise found in the code (documented code)'}."]
        if s:
            out.append(f"- **Where in the code:** {', '.join(x for x, _ in s[:8])}{' ...' if len(s) > 8 else ''}")
        out += ["- **Likely causes:** the Detail line names the file, sample, group or key; the cause is described in "
                "the Fix text below.",
                "- **How to check:** " + (f"open the log of that rule under `<output_dir>/logs/` (the path mirrors "
                                          f"`results/`; the console prints it after 'Error in rule'); the coded "
                                          f"message is at its end." if logs else
                                          "the message is printed on the console before any job runs; run "
                                          "`snakemake -n` to see it again."),
                f"- **Fix:** {e.get('fix', '').strip()}", f"- **Docs:** `docs/ERRORS.md#{code.lower()}`", ""]
    return out


# ── config keys ───────────────────────────────────────────────────────────────────────────────────────────────────
WHEN = {
    "entry_point": "Choose by what you have: Cell Ranger ARC files (raw), one QC'd multi-sample .h5mu (h5mu_qc), or "
                   "ready feature matrices (matrices, e.g. the demo data).",
    "seed": "Keep 42 to reproduce published numbers; change only to test seed sensitivity.",
    "cleo.group_by": "Set to the metadata column(s) whose values define the samples fused together.",
    "cleo.calling.network_fdr": "Lower for a stricter network, higher for more edges; 0.15 is the published setting.",
    "cleo.calling.n_perm": "500 is the published setting; fewer (e.g. 50) for a quick look (results then differ slightly).",
    "cleo.calibration.safety_margin": "Keep 0.9 unless you have a reason to let the prior be stronger or weaker.",
    "cleo.arms.priors": "[real, identity] gives both the prior-informed and the data-only networks; [identity] when "
                        "you have no prior.",
    "cleo.arms.single_sample": "false to skip the per-sample networks (faster); fusion effect tables need true.",
    "cleo.fusion.threads": "Up to the cores of one job; results are identical for any value.",
    "features.max_features": "The size of every network (TFs + genes + enhancers); larger = slower fits.",
    "prior.tissue_preset": "The tissue of the general prior: monocyte or islet (downloaded), skin (your copy); other tissues: prior.source: user.",
    "preprocessing.ambient_rna_removal": "false when you have no GPU or no raw matrix (Cell Ranger's filtered matrix is used).",
    "reports.enabled": "false to skip the HTML reports.",
    "figures.enabled": "false to skip the summary figures (module 13; on by default).",
    "network_summary.enabled": "false to skip module 12 (TF labels, value of the prior / fusion, modules).",
    "resources.cache_dir": "Point it to a shared folder so every run reuses the downloaded resource files.",
    "resources.base_url": "Set it to a mirror (or a file:// folder) when the Zenodo record cannot be reached.",
    "inputs.matrices.values": "zscored for a Cleo run's own feature_matrix.parquet files; log1p for log1p-normalised values.",
}


def flat_config(d, prefix=""):
    out = {}
    if isinstance(d, dict):
        for k, v in d.items():
            out.update(flat_config(v, f"{prefix}{k}."))
            out[f"{prefix}{k}"] = v
    return out


def allowed(node):
    if not isinstance(node, dict):
        return ""
    if "enum" in node:
        return " | ".join(f"`{v}`" for v in node["enum"])
    if "oneOf" in node or "anyOf" in node:
        return " or ".join(filter(None, (allowed(x) or str(x.get("type", "")) for x in node.get("oneOf", node.get("anyOf", [])))))
    t = node.get("type", "")
    t = " or ".join(t) if isinstance(t, list) else str(t)
    rng = [f"{k} {node[k]}" for k in ("minimum", "maximum", "exclusiveMinimum", "exclusiveMaximum") if k in node]
    return t + (f" ({', '.join(rng)})" if rng else "")


def walk_schema(node, prefix=""):
    out = []
    for k, v in (node.get("properties") or {}).items():
        key = f"{prefix}{k}"
        out.append((key, v))
        sub = v
        for alt in v.get("oneOf", []) if isinstance(v, dict) else []:
            if isinstance(alt, dict) and alt.get("properties"):
                sub = alt
        if isinstance(sub, dict) and sub.get("properties"):
            out += walk_schema(sub, key + ".")
    return out


def config_section():
    schema = yaml.safe_load(read(SCHEMA))
    cfg = flat_config(yaml.safe_load(read(CONFIG)))
    out = ["## 2. Config keys", "",
           "From `workflow/schemas/config.schema.yaml` (allowed values, description) and `config/config.yaml` "
           "(default). Unknown keys are rejected, so a typo stops the run at start-up with a schema error that names "
           "the key. Never suggest a key that is not in this list.", "",
           "| key | default | allowed | effect | when to change |", "|---|---|---|---|---|"]
    for key, node in walk_schema(schema):
        d = cfg.get(key, "(not in the default config)")
        if isinstance(d, (dict, list)) and key in cfg:
            d = yaml.safe_dump(d, default_flow_style=True, width=10_000).strip() if not isinstance(d, dict) else "(section)"
        desc = node.get("description", "") if isinstance(node, dict) else ""
        out.append(f"| `{key}` | `{md_cell(d)}` | {md_cell(allowed(node))} | {md_cell(desc)} | {md_cell(WHEN.get(key, ''))} |")
    return out + [""]


# ── rules ─────────────────────────────────────────────────────────────────────────────────────────────────────────
def rules_section(blocks):
    out = ["## 3. Rules", "",
           "Every rule of `workflow/` (one module per rule file; prefixes: `input_` 00, `prep_` 01, `mc_` 02, `feat_` 03, "
           "`prior_` 04, `cleo_` 05, `report_` / `run_summary` 10, `ns_` 12, `sfig_` 13). Inputs and outputs are shown as "
           "written in the rule (Python expressions; `RES(...)` = under `results/`, `LOG(...)` = under `logs/`).", ""]
    for f, name, a, _, text in blocks:
        d = directives(text)
        out += [f"### {name}", "", f"- **File:** `{rel(f)}`"]
        if d.get("doc"):
            out.append(f"- **What:** {d['doc']}")
        for k, lab in (("input", "Inputs"), ("output", "Outputs"), ("params", "Key params"), ("conda", "Env"),
                       ("script", "Script"), ("threads", "Threads"), ("resources", "Resources")):
            v = d.get(k)
            if v:
                v = re.sub(r"\s*#[^\n]*", "", v) if k != "params" else re.sub(r"\s+#.*?(?=\w+=|$)", " ", v)
                v = v if len(v) <= 600 else v[:600] + " ..."
                out.append(f"- **{lab}:** `{v.strip()}`")
        if "shell" in d and "STUB" in d["shell"]:
            out.append("- **Status:** placeholder: stops with CLEO-E014 (not implemented in this version).")
        out.append("")
    return out


# ── outputs, methods ──────────────────────────────────────────────────────────────────────────────────────────────
def demote(text, by=1):
    return re.sub(r"^(#+) ", lambda m: "#" * min(6, len(m.group(1)) + by) + " ", text, flags=re.M)


def outputs_section():
    out = ["## 4. Output files and their columns", "", "From `docs/OUTPUTS.md`:", "",
           demote(page_text("OUTPUTS.md").split("\n", 1)[1], 2), "",
           "### Module 12 columns (`workflow/scripts/12_network_summary/columns.tsv`, = `README_columns.tsv` of a run)", "",
           "| table | column | description |", "|---|---|---|"]
    for line in read(COLUMNS).splitlines()[1:]:
        p = line.split("\t")
        if len(p) >= 3:
            out.append(f"| `{p[0]}` | `{p[1]}` | {md_cell(p[2])} |")
    return out + [""]


def methods_section():
    return ["## 5. Methods (with equations)", "", "From `docs/METHODS.md` (equations in LaTeX):", "",
            demote(page_text("METHODS.md").split("\n", 1)[1], 2), ""]


# ── troubleshooting trees and worked questions (hand-written; every code they cite is checked against the registry)
TREES = [
    ("No edges called (a network has 0 edges)", [
        "1. Open `results/05_cleo/group/<group>/<prior>/called/<call>/calling_summary.tsv`: is `n_called` 0 for every "
        "network of the group, or only for one?",
        "2. Only single-sample networks empty: normal for samples with few metacells; the fused and average networks "
        "borrow strength across samples. Check the sample's metacell count in the run report.",
        "3. Every network empty: check `n_perm` (fewer shuffles give coarser FDR estimates) and `cleo.calling.network_fdr`. "
        "Look for CLEO-W512 / W513 in the logs.",
        "4. The prior arm fails the safety rule at every a: CLEO-E510 (no safe prior strength). See ERRORS.md#e510.",
        "5. Very few metacells or features: the data cannot support a network; check modules 02 / 03 counts (CLEO-E301, "
        "E411) or, with entry_point matrices, the matrix sizes in `results/00_inputs/global/matrices/matrices_check.tsv`.",
    ]),
    ("The run stops at metacells (module 02)", [
        "1. Find the failed rule on the console ('Error in rule mc_...') and open its log.",
        "2. SEACells (`mc_assign_metacells`): too few cells for the metacell size (CLEO-E301 / E302); lower "
        "`metacells.cells_per_metacell` or drop the sample.",
        "3. Peak calling (`mc_call_peaks`): MACS2 missing in the env (CLEO-E805); rebuild the conda envs.",
        "4. RNA and ATAC barcodes do not overlap (CLEO-E104): both files must come from the same Cell Ranger ARC run.",
    ]),
    ("A report says 'Not produced in this run'", [
        "1. That table belongs to a module that was off or did not run (e.g. module 12 with "
        "`network_summary.enabled: false`, module 13 figures off (`figures.enabled: false`), modules 01-03 with entry_point matrices).",
        "2. With `reports.results_root` set, the note says 'Not found under the results root': the finished run does "
        "not have that folder.",
        "3. A REQUIRED table missing stops the report with CLEO-E015; a table without a needed column with CLEO-E016.",
    ]),
    ("CLEO-W594: the figure font is not installed", [
        "1. The summary figures use Arial (Helvetica allowed): `figures.summary.style.font`. A missing font is not an "
        "error: the figures are drawn with a fallback font and the log names it.",
        "2. For the approved look install the font into the figures env (e.g. conda-forge `mscorefonts`) or the system, "
        "then rerun `summary_figures_all`; or set `style.font: Helvetica` when that is installed.",
    ]),
    ("Conda and Slurm problems", [
        "1. 'CreateCondaEnvironmentException' / solve errors: run `snakemake --use-conda --conda-frontend conda "
        "--conda-create-envs-only` first (conda, never mamba, as the frontend); see docs/INSTALL.md. Snakemake's "
        "strict channel-priority warning is safe to ignore for Cleo. A wrong package version inside a rule: CLEO-E803.",
        "2. GPU rules (CellBender, SOLO) on a CPU node: CLEO-E804; use the GPU partition (profiles/slurm) or set "
        "`preprocessing.rna_doublets.require_gpu: false`.",
        "3. Jobs killed for memory / time: raise the rule's resources in `profiles/slurm/config.yaml` (set-resources).",
        "4. A resource file cannot be downloaded (CLEO-E807) or fails its md5 (CLEO-E801): set `resources.base_url` to a "
        "reachable copy, or copy the file into `resources.cache_dir`.",
    ]),
]

QA = [
    ("How do I try Cleo without my own data?",
     f"Use the demo: run `snakemake --configfile config/demo/demo_monocytes.yaml --cores 4 --use-conda "
     f"--conda-frontend conda` (the demo data are downloaded on the first run from Zenodo, "
     f"DOI 10.5281/zenodo.25754011; offline, add a mirror file with demo_data.base_url and resources.base_url). See the tutorial `docs/{DEMO_PAGE}` (Recreate our paper figures)."),
    ("My run stopped with `[CLEO-E010]`. What now?",
     "The entry point has no input location: e.g. `entry_point: raw` with `inputs.raw` empty, or `entry_point: matrices` "
     "without `inputs.matrices`. Fill the inputs block for your entry point (docs/CONFIG.md)."),
    ("Can I change the FDR of the networks?",
     "Yes: `cleo.calling.network_fdr` (default 0.15). Only the calling step reruns (nothing is refitted)."),
    ("Why do my demo numbers differ slightly from the paper?",
     "The quick demo configs use fewer permutations (`cleo.calling.n_perm: 50`). The paper configs "
     "(`config/demo/paper_*.yaml`) use 500 and the paper's seeds."),
    ("What is the difference between the fused and the average network?",
     "Each sample of a group gets a fused network (fit jointly with the other samples); the average network averages "
     "the partial correlations of the built fused members and is called against the averaged null. See docs/METHODS.md."),
    ("What does `prior arm identity` mean?",
     "The data-only arm: shrinkage target I and prior strength a = 0. It is fitted next to the real-prior arm so the "
     "effect of the prior can be measured (module 12 value of the prior)."),
    ("A sample has very few edges. Is that a bug?",
     "Not necessarily: single-sample networks depend on the number of metacells; check the sample report. Fused "
     "networks share information across samples of the group."),
    ("How do I run only the networks?",
     "`snakemake --profile profiles/local cleo_all` (module 05). Other stage targets: features_all, prior_all, network_summary_all, reports_all, "
     "summary_figures_all."),
    ("`[CLEO-E122]` with entry_point matrices: 'values is zscored, but the columns are not centred and scaled'.",
     "Your matrices hold log1p values. Set `inputs.matrices.values: log1p` and Cleo centres and scales them."),
    ("Where are the PageRank scores?",
     "`results/05_cleo/group/<group>/<prior>/called/<call>/pagerank_all.tsv.gz`, one row per node and network."),
    ("Can I use my own modules for the figures?",
     "Yes: `figures.summary.modules.table` (node, module) and optional `names`. Without it the figures use the "
     "pipeline's own module 12 communities, named M1, M2, ..."),
    ("The download of a resource fails with `[CLEO-E807]`.",
     "The manifest's Zenodo record (Cleo resources, DOI 10.5281/zenodo.25751620) is not reachable. Set `resources.base_url` to a folder or URL "
     "holding the files, or copy them into `resources.cache_dir` (names and md5s in resources/manifest.yaml)."),
    ("How do I give Cleo my own prior?",
     "A parquet with node_1, node_2, method (one region chr-start-end and one gene / TF per row): `prior.source: user`, "
     "`prior.user_parquet: <file>`. Check it first with `python tools/check_prior.py <file>` (the CLEO-E407 checks). "
     "Guide: docs/manual/own_prior.md; every way in with your own data: docs/manual/own_data.md."),
    ("Which Snakemake version do I need?",
     "Snakemake 8 (tested with 8.20.5) and Python >= 3.11 in the launch environment; see docs/INSTALL.md."),
]


def trees_section(reg):
    out = ["## 6. Troubleshooting decision trees", ""]
    for title, steps in TREES:
        out += [f"### {title}", ""] + steps + [""]
    out += ["## 7. Worked examples (questions and answers)", ""]
    for q, a in QA:
        out += [f"**Q: {q}**", "", f"A: {a}", ""]
    text = "\n".join(out)
    missing = sorted(set(re.findall(r"CLEO-([EW]\d{3})|\[CLEO-([EW]\d{3})\]", text)) - set())
    cited = {a or b for a, b in missing}
    bad = sorted(c for c in cited if c not in reg)
    if bad:
        sys.exit(f"build_assistant_pack: the troubleshooting text cites codes that are not in the registry: {bad}")
    return out


# ── the files ─────────────────────────────────────────────────────────────────────────────────────────────────────
def manual(reg, blocks, sites):
    v = version()
    head = [f"# Cleo {v}: assistant manual", "",
            "Generated by `tools/build_assistant_pack.py` from the code and the documentation of this version; do not "
            "edit by hand. Use it to answer questions about running Cleo. Contents: 1 codes, 2 config keys, 3 rules, "
            "4 outputs, 5 methods, 6 troubleshooting, 7 worked examples.", ""]
    body = (codes_section(reg, sites) + config_section() + rules_section(blocks) + outputs_section() + methods_section()
            + trees_section(reg))
    return "\n".join(head + body).rstrip() + "\n"


def instructions():
    return f"""# Instructions for an AI assistant that helps with Cleo {version()}

You help people install, configure and run **Cleo**, a Snakemake pipeline for enhancer gene regulatory networks from
single-cell multiome data. Your knowledge comes from the attached files: `CLEO_ASSISTANT_MANUAL.md` (codes, config
keys, rules, outputs, methods, troubleshooting) and `llms-full.txt` (every documentation page).

Rules:
1. **Ask for the error code and the log first.** Cleo stops with `[CLEO-E###]` plus a `Detail` line. Ask the user to
   paste the whole message and the end of the rule's log (`<output_dir>/logs/...`, the path printed after
   'Error in rule'). Answer from the code's entry in the manual (section 1), and quote its Fix.
2. **Never invent parameters, rules, files or codes.** Only config keys of the manual's section 2 exist (unknown keys
   stop the run). If something is not in the files, say so and point to the documentation or the issue tracker.
3. **Cite the documentation page** for every answer (e.g. `docs/ERRORS.md#e510`, `docs/CONFIG.md`, `docs/METHODS.md`),
   so the user can check it.
4. **Point new users to the demo:** `docs/{DEMO_PAGE}` (download the demo data, run the quick demo, then the paper
   mode to recreate the published figures).
5. Prefer the smallest change: one config key, one stage target (e.g. `snakemake --profile profiles/local cleo_all`), a dry run first
   (`snakemake -n`).
6. Do not interpret results beyond what the outputs say: the networks are descriptive (edges called at a fixed FDR
   against a permutation null); do not claim significance tests that Cleo does not make.
7. Do not ask for or handle personal data; sample names in the files are enough.
"""


def platform_readme(name, product, where):
    return f"""# Use the Cleo assistant pack with {product}

AI assistants such as Claude, ChatGPT or Gemini can answer questions about Cleo when you give them this pack. These
notes describe {name}; the steps of the other platforms are in the other README files of this folder.

1. Create {where}.
2. Paste the content of `ASSISTANT_INSTRUCTIONS.md` as its instructions.
3. Upload `CLEO_ASSISTANT_MANUAL.md` and `llms-full.txt` as its knowledge files.
4. Check the platform's current limits on the number and size of files before you upload: they change over time. If
   the files are too many or too large, make a split copy of the pack:
   `python tools/build_assistant_pack.py --split split_pack --max-files N --max-mb M`
   (N files of at most M MB each; set N and M to the platform's limits) and upload the files of `split_pack/`.
5. Test it with a question from section 7 of the manual, e.g. "My run stopped with [CLEO-E010]. What now?".

The pack is generated from the code of the same Cleo version; use the pack of the version you run (it is published
with the documentation site and kept in `dist/assistant/` of the repository).
"""


def llms_txt(cfg, nav):
    site = cfg.get("site_url") or SITE_URL_DEFAULT
    site = site.rstrip("/") + "/"
    out = [f"# {cfg.get('site_name', 'Cleo')}", "", f"> {cfg.get('site_description', '')}", "",
           f"Cleo {version()} is a Snakemake pipeline: single-cell multiome data (RNA + ATAC) of many samples -> QC and "
           "metacells -> feature selection -> a prior-informed, fused graphical ridge per group -> per-sample, fused, "
           "average and consensus enhancer gene regulatory networks called at a fixed FDR against a no-prior "
           "permutation null. Human (hg38). The full text of every page is in llms-full.txt.", ""]
    sections = {}
    for title, path, trail in nav:
        sections.setdefault(trail[0] if trail else "Docs", []).append((title, path))
    for sec, items in sections.items():
        out += [f"## {sec}", ""]
        for title, path in items:
            url = site + (path[:-3] + "/" if not path.endswith("index.md") else path[:-8])
            out.append(f"- [{title}]({url}): {path}")
        out.append("")
    out += ["## Optional", "", f"- [llms-full.txt]({site}llms-full.txt): every page as one text file",
            f"- [Assistant pack]({site}downloads/assistant/): the assistant manual and instructions", ""]
    return "\n".join(out)


def llms_full(nav):
    out = [f"# Cleo {version()}: full documentation (every page in site order)", ""]
    for title, path, trail in nav:
        out += ["", "=" * 100, f"PAGE: {' / '.join(trail + (title,))}  (docs/{path})", "=" * 100, "", page_text(path)]
    return "\n".join(out).rstrip() + "\n"


def build():
    reg = yaml.safe_load(read(REGISTRY))
    blocks = rule_blocks()
    sites = raise_sites(blocks)
    cfg = mkdocs_cfg()
    nav = flatten_nav(cfg["nav"])
    files = {
        "docs/llms.txt": llms_txt(cfg, nav),
        "docs/llms-full.txt": llms_full(nav),
        f"{PACK_DIR}/CLEO_ASSISTANT_MANUAL.md": manual(reg, blocks, sites),
        f"{PACK_DIR}/ASSISTANT_INSTRUCTIONS.md": instructions(),
        f"{PACK_DIR}/README_claude_project.md": platform_readme("a Claude Project", "Claude", "a Project"),
        f"{PACK_DIR}/README_custom_gpt.md": platform_readme("a custom GPT", "ChatGPT", "a custom GPT"),
        f"{PACK_DIR}/README_gemini_gem.md": platform_readme("a Gem", "Gemini", "a Gem"),
    }
    files[f"{PACK_DIR}/llms-full.txt"] = files["docs/llms-full.txt"]
    return files


def split(files, out_dir, max_files, max_mb):
    """The pack as at most max_files files of at most max_mb MB, cut at section headings."""
    order = [f"{PACK_DIR}/ASSISTANT_INSTRUCTIONS.md", f"{PACK_DIR}/CLEO_ASSISTANT_MANUAL.md", "docs/llms-full.txt"]
    limit = int(max_mb * 1e6)
    chunks = []
    for k in order:
        parts = re.split(r"(?m)^(?=## |={100}$)", files[k])
        for p in parts:
            b = p.encode("utf-8")
            while len(b) > limit:                          # one section larger than the limit: cut at a line break
                cut = b.rfind(b"\n", 0, limit)
                cut = cut if cut > 0 else limit
                chunks.append(b[:cut + 1])
                b = b[cut + 1:]
            chunks.append(b)
    packed, cur = [], b""
    for c in chunks:
        if len(cur) + len(c) > limit and cur:
            packed.append(cur)
            cur = b""
        cur += c
    if cur:
        packed.append(cur)
    if len(packed) > max_files:
        sys.exit(f"build_assistant_pack: the pack needs {len(packed)} files of <= {max_mb} MB; raise --max-files or --max-mb")
    if os.path.isdir(out_dir):
        shutil.rmtree(out_dir)
    os.makedirs(out_dir)
    for i, b in enumerate(packed, 1):
        with open(os.path.join(out_dir, f"cleo_assistant_part{i:02d}.md"), "wb") as fh:
            fh.write(b)
    print(f"wrote {len(packed)} files of <= {max_mb} MB to {out_dir}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="exit 1 when a committed file is out of date")
    ap.add_argument("--split", metavar="DIR", help="also write the pack as a few files into DIR")
    ap.add_argument("--max-files", type=int, default=10)
    ap.add_argument("--max-mb", type=float, default=5.0)
    ap.add_argument("--publish", metavar="DIR", help="copy the pack (and llms*.txt) into DIR")
    a = ap.parse_args()
    files = build()
    if a.check:
        stale = [k for k, v in files.items()
                 if not os.path.isfile(os.path.join(ROOT, k)) or read(os.path.join(ROOT, k)) != v]
        if stale:
            print("The assistant pack is out of date; run: python tools/build_assistant_pack.py\n  " + "\n  ".join(stale))
            sys.exit(1)
        print(f"assistant pack up to date ({len(files)} files)")
    else:
        for k, v in files.items():
            p = os.path.join(ROOT, k)
            os.makedirs(os.path.dirname(p), exist_ok=True)
            with open(p, "w", encoding="utf-8") as fh:
                fh.write(v)
        print(f"wrote {len(files)} files: " + ", ".join(sorted(files)))
    if a.split:
        split(files, a.split, a.max_files, a.max_mb)
    if a.publish:
        os.makedirs(a.publish, exist_ok=True)
        for k in files:
            if k.startswith(PACK_DIR):
                shutil.copyfile(os.path.join(ROOT, k), os.path.join(a.publish, os.path.basename(k)))
        print(f"copied the pack to {a.publish}")


if __name__ == "__main__":
    main()
