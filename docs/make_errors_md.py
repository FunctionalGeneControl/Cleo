"""Write docs/ERRORS.md from the error registry and a scan of the code.

Run from the repository root:  python docs/make_errors_md.py
Every CLEO-Exxx / CLEO-Wxxx code comes from workflow/scripts/common/error_registry.yaml (message + fix). The
"Raised in" line lists the files under workflow/ that name the code (a plain text search, so a file that only
mentions a code in a comment is listed too).
"""
import os
import re

import yaml

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REGISTRY = os.path.join(ROOT, "workflow", "scripts", "common", "error_registry.yaml")
OUT = os.path.join(ROOT, "docs", "ERRORS.md")


def md_text(text):
    """Escape < and > outside `code` spans, so that placeholders such as <sample> show as text (not as HTML tags)."""
    parts = re.split(r"(`+[^`]*`+)", text)
    return "".join(p if p.startswith("`") else p.replace("<", "&lt;").replace(">", "&gt;") for p in parts)
SECTIONS = [("0", "Config and sample sheet"), ("1", "Inputs and entry points"), ("2", "Preprocessing (module 01)"),
            ("3", "Metacells (module 02)"), ("4", "Features and prior (modules 03, 04)"),
            ("5", "Cleo fit, networks, summaries and summary figures (modules 05, 12, 13)"), ("8", "Resources and environments"),
            ("9", "Internal checks")]


def users(codes):
    found = {c: set() for c in codes}
    for d, _, files in os.walk(os.path.join(ROOT, "workflow")):
        for f in files:
            p = os.path.join(d, f)
            if p == REGISTRY or not (f.endswith((".R", ".py", ".smk")) or f == "Snakefile"):
                continue
            text = open(p, errors="ignore").read()
            for c in codes:
                if re.search(r"(?<![A-Za-z0-9])%s(?![0-9])" % c, text):
                    found[c].add(os.path.relpath(p, ROOT))
    return found


def main():
    reg = yaml.safe_load(open(REGISTRY))
    where = users(list(reg))
    lines = ["# Error and warning codes", "",
             "Every deliberate stop in Cleo prints a coded message in the rule's log (and on the console):", "",
             "```", "[CLEO-E211] <what went wrong>", "  Detail : <the sample and the numbers involved>",
             "  Fix    : <what to do>", "  Docs   : docs/ERRORS.md#e211", "```", "",
             "An **E** code stops the run. A **W** code is a warning: the run goes on, but read it (the run summary,",
             "`snakemake --profile profiles/local run_summary_all --forcerun report_run_summary`, lists every code found in",
             "the logs).", "",
             "This page is written by `python docs/make_errors_md.py` from `workflow/scripts/common/error_registry.yaml`",
             "(message and fix) and a text search of `workflow/` (\"Raised in\"). A code with no file under \"Raised in\"",
             "is registered but not raised by any v0.1.0 code.", ""]
    for digit, title in SECTIONS:
        codes = sorted((c for c in reg if c[1] == digit), key=lambda c: (int(c[1:]), c[0]))
        if not codes:
            continue
        lines += [f"## {title}", ""]
        for c in codes:
            e = reg[c]
            lines += [f'### CLEO-{c} <a id="{c.lower()}"></a>', "", f"**{md_text(e['message'])}**", "", f"Fix: {md_text(e['fix'])}", ""]
            files = sorted(where[c])
            lines += [("Raised in: " + ", ".join(f"`{f}`" for f in files)) if files else "Raised in: (not raised in v0.1.0)", ""]
    open(OUT, "w").write("\n".join(lines).rstrip() + "\n")
    print(f"wrote {OUT}: {len(reg)} codes")


if __name__ == "__main__":
    main()
