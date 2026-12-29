"""Shared helpers of the module 10 report scripts (report_sample.py, report_group.py, report_run.py).

Reading: every file is read from the results root (reports.results_root, default this run's results/). A REQUIRED file
that is missing or empty stops the report with CLEO-E015; a table that cannot be read, or lacks a column the report
needs, stops it with CLEO-E016. An OPTIONAL file that is missing gives a "not produced in this run" note instead.
Writing: one self-contained HTML page (inline CSS, images embedded as base64; no JavaScript, no web fonts, no CDN).
Nothing here computes new results: the tables are shown as the pipeline wrote them (rounded for display only).
"""
import base64
import datetime
import glob
import html
import math
import os
import re
import sys
import urllib.parse

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "common"))
sys.path.insert(0, HERE)

import pandas as pd  # noqa: E402
import yaml  # noqa: E402

import cleo_tables as CT  # noqa: E402
from cleo_errors import cleo_fail  # noqa: E402

E = html.escape
FONT = "Arial,Helvetica,sans-serif"

# Colours: the Cleo palette (ivory pages, ink text, deep-gold links, yellow accents; dark: ink pages, ivory text, yellow
# links); the sequential blues (--st1..--st6) of the run summary stay for data marks.
CSS = """
:root{color-scheme:light;--page:#fdfbf7;--surface:#ffffff;--ink:#141416;--ink2:#4a4a4f;--muted:#86827a;
--grid:#ebe5d8;--axis:#d6cdb9;--border:rgba(168,111,12,.22);--s1:#8a5a00;--accent:#ffad29;--crit:#d03b3b;--warnbg:#fff4dc;--flagbg:#fdecea;
--st1:#86b6ef;--st2:#5598e7;--st3:#2a78d6;--st4:#1c5cab;--st5:#104281;--st6:#0d366b}
@media (prefers-color-scheme:dark){:root:has(#cleo-t-auto:checked){color-scheme:dark;--page:#141416;--surface:#1c1c1f;
--ink:#f7f3ea;--ink2:#cfc9bc;--muted:#8f8a80;--grid:#2c2c30;--axis:#3a3a3f;--border:rgba(255,173,41,.18);--s1:#ffad29;
--crit:#e66767;--warnbg:#3a2f12;--flagbg:#3b1d1d;--st1:#184f95;--st2:#256abf;--st3:#3987e5;--st4:#6da7ec;--st5:#9ec5f4;
--st6:#cde2fb;--hero:#1c1c1f;--motif:.08}}
:root:has(#cleo-t-dark:checked){color-scheme:dark;--page:#141416;--surface:#1c1c1f;
--ink:#f7f3ea;--ink2:#cfc9bc;--muted:#8f8a80;--grid:#2c2c30;--axis:#3a3a3f;--border:rgba(255,173,41,.18);--s1:#ffad29;
--crit:#e66767;--warnbg:#3a2f12;--flagbg:#3b1d1d;--st1:#184f95;--st2:#256abf;--st3:#3987e5;--st4:#6da7ec;--st5:#9ec5f4;
--st6:#cde2fb;--hero:#1c1c1f;--motif:.08}
:root{--hero:#f7f3ea;--motif:.05}
*{box-sizing:border-box}
body{margin:0;background:var(--page);color:var(--ink);font:14px/1.45 FONT}
main{max-width:1180px;margin:0 auto;padding:24px 16px 64px}
h1{font-size:24px;margin:0 0 4px}h2{font-size:19px;margin:36px 0 8px;padding-top:10px;border-top:1px solid var(--grid)}
h3{font-size:15px;margin:20px 0 6px}
p,li{color:var(--ink2);max-width:90ch}.sub{color:var(--ink2);margin:0 0 16px}
nav.toc{background:var(--surface);border:1px solid var(--border);border-radius:8px;padding:8px 14px;margin:12px 0}
nav.toc a{margin-right:14px;white-space:nowrap;color:var(--s1)}
a{color:var(--s1)}
.tiles{display:flex;flex-wrap:wrap;gap:10px;margin:10px 0}.tile{background:var(--surface);border:1px solid var(--border);
border-radius:8px;padding:8px 12px;min-width:150px}.tile b{display:block;font-size:20px;color:var(--ink)}
.tile span{color:var(--ink2);font-size:12px}
.scroll{overflow-x:auto;border:1px solid var(--border);border-radius:8px;background:var(--surface);margin:6px 0 4px}
table{border-collapse:collapse;font-size:13px;width:100%}
th,td{padding:4px 8px;text-align:right;white-space:nowrap;border-bottom:1px solid var(--grid);font-variant-numeric:tabular-nums}
th{color:var(--ink2);font-weight:600;background:var(--surface);vertical-align:bottom}
th.grp{text-align:center;border-bottom:2px solid var(--axis)}
td.l,th.l{text-align:left}td.wrap{white-space:normal;min-width:260px;text-align:left}
table.trace td:first-child,table.trace th:first-child{position:sticky;left:0;background:var(--surface);text-align:left;z-index:1}
.na{color:var(--muted);font-style:italic}.off{color:var(--muted)}.bad{color:var(--crit);font-weight:600}
td.flag{background:var(--flagbg)}
ul.flags{padding-left:20px}ul.flags li{color:var(--ink);margin:3px 0}
.missing{background:var(--warnbg);border-radius:8px;padding:8px 12px;color:var(--ink)}
.warn{background:var(--warnbg);border-radius:8px;padding:8px 12px}
.src{font-size:12px;color:var(--muted);margin:2px 0 10px}
figure{margin:14px 0;background:#fff;border:1px solid var(--border);border-radius:8px;padding:10px}
figure img{max-width:100%;height:auto;display:block;margin:0 auto}
figcaption{color:#52514e;font-size:13px;margin-top:6px;white-space:pre-wrap}
details{margin:4px 0}summary{cursor:pointer;color:var(--ink)}
pre{background:var(--surface);border:1px solid var(--border);border-radius:8px;padding:10px;overflow-x:auto;font-size:12px}
code{font-size:12px}
.t-TF{color:var(--st5);font-weight:600}.t-Enhancer{color:var(--muted)}
.sid{color:var(--muted);font-size:11px;font-weight:400}
.theme-radio{position:absolute;opacity:0;pointer-events:none}
.hero{position:relative;overflow:hidden;border-radius:14px;background:var(--hero);padding:18px 20px 16px;margin:0 0 18px;
border-bottom:3px solid var(--accent)}
.hero .motif{position:absolute;left:-20%;top:-60%;width:140%;height:220%;opacity:var(--motif);pointer-events:none;
transform:rotate(-8deg)}
.hero>*{position:relative}.hero h1{margin:6px 0 2px}.hero .sub{margin:0}
.brandbar{display:flex;align-items:center;gap:12px}
.brandbar svg{height:34px;width:auto}.brandbar .logo-dark{display:none}
.brandbar span.kind{color:var(--ink2);font-size:12px;letter-spacing:.04em;text-transform:uppercase}
.themes{margin-left:auto;display:flex;gap:2px;border:1px solid var(--border);border-radius:20px;padding:2px;background:var(--page)}
.themes label{cursor:pointer;font-size:12px;padding:2px 10px;border-radius:16px;color:var(--ink2)}
:root:has(#cleo-t-auto:checked) label[for=cleo-t-auto],:root:has(#cleo-t-light:checked) label[for=cleo-t-light],
:root:has(#cleo-t-dark:checked) label[for=cleo-t-dark]{background:var(--accent);color:#141416}
@media (prefers-color-scheme:dark){:root:has(#cleo-t-auto:checked) .brandbar .logo-light{display:none}
:root:has(#cleo-t-auto:checked) .brandbar .logo-dark{display:inline}}
:root:has(#cleo-t-dark:checked) .brandbar .logo-light{display:none}:root:has(#cleo-t-dark:checked) .brandbar .logo-dark{display:inline}
""".replace("FONT", FONT)


def _hero_motif():
    """The emblem tiled behind the report title, as inline SVG (<use> of one symbol: no url(), nothing loaded)."""
    import re as _re
    svg = open(os.path.join(HERE, "assets", "cleo_emblem_gold.svg")).read()
    inner = _re.sub(r"^.*?<title>.*?</title>|</svg>\s*$", "", svg, flags=_re.S)
    uses = "".join(f'<use href="#cleo-em" x="{x * 200 + (100 if y % 2 else 0)}" y="{y * 200}"/>'
                   for y in range(4) for x in range(-1, 9))
    return ('<svg class="motif" viewBox="0 0 1600 800" preserveAspectRatio="xMidYMid slice" aria-hidden="true">'
            f'<defs><symbol id="cleo-em" viewBox="0 0 512 512" width="200" height="200">{inner}</symbol></defs>'
            f"{uses}</svg>")


HERO_MOTIF = _hero_motif()

# ── sample display names ────────────────────────────────────────────────────────────────────────────────────────────
# Sample IDs are shown by their display name (figures.summary.sample_labels / sample_label_pattern, else
# reports.sample_labels) with the ID in a small grey "(id)". Text carries the ID between two private marks, so it
# survives html.escape; page() turns the marks into the grey span.
SAMPLE_LABELS = {}
_ID_OPEN, _ID_CLOSE = "\x00", "\x01"


def set_sample_labels(labels):
    SAMPLE_LABELS.clear()
    SAMPLE_LABELS.update({str(k): str(v) for k, v in (labels or {}).items() if str(v) and str(v) != str(k)})


def sname(s):
    """Text of a sample name: '<display name>' + the marked ID when a display name is set, else the ID."""
    s = str(s)
    return f"{SAMPLE_LABELS[s]}{_ID_OPEN}{s}{_ID_CLOSE}" if s in SAMPLE_LABELS else s


def _ids_to_html(text):
    return re.sub(f"{_ID_OPEN}([^{_ID_CLOSE}]*){_ID_CLOSE}", r' <span class="sid">(\1)</span>', text)


def _ids_to_text(text):
    return re.sub(f"{_ID_OPEN}([^{_ID_CLOSE}]*){_ID_CLOSE}", r" (\1)", text)


# ── paths and reading ────────────────────────────────────────────────────────────────────────────────────────────────
class Reader:
    """Reads files under the results root and keeps the list of files it used (shown at the end of each page)."""

    def __init__(self, root, log):
        self.root = root
        self.log = log
        self.used = []
        self.missing = []

    def path(self, rel):
        return os.path.join(self.root, rel)

    def has(self, rel):
        p = self.path(rel)
        return os.path.isfile(p) and os.path.getsize(p) > 0

    def require(self, rels, what):
        """Stop with CLEO-E015 if any required file is missing or empty."""
        bad = [self.path(r) for r in rels if not self.has(r)]
        if bad:
            cleo_fail("E015", f"{what}: {len(bad)} required file(s) missing or empty, e.g. {bad[:3]} "
                              f"(results root: {self.root})")

    def table(self, rel, cols=(), required=False):
        """A Cleo table (CLEO empty-table line skipped) or None when missing and not required. A W561 not-built stub
        returns an empty table with the attribute stub (its first line). cols: columns the report needs (CLEO-E016)."""
        p = self.path(rel)
        if not self.has(rel):
            if required:
                cleo_fail("E015", f"required table missing or empty: {p}")
            self.missing.append(rel)
            return None
        try:
            if CT.is_network_stub(p):
                df = pd.DataFrame()
                df.attrs["stub"] = CT.stub_line(p)
                self.used.append(rel)
                return df
            df = CT.read_table(p)
        except Exception as e:  # noqa: BLE001  (any reader failure is reported with its file)
            cleo_fail("E016", f"{p}: cannot be read as a tab-separated table ({type(e).__name__}: {e})")
        miss = [c for c in cols if c not in df.columns]
        if miss:
            cleo_fail("E016", f"{p}: lacks the column(s) {miss} (has {list(df.columns)[:30]})")
        self.used.append(rel)
        self.log.info(f"read {rel}: {len(df)} rows")
        return df

    def yaml(self, rel, keys=(), required=False):
        p = self.path(rel)
        if not self.has(rel):
            if required:
                cleo_fail("E015", f"required file missing or empty: {p}")
            self.missing.append(rel)
            return None
        try:
            with open(p) as fh:
                d = yaml.safe_load(fh)
        except Exception as e:  # noqa: BLE001
            cleo_fail("E016", f"{p}: cannot be read as YAML ({type(e).__name__}: {e})")
        if not isinstance(d, dict):
            cleo_fail("E016", f"{p}: not a YAML mapping")
        miss = [k for k in keys if k not in d]
        if miss:
            cleo_fail("E016", f"{p}: lacks the key(s) {miss}")
        self.used.append(rel)
        return d


# ── formatting ───────────────────────────────────────────────────────────────────────────────────────────────────────
def is_na(v):
    if v is None:
        return True
    try:
        return bool(pd.isna(v))
    except (TypeError, ValueError):
        return False


def fmt(v, digits=4):
    """Display only: integers with thousands separators, other numbers to `digits` significant digits."""
    if is_na(v):
        return '<span class="na">NA</span>'
    if isinstance(v, bool) or type(v).__name__ == "bool_":
        return "yes" if v else "no"
    if isinstance(v, str):
        if v.upper() in ("TRUE", "FALSE"):
            return "yes" if v.upper() == "TRUE" else "no"
        return E(v)
    try:
        x = float(v)
    except (TypeError, ValueError):
        return E(str(v))
    if math.isinf(x):
        return "Inf" if x > 0 else "-Inf"
    if x.is_integer() and abs(x) < 1e15:
        return f"{int(x):,}"
    if abs(x) >= 1000:
        return f"{x:,.1f}"
    return f"{x:.{digits}g}"


def table(df, cols=None, labels=None, left=(), tips=None, max_rows=None):
    """HTML table of a DataFrame (cols in order; labels = header text; left = left-aligned columns)."""
    if df is None or not len(df):
        return '<p class="na">no rows</p>'
    cols = [c for c in (cols or list(df.columns)) if c in df.columns]
    labels = labels or {}
    tips = tips or {}
    h = ['<div class="scroll"><table><thead><tr>']
    for c in cols:
        cls = ' class="l"' if c in left else ""
        tip = f' title="{E(tips[c])}"' if c in tips else ""
        h.append(f"<th{cls}{tip}>{E(labels.get(c, c))}</th>")
    h.append("</tr></thead><tbody>")
    rows = df if max_rows is None else df.head(max_rows)
    for _, r in rows.iterrows():
        h.append("<tr>" + "".join(f'<td{" class=l" if c in left else ""}>'
                                  f'{fmt(sname(r[c]) if c == "sample" and isinstance(r[c], str) else r[c])}</td>'
                                  for c in cols) + "</tr>")
    h.append("</tbody></table></div>")
    if max_rows is not None and len(df) > max_rows:
        h.append(f'<p class="src">first {max_rows} of {len(df):,} rows</p>')
    return "".join(h)


def kv_table(pairs):
    """Two-column table: (label, value html)."""
    return ('<div class="scroll"><table><tbody>' + "".join(
        f'<tr><td class="l">{E(k)}</td><td class="l">{v}</td></tr>' for k, v in pairs) + "</tbody></table></div>")


def tiles(items):
    return '<div class="tiles">' + "".join(f'<div class="tile"><b>{v}</b><span>{E(t)}</span></div>' for v, t in items) + "</div>"


OVERRIDE = {"on": False}   # set by start_params(): reports.results_root in use (a finished run elsewhere is read)


def missing(what, how):
    """The note for an optional input that is not there ("not found under the results root" with reports.results_root)."""
    head = "Not found under the results root" if OVERRIDE["on"] else "Not produced in this run"
    return f'<p class="missing"><b>{head}</b>: {E(what)}. {how}</p>'


def src(*rels):
    rels = [r for r in rels if r]
    return f'<p class="src">Source: {", ".join(f"<code>{E(r)}</code>" for r in rels)}</p>' if rels else ""


def node_html(node, node_type):
    return f'<span class="t-{E(str(node_type))}" title="{E(str(node_type))}">{E(str(node))}</span>'


def module_label(module, name):
    """Module labels as in the summary figures: 'S1: Name' style, i.e. '<module>: <name>'."""
    return f"{module}: {name}" if not is_na(name) and str(name) else str(module)


def link(href_parts, text):
    return f'<a href="{"/".join(urllib.parse.quote(str(x)) for x in href_parts)}">{E(sname(text))}</a>'


# ── networks ─────────────────────────────────────────────────────────────────────────────────────────────────────────
NETWORK_ORDER = ("single_", "ridge_", "fused_", "average", "consensus")


def network_sort_key(name):
    for i, p in enumerate(NETWORK_ORDER):
        if str(name).startswith(p):
            return (i, str(name))
    return (len(NETWORK_ORDER), str(name))


def network_label(name):
    n = str(name)
    for p, lab in (("single_", "single-sample"), ("ridge_", "single-sample (1-sample group)"), ("fused_", "fused")):
        if n.startswith(p):
            return f"{lab}: {sname(n[len(p):])}"
    return {"average": "fused average", "consensus": "fused consensus"}.get(n, n)


CALL_COLS = ["network", "kind", "status", "n_called", "cutoff_abs_pcor", "n_prior_called", "n_direct_regulatory",
             "n_indirect_regulatory", "n_conditional_coaccessibility", "realised_fdr"]
CALL_LABELS = {"network": "network", "kind": "kind", "status": "status", "n_called": "edges",
               "cutoff_abs_pcor": "cut-off |pcor|", "n_prior_called": "prior-supported edges",
               "n_direct_regulatory": "direct regulatory", "n_indirect_regulatory": "indirect regulatory",
               "n_conditional_coaccessibility": "co-accessibility", "realised_fdr": "estimated FDR"}
CALL_TIPS = {"cutoff_abs_pcor": "weakest called |partial correlation| (summary.tsv cutoff_abs_pcor)",
             "n_prior_called": "called edges that are pairs of this arm's prior",
             "n_direct_regulatory": "enhancer-gene + enhancer-TF edges",
             "n_indirect_regulatory": "TF-gene, gene-gene, TF-TF edges",
             "n_conditional_coaccessibility": "enhancer-enhancer edges",
             "realised_fdr": "the FDR of the call as written by module 05 (consensus: the highest member value)"}
TYPE_COLS = ["network", "n_enh_gene", "n_enh_TF", "n_enh_enh", "n_TF_gene", "n_gene_gene", "n_TF_TF"]
TYPE_LABELS = {"n_enh_gene": "enh-gene", "n_enh_TF": "enh-TF", "n_enh_enh": "enh-enh", "n_TF_gene": "TF-gene",
               "n_gene_gene": "gene-gene", "n_TF_TF": "TF-TF"}


def sort_networks(df):
    if df is None or not len(df) or "network" not in df.columns:
        return df
    df = df.copy()
    df["_k"] = [network_sort_key(n) for n in df["network"]]
    return df.sort_values("_k").drop(columns="_k")


NOPRIOR_ARMS = ("identity", "daie")
NOPRIOR_NOTE = ('<p class="src">Data-only arm: it has no prior, so prior-supported edges are shown as &mdash;; the '
                "real-prior pairs its networks call are in the Prior effect table of the group report.</p>")


def calls_table(cs, with_types=True, arm=None, extra_left=(), sort=True):
    """The calling summary (one row per network) as two tables: size + classes, and edge types. arm: a data-only arm
    shows prior-supported edges as a dash (its own prior is empty, so the count is 0 by definition)."""
    if "status" not in cs.columns:
        cs = cs.assign(status="ok")
    cs = (sort_networks(cs) if sort else cs).assign(network=lambda d: [network_label(n) for n in d["network"]])
    noprior = arm in NOPRIOR_ARMS and "n_prior_called" in cs.columns
    if noprior:
        cs = cs.assign(n_prior_called="\u2014")
    out = table(cs, list(extra_left) + CALL_COLS, CALL_LABELS, left=tuple(extra_left) + ("network", "kind", "status"),
                tips=CALL_TIPS)
    if noprior:
        out += NOPRIOR_NOTE
    if with_types:
        out += "<h4>Edges by type</h4>" + table(cs, TYPE_COLS, TYPE_LABELS, left=("network",))
    return out


def pagerank_top(pr, n, networks=None):
    """Top-n PageRank nodes of every network as one table: rank rows x network columns (node coloured by type)."""
    if pr is None or not len(pr):
        return '<p class="na">no PageRank rows</p>'
    nets = sorted(pr["network"].unique(), key=network_sort_key) if networks is None else networks
    cols = {}
    for net in nets:
        d = pr[pr["network"] == net].sort_values("pagerank", ascending=False, kind="mergesort").head(n)
        cols[net] = [node_html(a, b) for a, b in zip(d["node"], d["node_type"])]
    h = ['<div class="scroll"><table><thead><tr><th>rank</th>']
    h += [f'<th class="l">{E(network_label(x))}</th>' for x in nets]
    h.append("</tr></thead><tbody>")
    for i in range(n):
        h.append(f"<tr><td>{i + 1}</td>" + "".join(f'<td class="l">{c[i] if i < len(c) else ""}</td>' for c in cols.values()) + "</tr>")
    h.append("</tbody></table></div>")
    return "".join(h)


# ── figures (module 13) ──────────────────────────────────────────────────────────────────────────────────────────────
TUNING = [("tuning_alpha", "Prior strength a"), ("tuning_lambda_ridge", "Ridge penalty lambda_R"),
          ("tuning_lambda_fusion", "Fusion penalty lambda_F")]
FIG_ENABLE = ("Set <code>figures.enabled: true</code> (the default) "
              "(docs/FIGURES.md).")


def fig_base(p):
    """The module 13 summary figures shown: the finished run's own (results_root/13_figures/summary) with
    reports.results_root, else this run's (only when figures are on). None = nothing to show."""
    if p["root_is_override"]:
        d = os.path.join(p["root"], "13_figures", "summary")
        return d if os.path.isdir(d) else None
    return os.path.join(p["res"], "13_figures", "summary") if p["fig_on"] else None


def link_dir(p):
    """Where figures too large to embed are copied, so that the report folder holds everything it links to."""
    return os.path.join(p["res"], "10_reports", "linked_figures")


def figs(p, folder, title, page_dir, only=None):
    base = fig_base(p)
    if base is None:
        return []
    return figure_blocks(os.path.join(base, folder), title, p.get("fig_max_bytes", 2_000_000), page_dir,
                         link_dir(p), only)


def caption_for(png, caps):
    """The caption file of one PNG: <stem>_caption.txt exactly (same folder first), else the folder's only caption."""
    stem = os.path.splitext(os.path.basename(png))[0]
    want = stem + "_caption.txt"
    same = [c for c in caps if os.path.basename(c) == want]
    same.sort(key=lambda c: (os.path.dirname(c) != os.path.dirname(png), c))
    if same:
        return same[0]
    return caps[0] if len(caps) == 1 else None


def figure_blocks(folder, title=None, max_bytes=2_000_000, page_dir=None, link_dir=None, only=None):
    """Every PNG of a module 13 figure folder with its caption (<stem>_caption.txt, or the folder's only caption):
    embedded (base64) up to max_bytes. A larger PNG is linked instead, with a note, so the page stays small: it is
    copied to link_dir (10_reports/linked_figures/<folder>/...) and linked by a path relative to the page (page_dir),
    so the link works wherever the 10_reports folder is moved. only: keep the PNGs whose file stem passes this test.
    [] when the folder has no PNG."""
    import shutil
    pngs = sorted(glob.glob(os.path.join(folder, "**", "*.png"), recursive=True))
    if only is not None:
        pngs = [p for p in pngs if only(os.path.splitext(os.path.basename(p))[0])]
    caps = sorted(glob.glob(os.path.join(folder, "**", "*caption*.txt"), recursive=True))
    out = []
    for p in pngs:
        stem = os.path.splitext(os.path.basename(p))[0]
        cap = caption_for(p, caps)
        text = open(cap, encoding="utf-8", errors="replace").read().strip() if cap else ""
        rel = os.path.relpath(p, os.path.dirname(folder))
        cap_html = f'<figcaption><b>{E(title or rel)}</b> (<code>{E(rel)}</code>){"<br>" + E(text) if text else ""}</figcaption>'
        size = os.path.getsize(p)
        if size > max_bytes:
            target = p
            if link_dir:
                target = os.path.join(link_dir, rel)
                os.makedirs(os.path.dirname(target), exist_ok=True)
                if not os.path.exists(target) or os.path.getsize(target) != size or os.path.getmtime(target) < os.path.getmtime(p):
                    shutil.copyfile(p, target)
            href = os.path.relpath(target, page_dir) if page_dir else target
            href = "/".join(urllib.parse.quote(x) for x in href.split(os.sep))
            out.append(f'<figure><p class="missing">Not embedded: {size / 1e6:.1f} MB is above the '
                       f'{max_bytes / 1e6:g} MB limit (<code>reports.max_embed_mb</code>). Open it: '
                       f'<a href="{E(href)}">{E(rel)}</a></p>{cap_html}</figure>')
            continue
        with open(p, "rb") as fh:
            b64 = base64.b64encode(fh.read()).decode("ascii")
        out.append(f'<figure><img alt="{E(stem)}" src="data:image/png;base64,{b64}">{cap_html}</figure>')
    return out


def brand_logo():
    """The Cleo header logo, inline (light and dark versions; the page stays self-contained)."""
    out = []
    for kind in ("light", "dark"):
        p = os.path.join(HERE, "assets", f"cleo_docs_header_{kind}.svg")
        if os.path.isfile(p):
            svg = open(p, encoding="utf-8").read().replace(' xmlns="http://www.w3.org/2000/svg"', "")
            svg = re.sub(r"<title>.*?</title>", "", svg, count=1)
            out.append(svg.replace("<svg ", f'<svg class="logo-{kind}" role="img" aria-label="Cleo" ', 1))
    return "".join(out)


# ── page ─────────────────────────────────────────────────────────────────────────────────────────────────────────────
def page(title, subtitle_html, sections, reader=None):
    """sections: [(anchor, heading, body html)]. Adds a table of contents and the list of files read."""
    now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    toc = " ".join(f'<a href="#{a}">{E(h)}</a>' for a, h, _ in sections)
    b = ["<!doctype html><html lang=en><head><meta charset=utf-8>"
         "<meta name=viewport content='width=device-width,initial-scale=1'>"
         f"<title>{E(title)}</title><style>{CSS}</style></head><body>"
         '<input class="theme-radio" type="radio" name="cleo-theme" id="cleo-t-auto" checked>'
         '<input class="theme-radio" type="radio" name="cleo-theme" id="cleo-t-light">'
         '<input class="theme-radio" type="radio" name="cleo-theme" id="cleo-t-dark"><main>',
         f'<header class="hero">{HERO_MOTIF}<div class="brandbar">{brand_logo()}<span class="kind">Cleo report</span>'
         '<div class="themes" title="Colour scheme (no script: CSS only)"><label for="cleo-t-auto">System</label>'
         '<label for="cleo-t-light">Light</label><label for="cleo-t-dark">Dark</label></div></div>'
         f"<h1>{E(title)}</h1><p class='sub'>{subtitle_html} &middot; page made {E(now)}</p></header>",
         f'<nav class="toc">{toc}</nav>']
    for a, h, body in sections:
        b.append(f'<h2 id="{a}">{E(h)}</h2>{body}')
    if reader is not None:
        used = sorted(set(reader.used))
        b.append('<h2 id="files">Files read</h2><p>Every number above comes from these files (paths relative to the '
                 f'results root <code>{E(reader.root)}</code>); nothing was refitted.</p>'
                 f'<details><summary>{len(used)} files</summary><ul>'
                 + "".join(f"<li><code>{E(u)}</code></li>" for u in used) + "</ul></details>")
    b.append("</main></body></html>")
    text = "\n".join(b)
    head, rest = text.split("</title>", 1)
    return _ids_to_text(head) + "</title>" + _ids_to_html(rest)


def write(path, text):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)


def start(snakemake):
    """Log to the rule's log (stdout + stderr) and return CleoLog."""
    sys.stdout = sys.stderr = open(snakemake.log[0], "w")
    from cleo_log import CleoLog
    OVERRIDE["on"] = bool(snakemake.params.rep.get("root_is_override"))
    return CleoLog(snakemake)


def logs_note(qc):
    """'' when the run's logs/ folder exists, else the note shown instead of the log-based sections."""
    d = os.path.join(qc["output_dir"], "logs")
    if os.path.isdir(d) and any(f.endswith(".log") for _, _, fs in os.walk(d) for f in fs):
        return ""
    return missing(f"the run's log folder ({d})", "The QC trace and the warning summary are read from the rule logs "
                   "(the same as the run summary page); they appear once the run's <code>logs/</code> folder is there.")


def stage_logs_found(data):
    """True when at least one per-sample stage log (modules 01-03) exists; else the trace table would be all 'not run yet'."""
    return any(x["log"] for x in data["stages"] if x["sample"] != "(all samples)") or \
        any(x["log"] for x in data["stages"] if x["sample"] == "(all samples)")


NO_STAGE_LOGS = ("No log of modules 01-03 was found in the run's <code>logs/</code> folder (e.g. the run started at "
                 "module 05, or only later modules' logs were kept), so the per-stage QC trace is not shown.")


def clean_number_list(v):
    if isinstance(v, (list, tuple)):
        return ", ".join(fmt(x) for x in v)
    return fmt(v)


def safe_id(s):
    return re.sub(r"[^A-Za-z0-9_-]", "_", str(s))
