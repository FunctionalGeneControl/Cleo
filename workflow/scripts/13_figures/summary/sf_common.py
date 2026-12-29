"""Shared helpers of the module 13 SUMMARY figures (the generic preprint figures, workflow/rules/13_figures.smk sfig_*).

Every summary figure script:
  * reads ONLY saved network outputs under one NETWORK ROOT (a folder with group/<group>/<arm>/... and global/...;
    the pipeline default is results/05_cleo), by column name, and never refits anything;
  * takes every dataset-specific choice (group order, labels, colours, sample labels, module table, highlight lists,
    sizes, font) from the config block figures.summary (docs/FIGURES.md; defaults in config/config.yaml), never from code;
  * writes <out>/<name>.{pdf,svg,png} (figures.summary.style.formats) AND the plotted values as <out>/<name>_*.tsv;
  * fails hard (coded CLEO-E59x error, exit 1) on a missing file, a missing column or an inconsistent table.

Two ways to run a script:
  * from Snakemake (`script:`): params cfg (the figures.summary block), root (network root), plus the rule's output
    directory (output[0]) and log (log[0]);
  * from the command line (tests, by hand):
      python <script>.py --config a.yaml [--config b.yaml ...] --root <network root> --out <dir>
    every --config file is a YAML with a top-level `summary:` block (later files override earlier ones, key by key).
"""
import argparse
import os
import re
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import yaml  # noqa: E402

# ── coded errors (the same text as workflow/scripts/common/error_registry.yaml E590-E596) ──
ERRORS = {
    "E590": ("A file a summary figure needs does not exist (module 13 summary figures).",
             "The Detail line names the file. Summary figures read the saved outputs of a FINISHED run under the network "
             "root (figures.summary.network_root, default results/05_cleo): run the network module first (cleo_all), or "
             "point network_root at the folder that holds group/<group>/<arm>/ and global/."),
    "E591": ("A table a summary figure reads lacks a column, or the run's tables disagree with each other.",
             "The Detail line names the table, the file and the problem. The summary figures read tables by column name "
             "and check them against each other (e.g. a summary's n_called against the edge file); a mismatch means the "
             "files come from different runs or an older Cleo version: rerun the module that writes them."),
    "E592": ("The figures.summary settings are not usable.",
             "The Detail line names the key. See docs/FIGURES.md (figures.summary) for every key, its meaning and "
             "its default; groups must name group folders of the network root, in plotting order."),
    "E593": ("The module table given for the module figures is not usable.",
             "figures.summary.modules.table must be a TSV with the columns node and module (one row per node; node = a "
             "feature name exactly as in selected_features.tsv); modules.names (optional) a TSV with module and name. "
             "By default the module figures use the module 12 communities; a table of your own must have these columns."),
    "W594": ("WARNING: the configured figure font is not installed; the figures use a fallback font.",
             "figures.summary.style.font names a font matplotlib cannot find (the approved style is Arial; Helvetica is "
             "the alternative). The figures are drawn with the fallback named in the Detail line (Helvetica / Arial if "
             "one is installed, else DejaVu Sans, which matplotlib ships). For the approved look install Arial (e.g. "
             "conda-forge mscorefonts or a system TrueType font) and rerun summary_figures_all."),
    "E595": ("A summary figure check failed.",
             "Internal consistency check of a summary figure (the Detail line says which). The plotted numbers would not "
             "match the saved outputs: please report it with the Detail line."),
    "E596": ("A Python package a summary figure needs is missing from the figures' environment.",
             "The Detail line names the package. The summary-figure rules run in workflow/envs/figures_summary.yaml "
             "(the scanpy_embed pins + pyarrow); rebuild that env (snakemake --use-conda) or install the package in the "
             "Python you run the script with."),
}


def warn(code, detail=""):
    """Coded WARNING (W-codes): printed to the log (stderr), the figure is still made."""
    msg, fix = ERRORS.get(code, ("Unexpected warning.", ""))
    sys.stderr.write(f"\n[CLEO-{code}] {msg}\n  Detail : {detail}\n  Note   : {fix}\n"
                     f"  Docs   : docs/ERRORS.md#{code.lower()}\n")


def fail(code, detail=""):
    msg, fix = ERRORS.get(code, ("Unexpected error.", "Please report it with the Detail line."))
    sys.stderr.write(f"\n[CLEO-{code}] {msg}\n  Detail : {detail}\n  Fix    : {fix}\n"
                     f"  Docs   : docs/ERRORS.md#{code.lower()}\n")
    sys.exit(1)


def check(cond, detail):
    """Fail hard (E595) unless cond: the figure's OWN internal checks (a bug in the figure code if it fires)."""
    if not cond:
        fail("E595", detail)


def require(module, why=""):
    """Import a module or stop with E596 (a package missing from the figures' env)."""
    import importlib
    try:
        return importlib.import_module(module)
    except ImportError as e:
        fail("E596", f"{module} ({why}): {e}" if why else f"{module}: {e}")


def read_parquet(path, **kw):
    """pd.read_parquet with a coded error when pyarrow is missing (E596) or the file is absent (E590)."""
    need(path)
    require("pyarrow", "reading parquet files")
    return pd.read_parquet(path, **kw)


def setting(cond, detail):
    """Fail hard (E592) unless cond: a figures.summary setting (or a run setting the figure does not support)."""
    if not cond:
        fail("E592", detail)


def agree(cond, detail):
    """Fail hard (E591) unless cond: a check of the run's saved tables against each other (e.g. an edge file vs its
    summary). If it fires, the tables come from different runs or an older Cleo version: rerun the module that writes
    them."""
    if not cond:
        fail("E591", f"{detail} -- the run's tables disagree (files from different runs?): rerun the module that "
                     f"writes them")


# ── settings ────────────────────────────────────────────────────────────────────────────────────────────────────────
DEFAULTS = {
    "call": "perm0.15",
    "arms": {"with": "real", "without": "identity"},
    "groups": [],
    "sample_labels": {},
    "sample_label_pattern": None,
    "style": {"font": "Arial", "font_size": 16, "tick_size": 14, "formats": ["pdf", "svg", "png"], "dpi": 300},
}


def deep_merge(a, b):
    out = dict(a)
    for k, v in (b or {}).items():
        out[k] = deep_merge(out[k], v) if isinstance(v, dict) and isinstance(out.get(k), dict) else v
    return out


# Default group colours (groups without a colour), in group order: the Okabe-Ito palette without black.
OKABE_ITO = ["#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7"]


class Ctx:
    """Settings + paths of one figure run."""

    def __init__(self, cfg, root, out, log=None):
        self.cfg = deep_merge(DEFAULTS, cfg)
        self.root = os.path.abspath(os.path.expanduser(root))
        self.out = os.path.abspath(os.path.expanduser(out))
        self.log = log
        os.makedirs(self.out, exist_ok=True)
        if not os.path.isdir(self.root):
            fail("E590", f"network root {self.root} (figures.summary.network_root) is not a folder")
        g = self.cfg["groups"]
        if not g or not all(isinstance(x, dict) and "id" in x for x in g):
            fail("E592", "figures.summary.groups must be a non-empty list of {id, label, colour, text_colour}")
        ids = [x["id"] for x in g]
        if len(set(ids)) != len(ids):
            fail("E592", f"figures.summary.groups has duplicated ids: {ids}")
        # a group without a colour gets the next Okabe-Ito colour, in group order (colour-blind safe; Okabe & Ito 2008)
        free = iter(OKABE_ITO * (len(g) // len(OKABE_ITO) + 1))
        self.cfg["groups"] = g = [x if x.get("colour") else {**x, "colour": next(free)} for x in g]
        for x in g:
            if not os.path.isdir(self.group_dir(x["id"])):
                fail("E590", f"group folder {self.group_dir(x['id'])} (figures.summary.groups id {x['id']!r})")
        self.call = self.cfg["call"]
        self.arm_with = self.cfg["arms"]["with"]
        self.arm_without = self.cfg["arms"]["without"]

    # groups
    @property
    def group_ids(self):
        return [x["id"] for x in self.cfg["groups"]]

    def group(self, gid):
        for x in self.cfg["groups"]:
            if x["id"] == gid:
                return {**x, "label": x.get("label", gid), "colour": x.get("colour", "#555555"),
                        "text_colour": x.get("text_colour", x.get("colour", "#555555"))}
        fail("E592", f"group {gid!r} is not in figures.summary.groups")

    def label(self, gid):
        return self.group(gid)["label"]

    def colour(self, gid):
        return self.group(gid)["colour"]

    def text_colour(self, gid):
        return self.group(gid)["text_colour"]

    def sample_label(self, s):
        m = self.cfg.get("sample_labels") or {}
        if s in m:
            return str(m[s])
        pat = self.cfg.get("sample_label_pattern")
        if pat:
            r = re.search(pat, s)
            if not r or not r.groups():
                fail("E592", f"sample_label_pattern {pat!r} does not match sample {s!r} (one capture group needed)")
            return r.group(1)
        return s

    # paths
    def group_dir(self, gid, arm=None):
        d = os.path.join(self.root, "group", gid)
        return os.path.join(d, arm) if arm else d

    def called_dir(self, gid, arm, network=None, call=None):
        d = os.path.join(self.group_dir(gid, arm), "called", call or self.call)
        return os.path.join(d, network) if network else d

    def samples(self, gid, arm=None):
        """Samples of a group = the per-sample calibration tables of the arm (the run's own list), in the order of
        figures.summary.groups[].samples when given (that list must then name exactly the run's samples)."""
        arm = arm or self.arm_with
        cdir = os.path.join(self.group_dir(gid, arm), "calibration")
        need_dir(cdir)
        s = sorted(f[: -len(".calibration.tsv")] for f in os.listdir(cdir) if f.endswith(".calibration.tsv"))
        if not s:
            fail("E590", f"no <sample>.calibration.tsv in {cdir}")
        order = self.group(gid).get("samples")
        if order:
            if sorted(order) != s:
                fail("E592", f"figures.summary.groups[{gid}].samples {sorted(order)} != the run's samples {s} ({cdir})")
            return list(order)
        return s

    def sample_colour(self, s, gid):
        return (self.cfg.get("sample_colours") or {}).get(s, self.colour(gid))

    def sample_networks(self, gid, arm=None):
        """Per-sample called networks of a group: single_<s> (multi-sample group) or ridge_<s> (1-sample group)."""
        arm = arm or self.arm_with
        d = self.called_dir(gid, arm)
        need_dir(d)
        single = sorted(x for x in os.listdir(d) if x.startswith("single_") and os.path.isdir(os.path.join(d, x)))
        ridge = sorted(x for x in os.listdir(d) if x.startswith("ridge_") and os.path.isdir(os.path.join(d, x)))
        return single if single else ridge

    def is_one_sample_group(self, gid):
        return len(self.samples(gid)) == 1

    def path(self, name):
        return os.path.join(self.out, name)


def need(path):
    if not os.path.isfile(path):
        fail("E590", path)
    return path


def need_dir(path):
    if not os.path.isdir(path):
        fail("E590", f"{path} (folder)")
    return path


def read_tsv(path, cols=(), what="table", code="E591", **kw):
    """Read a TSV by column name; a missing column stops with `code` (E591; E593 for user-supplied module tables)."""
    need(path)
    try:
        df = pd.read_csv(path, sep="\t", comment=kw.pop("comment", None), **kw)
    except Exception as e:  # noqa: BLE001
        fail("E591", f"{what} {path}: not a readable TSV ({e})")
    miss = [c for c in cols if c not in df.columns]
    if miss:
        fail(code, f"{what} {path}: missing column(s) {miss}")
    return df


def read_yaml(path):
    need(path)
    with open(path) as fh:
        return yaml.safe_load(fh)


def pair_set(a, b):
    return set(frozenset(p) for p in zip(a, b))


def read_called(ctx, gid, arm, network, cols=("node_1", "node_2")):
    """A called network's edge table (called_edges.tsv.gz; '#' lines = W561 stub notes) + its summary row."""
    d = ctx.called_dir(gid, arm, network)
    df = read_tsv(os.path.join(d, "called_edges.tsv.gz"), cols, "called edges", comment="#")
    sm = read_tsv(os.path.join(d, "summary.tsv"), ("network", "n_called"), "call summary")
    if len(sm) != 1:
        fail("E591", f"call summary {d}/summary.tsv has {len(sm)} rows (1 expected)")
    return df, sm.iloc[0]


def args_from_cli(argv=None, extra=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--config", action="append", required=True, help="YAML with a top-level summary: block (repeatable)")
    p.add_argument("--root", required=True, help="network root (folder with group/ and global/)")
    p.add_argument("--out", required=True, help="output folder")
    for a, kw in (extra or {}).items():
        p.add_argument(a, **kw)
    a = p.parse_args(argv)
    cfg = {}
    for f in a.config:
        with open(f) as fh:
            y = yaml.safe_load(fh) or {}
        y = y.get("figures", y).get("summary", y.get("summary", y)) if isinstance(y, dict) else {}
        cfg = deep_merge(cfg, y)
    return a, cfg


def get_ctx(extra_cli=None):
    """Ctx from Snakemake (`script:`) or from the command line. Returns (ctx, extra) with extra = the rule's extra params
    (Snakemake) or the parsed CLI namespace."""
    sm = globals().get("snakemake") or getattr(sys.modules.get("__main__"), "snakemake", None)
    if sm is not None:
        if sm.log:
            sys.stdout = sys.stderr = open(sm.log[0], "w")
        print(f"======== CLEO | rule {sm.rule} | summary figure ========", flush=True)
        for k, v in sm.input.items():
            print(f"INPUT  {k}: {v}")
        ctx = Ctx(sm.params.cfg, sm.params.root, sm.output[0], sm.log[0] if sm.log else None)
        return ctx, sm.params
    a, cfg = args_from_cli(extra=extra_cli)
    return Ctx(cfg, a.root, a.out), a


# ── style (the approved preprint style: Arial only, big fonts, no SE, no stars) ──────────────────────────────────────
INK, INK2, GRID = "#222222", "#555555", "#E6E6E6"


def apply_style(ctx, extra=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.font_manager as fm
    import matplotlib.pyplot as plt
    st = ctx.cfg["style"]
    font = st["font"]

    def found(name):
        try:
            fm.findfont(name, fallback_to_default=False)
            return True
        except Exception:  # noqa: BLE001
            return False
    if not found(font):
        fallback = next((f for f in ("Arial", "Helvetica") if f != font and found(f)), "DejaVu Sans")
        warn("W594", f"font {font!r} (figures.summary.style.font) not found by matplotlib; using {fallback!r}")
        font = fallback
    st["font_used"] = font          # the font the figures are drawn in (save_fig checks the PDFs embed only it)
    rc = {"font.family": font, "font.size": st["font_size"], "pdf.fonttype": 42, "svg.fonttype": "none",
          "mathtext.fontset": "custom", "mathtext.rm": font, "mathtext.it": f"{font}:italic",
          "mathtext.bf": f"{font}:bold", "mathtext.sf": font, "mathtext.default": "rm"}
    rc.update(extra or {})
    plt.rcParams.update(rc)
    return plt


def save_fig(ctx, fig, name, dpi=None, **kw):
    """Write <out>/<name>.<fmt> for every configured format; check the PDF embeds only the configured font."""
    st = ctx.cfg["style"]
    kw.setdefault("bbox_inches", "tight")
    paths = []
    for e in st["formats"]:
        p = ctx.path(f"{name}.{e}")
        fig.savefig(p, dpi=dpi or st["dpi"], **kw)
        paths.append(p)
    if "pdf" in st["formats"]:
        pdf = open(ctx.path(f"{name}.pdf"), "rb").read()
        fonts = set(re.findall(rb"/BaseFont\s*/([A-Za-z0-9+\-]+)", pdf))
        used = st.get("font_used", st["font"])
        want = used.replace(" ", "").encode()
        check(all(want in f for f in fonts), f"{name}.pdf embeds fonts other than {used}: {fonts}")
    print(f"OUTPUT figure {name}: {', '.join(os.path.basename(p) for p in paths)}", flush=True)
    return paths


def write_tsv(ctx, df, name, **kw):
    p = ctx.path(name)
    df.to_csv(p, sep="\t", index=False, **kw)
    print(f"OUTPUT table {name}: {len(df)} rows", flush=True)
    return p


def write_caption(ctx, name, text):
    with open(ctx.path(name), "w") as fh:
        fh.write(text.rstrip() + "\n")


def done():
    print("======== FINISHED ========", flush=True)


__all__ = ["np", "pd", "fail", "check", "Ctx", "need", "need_dir", "read_tsv", "read_yaml", "pair_set", "read_called",
           "agree", "setting", "require", "read_parquet", "get_ctx", "apply_style", "save_fig", "write_tsv", "write_caption", "done", "INK", "INK2", "GRID"]
