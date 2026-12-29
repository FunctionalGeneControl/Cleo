"""Helpers of the PageRank movers / network wheel summary figures (module tables, labels, colours)."""
import os
import re

import pandas as pd

from sf_common import fail, read_tsv

DEFAULT_MODULE_COLOURS = ["#1E88E5", "#00BFA5", "#283593", "#E91E63", "#FF8F00", "#AB47BC", "#4E342E", "#7CB342",
                          "#00838F", "#C62828", "#6D4C41", "#5E35B1"]


def group_tag(ctx, gid):
    """Short tag of a group for column names: groups[].tag, else the label without non-alphanumerics (e.g. "Pre-X" -> "PreX")."""
    g = ctx.group(gid)
    t = g.get("tag") or re.sub(r"[^A-Za-z0-9]", "", str(g["label"]))
    if not t:
        fail("E592", f"group {gid!r}: give figures.summary.groups[].tag (label has no letters or digits)")
    return t


def load_modules(ctx, nodes=None, required=False):
    """(module of node dict, name of module dict, colour of module dict) from figures.summary.modules.{table,names};
    ({}, {}, {}) when no table is configured (and not required). Modules are user-supplied (not detected by core v1)."""
    mc = ctx.cfg.get("modules") or {}
    tab = mc.get("table")
    if not tab:
        if required:
            fail("E593", "figures.summary.modules.table is empty, but this figure needs modules")
        return {}, {}, {}
    t = read_tsv(os.path.expanduser(tab), ("node", "module"), "module table")
    if t.node.duplicated().any():
        fail("E593", f"{tab}: node(s) listed twice: {sorted(t.node[t.node.duplicated()])[:5]}")
    t["module"] = t.module.astype(str)
    if nodes is not None:
        miss = sorted(set(nodes) - set(t.node))
        if miss:
            fail("E593", f"{tab}: {len(miss)} network node(s) have no module, e.g. {miss[:5]}")
    mods = sorted(t.module.unique(), key=_mod_key)
    names = {m: m for m in mods}
    cols = {m: DEFAULT_MODULE_COLOURS[i % len(DEFAULT_MODULE_COLOURS)] for i, m in enumerate(mods)}
    nf = mc.get("names")
    if nf:
        n = read_tsv(os.path.expanduser(nf), ("module", "name"), "module names")
        n["module"] = n.module.astype(str)
        names.update(dict(zip(n.module, n.name.astype(str))))
        if "colour" in n.columns:
            cols.update({m: c for m, c in zip(n.module, n.colour) if isinstance(c, str) and c})
    cols.update({str(k): v for k, v in (mc.get("colours") or {}).items()})
    return dict(zip(t.node, t.module)), names, cols


def _mod_key(m):
    r = re.match(r"^([A-Za-z]*)(\d+)$", str(m))
    return (0, r.group(1), int(r.group(2))) if r else (1, str(m), 0)


def module_label(m, names):
    """'S#: Name' (approved preprint style); just the module when it has no name."""
    n = names.get(m, m)
    return f"{m}: {n}" if n and n != m else str(m)


def node_labels(ctx, key):
    """Optional node -> label map (TSV node, label) from figures.summary.<key>; {} when not set."""
    f = key
    if not f:
        return {}
    t = read_tsv(os.path.expanduser(f), ("node", "label"), "node labels")
    return dict(zip(t.node, t.label.astype(str)))


def default_node_label(node, node_type, custom):
    """custom map first; an enhancer = 'enhancer (<chr>)'; otherwise the node name."""
    if node in custom:
        return custom[node]
    if node_type == "Enhancer":
        return f"enhancer ({node.split('_')[0]})"
    return node


def darker(h, f):
    r, g, b = (int(h[i:i + 2], 16) for i in (1, 3, 5))
    return "#%02x%02x%02x" % tuple(int(x * (1 - f)) for x in (r, g, b))


__all__ = ["group_tag", "load_modules", "module_label", "node_labels", "default_node_label", "darker", "pd"]
