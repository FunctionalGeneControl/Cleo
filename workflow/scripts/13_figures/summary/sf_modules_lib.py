"""Helpers shared by the overlap / module / table summary figures (sf_venn, sf_module_edges, sf_module_pair_edges,
sf_table_s1): edge sets of called networks, the user-supplied module table and module labels.

The module figures read a module table: by default the module 12 communities (rule sfig_module_table), or one you supply:
  figures.summary.modules.table  TSV, columns node + module (one row per node; node = feature name as in
                                 global/features/selected_features.tsv; module = any id, e.g. S1). Extra columns ignored.
                                 A module value 'unassigned' (or a node missing from the table) = no module.
  figures.summary.modules.names  optional TSV, columns module + name (+ optional colour, text_colour). Row order = the
                                 module order in the figures (default: natural order of the module ids). Labels are
                                 drawn as "<module>: <name>" (e.g. "S1: Core").
  figures.summary.modules.colours  optional {module: "#hex"}, overrides the names file colours.
"""
import itertools
import os
import re
import textwrap

from sf_common import agree, fail, pd, read_called, read_tsv

UNASSIGNED = "unassigned"


def edge_dict(ctx, gid, network, arm=None):
    """{(node_a, node_b) sorted: pcor} of one called network; checks: no self edge, no duplicate pair, no zero pcor,
    rows = the call summary's n_called."""
    arm = arm or ctx.arm_with
    df, sm = read_called(ctx, gid, arm, network, cols=("node_1", "node_2", "pcor"))
    d = {}
    for a, b, p in zip(df.node_1.astype(str), df.node_2.astype(str), df.pcor.astype(float)):
        e = tuple(sorted((a, b)))
        agree(e[0] != e[1], f"{gid}/{arm}/{network}: self edge {e}")
        agree(e not in d, f"{gid}/{arm}/{network}: duplicate edge {e}")
        agree(p != 0.0, f"{gid}/{arm}/{network}: zero pcor on called edge {e}")
        d[e] = p
    agree(len(d) == int(sm.n_called), f"{gid}/{arm}/{network}: {len(d)} edges != summary n_called {sm.n_called}")
    return d


def natural_key(s):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", str(s))]


class Modules:
    def __init__(self, ctx):
        m = (ctx.cfg.get("modules") or {})
        table = m.get("table")
        if not table:
            fail("E593", "figures.summary.modules.table is not set (module figures need a module table)")
        t = read_tsv(os.path.expanduser(table), ("node", "module"), "module table", code="E593")
        t["node"] = t.node.astype(str)
        t["module"] = t.module.astype(str)
        if not t.node.is_unique:
            fail("E593", f"{table}: duplicated node(s) {sorted(t.node[t.node.duplicated()].unique())[:5]}")
        self.of = dict(zip(t.node, t.module))
        mods = sorted({x for x in t.module if x != UNASSIGNED}, key=natural_key)
        self.names, self.colours, self.text_colours = {}, {}, {}
        names = m.get("names")
        if names:
            n = read_tsv(os.path.expanduser(names), ("module", "name"), "module names", code="E593")
            n["module"] = n.module.astype(str)
            miss = sorted(set(mods) - set(n.module))
            if miss:
                fail("E593", f"{names}: no name for module(s) {miss}")
            self.order = [x for x in n.module if x in set(mods)]
            self.names = dict(zip(n.module, n.name.astype(str)))
            if "colour" in n.columns:
                self.colours = {k: v for k, v in zip(n.module, n.colour) if isinstance(v, str) and v}
            if "text_colour" in n.columns:
                self.text_colours = {k: v for k, v in zip(n.module, n.text_colour) if isinstance(v, str) and v}
        else:
            self.order = mods
        for k, v in (m.get("colours") or {}).items():          # modules.colours overrides the names file
            self.colours[str(k)] = v
        if not self.order:
            fail("E593", f"{table}: no module (every node is '{UNASSIGNED}')")
        self.wrap = int(m.get("label_wrap", 24))

    def module(self, node):
        return self.of.get(node, UNASSIGNED)

    def name(self, mod):
        return self.names.get(mod, mod)

    def label(self, mod, wrap=True):
        """'S1: Core' (name wrapped, continuation lines indented under the name)."""
        nm = self.names.get(mod)
        if not nm:
            return mod
        if not wrap:
            return f"{mod}: {nm}"
        lines = textwrap.wrap(nm, self.wrap) or [nm]
        pad = " " * (len(mod) + 2)
        return f"{mod}: " + ("\n" + pad).join(lines)

    def colour(self, mod, default="#333333"):
        return self.colours.get(mod, default)

    def text_colour(self, mod, default="#333333"):
        return self.text_colours.get(mod, self.colours.get(mod, default))


def patterns(labels, kmin, kmax):
    """' + '-joined label combinations with kmin..kmax members, in group order (larger first)."""
    out = []
    for k in range(kmax, kmin - 1, -1):
        out += [" + ".join(c) for c in itertools.combinations(labels, k)]
    return out


def multi_groups(ctx, key):
    """Groups of a figure: figures.summary.<key>.groups (ids, in order) or every group with > 1 sample."""
    g = ((ctx.cfg.get(key) or {}).get("groups")) or [x for x in ctx.group_ids if not ctx.is_one_sample_group(x)]
    for x in g:
        if x not in ctx.group_ids:
            fail("E592", f"figures.summary.{key}.groups: {x!r} is not in figures.summary.groups")
        if ctx.is_one_sample_group(x):
            fail("E592", f"figures.summary.{key}.groups: {x!r} has one sample (no fused average network)")
    return list(g)


__all__ = ["edge_dict", "Modules", "patterns", "multi_groups", "UNASSIGNED", "natural_key"]
