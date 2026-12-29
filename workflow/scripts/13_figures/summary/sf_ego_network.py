"""Ego networks: the links of one chosen node (gene, TF or enhancer) in every group's called network, side by side
(module 13 summary figure; port of the approved preprint ego figures).

For every node in figures.summary.ego.nodes, one figure with one panel per group:
  * the chosen node in the centre (marker + optional short label inside it; a legend key entry);
  * the ring = every node linked to it in ANY drawn network, at the same position in every panel, grouped by module
    (modules.table; arcs + node rims, legend "S#: Name"), then TF < gene < enhancer, then name; a ring node without a link
    to the centre in that panel is faded;
  * centre links: green = positive, red = negative partial correlation, width increases with |pcor|, black outline =
    pair in the prior; links among the ring nodes (called in that network) drawn light grey beneath;
  * optional ring-node labels / markers from a user TSV (ego.node_labels: node, label[, marker]); e.g. variant
    enhancers as diamonds labelled V#; the labels are user input.
  * optional note on one partner pair (nodes[].note_partner): its pcor / q / called per group from pairs_q.tsv.gz, in
    the caption and <stem>_note_pair.tsv.
Writes <stem>.{pdf,svg,png}, <stem>_edges.tsv (every drawn edge per group) and <stem>_caption.txt per node.
Checks: every drawn edge is called in its network; the prior flag of every called edge equals membership in the run's
prior (global/prior/<arm>/prior_edges.tsv); the module table covers the features. Descriptive only.
CLI: python sf_ego_network.py --config c.yaml --root <network root> --out <dir>
"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sf_common import (np, pd, fail, agree, get_ctx, read_tsv, apply_style, save_fig, write_tsv,  # noqa: E402
                       write_caption, done, deep_merge)
from sf_pagerank_lib import load_modules, module_label, _mod_key  # noqa: E402

EGO_DEFAULTS = {"network": "average", "groups": [], "nodes": [], "node_labels": "", "panel_inches": 11,
                "arc_label_radius": 1.85}
POS, NEG, NAVY, GREY, INK = "#2E8B57", "#C0392B", "#14213D", "#6B6B6B", "#222222"
TYPE_COL = {"TF": "#D4A017", "HVG": "#CC5500", "Enhancer": "#7E57C2"}
TYPE_ORDER = {"TF": 0, "HVG": 1, "Enhancer": 2}
NO_MOD_COL = "#9E9E9E"
PP_COL, PP_LW, PP_A = "#9A9A9A", 0.8, 0.30
ARC_R, LAB_R = 1.12, 0.20
NODE_FS, ARC_FS, SEED_FS, SUB_FS, PT_FS, SUP_FS, LEG_FS, FOOT_FS = 13, 18, 17, 17, 26, 26, 17, 16
MARKERS = {"circle": "o", "diamond": "D", "square": "s", "triangle": "^"}


def network_of(ctx, g, net):
    return f"ridge_{ctx.samples(g)[0]}" if ctx.is_one_sample_group(g) else net


def nets_desc(NET, C):
    """'the 3 average networks' / 'the 2 average networks and the 1 ridge network' (1-sample groups: ridge network)."""
    kinds = {}
    for c in C:
        net = NET[c][1]
        k = "ridge" if net.startswith("ridge_") else net
        kinds[k] = kinds.get(k, 0) + 1
    parts = [f"the {n} {k} network{'s' if n != 1 else ''}" for k, n in kinds.items()]
    return parts[0] if len(parts) == 1 else ", ".join(parts[:-1]) + " and " + parts[-1]


def safe(s):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(s)).strip("_")


def enh_label(v):
    ch, s, e = v.split("_")
    return f"enh {ch}:{(int(s) + int(e)) / 2e6:.2f} Mb"


def main():
    ctx, _ = get_ctx()
    eg = deep_merge(EGO_DEFAULTS, ctx.cfg.get("ego") or {})
    if not eg["nodes"]:
        fail("E592", "figures.summary.ego.nodes is empty: list the nodes to draw, e.g. [{node: GENE1}]")
    groups = list(eg["groups"]) or ctx.group_ids
    for g in groups:
        ctx.group(g)
    plt = apply_style(ctx)
    import matplotlib.patheffects as pe
    from matplotlib.lines import Line2D

    feat = read_tsv(os.path.join(ctx.root, "global", "features", "selected_features.tsv"), ("feature", "type"), "selected features")
    TYPE = dict(zip(feat.feature.astype(str), feat.type))
    MOD, MNAME, MCOL = load_modules(ctx, nodes=list(TYPE))
    ORDER = sorted(set(MOD.values()), key=_mod_key) if MOD else []
    labmap, markmap = {}, {}
    if eg["node_labels"]:
        t = read_tsv(os.path.expanduser(eg["node_labels"]), ("node", "label"), "ego node labels (ego.node_labels)", code="E592")
        labmap = dict(zip(t.node.astype(str), t.label.astype(str)))
        if "marker" in t.columns:
            for n, m in zip(t.node.astype(str), t.marker):
                if isinstance(m, str) and m:
                    if m not in MARKERS:
                        fail("E592", f"ego.node_labels: marker {m!r} for {n}: {sorted(MARKERS)}")
                    markmap[n] = MARKERS[m]
    prior_f = os.path.join(ctx.root, "global", "prior", ctx.arm_with, "prior_edges.tsv")
    pr = read_tsv(prior_f, ("node_1", "node_2"), "prior")
    prior_pairs = {tuple(sorted(p)) for p in zip(pr.node_1.astype(str), pr.node_2.astype(str))}

    C = [ctx.label(g) for g in groups]
    E, NET = {}, {}
    for g, c in zip(groups, C):
        net = network_of(ctx, g, eg["network"])
        NET[c] = (g, net)
        df = read_tsv(os.path.join(ctx.called_dir(g, ctx.arm_with, net), "called_edges.tsv.gz"),
                      ("network", "node_1", "node_2", "pcor", "prior", "edge_class"), "called edges", comment="#")
        qcol = "q_perm" if "q_perm" in df.columns else ("q" if "q" in df.columns else None)
        if qcol is None:
            fail("E591", f"{g}/{net} called_edges.tsv.gz has no q column (q_perm or q): the call file is incomplete; "
                         "rerun the calling step")
        d = {}
        for r in df.itertuples(index=False):
            agree(r.network == net, f"{g}: called_edges network column {r.network} != {net}")
            k = tuple(sorted([str(r.node_1), str(r.node_2)]))
            agree(k not in d, f"{g}/{net}: duplicated pair {k}")
            d[k] = dict(pcor=float(r.pcor), q=float(getattr(r, qcol)),
                        prior=str(r.prior).upper() == "TRUE", cls=r.edge_class)
        for k, x in d.items():
            agree(x["prior"] == (k in prior_pairs), f"{g}/{net}: prior flag of {k} != membership in {prior_f}")
        E[c] = d

    for spec in eg["nodes"]:
        if isinstance(spec, str):
            spec = {"node": spec}
        seed = str(spec.get("node", ""))
        if seed not in TYPE:
            fail("E592", f"ego.nodes: {seed!r} is not a selected feature of this run")
        draw_one(ctx, eg, spec, seed, C, E, NET, TYPE, MOD, MNAME, MCOL, ORDER, labmap, markmap, prior_pairs, plt, pe, Line2D)
    done()


def draw_one(ctx, eg, spec, seed, C, E, NET, TYPE, MOD, MNAME, MCOL, ORDER, labmap, markmap, prior_pairs, plt, pe, Line2D):
    stem = spec.get("name") or f"ego_{safe(seed)}"
    lab_in = spec.get("label")
    key = spec.get("key") or (f"{lab_in} = {seed}" if lab_in else seed)
    smark = MARKERS.get(spec.get("marker") or ("diamond" if TYPE[seed] == "Enhancer" else "circle"))
    if smark is None:
        fail("E592", f"ego.nodes[{seed}].marker {spec.get('marker')!r}: {sorted(MARKERS)}")
    mod_of = lambda v: MOD.get(v)  # noqa: E731
    mcol = lambda v: MCOL.get(MOD.get(v), NO_MOD_COL) if MOD else NO_MOD_COL  # noqa: E731
    DEG = {c: sum(seed in k for k in E[c]) for c in C}
    if not any(DEG.values()):
        fail("E592", f"ego.nodes: {seed!r} has no called link in any drawn network ({', '.join(C)})")
    nb = sorted({u for c in E for e in E[c] for u in e if seed in e and u != seed},
                key=lambda v: ((ORDER.index(MOD[v]) if MOD else 0), TYPE_ORDER.get(TYPE[v], 3), v))
    n = len(nb)

    def lab(v):
        if v in labmap:
            return labmap[v]
        return enh_label(v) if TYPE[v] == "Enhancer" else v

    ang = {v: np.pi / 2 - 2 * np.pi * (i + 0.5) / n for i, v in enumerate(nb)}
    pos = {v: np.array([np.cos(ang[v]), np.sin(ang[v])]) for v in nb}
    pos[seed] = np.zeros(2)
    halo = [pe.withStroke(linewidth=3.2, foreground="white")]
    rows = []
    W = float(eg["panel_inches"])
    fig, axs = plt.subplots(1, len(C), figsize=(W * len(C), 14.5), squeeze=False)
    axs = axs[0]
    fig.subplots_adjust(left=0.005, right=0.995, top=0.86, bottom=0.135, wspace=0.02)
    ARC_T, NODE_T = [], []
    for ax, c in zip(axs, C):
        se = {e: x for e, x in E[c].items() if seed in e}
        linked = {u for e in se for u in e if u != seed}
        for m in ORDER:
            vs = [v for v in nb if MOD[v] == m]
            if not vs:
                continue
            a0, a1 = ang[vs[0]] + np.pi / n, ang[vs[-1]] - np.pi / n
            tt = np.linspace(a0, a1, 60)
            ax.plot(ARC_R * np.cos(tt), ARC_R * np.sin(tt), color=MCOL[m], lw=9, solid_capstyle="butt", alpha=0.9, zorder=0)
            am = (a0 + a1) / 2
            R0 = float(eg["arc_label_radius"])
            ARC_T.append((ax.text(R0 * np.cos(am), R0 * np.sin(am), m, ha="center", va="center", fontsize=ARC_FS,
                                  fontweight="bold", color=MCOL[m], path_effects=halo, zorder=6), am))
        for (a, b), x in E[c].items():
            if seed in (a, b) or a not in pos or b not in pos:
                continue
            ax.plot(*zip(pos[a], pos[b]), color=PP_COL, lw=PP_LW, alpha=PP_A, zorder=0.5)
            rows.append(dict(condition=c, node_1=a, node_2=b, is_partner_partner=True,
                             both_linked_to_seed_here=a in linked and b in linked, **x))
        for (a, b), x in sorted(se.items(), key=lambda kv: abs(kv[1]["pcor"])):
            u = b if a == seed else a
            lw = 1.5 + 90 * abs(x["pcor"])
            if x["prior"]:
                ax.plot(*zip(pos[seed], pos[u]), color="black", lw=lw + 3.0, zorder=1.4, solid_capstyle="round")
            ax.plot(*zip(pos[seed], pos[u]), color=POS if x["pcor"] > 0 else NEG, lw=lw, zorder=1.5, solid_capstyle="round")
            rows.append(dict(condition=c, node_1=a, node_2=b, is_partner_partner=False, both_linked_to_seed_here=True, **x))
        for v in nb:
            on = v in linked
            mk = markmap.get(v, "o")
            ax.scatter(*pos[v], s=(300 if mk != "o" else 260 if TYPE[v] != "Enhancer" else 160), marker=mk,
                       c=TYPE_COL.get(TYPE[v], "#888888"), ec=mcol(v), lw=3.0, zorder=3, alpha=1.0 if on else 0.22)
            t = ang[v]
            dg = np.degrees(t) % 360
            flip = 90 < dg < 270
            uu = np.array([np.cos(t), np.sin(t)])
            NODE_T.append(ax.text(*(pos[v] + LAB_R * uu), lab(v), rotation=dg + (180 if flip else 0), rotation_mode="anchor",
                                  ha="right" if flip else "left", va="center", fontsize=NODE_FS,
                                  fontweight="bold" if (TYPE[v] == "TF" or v in labmap) else "normal",
                                  style="italic" if TYPE[v] != "Enhancer" else "normal",
                                  color=INK if on else "#C4C4C4", zorder=5, path_effects=halo))
        ax.scatter(0, 0, s=1900, marker=smark, c=TYPE_COL.get(TYPE[seed], "#888888"), ec="black", lw=2.2, zorder=6)
        if lab_in:
            ax.text(0, 0, lab_in, ha="center", va="center", fontsize=SEED_FS, fontweight="bold", color="white", zorder=7)
        else:
            ax.text(0, -0.17, seed if TYPE[seed] != "Enhancer" else enh_label(seed), ha="center", va="top",
                    fontsize=SEED_FS, fontweight="bold", color=INK, zorder=7, path_effects=halo)
        npos = sum(x["pcor"] > 0 for x in se.values())
        ax.set_title(c, fontsize=PT_FS, fontweight="bold", color=ctx.text_colour(NET[c][0]), pad=46)
        ax.text(0.5, 1.012, f"{len(se)} link{'s' if len(se) != 1 else ''} of {lab_in or seed} ({npos} positive and "
                f"{len(se) - npos} negative)", transform=ax.transAxes, ha="center", va="bottom", fontsize=SUB_FS, color=GREY)
        ax.set_xlim(-2.0, 2.0)
        ax.set_ylim(-2.0, 2.0)
        ax.set_aspect("equal")
        ax.axis("off")
    joined = ", ".join(C[:-1]) + " and " + C[-1] if len(C) > 1 else C[0]
    fig.suptitle(spec.get("title") or f"Links of {key} in the {joined} networks", fontsize=SUP_FS, fontweight="bold",
                 color=NAVY, y=0.985)
    mods_present = [m for m in ORDER if any(MOD[v] == m for v in nb)]
    H = [Line2D([], [], marker=smark, ls="", mfc=TYPE_COL.get(TYPE[seed], "#888888"), mec="black", mew=1.5, ms=18, label=key),
         Line2D([], [], marker="o", ls="", mfc=TYPE_COL["TF"], mec="white", ms=14, label="TF"),
         Line2D([], [], marker="o", ls="", mfc=TYPE_COL["HVG"], mec="white", ms=14, label="gene"),
         Line2D([], [], marker="o", ls="", mfc=TYPE_COL["Enhancer"], mec="white", ms=12, label="enhancer"),
         Line2D([0], [0], color=POS, lw=4, label="positive link"), Line2D([0], [0], color=NEG, lw=4, label="negative link"),
         Line2D([0], [0], color=POS, lw=4, path_effects=[pe.Stroke(linewidth=7.5, foreground="black"), pe.Normal()],
                label="pair in the prior"),
         Line2D([0], [0], color=PP_COL, lw=1.6, alpha=0.6, label="link among these nodes (light)")]
    marked = sorted({markmap[v] for v in nb if v in markmap and markmap[v] != "o"})
    for mk in marked:
        H.append(Line2D([], [], marker=mk, ls="", mfc="#777777", mec="white", ms=13, label="labelled node (ego.node_labels)"))
    H += [Line2D([0], [0], color=MCOL[m], lw=9, label=module_label(m, MNAME)) for m in mods_present]
    fig.legend(handles=H, loc="lower center", ncol=5, frameon=False, fontsize=LEG_FS, bbox_to_anchor=(0.5, 0.035),
               columnspacing=2.2)
    fig.text(0.5, 0.008, f"Every node linked to {lab_in or seed} in any of {nets_desc(NET, C)} (called links, "
             f"{ctx.call}), same position in each panel; faded = no link to it in that network; light grey = links among these "
             "nodes." + (f" Outer arcs / node rims = module ({', '.join(mods_present)})." if mods_present else ""),
             ha="center", fontsize=FOOT_FS, color=GREY)
    # arc labels pushed outward in 0.03 steps (max r 2.10) until clear of every node label of their panel
    fig.canvas.draw()
    rd = fig.canvas.get_renderer()
    nlab = [(n_.axes, n_.get_window_extent(rd)) for n_ in NODE_T]
    for t, am in ARC_T:
        r = float(eg["arc_label_radius"])
        while r < 2.10 - 1e-9:
            b = t.get_window_extent(rd)
            if not any(ax_ is t.axes and b.x0 < o.x1 + 4 and b.x1 > o.x0 - 4 and b.y0 < o.y1 + 4 and b.y1 > o.y0 - 4
                       for ax_, o in nlab):
                break
            r += 0.03
            t.set_position((r * np.cos(am), r * np.sin(am)))
    save_fig(ctx, fig, stem, dpi=250, bbox_inches=None)
    plt.close(fig)

    T = pd.DataFrame(rows)
    T["called"] = True
    T["prior_in_prior_file"] = [tuple(sorted([a, b])) in prior_pairs for a, b in zip(T.node_1, T.node_2)]
    T["module_1"] = T.node_1.map(MOD) if MOD else ""
    T["module_2"] = T.node_2.map(MOD) if MOD else ""
    T["type_1"] = T.node_1.map(TYPE)
    T["type_2"] = T.node_2.map(TYPE)
    T["partner"] = np.where(T.is_partner_partner, "", np.where(T.node_1 == seed, T.node_2, T.node_1))
    for c in C:
        for r in T[T.condition == c].itertuples():
            agree(tuple(sorted([r.node_1, r.node_2])) in E[c], f"{c}: drawn edge {r.node_1}-{r.node_2} not called")
    T = T.rename(columns={"q": "q_perm", "cls": "edge_class"})
    T = T[["condition", "node_1", "node_2", "partner", "type_1", "type_2", "module_1", "module_2", "is_partner_partner",
           "both_linked_to_seed_here", "pcor", "q_perm", "called", "prior", "prior_in_prior_file", "edge_class"]]
    write_tsv(ctx, T.sort_values(["condition", "is_partner_partner", "pcor"], ascending=[True, True, False]),
              f"{stem}_edges.tsv")
    cnt = {c: dict(seed=DEG[c], pp=int((T.condition.eq(c) & T.is_partner_partner).sum()),
                   pp_both=int((T.condition.eq(c) & T.is_partner_partner & T.both_linked_to_seed_here).sum())) for c in C}
    deg_txt = ", ".join(f"{c} {cnt[c]['seed']}" for c in C)
    pp_txt = ", ".join(f"{c} {cnt[c]['pp']}" for c in C)
    note = ""
    if spec.get("note_partner"):
        note = partner_note(ctx, spec, seed, str(spec["note_partner"]), C, NET, E, stem)
    cap = (f"Links of {key} in the {joined} networks ({nets_desc(NET, C)}, links called at {ctx.call}). The node is "
           f"in the centre. Around it are all {n} nodes linked to it in at least one network, at the same position in each "
           "panel" + (f" and grouped by module (outer arcs and node rims; modules present: {', '.join(mods_present)}"
                      + (f"; the centre node is in {MOD[seed]}" if MOD else "") + ")" if mods_present else "")
           + ". A node with no link to it in that network is faded. Links: green = positive, red = negative partial "
           "correlation, width increases with |pcor|, black outline = pair in the prior. Light grey lines = called links "
           f"among these nodes in that network. Links of the centre node: {deg_txt}. "
           f"Light links among the {n} nodes: {pp_txt} (of which between "
           f"two partners in that same network: {', '.join(str(cnt[c]['pp_both']) for c in C)})." + note)
    write_caption(ctx, f"{stem}_caption.txt", cap)
    print(f"{seed}: degrees {DEG}, ring {n}, light links {[cnt[c]['pp'] for c in C]}", flush=True)


def partner_note(ctx, spec, seed, partner, C, NET, E, stem):
    rows = []
    for c in C:
        g, net = NET[c]
        q = read_tsv(os.path.join(ctx.called_dir(g, ctx.arm_with, net), "pairs_q.tsv.gz"),
                     ("network", "node_1", "node_2", "pcor", "called"), "all tested pairs", comment="#")
        hit = q[(q.network == net) & (((q.node_1 == seed) & (q.node_2 == partner)) | ((q.node_1 == partner) & (q.node_2 == seed)))]
        if len(hit) != 1:
            fail("E592", f"ego.nodes[{seed}].note_partner {partner!r}: {len(hit)} rows in {g}/{net} pairs_q (1 expected)")
        r = hit.iloc[0]
        called = str(r.called).upper() == "TRUE"
        agree(called == (tuple(sorted([seed, partner])) in E[c]), f"{c}: pairs_q called flag of {seed}-{partner} != called network")
        if "q_perm" not in q.columns and "q" not in q.columns:
            fail("E591", f"{g}/{net} pairs_q.tsv.gz has no q column (q_perm or q): rerun the calling step")
        qv = float(r.q_perm) if "q_perm" in q.columns else float(r.q)
        rows.append(dict(condition=c, node_1=seed, node_2=partner, pcor=float(r.pcor), q=qv, called=called,
                         prior=str(r.get("prior", "")).upper() == "TRUE"))
    write_tsv(ctx, pd.DataFrame(rows), f"{stem}_note_pair.tsv")
    return (f" {spec.get('label') or seed}–{partner} pair: " + "; ".join(f"{x['condition']} {x['pcor']:+.4f} q {x['q']:.3f} "
                                              f"{'called' if x['called'] else 'not called'}" for x in rows) + ".")


if __name__ == "__main__":
    main()
