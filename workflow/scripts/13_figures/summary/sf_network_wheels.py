"""Network wheels: one module wheel per group's called network + all groups side by side + the shared network
(module 13 summary figure). Ported from the approved preprint wheel figures (same layout
algorithm for every dataset). Modules: the module 12 communities by default, or figures.summary.modules.table.

Layout (one layout for every panel, on the union of the drawn networks, edge weight = max |pcor|): modules pinned on a
circle, the module with the most between-module edges in the centre, TFs / genes on a ring inside each module (spectral
order), enhancers on the module rim next to their neighbours, between-module edges as faint curves; nodes without a link
in that network faded; node size = that network's PageRank (shared network: the mean). Module titles "S#: Name".
Shared network = pairs called in EVERY drawn network with the same sign (mean pcor; prior / class must agree).
Optional (off by default): variant-seed markers (selected_features set_role == variant_seed, numbered V1.. by position;
a column Cleo v0.1.0 core does not write) -- figures.summary.network_wheels.variant_seeds.
Writes wheel_<group>.{pdf,svg,png}, wheels_all.*, shared_network.* (when 2+ groups), <name>_module_counts.tsv,
<name>_shared_counts.tsv, <name>_caption.txt.
CLI: python sf_network_wheels.py --config c.yaml --root <network root> --out <dir>
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sf_common import (np, pd, fail, check, agree, get_ctx, read_tsv, apply_style, save_fig, write_tsv,  # noqa: E402
                       write_caption, done, deep_merge)
from sf_pagerank_lib import load_modules, darker, _mod_key  # noqa: E402

NW_DEFAULTS = {"name": "network_wheels", "groups": [], "network": "average", "shared": True, "variant_seeds": False,
               "panel_inches": 16, "fill_alpha": {}, "unassigned": "unassigned"}
POS, NEG = "#2E8B57", "#C0392B"
TYPE_COL = {"TF": "#D4A017", "HVG": "#CC5500", "Enhancer": "#7E57C2"}
TITLE_FS, MOD_FS, CNT_FS, KEY_FS = 24, 18, 16, 16
LAB_BIG, LAB_SMALL = 9, 8
Y_OFF, ONE_LINE, ENH_PACK, ENH_MINANG = 0.35, 26, 0.62, 0.055
BETW_A = (0.12, 0.035)
BETW_A_SHARED = (0.5, 0.25)
CHAR_W, LAB_H = 0.27, 0.68
RING_GAP, LINE_U, LIM_PAD, ARC_GAP = 6.0, 1.15, 2.0, 3.2
SEED_FADE, SEED_FADE_LEG, SEED_LAB_COL, SEED_LAB_FADED, V_OFF = 0.2, 0.35, "#3B1F6B", "#BBB", 17
ALL_WORD = {2: "both", 3: "all three", 4: "all four", 5: "all five"}


def network_of(ctx, g, net):
    """The group's drawn network: <network> for a multi-sample group, its ridge_<s> network for a 1-sample group."""
    if ctx.is_one_sample_group(g):
        s = ctx.samples(g)
        return f"ridge_{s[0]}"
    return net


def main():
    ctx, _ = get_ctx()
    nw = deep_merge(NW_DEFAULTS, ctx.cfg.get("network_wheels") or {})
    groups = list(nw["groups"]) or ctx.group_ids
    for g in groups:
        ctx.group(g)
    plt = apply_style(ctx)
    from matplotlib.patches import Circle, PathPatch
    from matplotlib.path import Path
    from matplotlib.lines import Line2D
    import matplotlib.patheffects as pe
    import networkx as nx

    feat = read_tsv(os.path.join(ctx.root, "global", "features", "selected_features.tsv"), ("feature", "type"), "selected features")
    MOD, NAMES, MCOL = load_modules(ctx, nodes=list(feat.feature), required=True)
    TYP = dict(zip(feat.feature.astype(str), feat.type))
    UNA = str(nw["unassigned"])
    M = {v: dict(type=TYP[v], module=MOD[v]) for v in feat.feature.astype(str)}
    rng = np.random.default_rng(42)
    LAB = {g: ctx.label(g) for g in groups}
    EDGES, PR, NET = {}, {}, {}
    for g in groups:
        net = network_of(ctx, g, nw["network"])
        NET[g] = net
        df, sm = read_called(ctx, g, ctx.arm_with, net, ("network", "node_1", "node_2", "pcor", "edge_class"))
        agree(int(sm.n_called) == len(df), f"{g}/{net}: summary n_called {sm.n_called} != {len(df)} edges")
        E = {}
        for r in df.itertuples():
            agree(r.network == net, f"{g}: called_edges network column {r.network} != {net}")
            a, b = sorted([str(r.node_1), str(r.node_2)])
            agree((a, b) not in E, f"{g}/{net}: duplicated pair {a}-{b}")
            E[(a, b)] = dict(pcor=float(r.pcor), cls=r.edge_class, prior=str(getattr(r, "prior", "")).upper() == "TRUE")
        EDGES[LAB[g]] = E
        p = read_tsv(os.path.join(ctx.called_dir(g, ctx.arm_with, net), "pagerank.tsv"), ("network", "node", "pagerank"), "PageRank")
        PR[LAB[g]] = {str(n): float(x) for n, x, w in zip(p.node, p.pagerank, p.network) if w == net}
        agree(set(PR[LAB[g]]) == set(M), f"{g}/{net}: pagerank.tsv nodes != selected features")
    C = [LAB[g] for g in groups]
    U = {}
    for E in EDGES.values():
        for k, d in sorted(E.items()):
            U[k] = max(U.get(k, 0.0), abs(d["pcor"]))
    nodes = sorted(M)
    mods = sorted({d["module"] for d in M.values() if d["module"] != UNA}, key=_mod_key)
    members = {m: [v for v in nodes if M[v]["module"] == m] for m in mods}
    loose = [v for v in nodes if M[v]["module"] == UNA]
    for m in mods:
        NAMES.setdefault(m, m)
    FILL_A = {m: float((nw["fill_alpha"] or {}).get(m, 0.20)) for m in mods}
    ECOL = {m: darker(MCOL[m], 0.2) for m in mods}
    MSEP = ": "

    # ── layout (verbatim port of the approved preprint wheels) ──
    out_edges = {m: sum(1 for (a, b) in U if (M[a]["module"] == m) != (M[b]["module"] == m)) for m in mods}
    centre = max(mods, key=lambda m: (out_edges[m], len(members[m])))
    ring = sorted([m for m in mods if m != centre], key=lambda m: -len(members[m]))
    rad = {m: max(1.4, 0.9 * np.sqrt(len(members[m]))) for m in mods}
    RC = {}
    for m in mods:
        core_m = [v for v in members[m] if M[v]["type"] != "Enhancer"]
        has_enh = any(M[v]["type"] == "Enhancer" for v in members[m])
        need = (CHAR_W * max((len(v) for v in core_m), default=0) + len(core_m) * LAB_H / (2 * np.pi)) if len(core_m) > 1 else 0.0
        RC[m] = max(rad[m] * (0.62 if has_enh else 0.8), need)
        n_enh = sum(M[v]["type"] == "Enhancer" for v in members[m])
        if n_enh > len(core_m):
            rad[m] = max(1.4, ENH_PACK * np.sqrt(len(members[m])), RC[m] + 1.3)
        rad[m] = max(rad[m], RC[m] + 1.3 if has_enh else RC[m] / 0.8)
    R_ring = max(rad[centre] + max([rad[m] for m in ring], default=0) + RING_GAP,
                 sum(2 * rad[m] * 1.08 + ARC_GAP for m in ring) / (2 * np.pi))
    centres = {centre: np.array([0.0, 0.0])}
    _w = [2 * rad[m] * 1.08 + ARC_GAP for m in ring]
    _tot = sum(_w) or 1.0
    _acc = 0.0
    for m, w_ in zip(ring, _w):
        t = np.pi / 2 - 2 * np.pi * (_acc + w_ / 2) / _tot
        _acc += w_
        centres[m] = R_ring * np.array([np.cos(t), np.sin(t)])

    def fiedler_order(Gc):
        out = []
        comps = sorted((sorted(c) for c in nx.connected_components(Gc)), key=lambda c: (-len(c), c[0]))
        for c in comps:
            if len(c) <= 2:
                out += c
                continue
            L = nx.laplacian_matrix(Gc, nodelist=c, weight="w").toarray().astype(float)
            _, V = np.linalg.eigh(L)
            f = V[:, 1]
            if f[0] > 0:
                f = -f
            out += [c[i] for i in np.lexsort((np.arange(len(c)), np.round(f, 10)))]
        return out

    pos, LABEL_ANG = {}, {}
    for m in mods:
        G = nx.Graph()
        G.add_nodes_from(members[m])
        G.add_edges_from([(a, b, {"w": w_}) for (a, b), w_ in U.items() if a in G and b in G])
        core = [v for v in G if M[v]["type"] != "Enhancer"]
        enh = [v for v in G if M[v]["type"] == "Enhancer"]
        Gc = G.subgraph(core)
        try:
            order = fiedler_order(Gc) if Gc.number_of_edges() and len(core) > 2 else sorted(core)
        except Exception:  # noqa: BLE001
            order = sorted(core)
        ang = {}
        for k, v in enumerate(order):
            t = 2 * np.pi * k / max(len(order), 1) + np.pi / 2
            ang[v] = t
            pos[v] = centres[m] + RC[m] * np.array([np.cos(t), np.sin(t)])
        if len(order) == 1:
            pos[order[0]] = centres[m].copy()
        placed = []
        for j, v in enumerate(sorted(enh, key=lambda v: (-G.degree(v), v))):
            if len(order) <= 1:
                t = np.pi / 2 + 2 * np.pi * j / len(enh)
                placed.append(t)
                pos[v] = centres[m] + rad[m] * 0.93 * np.array([np.cos(t), np.sin(t)])
                continue
            nb = [u for u in G.neighbors(v) if u in ang]
            t = np.angle(np.mean([np.exp(1j * ang[u]) for u in nb])) if nb else rng.uniform(0, 2 * np.pi)
            for _ in range(130):
                if all(abs(np.angle(np.exp(1j * (t - q)))) > ENH_MINANG for q in placed):
                    break
                t += 0.05
            placed.append(t)
            pos[v] = centres[m] + rad[m] * (0.93 if nb else 0.98) * np.array([np.cos(t), np.sin(t)])
        LABEL_ANG.update({v: ang[v] for v in core if len(order) > 1})
    for i, v in enumerate(sorted(loose)):
        t = -np.pi / 2 + (i - (len(loose) - 1) / 2) * 0.12
        pos[v] = (R_ring + max(rad.values()) + 1.2) * np.array([np.cos(t), np.sin(t)])

    # optional variant seeds (needs a set_role column in selected_features.tsv)
    SEED_ORDER, VID = [], {}
    if nw["variant_seeds"]:
        if "set_role" not in feat.columns:
            fail("E591", "network_wheels.variant_seeds is on, but selected_features.tsv has no set_role column")
        sd = feat[feat.set_role == "variant_seed"].copy()
        if sd.empty:
            fail("E592", "network_wheels.variant_seeds is on, but no feature has set_role variant_seed")
        sd["chrn"] = pd.to_numeric(sd.feature.str.split("_").str[0].str.replace("chr", "", regex=False), errors="coerce")
        sd["st"] = sd.feature.str.split("_").str[1].astype(int)
        sd = sd.sort_values(["chrn", "st"], kind="mergesort")
        SEED_ORDER = list(sd.feature.astype(str))
        VID = {v: f"V{i + 1}" for i, v in enumerate(SEED_ORDER)}
        check(all(v in pos and M[v]["module"] != UNA for v in SEED_ORDER), "a variant seed is not placed in a module")

    def mod_title(m):
        t = f"{m}{MSEP}{NAMES[m]}"
        if len(t) <= ONE_LINE:
            return t
        w = t.split(" ")
        lm = lambda i: max(len(" ".join(w[:i])), len(" ".join(w[i:])))  # noqa: E731
        best = min(range(1, len(w)), key=lambda i: (lm(i), -i))
        amp = [i for i in range(1, len(w)) if w[i] == "&" and lm(i) <= lm(best) + 2]
        best = amp[0] if amp else best
        return " ".join(w[:best]) + "\n" + " ".join(w[best:])

    _nl = {m: mod_title(m).count("\n") + 1 for m in mods}
    XL = (min(centres[m][0] - max(rad[m] * 1.08, 6.5) for m in mods) - 1.0,
          max(centres[m][0] + max(rad[m] * 1.08, 6.5) for m in mods) + 1.0)
    YL = (min(centres[m][1] - rad[m] * 1.08 for m in mods) - 0.6,
          max(centres[m][1] + rad[m] * 1.08 + Y_OFF + (_nl[m] + 1) * LINE_U + 0.4 for m in mods) + 0.6)
    if loose:
        XL = (min(XL[0], min(pos[v][0] for v in loose) - 1), max(XL[1], max(pos[v][0] for v in loose) + 1))
        YL = (min(YL[0], min(pos[v][1] for v in loose) - 1), YL[1])
    halo = [pe.withStroke(linewidth=1.6, foreground="white")]

    def draw(ax, c, title=None, subtitle=None, betw=BETW_A):
        E = EDGES[c]
        P = PR[c]
        mx = max(P.values()) or 1.0
        deg = {v: 0 for v in nodes}
        for a, b in E:
            deg[a] += 1
            deg[b] += 1
        for m in mods:
            ax.add_patch(Circle(centres[m], rad[m] * 1.08, fc=MCOL[m], alpha=FILL_A[m], ec="none", zorder=0))
            ax.add_patch(Circle(centres[m], rad[m] * 1.08, fc="none", ec=ECOL[m], alpha=0.9, lw=1.6, zorder=0.1))
        for (a, b), d in E.items():
            if M[a]["module"] == M[b]["module"] and M[a]["module"] != UNA:
                continue
            p, q = pos[a], pos[b]
            direct = d["cls"] == "direct_regulatory"
            ax.add_patch(PathPatch(Path([p, (p + q) / 2 * 0.6, q], [Path.MOVETO, Path.CURVE3, Path.CURVE3]), fc="none",
                                   ec=POS if d["pcor"] > 0 else NEG, lw=0.4 if direct else 0.2,
                                   alpha=betw[0] if direct else betw[1], zorder=1))
        for (a, b), d in E.items():
            if M[a]["module"] != M[b]["module"] or M[a]["module"] == UNA:
                continue
            direct = d["cls"] == "direct_regulatory"
            ls = "-" if direct else ((0, (3, 1.6)) if d["cls"] == "indirect_regulatory" else (0, (0.8, 1.2)))
            if d["prior"]:
                ax.plot(*zip(pos[a], pos[b]), color="black", lw=1.6, alpha=0.7, zorder=2, solid_capstyle="butt")
            ax.plot(*zip(pos[a], pos[b]), color=POS if d["pcor"] > 0 else NEG,
                    lw=0.4 + 18 * abs(d["pcor"]) * (1.0 if direct else 0.5), alpha=0.9 if direct else 0.35, ls=ls, zorder=2.1)
        for t in ("Enhancer", "HVG", "TF"):
            for on in (False, True):
                vs = [v for v in nodes if M[v]["type"] == t and (deg[v] > 0) == on]
                if not vs:
                    continue
                ax.scatter([pos[v][0] for v in vs], [pos[v][1] for v in vs], c=TYPE_COL[t], ec="white", lw=0.4, zorder=3,
                           alpha=1.0 if on else 0.18,
                           s=[(8 if t == "Enhancer" else 25) + (20 if t == "Enhancer" else 260) * P.get(v, 0) / mx for v in vs])
        for v in nodes:
            if M[v]["type"] == "Enhancer":
                continue
            big = P.get(v, 0) / mx > 0.35
            fw = "bold" if (big or M[v]["type"] == "TF") else "normal"
            col = "#222" if deg[v] > 0 else "#BBB"
            if v in LABEL_ANG:
                t = LABEL_ANG[v]
                dg = np.degrees(t) % 360
                flip = 90 < dg < 270
                ax.text(*(pos[v] - 0.22 * np.array([np.cos(t), np.sin(t)])), v, fontsize=LAB_BIG if big else LAB_SMALL,
                        fontweight=fw, rotation=dg + (180 if flip else 0), rotation_mode="anchor",
                        ha="left" if flip else "right", va="center", zorder=4, path_effects=halo, color=col)
            else:
                ax.text(pos[v][0], pos[v][1] + 0.25, v, fontsize=LAB_BIG, fontweight=fw, ha="center", va="bottom", zorder=4,
                        path_effects=halo, color=col)
        for m in mods:
            cc = centres[m]
            n_in = sum(1 for (a, b) in E if M[a]["module"] == m and M[b]["module"] == m)
            ttl = mod_title(m)
            k_n = sum(1 for v in members[m] if deg[v] > 0) if c == "shared" else len(members[m])
            cnt = f"{k_n} node{'' if k_n == 1 else 's'} · {n_in} edge{'' if n_in == 1 else 's'} inside"
            y = cc[1] + rad[m] * 1.08 + Y_OFF
            ax.text(cc[0], y, cnt, ha="center", va="bottom", fontsize=CNT_FS, color="#666", zorder=5, path_effects=halo)
            ax.text(cc[0], y + LINE_U + 0.15, ttl, ha="center", va="bottom", fontsize=MOD_FS, fontweight="bold", color=MCOL[m],
                    zorder=5, path_effects=halo, linespacing=1.05, multialignment="center")
        for v in SEED_ORDER:
            on = deg[v] > 0
            al = 1.0 if on else SEED_FADE
            ax.scatter(*pos[v], s=900, marker="o", c="#EDE4F7", ec=TYPE_COL["Enhancer"], lw=1.6, zorder=0.5, alpha=al)
            ax.scatter(*pos[v], s=170, marker="D", c=TYPE_COL["Enhancer"], ec="white", lw=1.4, zorder=3.2, alpha=al)
            u = pos[v] - centres[M[v]["module"]]
            u = u / (np.linalg.norm(u) or 1.0)
            dx, dy = tuple(V_OFF * u)
            ax.annotate(VID[v], pos[v], xytext=(dx, dy), textcoords="offset points", fontsize=CNT_FS, fontweight="bold",
                        color=SEED_LAB_COL if on else SEED_LAB_FADED,
                        ha="left" if dx > 4 else ("right" if dx < -4 else "center"),
                        va="bottom" if dy > 4 else ("top" if dy < -4 else "center"), zorder=8, path_effects=halo)
        ax.set_xlim(*XL)
        ax.set_ylim(*YL)
        ax.set_aspect("equal")
        ax.axis("off")
        if subtitle:
            ax.text((XL[0] + XL[1]) / 2, YL[1], subtitle, ha="center", va="bottom", fontsize=CNT_FS, color="#555")
        ax.text((XL[0] + XL[1]) / 2, YL[1] + (1.35 if subtitle else 0), title or f"{c} · {len(E):,} edges", ha="center",
                va="bottom", fontsize=TITLE_FS, fontweight="bold", color="black")

    def key_handles(shared=False):
        dot = lambda col, ms, al=1.0: Line2D([], [], ls="none", marker="o", ms=ms, mfc=col, mec="white", alpha=al)  # noqa: E731
        ln = lambda col, ls="-", lw=2.2, al=1.0: Line2D([], [], color=col, ls=ls, lw=lw, alpha=al)  # noqa: E731
        H = [(dot(TYPE_COL["TF"], 13), "TF"), (dot(TYPE_COL["HVG"], 13), "gene"), (dot(TYPE_COL["Enhancer"], 7), "enhancer"),
             (dot(TYPE_COL["HVG"], 13, 0.2), "no shared edge" if shared else "no link in this network"),
             (ln("#555"), "enhancer–gene/TF"), (ln("#555", (0, (3, 1.6))), "gene/TF–gene/TF"),
             (ln("#555", (0, (0.8, 1.2))), "enhancer–enhancer"), (ln("#555", lw=1.0, al=0.35), "between modules"),
             (ln(POS, lw=3), "positive"), (ln(NEG, lw=3), "negative"), (ln("black", lw=5, al=0.7), "prior pair (outline)"),
             (Line2D([], [], ls="none"), f"node size = mean PageRank ({', '.join(C)})" if shared else "node size = PageRank")]
        if SEED_ORDER:
            H.append((Line2D([], [], ls="none", marker="D", ms=12, mfc=TYPE_COL["Enhancer"], mec="white"), "GWAS variant enhancer (V#)"))
            H.append((Line2D([], [], ls="none", marker="D", ms=12, mfc=TYPE_COL["Enhancer"], mec="#888", mew=0.8, alpha=SEED_FADE_LEG),
                      "variant enhancer, no shared edge" if shared else "variant enhancer, no edge in this network"))
        if shared:
            H.append((Line2D([], [], ls="none"), f"line width = mean |pcor| of the {len(C)}"))
        return [h for h, _ in H], [lab for _, lab in H]

    SINGLE = float(nw["panel_inches"])
    asp = (YL[1] - YL[0]) / (XL[1] - XL[0])
    for g, c in zip(groups, C):
        fig, ax = plt.subplots(figsize=(SINGLE, SINGLE * asp))
        draw(ax, c)
        fig.subplots_adjust(left=0, right=1, top=1, bottom=0)
        fig.legend(*key_handles(), loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=4, fontsize=KEY_FS, frameon=False,
                   handlelength=2.4, columnspacing=1.6, handletextpad=0.6)
        save_fig(ctx, fig, f"wheel_{g}")
        plt.close(fig)
    if len(C) > 1:
        fig, axs = plt.subplots(1, len(C), figsize=(SINGLE * len(C), SINGLE * asp))
        fig.subplots_adjust(left=0.0, right=1.0, bottom=0.0, top=1.0, wspace=0.02)
        for ax, c in zip(np.atleast_1d(axs), C):
            draw(ax, c)
        fig.legend(*key_handles(), loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=6, fontsize=KEY_FS, frameon=False,
                   handlelength=2.4, columnspacing=2.0, handletextpad=0.6)
        save_fig(ctx, fig, "wheels_all", dpi=200)
        plt.close(fig)

    # per-network module counts
    rows = []
    for c in C:
        E = EDGES[c]
        for m in mods:
            rows.append(dict(condition=c, module=m, name=NAMES[m], nodes=len(members[m]),
                             TF=sum(M[v]["type"] == "TF" for v in members[m]), gene=sum(M[v]["type"] == "HVG" for v in members[m]),
                             enhancer=sum(M[v]["type"] == "Enhancer" for v in members[m]),
                             nodes_with_link=sum(1 for v in members[m] if any(v in k for k in E)),
                             edges_inside=sum(1 for (a, b) in E if M[a]["module"] == m and M[b]["module"] == m),
                             pagerank_share=100 * sum(PR[c].get(v, 0.0) for v in members[m]) / sum(PR[c].values())))
        if loose:
            rows.append(dict(condition=c, module=UNA, name=UNA, nodes=len(loose),
                             TF=sum(M[v]["type"] == "TF" for v in loose), gene=sum(M[v]["type"] == "HVG" for v in loose),
                             enhancer=sum(M[v]["type"] == "Enhancer" for v in loose),
                             nodes_with_link=sum(1 for v in loose if any(v in k for k in E)),
                             edges_inside=sum(1 for (a, b) in E if M[a]["module"] == UNA and M[b]["module"] == UNA),
                             pagerank_share=100 * sum(PR[c].get(v, 0.0) for v in loose) / sum(PR[c].values())))
        rows.append(dict(condition=c, module="between", name="between-module", nodes=0, TF=0, gene=0, enhancer=0,
                         nodes_with_link=0, edges_inside=sum(1 for (a, b) in E if M[a]["module"] != M[b]["module"])))
        tot = sum(r["edges_inside"] for r in rows if r["condition"] == c)
        check(tot == len(E), f"{c}: within + between edges {tot} != {len(E)}")
        check(abs(sum(r.get("pagerank_share", 0) or 0 for r in rows if r["condition"] == c and r["module"] != "between") - 100) < 1e-6,
              f"{c}: PageRank shares do not sum to 100")
    write_tsv(ctx, pd.DataFrame(rows), f"{nw['name']}_module_counts.tsv")

    # shared network: called in every drawn network, same sign in all
    if nw["shared"] and len(C) > 1:
        k_all = sorted(set.intersection(*[set(EDGES[c]) for c in C]))
        SH, n_flip = {}, 0
        for k in k_all:
            ps = [EDGES[c][k]["pcor"] for c in C]
            if not (all(x > 0 for x in ps) or all(x < 0 for x in ps)):
                n_flip += 1
                continue
            agree(len({EDGES[c][k]["prior"] for c in C}) == 1 and len({EDGES[c][k]["cls"] for c in C}) == 1,
                  f"shared pair {k}: prior flag / edge class differ between networks")
            SH[k] = dict(pcor=float(np.mean(ps)), cls=EDGES[C[0]][k]["cls"], prior=EDGES[C[0]][k]["prior"])
        EDGES["shared"] = SH
        PR["shared"] = {v: np.mean([PR[c].get(v, 0.0) for c in C]) for v in nodes}
        sh_nodes = sorted({v for k in SH for v in k})
        allw = ALL_WORD.get(len(C), f"all {len(C)}")
        fig, ax = plt.subplots(figsize=(SINGLE, SINGLE * (YL[1] - YL[0] + 1.4) / (XL[1] - XL[0])))
        fig.subplots_adjust(left=0, right=1, top=1, bottom=0)
        joined = ", ".join(C[:-1]) + " and " + C[-1]
        draw(ax, "shared", title=f"Edges shared by {joined}",
             subtitle=f"{len(SH):,} edges called in {allw} networks · {len(sh_nodes)} nodes", betw=BETW_A_SHARED)
        ax.set_ylim(YL[0], YL[1] + 1.4)
        fig.legend(*key_handles(shared=True), loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=4, fontsize=KEY_FS,
                   frameon=False, handlelength=2.4, columnspacing=1.6, handletextpad=0.6)
        fig.text(0.5, -0.105, f"{len(k_all):,} pairs are called in {allw} {nw['network']} networks; {len(SH):,} have the same "
                 f"sign in {allw} and are drawn ({n_flip} opposite-sign pairs excluded). Descriptive.", ha="center", va="top",
                 fontsize=KEY_FS, color="#555", wrap=True)
        save_fig(ctx, fig, "shared_network")
        plt.close(fig)
        rs = [dict(module=m, name=NAMES[m], nodes_in_module=len(members[m]),
                   nodes_with_shared_edge=sum(1 for v in members[m] if v in sh_nodes),
                   shared_edges_inside=sum(1 for (a, b) in SH if M[a]["module"] == m and M[b]["module"] == m)) for m in mods]
        rs.append(dict(module="between", name="between-module", nodes_in_module=0, nodes_with_shared_edge=0,
                       shared_edges_inside=sum(1 for (a, b) in SH if M[a]["module"] != M[b]["module"])))
        rs.append(dict(module="total", name=f"called in {allw} {len(k_all)}; opposite sign excluded {n_flip}",
                       nodes_in_module=len(nodes), nodes_with_shared_edge=len(sh_nodes), shared_edges_inside=len(SH)))
        write_tsv(ctx, pd.DataFrame(rs), f"{nw['name']}_shared_counts.tsv")
    write_caption(ctx, f"{nw['name']}_caption.txt",
                  f"Module wheels of the {', '.join(f'{c} ({NET[g]})' for g, c in zip(groups, C))} called networks "
                  f"({ctx.call}, {ctx.arm_with} prior arm). Modules = user-supplied module table (not detected by Cleo). "
                  "One layout for every panel; node size = PageRank of that network; faded = no link in that network; "
                  "within-module edges drawn straight (width ~ |pcor|; solid = enhancer–gene/TF, dashed = gene/TF–gene/TF, "
                  "dotted = enhancer–enhancer; black outline = prior pair), between-module edges as faint curves; green = "
                  "positive, red = negative partial correlation." + (" Shared network = pairs called in every network with the "
                                                                     "same sign (mean pcor)." if nw["shared"] and len(C) > 1 else ""))
    done()


from sf_common import read_called  # noqa: E402

if __name__ == "__main__":
    main()
