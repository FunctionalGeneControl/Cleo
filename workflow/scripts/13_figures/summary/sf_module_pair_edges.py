"""Summary figure: module edge bars WITH the partially shared edges drawn (preprint T2D Fig 2e, versions v1 / v2).

Same inputs, categories and counting rule as sf_module_edges.py (fused AVERAGE networks of
figures.summary.module_edges.groups, 3 or more groups; user-supplied module table), but the edges called in some but not
all networks are drawn too:
  * module_pair_edges_any  (v1): Shared / Any <k> networks (all partial patterns summed) / "<label> only" per group
  * module_pair_edges      (v2): Shared / every partial pattern ("A + B", in group order) / "<label> only" per group
Sign per edge: pos / neg when every network that calls it agrees, else 'sign_differs' (its own hatched segment, never
given either network's sign). Within once, between-module edges for both modules, edge to a node without a module =
outgoing for the one module (as sf_module_edges.py).
Outputs: module_pair_edges_any.{pdf,svg,png} + module_pair_edges_any_counts.tsv, module_pair_edges.{pdf,svg,png} +
module_pair_edges_counts.tsv (module, module_name, category, sign [pos, neg, sign_differs], within, outgoing, total),
module_pair_edges_patterns.tsv (edge-level counts per exact pattern + union), module_pair_edges_sign_differs.tsv (the
partially shared or shared edges whose sign differs, with each network's pcor), module_pair_edges_caption.txt.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sf_common import np, pd, check, fail, get_ctx, apply_style, save_fig, write_tsv, write_caption, done  # noqa: E402
from sf_modules_lib import Modules, edge_dict, multi_groups, patterns, UNASSIGNED  # noqa: E402

ctx, _ = get_ctx()
CFG = ctx.cfg.get("module_edges") or {}
PCFG = ctx.cfg.get("module_pair_edges") or {}
MOD = Modules(ctx)
G = multi_groups(ctx, "module_edges")
if len(G) < 3:
    fail("E592", f"module_pair_edges needs 3 or more groups (module_edges.groups = {G}); with 2 groups use module_edges")
LAB = [ctx.label(g) for g in G]
NUM = {3: "three", 4: "four", 5: "five", 6: "six"}
net = {lab: edge_dict(ctx, g, "average") for g, lab in zip(G, LAB)}
union = set().union(*[set(d) for d in net.values()])
PART = patterns(LAB, 2, len(LAB) - 1)
ONLY = [f"{lab} only" for lab in LAB]
PATS = ["Shared"] + PART + ONLY
ANY = "Any two" if len(LAB) == 3 else "Partially shared"
pat_of, sign_of, flip_rows = {}, {}, []
for e in union:
    present = [lab for lab in LAB if e in net[lab]]
    pat = "Shared" if len(present) == len(LAB) else (f"{present[0]} only" if len(present) == 1 else " + ".join(present))
    signs = {net[lab][e] > 0 for lab in present}
    if len(signs) == 1:
        s = "pos" if signs.pop() else "neg"
    else:
        s = "sign_differs"
        flip_rows.append(dict(node_1=e[0], node_2=e[1], module_1=MOD.module(e[0]), module_2=MOD.module(e[1]), pattern=pat,
                              **{f"pcor_{lab}": net[lab].get(e, np.nan) for lab in LAB}))
    pat_of[e], sign_of[e] = pat, s
n_pat = {p: sum(1 for v in pat_of.values() if v == p) for p in PATS}
n_flip = {p: sum(1 for e, v in pat_of.items() if v == p and sign_of[e] == "sign_differs") for p in PATS}
check(sum(n_pat.values()) == len(union), "exact patterns do not sum to the union")
for lab in LAB:
    mine = [p for p in PART if lab in p.split(" + ")]
    check(len(net[lab]) == n_pat["Shared"] + sum(n_pat[p] for p in mine) + n_pat[f"{lab} only"],
          f"{lab}: network != shared + its partial patterns + only")

MODS = MOD.order
SIGNS = ("pos", "neg", "sign_differs")
cnt = {(m, p, w, s): 0 for m in MODS for p in PATS + [ANY] for w in ("in", "out") for s in SIGNS}
n_between = {p: 0 for p in PATS}
n_in = {p: 0 for p in PATS}
n_un1 = {p: 0 for p in PATS}
for e in union:
    ma, mb = MOD.module(e[0]), MOD.module(e[1])
    p = pat_of[e]
    if ma == mb == UNASSIGNED:
        continue
    if ma == mb:
        tg = [(ma, "in")]
        n_in[p] += 1
    else:
        tg = [(m, "out") for m in (ma, mb) if m != UNASSIGNED]
        if len(tg) == 2:
            n_between[p] += 1
        else:
            n_un1[p] += 1
    for m, w in tg:
        cnt[(m, p, w, sign_of[e])] += 1
for m in MODS:
    for w in ("in", "out"):
        for s in SIGNS:
            cnt[(m, ANY, w, s)] = sum(cnt[(m, p, w, s)] for p in PART)
for p in PATS:
    tin = sum(cnt[(m, p, "in", s)] for m in MODS for s in SIGNS)
    tout = sum(cnt[(m, p, "out", s)] for m in MODS for s in SIGNS)
    check(tin == n_in[p] and tout == 2 * n_between[p] + n_un1[p], f"{p}: per-module double counting check failed")
CATS1 = ["Shared", ANY] + ONLY
CATS2 = ["Shared"] + PART + ONLY


def table(cats):
    return pd.DataFrame([dict(module=m, module_name=MOD.name(m), category=c, sign=s, within=cnt[(m, c, "in", s)],
                              outgoing=cnt[(m, c, "out", s)], total=cnt[(m, c, "in", s)] + cnt[(m, c, "out", s)])
                         for m in MODS for c in cats for s in SIGNS])


write_tsv(ctx, table(CATS1), "module_pair_edges_any_counts.tsv")
write_tsv(ctx, table(CATS2), "module_pair_edges_counts.tsv")
fr = pd.DataFrame(flip_rows, columns=["node_1", "node_2", "module_1", "module_2", "pattern"] + [f"pcor_{lab}" for lab in LAB])
write_tsv(ctx, fr.sort_values(["pattern", "node_1", "node_2"]), "module_pair_edges_sign_differs.tsv")
bm = {p: sum(1 for e, v in pat_of.items() if v == p and MOD.module(e[0]) != MOD.module(e[1])
             and UNASSIGNED not in (MOD.module(e[0]), MOD.module(e[1]))) for p in PATS}
write_tsv(ctx, pd.DataFrame([dict(pattern=p, edges=n_pat[p], sign_differs=n_flip[p], between_modules=bm[p]) for p in PATS]
                            + [dict(pattern="union", edges=len(union), sign_differs=sum(n_flip.values()),
                                    between_modules=np.nan)]), "module_pair_edges_patterns.tsv")

# ── figures ─────────────────────────────────────────────────────────────────────────────────────────────────────────
plt = apply_style(ctx, {"hatch.linewidth": 1.0})
from matplotlib.colors import to_rgb  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

fs = ctx.cfg["style"]["font_size"]
tint = lambda h, a: tuple(a * np.array(to_rgb(h)) + (1 - a) * np.ones(3))  # noqa: E731
user = {**(CFG.get("category_colours") or {}), **(PCFG.get("category_colours") or {})}
AUTO = ["#3F5F8C", "#C9A227", "#2A8C9E", "#B5542A", "#6A4C93", "#8C6D31", "#1B7837", "#B2182B"]   # partial patterns
DARK, LIGHT, EDGE = {}, {}, {}
for i, c in enumerate(["Shared", ANY] + PART + ONLY):
    if c == "Shared":
        d, ed = "#222222", "#222222"
    elif c in ONLY:
        g = G[ONLY.index(c)]
        d, ed = ctx.colour(g), ctx.text_colour(g)
    elif c == ANY:
        d = ed = AUTO[0]
    else:
        d = ed = AUTO[1 + PART.index(c) % (len(AUTO) - 1)]
    uc = list(user.get(c) or [])
    DARK[c] = uc[0] if uc else d
    LIGHT[c] = uc[1] if len(uc) > 1 else tint(DARK[c], 0.35)
    EDGE[c] = uc[2] if len(uc) > 2 else (ed if not uc else DARK[c])
FLIPC = "#808080"
LEGL = {"Shared": f"Shared (all {NUM.get(len(LAB), len(LAB))})", ANY: f"{ANY} networks" if ANY == "Any two" else ANY}
slot = 12.6 * 0.835 / (7 * 4 + 6 * 1.1)                  # inches per bar slot (the approved 2e)


def draw(cats, base, ncol_leg=4):
    nb = len(cats)
    tot = {(m, c): sum(cnt[(m, c, w, s)] for w in ("in", "out") for s in SIGNS) for m in MODS for c in cats}
    xmax = max(max(tot.values()), 1)
    bh, gap = 0.8, 1.1
    figh = slot * (len(MODS) * nb + (len(MODS) - 1) * gap) + 0.63 + 2.25
    fig = plt.figure(figsize=(11, figh))
    axh = 1 - (2.25 + 0.63) / figh
    axN = fig.add_axes([0.0, 0.63 / figh, 0.36, axh])
    ax = fig.add_axes([0.37, 0.63 / figh, 0.60, axh])
    ytick, y0, any_flip = {}, 0.0, False
    for m in MODS[::-1]:
        ys = [y0 + j for j in range(nb)][::-1]
        for c, y in zip(cats, ys):
            p = cnt[(m, c, "in", "pos")] + cnt[(m, c, "out", "pos")]
            n = cnt[(m, c, "in", "neg")] + cnt[(m, c, "out", "neg")]
            f = cnt[(m, c, "in", "sign_differs")] + cnt[(m, c, "out", "sign_differs")]
            if p:
                ax.barh(y, p, bh, color=DARK[c], edgecolor=EDGE[c], linewidth=0.9)
            if n:
                ax.barh(y, n, bh, left=p, color=LIGHT[c], edgecolor=EDGE[c], linewidth=0.9)
            if f:
                any_flip = True
                ax.barh(y, f, bh, left=p + n, color="white", edgecolor=FLIPC, hatch="////", linewidth=0.9)
            ax.text(p + n + f + xmax * 0.012, y, f"{p + n + f}", va="center", ha="left", fontsize=fs - 2, color="#333333")
        ytick[m] = (ys[0] + ys[-1]) / 2
        ax.axhspan(ys[-1] - 0.5, ys[0] + 0.5, color="#F4F4F4" if MODS.index(m) % 2 == 0 else "white", zorder=0)
        y0 += nb + gap
    ax.set_ylim(-0.6, y0 - gap - 0.4)
    ax.set_xlim(0, xmax * 1.13)
    ax.set_yticks([])
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="x", labelsize=fs - 1)
    ax.xaxis.grid(True, color="#E2E2E2", linewidth=0.7)
    ax.set_axisbelow(True)
    ax.set_xlabel("Edges touching a module member (inside + outgoing)", fontsize=fs)
    axN.axis("off")
    axN.set_ylim(ax.get_ylim())
    axN.set_xlim(0, 1)
    for m in MODS:
        axN.text(0.98, ytick[m], MOD.label(m), ha="right", va="center", fontsize=fs, fontweight="bold",
                 color=MOD.text_colour(m), linespacing=1.15)
    cols = [[Patch(facecolor=DARK[c], edgecolor=EDGE[c], lw=0.9, label=f"{LEGL.get(c, c)}, positive"),
             Patch(facecolor=LIGHT[c], edgecolor=EDGE[c], lw=0.9, label=f"{LEGL.get(c, c)}, negative")] for c in cats]
    if any_flip:
        cols.append([Patch(facecolor="white", edgecolor=FLIPC, hatch="////", lw=0.9, label="Sign differs"),
                     Patch(facecolor="none", edgecolor="none", label=" ")])
    ytop = 1 - 0.62 / figh
    for i in range(0, len(cols), ncol_leg):
        b = cols[i:i + ncol_leg]
        fig.legend(handles=[x for col in b for x in col], loc="upper center", bbox_to_anchor=(0.5, ytop), ncol=len(b),
                   fontsize=fs - 2.5, frameon=False, handlelength=1.4, handleheight=1.1, columnspacing=1.0,
                   handletextpad=0.5)
        ytop -= 0.78 / figh
    fig.text(0.5, 1 - 0.06 / figh, CFG.get("title", "Shared and group-specific links of each module's members"),
             ha="center", va="top", fontsize=fs + 3, fontweight="bold")
    save_fig(ctx, fig, base)
    plt.close(fig)
    return any_flip


draw(CATS1, "module_pair_edges_any")
draw(CATS2, "module_pair_edges")
flip_txt = "; ".join(f"{p} {n_flip[p]} of {n_pat[p]:,}" for p in ["Shared"] + PART)
cap = (f"Shared, partially shared and group-specific links of each module's members (fused average networks of "
       f"{', '.join(LAB)}; {ctx.call}, arm {ctx.arm_with}). module_pair_edges_any: Shared = called in all networks; {ANY} "
       f"= called in some but not all (patterns summed); '<group> only' = called in that one network only. "
       "module_pair_edges: every partial pattern drawn separately. Counting as module_edges (inside once; an edge "
       "between two modules counts for both). Dark = positive partial correlation, light = negative, hatched grey = the "
       f"networks that call the edge disagree on its sign (never given either sign): {flip_txt}. Network sizes: "
       + ", ".join(f"{lab} {len(net[lab]):,}" for lab in LAB) + " edges. Raw counts, descriptive.")
write_caption(ctx, "module_pair_edges_caption.txt", cap)
print(pd.Series(n_pat).to_string(), "\n", pd.Series(n_flip).to_string())
done()
