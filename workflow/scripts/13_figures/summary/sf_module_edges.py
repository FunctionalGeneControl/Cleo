"""Summary figure: shared and group-specific links of each module's members (preprint Fig 1g monocytes / Fig 2e T2D).

Inputs: the fused AVERAGE networks (called/<call>/average/called_edges.tsv.gz, arm figures.summary.arms.with) of the
groups figures.summary.module_edges.groups (default: every group with > 1 sample; 2 or more), and the user-supplied module
table (default: the module 12 communities; or figures.summary.modules.table + optional modules.names).
Categories (edge = unordered node pair): Shared = called in ALL the groups' networks; "<label> only" = called in that one
network only. With 3+ groups, edges called in some but not all networks are not drawn: their per-module counts are written
to module_edges_partial_not_shown.tsv and summarised in the caption (sf_module_pair_edges.py draws them).
Per module (as the preprint): an edge with both ends in the module counts once (within); an edge between two modules
counts as outgoing for BOTH; an edge from a module member to a node without a module counts as outgoing for that module
(an edge between two nodes without a module is not counted). total = within + outgoing. Dark segment = positive pcor,
light = negative; a Shared edge whose sign differs between the networks is its own hatched segment 'sign_differs'
(module_edges.sign_differs_rows: if_any = rows only when such edges exist; always = always a row for Shared).
Outputs: module_edges.{pdf,svg,png}, module_edges_counts.tsv (module, module_name, category, sign, within, outgoing,
total), module_edges_partial_not_shown.tsv (3+ groups), module_edges_caption.txt. Raw counts, descriptive.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sf_common import np, pd, check, fail, get_ctx, apply_style, save_fig, write_tsv, write_caption, done  # noqa: E402
from sf_modules_lib import Modules, edge_dict, multi_groups, patterns, UNASSIGNED  # noqa: E402

ctx, _ = get_ctx()
CFG = ctx.cfg.get("module_edges") or {}
MOD = Modules(ctx)
G = multi_groups(ctx, "module_edges")
if len(G) < 2:
    fail("E592", f"figures.summary.module_edges.groups: {G}; at least 2 multi-sample groups are needed")
LAB = [ctx.label(g) for g in G]
policy = CFG.get("sign_differs_rows", "if_any")
if policy not in ("if_any", "always"):
    fail("E592", f"figures.summary.module_edges.sign_differs_rows must be if_any or always, not {policy!r}")

net = {lab: edge_dict(ctx, g, "average") for g, lab in zip(G, LAB)}
union = set().union(*[set(d) for d in net.values()])
CATS = ["Shared"] + [f"{lab} only" for lab in LAB]
PARTIAL = patterns(LAB, 2, len(LAB) - 1) if len(LAB) >= 3 else []
cat_of, sign_of, part_of = {}, {}, {}
for e in union:
    present = [lab for lab in LAB if e in net[lab]]
    signs = {net[lab][e] > 0 for lab in present}
    s = ("pos" if next(iter(signs)) else "neg") if len(signs) == 1 else "sign_differs"
    if len(present) == len(LAB):
        cat_of[e], sign_of[e] = "Shared", s
    elif len(present) == 1:
        cat_of[e], sign_of[e] = f"{present[0]} only", s
    else:
        part_of[e] = " + ".join(present)
check(len(cat_of) + len(part_of) == len(union), "edge categories do not cover the union")
for lab in LAB:
    n_sh = sum(1 for e, c in cat_of.items() if c == "Shared")
    n_only = sum(1 for e, c in cat_of.items() if c == f"{lab} only")
    n_part = sum(1 for e, p in part_of.items() if lab in p.split(" + "))
    check(n_sh + n_only + n_part == len(net[lab]), f"{lab}: shared + only + partial != network size")
n_flip = sum(1 for e, c in cat_of.items() if c == "Shared" and sign_of[e] == "sign_differs")

MODS = MOD.order
nodes = {n for e in union for n in e}
unassigned = sorted(n for n in nodes if MOD.module(n) == UNASSIGNED)
SIGNS = ["pos", "neg", "sign_differs"]
cnt = {(m, c, w, s): 0 for m in MODS for c in CATS for w in ("in", "out") for s in SIGNS}
pcnt = {(m, p, w): 0 for m in MODS for p in PARTIAL for w in ("in", "out")}
n_in = {c: 0 for c in CATS + PARTIAL}
n_bt = {c: 0 for c in CATS + PARTIAL}
n_un1 = {c: 0 for c in CATS + PARTIAL}
for e in union:
    ma, mb = MOD.module(e[0]), MOD.module(e[1])
    c = cat_of.get(e) or part_of[e]
    if ma == mb == UNASSIGNED:
        continue
    if ma == mb:
        tg = [(ma, "in")]
        n_in[c] += 1
    else:
        tg = [(m, "out") for m in (ma, mb) if m != UNASSIGNED]
        if len(tg) == 2:
            n_bt[c] += 1
        else:
            n_un1[c] += 1
    for m, w in tg:
        if m not in MODS:
            fail("E593", f"module {m!r} of the module table is not in the module order (modules.names)")
        if e in cat_of:
            cnt[(m, c, w, sign_of[e])] += 1
        else:
            pcnt[(m, c, w)] += 1
# within counted once, between twice, module-to-unassigned once
for c in CATS:
    tin = sum(cnt[(m, c, "in", s)] for m in MODS for s in SIGNS)
    tout = sum(cnt[(m, c, "out", s)] for m in MODS for s in SIGNS)
    check(tin == n_in[c] and tout == 2 * n_bt[c] + n_un1[c], f"{c}: per-module double counting check failed")
    if c != "Shared":
        check(all(cnt[(m, c, w, "sign_differs")] == 0 for m in MODS for w in ("in", "out")), f"{c}: sign_differs")

rows = []
for m in MODS:
    for c in CATS:
        signs = ["pos", "neg"] + (["sign_differs"] if c == "Shared" and (policy == "always" or n_flip) else [])
        for s in signs:
            i, o = cnt[(m, c, "in", s)], cnt[(m, c, "out", s)]
            rows.append(dict(module=m, module_name=MOD.name(m), category=c, sign=s, within=i, outgoing=o, total=i + o))
T = pd.DataFrame(rows)
write_tsv(ctx, T, "module_edges_counts.tsv")
if PARTIAL:
    W2 = pd.DataFrame([dict(module=m, module_name=MOD.name(m), pattern=p, within=pcnt[(m, p, "in")],
                            outgoing=pcnt[(m, p, "out")], total=pcnt[(m, p, "in")] + pcnt[(m, p, "out")])
                       for m in MODS for p in PARTIAL])
    write_tsv(ctx, W2, "module_edges_partial_not_shown.tsv")

# ── figure ──────────────────────────────────────────────────────────────────────────────────────────────────────────
plt = apply_style(ctx, {"hatch.color": "#555555", "hatch.linewidth": 1.0})
from matplotlib.colors import to_rgb  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

fs = ctx.cfg["style"]["font_size"]
tint = lambda h, a: tuple(a * np.array(to_rgb(h)) + (1 - a) * np.ones(3))  # noqa: E731
user_cols = CFG.get("category_colours") or {}
DARK, LIGHT, EDGE = {}, {}, {}
for c, g in zip(CATS, [None] + G):
    uc = list(user_cols.get(c) or [])
    dk = uc[0] if uc else ("#222222" if g is None else ctx.colour(g))
    DARK[c], LIGHT[c] = dk, (uc[1] if len(uc) > 1 else tint(dk, 0.35))
    EDGE[c] = dk if g is None else ctx.text_colour(g)
FLIP = "#9A9A9A"
NUM = {3: "three", 4: "four", 5: "five", 6: "six"}
LEG = {"Shared": f"Shared ({' and '.join(LAB) if len(LAB) == 2 else 'all ' + NUM.get(len(LAB), str(len(LAB)))})"}
nb = len(CATS)
tot = T.groupby(["module", "category"]).total.sum()
xmax = max(int(tot.max()), 1)
bar_h, gap = 0.8, 1.1
slot = 0.36                                             # inches per bar slot (preprint 2e: 12.6 * 0.835 / 34.6)
figh = slot * (len(MODS) * nb + (len(MODS) - 1) * gap) + 0.63 + 1.9
fig = plt.figure(figsize=(11.5, figh))
bot, axh = 0.63 / figh, 1 - (0.63 + 1.9) / figh
axN = fig.add_axes([0.0, bot, 0.36, axh])
ax = fig.add_axes([0.37, bot, 0.60, axh])
ytick, y0 = {}, 0.0
for k, m in enumerate(MODS[::-1]):
    ys = [y0 + j for j in range(nb)][::-1]
    for c, y in zip(CATS, ys):
        p = cnt[(m, c, "in", "pos")] + cnt[(m, c, "out", "pos")]
        n = cnt[(m, c, "in", "neg")] + cnt[(m, c, "out", "neg")]
        x = cnt[(m, c, "in", "sign_differs")] + cnt[(m, c, "out", "sign_differs")]
        if p:
            ax.barh(y, p, bar_h, color=DARK[c], edgecolor=EDGE[c], linewidth=0.9)
        if n:
            ax.barh(y, n, bar_h, left=p, color=LIGHT[c], edgecolor=EDGE[c], linewidth=0.9)
        if x:
            ax.barh(y, x, bar_h, left=p + n, facecolor=FLIP, hatch="///", edgecolor="#555555", linewidth=0)
        ax.text(p + n + x + xmax * 0.012, y, f"{p + n + x}", va="center", ha="left", fontsize=fs - 2, color="#333333")
    ytick[m] = (ys[0] + ys[-1]) / 2
    if MODS.index(m) % 2 == 0:
        ax.axhspan(ys[-1] - 0.5, ys[0] + 0.5, color="#F4F4F4", zorder=0)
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
handles = []
for c in CATS:
    handles += [Patch(facecolor=DARK[c], edgecolor=EDGE[c], lw=0.9, label=f"{LEG.get(c, c)}, positive"),
                Patch(facecolor=LIGHT[c], edgecolor=EDGE[c], lw=0.9, label=f"{LEG.get(c, c)}, negative")]
if n_flip:
    handles.append(Patch(facecolor=FLIP, hatch="///", edgecolor="#555555", lw=0, label="Shared, sign differs"))
fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 1 - 0.75 / figh), ncol=min(len(CATS), 4),
           fontsize=fs - 2.5, frameon=False, handlelength=1.4, handleheight=1.1, columnspacing=1.0, handletextpad=0.5)
fig.text(0.5, 1 - 0.05 / figh, CFG.get("title", "Shared and group-specific links of each module's members"),
         ha="center", va="top", fontsize=fs + 3, fontweight="bold")
if CFG.get("subtitle"):
    fig.text(0.5, 1 - 0.42 / figh, CFG["subtitle"], ha="center", va="top", fontsize=fs, color="#444444")
save_fig(ctx, fig, "module_edges")
plt.close(fig)

# ── caption ─────────────────────────────────────────────────────────────────────────────────────────────────────────
sizes = ", ".join(f"{lab} {len(net[lab]):,}" for lab in LAB)
n_sh = sum(1 for c in cat_of.values() if c == "Shared")
flip_txt = (f"All {n_sh:,} shared edges have the same sign in every network." if n_flip == 0 else
            f"{n_flip} of {n_sh:,} shared edges have different signs between the networks (hatched grey segment).")
part_txt = ""
if PARTIAL:
    tw = {p: sum(1 for v in part_of.values() if v == p) for p in PARTIAL}
    part_txt = (" Edges called in some but not all networks are not shown (" +
                ", ".join(f"{p} {tw[p]:,}" for p in PARTIAL) + " edges; per module in module_edges_partial_not_shown.tsv).")
un_txt = (f" {len(unassigned)} network node(s) have no module; an edge to such a node counts as outgoing for the one "
          "module it touches." if unassigned else f" All {len(nodes)} network nodes belong to a module.")
cap = (f"Shared and group-specific links of each module's members (fused average networks of {', '.join(LAB)}; "
       f"{ctx.call}, arm {ctx.arm_with}). For each module, the bars count the called edges that touch a module member "
       "(both ends inside the module, counted once, plus outgoing edges with one end in the module): Shared = called in "
       "all networks; '<group> only' = called in that one network only. An edge between two modules touches members of "
       "both and is counted for both, so totals across modules exceed the number of edges. Dark segment = positive "
       "partial correlation, light = negative; the number at the bar end is the edge count. " + flip_txt + part_txt +
       un_txt + f" Network sizes: {sizes} edges. Modules: user-supplied table ({os.path.basename(str(ctx.cfg['modules']['table']))}). "
       "Raw counts, descriptive.")
write_caption(ctx, "module_edges_caption.txt", cap)
print(T.pivot_table(index="module", columns="category", values="total", aggfunc="sum").loc[MODS, CATS].to_string())
done()
