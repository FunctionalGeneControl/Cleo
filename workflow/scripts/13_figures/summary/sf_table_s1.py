"""Summary table: Table S1, summary statistics of the single-sample and fused (average) networks and their overlaps
(preprint Table S1, monocytes and T2D). Computed from the called-edge files only, then rendered as a vector table figure.

Rows (groups in figures.summary.table_s1.group_order, default figures.summary.groups order):
  * 1-sample group: its only network (ridge_<s>) "<sample label> (single)" with the edge statistics;
  * multi-sample group: every single-sample network "<sample label> (single)" (+ overlap with the group's fused average),
    "Singles combined (union)", "In >= 2 singles" (when > 2 samples), "In >= m singles (majority)" (when 2 < m < n),
    "In all n singles", and "Fused average" (+ "Found in >= 1 single");
  * Shared (same sign, between the fused averages of the multi-sample groups): 2 groups "In both A and B fused averages";
    3+ groups "In all <n> fused averages" then every pair "A ∩ B" (consecutive pairs first); then for every 1-sample group
    "… also in <label>" (edges of the first shared row also called in its network).
Edge statistics: Edges, Nodes, |pcor| cut-off (= min |pcor|), median / max |pcor|, Positive (%), edge classes
(edge_class: indirect_regulatory = gene/TF-gene/TF, direct_regulatory = enhancer-gene/TF, conditional_coaccessibility =
enhancer-enhancer), Prior-supported (prior column). Arm figures.summary.arms.with, call figures.summary.call.
Outputs: table_s1_network_summary.tsv, table_s1_network_summary.{pdf,svg,png}, table_s1_caption.txt.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sf_common import np, pd, check, fail, get_ctx, apply_style, save_fig, write_tsv, write_caption, done  # noqa: E402
from sf_common import agree, read_called  # noqa: E402

ctx, _ = get_ctx()
CFG = ctx.cfg.get("table_s1") or {}
ORDER = CFG.get("group_order") or ctx.group_ids
for g in ORDER:
    if g not in ctx.group_ids:
        fail("E592", f"figures.summary.table_s1.group_order: {g!r} is not in figures.summary.groups")
COND = {g: (CFG.get("condition_labels") or {}).get(g, ctx.label(g)) for g in ORDER}
NUM = {2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven", 8: "eight", 9: "nine", 10: "ten"}
EDGE_COLS = ("node_1", "node_2", "pcor", "edge_class", "prior")


def load(g, n):
    e, sm = read_called(ctx, g, ctx.arm_with, n, cols=EDGE_COLS)
    e["key"] = [tuple(sorted(x)) for x in zip(e.node_1.astype(str), e.node_2.astype(str))]
    agree(e.key.is_unique, f"{g}/{n}: duplicated pairs")
    agree(len(e) == int(sm.n_called), f"{g}/{n}: {len(e)} edges != summary n_called {sm.n_called}")
    return e.set_index("key")


def stats(e):
    a = e.pcor.abs()
    d = {"Edges": len(e), "Nodes": len(set(e.node_1) | set(e.node_2)),
         "|pcor| cut-off": a.min(), "Median |pcor|": a.median(), "Max |pcor|": a.max(), "Positive (%)": 100 * (e.pcor > 0).mean(),
         "Enhancer–gene/TF": int((e.edge_class == "direct_regulatory").sum()),
         "Gene/TF–gene/TF": int((e.edge_class == "indirect_regulatory").sum()),
         "Enhancer–enhancer": int((e.edge_class == "conditional_coaccessibility").sum()),
         "Prior-supported": int(e.prior.astype(bool).sum())}
    agree(d["Enhancer–gene/TF"] + d["Gene/TF–gene/TF"] + d["Enhancer–enhancer"] == d["Edges"],
          "edge classes do not sum to the edges (unknown edge_class value)")
    return d


rows, AV, ONE = [], {}, {}
for g in ORDER:
    cond = COND[g]
    smp = ctx.samples(g)
    if len(smp) == 1:
        e = load(g, f"ridge_{smp[0]}")
        ONE[g] = e
        d = stats(e)
        d.update(Condition=cond, Network=f"{ctx.sample_label(smp[0])} (single)")
        rows.append(d)
        continue
    A = load(g, "average")
    AV[g] = A
    S = []
    for s in smp:
        e = load(g, f"single_{s}")
        S.append(set(e.index))
        d = stats(e)
        inA = len(set(e.index) & set(A.index))
        d.update(Condition=cond, Network=f"{ctx.sample_label(s)} (single)",
                 **{"In fused average": f"{inA} ({100 * inA / len(e):.0f}%)",
                    "Share of fused average (%)": round(100 * inA / len(A), 1)})
        rows.append(d)
    U = set().union(*S)
    cnt = pd.Series([sum(k in s for s in S) for k in U], index=list(U), dtype=int)
    inA = len(U & set(A.index))
    rows.append({"Condition": cond, "Network": "Singles combined (union)", "Edges": len(U),
                 "In fused average": f"{inA} ({100 * inA / len(U):.0f}%)",
                 "Share of fused average (%)": round(100 * inA / len(A), 1)})
    n = len(smp)
    maj = n // 2 + 1
    rec = []
    if n > 2:
        rec.append(("In ≥ 2 singles", set(cnt[cnt >= 2].index)))
    if 2 < maj < n:
        rec.append((f"In ≥ {maj} singles (majority)", set(cnt[cnt >= maj].index)))
    rec.append((f"In all {n} singles", set(cnt[cnt == n].index)))
    for lab, ks in rec:
        i = len(ks & set(A.index))
        rows.append({"Condition": cond, "Network": lab, "Edges": len(ks), "In fused average": f"{i} ({100 * i / max(len(ks), 1):.0f}%)",
                     "Share of fused average (%)": round(100 * i / len(A), 1)})
    d = stats(A)
    d.update(Condition=cond, Network="Fused average", **{"In fused average": "—", "Share of fused average (%)": 100.0})
    d["Found in ≥ 1 single"] = f"{len(set(A.index) & U)} ({100 * len(set(A.index) & U) / len(A):.0f}%)"
    rows.append(d)

MG = [g for g in ORDER if g in AV]
flips = {}


def shared(gs):
    ks = set.intersection(*[set(AV[g].index) for g in gs])
    same = {k for k in ks if len({AV[g].pcor[k] > 0 for g in gs}) == 1}
    return ks, same


if len(MG) >= 2:
    ks, sh = shared(MG)
    flips["all"] = len(ks) - len(sh)
    first = (f"In both {COND[MG[0]]} and {COND[MG[1]]} fused averages" if len(MG) == 2
             else f"In all {NUM.get(len(MG), len(MG))} fused averages")
    rows.append({"Condition": "Shared", "Network": first, "Edges": len(sh),
                 "Positive (%)": 100 * np.mean([AV[MG[0]].pcor[k] > 0 for k in sh])})
    for g, C in ONE.items():
        c1 = sh & set(C.index)
        rows.append({"Condition": "Shared", "Network": f"… also in {ctx.label(g)}", "Edges": len(c1),
                     "Positive (%)": 100 * np.mean([C.pcor[k] > 0 for k in c1]) if c1 else np.nan})
    if len(MG) >= 3:
        pairs = [(MG[i], MG[i + 1]) for i in range(len(MG) - 1)]
        pairs += [(a, b) for i, a in enumerate(MG) for b in MG[i + 1:] if (a, b) not in pairs]
        for a, b in pairs:
            ks2, sh2 = shared([a, b])
            flips[f"{COND[a]} ∩ {COND[b]}"] = len(ks2) - len(sh2)
            rows.append({"Condition": "Shared", "Network": f"{COND[a]} ∩ {COND[b]}", "Edges": len(sh2),
                         "Positive (%)": 100 * np.mean([AV[a].pcor[k] > 0 for k in sh2])})
print("sign flips between fused averages (excluded from the shared rows):", flips, flush=True)

T = pd.DataFrame(rows)
cols = ["Condition", "Network", "Edges", "Nodes", "|pcor| cut-off", "Median |pcor|", "Max |pcor|", "Positive (%)",
        "Gene/TF–gene/TF", "Enhancer–gene/TF", "Enhancer–enhancer", "Prior-supported", "In fused average",
        "Share of fused average (%)", "Found in ≥ 1 single"]
for c in cols:
    if c not in T.columns:
        T[c] = np.nan
T = T[cols]
write_tsv(ctx, T, "table_s1_network_summary.tsv")

# ── render (layout of the approved Table S1: condition banners, tinted fused rows, sample swatches) ─────────────────
plt = apply_style(ctx)
from matplotlib.colors import to_hex, to_rgb  # noqa: E402
from matplotlib.patches import Circle, FancyBboxPatch  # noqa: E402

mix = lambda h, a: to_hex(a * np.array(to_rgb(h)) + (1 - a) * np.ones(3))  # noqa: E731
dark = lambda h, a: to_hex(a * np.array(to_rgb(h)))  # noqa: E731
SHARED_COL, SHARED_TINT = "#3A3A3A", "#F0F0F0"
GCOL = {COND[g]: ctx.text_colour(g) for g in ORDER}
GCOL["Shared"] = SHARED_COL
TINT = {COND[g]: mix(ctx.colour(g), 0.12) for g in ORDER}
TINT["Shared"] = SHARED_TINT
FUSED = {COND[g]: ctx.colour(g) for g in ORDER}
SCOL = {}
for g in ORDER:
    smp = ctx.samples(g)
    shades = [mix(ctx.colour(g), a) for a in np.linspace(0.35, 0.8, len(smp))] if len(smp) > 1 else [ctx.colour(g)]
    for i, s in enumerate(smp):
        user = (ctx.cfg.get("sample_colours") or {}).get(s)
        SCOL[f"{ctx.sample_label(s)} (single)"] = user or shades[i]
COLS = [("Network", "Network"), ("Edges", "Edges"), ("Nodes", "Nodes"), ("|pcor| cut-off", "|pcor|\ncut-off"),
        ("Median |pcor|", "Median\n|pcor|"), ("Positive (%)", "Positive\n(%)"), ("Gene/TF–gene/TF", "Gene/TF–\ngene/TF"),
        ("Enhancer–gene/TF", "Enhancer–\ngene/TF"), ("Enhancer–enhancer", "Enhancer–\nenhancer"),
        ("Prior-supported", "Prior-\nsupported"), ("In fused average", "Also in fused\naverage"),
        ("Share of fused average (%)", "Share of fused\naverage (%)"), ("Found in ≥ 1 single", "Also in ≥ 1\nsingle network")]
COLW = [2.75, 0.70, 0.62, 0.70, 0.70, 0.70, 0.80, 0.80, 0.80, 0.75, 1.05, 1.05, 1.10]
x = np.r_[0, np.cumsum(COLW)]
W = x[-1]


def fmt(c, v):
    if pd.isna(v) or v == "—":
        return "–"
    if c in ("|pcor| cut-off", "Median |pcor|"):
        return f"{v:.3f}"
    if c in ("Positive (%)", "Share of fused average (%)"):
        return f"{v:.0f}" if v >= 10 or v == 0 else f"{v:.1f}"
    if isinstance(v, (float, int, np.integer)):
        return f"{int(v):,}"
    return str(v)


BANNERS = [(COND[g], COND[g]) for g in ORDER] + ([("Shared", "Shared between fused averages (same sign)")] if len(MG) >= 2 else [])
lines = []
for c, title in BANNERS:
    lines.append(("group", c, title))
    for _, r in T[T.Condition == c].iterrows():
        lines.append(("row", c, r))
RH, HH, GH = 0.31, 0.66, 0.36
H = HH + sum(GH if k == "group" else RH for k, _, _ in lines) + 0.1
fig = plt.figure(figsize=(W + 0.3, H + 0.25))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(-0.15, W + 0.15)
ax.set_ylim(H + 0.12, -0.12)
ax.axis("off")
INK, MUTED = "#1F2937", "#6B7280"
FS = float(CFG.get("font_size", 8.0))                  # the approved table: 7.9-8.8 pt at native size (A4 width)
for i, (c, lab) in enumerate(COLS):
    ax.text(x[i] + (0.06 if i == 0 else COLW[i] / 2), HH / 2, lab, ha="left" if i == 0 else "center", va="center",
            fontsize=FS, fontweight="bold", color=INK, linespacing=1.1)
ax.plot([0, W], [HH, HH], color=INK, lw=1.1)
y = HH
for kind, c, r in lines:
    if kind == "group":
        ax.add_patch(FancyBboxPatch((0.02, y + 0.07), W - 0.04, GH - 0.1, boxstyle="square,pad=0", fc=GCOL[c], ec="none"))
        ax.text(0.12, y + GH / 2 + 0.01, r, ha="left", va="center", fontsize=FS + 0.8, fontweight="bold", color="white")
        y += GH
        continue
    key = r["Network"]
    fused = key == "Fused average"
    sub = (key == "Singles combined (union)" or key.startswith("In ≥") or " ∩ " in key
           or (c != "Shared" and key.startswith("In all")))
    emph = fused or (c == "Shared" and key.startswith(("In both", "In all")))
    ax.add_patch(plt.Rectangle((0, y), W, RH, color=TINT[c] if emph else "white", lw=0, zorder=0))
    ax.plot([0, W], [y + RH, y + RH], color="#E5E7EB", lw=0.6, zorder=0.5)
    sw = SCOL.get(key) or (FUSED.get(c) if fused else None)
    if sw:
        ax.add_patch(Circle((0.17, y + RH / 2), 0.075, color=sw, zorder=2))
    name = key.replace(" (single)", "")
    if c == "Shared" and " ∩ " in key:
        name = f"{key} fused averages"
    if fused:
        name = f"{c} fused average"
    ax.text(0.34 if sw else 0.40, y + RH / 2, name, ha="left", va="center", fontsize=FS + 0.1,
            fontweight="bold" if emph else "normal", color=MUTED if sub else INK)
    for i, (cc, _) in enumerate(COLS[1:], start=1):
        ax.text(x[i] + COLW[i] / 2, y + RH / 2, fmt(cc, r[cc]), ha="center", va="center", fontsize=FS - 0.1, color=INK,
                fontweight="bold" if emph else "normal")
    y += RH
ax.plot([0, W], [y, y], color=INK, lw=1.1)
save_fig(ctx, fig, "table_s1_network_summary", pad_inches=0.05)
plt.close(fig)
write_caption(ctx, "table_s1_caption.txt",
              f"Table S1. Summary statistics of the single-sample and fused (average) networks and their overlaps "
              f"({ctx.call}, arm {ctx.arm_with}). Edges = unordered node pairs; |pcor| cut-off = smallest |pcor| called; "
              "'Also in fused average' = edges of the row also called in the group's fused average (n, % of the row); "
              "'Share of fused average' = that n as % of the fused average; shared rows = edges called with the same "
              f"sign in the fused averages (sign flips excluded: {flips}). Max |pcor| is in the TSV only. Descriptive.")
print(T.to_string(index=False))
done()
