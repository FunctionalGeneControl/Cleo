"""Summary figure: Venn diagrams of called networks (preprint Fig 1c monocytes / Fig 2 T2D).

Two families (figures.summary.venn):
  * fused (venn.fused.enabled, default on): Venn of the fused AVERAGE networks of 2 or 3 groups (venn.fused.groups;
    default every group with > 1 sample, which must then be 2 or 3 groups). One circle per group, the count of every
    exact region inside it (bold = in all), group label + total edges outside.
    -> venn_fused.{pdf,svg,png}, venn_fused_counts.tsv (region code, one True/False column per group LABEL, n_edges)
  * singles vs fused (venn.singles_vs_fused.groups, default []): per listed group, its single-sample networks + its fused
    average network as one Venn (2 or 3 samples: 3 or 4 sets; 4 ellipses for 3 samples, as the preprint).
    -> venn_singles_vs_fused.{pdf,svg,png}, venn_singles_vs_fused_counts.tsv (group, region, n_edges; region = one
       0/1 per set in the order samples (figures.summary.groups[].samples), then the fused average)
Edge = unordered node pair of called/<call>/<network>/called_edges.tsv.gz (arm figures.summary.arms.with). Raw counts.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sf_common import np, pd, check, fail, get_ctx, apply_style, save_fig, write_tsv, write_caption, done  # noqa: E402
from sf_modules_lib import edge_dict  # noqa: E402

ctx, _ = get_ctx()
V = ctx.cfg.get("venn") or {}
plt = apply_style(ctx)
from matplotlib.patches import Circle, Ellipse  # noqa: E402


def codes(n):
    """Region codes 0..01 .. 1..1 (one 0/1 per set), in the order of the approved TSVs."""
    return [format(k, f"0{n}b") for k in range(1, 2 ** n)]


def region_counts(sets):
    allE = set().union(*sets)
    n = len(sets)
    cnt = {c: 0 for c in codes(n)}
    for e in allE:
        cnt["".join("1" if e in s else "0" for s in sets)] += 1
    check(sum(cnt.values()) == len(allE), "Venn regions do not sum to the union")
    return cnt


def interior_points(shapes_mask, xs, ys, n, step):
    """Label point of every exact region: the grid point deepest inside it (max distance to the outside)."""
    pos = {}
    for code in codes(n):
        m = np.all([shapes_mask[i] if c == "1" else ~shapes_mask[i] for i, c in enumerate(code)], axis=0)
        if not m.any():
            pos[code] = None
            continue
        px, py = xs[m], ys[m]
        out = np.c_[xs[~m], ys[~m]][::step]
        d = np.hypot(px[:, None] - out[None, :, 0], py[:, None] - out[None, :, 1]).min(1)
        j = np.argmax(d)
        pos[code] = (px[j], py[j])
    return pos


# ── layouts (from the approved scripts) ──────────────────────────────────────────────────────────────────────────────
GRID = np.meshgrid(np.linspace(0, 1, 500), np.linspace(0, 1, 500))
XS, YS = GRID[0].ravel(), GRID[1].ravel()
CIRCLES = {2: [(0.38, 0.50, 0.27), (0.62, 0.50, 0.27)],
           3: [(0.36, 0.60, 0.25), (0.64, 0.60, 0.25), (0.50, 0.36, 0.25)]}
CIRCLE_NAMES = {2: [(0.06, 0.86, "left"), (0.94, 0.86, "right")],
                3: [(0.06, 0.93, "left"), (0.94, 0.93, "right"), (0.50, 0.02, "center")]}
ELLIPSES = [(0.350, 0.400, 0.72, 0.45, 140), (0.450, 0.500, 0.72, 0.45, 140), (0.544, 0.500, 0.72, 0.45, 40),
            (0.644, 0.400, 0.72, 0.45, 40)]
ELLIPSE_NAMES = [(0.10, 0.12, "left"), (0.16, 0.86, "left"), (0.84, 0.86, "right"), (1.10, 0.10, "right")]


def in_ellipse(x, y, e):
    cx, cy, w, h, a = e
    t = np.deg2rad(a)
    dx, dy = x - cx, y - cy
    u = dx * np.cos(t) + dy * np.sin(t)
    v = -dx * np.sin(t) + dy * np.cos(t)
    return (u / (w / 2)) ** 2 + (v / (h / 2)) ** 2 <= 1


fs = ctx.cfg["style"]["font_size"]
caps = []

# ── fused averages across groups ────────────────────────────────────────────────────────────────────────────────────
if (V.get("fused") or {}).get("enabled", True):
    G = list((V.get("fused") or {}).get("groups") or
             [g for g in ctx.group_ids if not ctx.is_one_sample_group(g)])
    for g in G:
        if g not in ctx.group_ids or ctx.is_one_sample_group(g):
            fail("E592", f"figures.summary.venn.fused.groups: {g!r} is not a multi-sample group of figures.summary.groups")
    if len(G) not in (2, 3):
        fail("E592", f"figures.summary.venn.fused.groups: {len(G)} groups ({G}); a Venn needs 2 or 3")
    S = [set(edge_dict(ctx, g, "average")) for g in G]
    cnt = region_counts(S)
    n = len(G)
    labels = [ctx.label(g) for g in G]
    M = np.array([(XS - cx) ** 2 + (YS - cy) ** 2 <= r ** 2 for cx, cy, r in CIRCLES[n]])
    pos = interior_points(M, XS, YS, n, 53)
    fig, ax = plt.subplots(figsize=(9, 9 if n == 3 else 7))
    for (cx, cy, r), g in zip(CIRCLES[n], G):
        ax.add_patch(Circle((cx, cy), r, facecolor=ctx.colour(g), alpha=0.25, edgecolor=ctx.colour(g), lw=2.5))
    for code in codes(n):
        check(pos[code] is not None, f"Venn layout has no room for region {code}")
        x, y = pos[code]
        ax.text(x, y, f"{cnt[code]:,}", ha="center", va="center", fontsize=fs + 4,
                fontweight="bold" if code == "1" * n else "normal")
    for g, s, (x, y, ha) in zip(G, S, CIRCLE_NAMES[n]):
        ax.text(x, y, f"{ctx.label(g)}\n({len(s):,} edges)", ha=ha, va="center", color=ctx.text_colour(g),
                fontsize=fs + 4, fontweight="bold")
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.03 if n == 3 else 0.15, 1 if n == 3 else 0.95)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(V.get("title", "Fused eGRNs"), fontsize=fs + 5, fontweight="bold", loc="left")
    save_fig(ctx, fig, "venn_fused")
    plt.close(fig)
    rows = [dict(region=c, **{lab: c[i] == "1" for i, lab in enumerate(labels)}, n_edges=cnt[c]) for c in codes(n)]
    write_tsv(ctx, pd.DataFrame(rows), "venn_fused_counts.tsv")
    caps.append(f"venn_fused: called edges (unordered node pairs; {ctx.call}, arm {ctx.arm_with}) of the fused average "
                f"networks of {', '.join(labels)} ({', '.join(f'{len(s):,}' for s in S)} edges); every exact region "
                f"counted once; bold = in all {n}. Not area-proportional.")
    print("fused Venn:", cnt, [len(s) for s in S], flush=True)

# ── single-sample networks vs the fused average, per group ─────────────────────────────────────────────────────────
SVF = (V.get("singles_vs_fused") or {}).get("groups") or []
if SVF:
    for g in SVF:
        if g not in ctx.group_ids or ctx.is_one_sample_group(g):
            fail("E592", f"figures.summary.venn.singles_vs_fused.groups: {g!r} is not a multi-sample group")
        if len(ctx.samples(g)) not in (2, 3):
            fail("E592", f"figures.summary.venn.singles_vs_fused.groups: {g!r} has {len(ctx.samples(g))} samples; "
                         "this Venn is drawn for 2 or 3 samples (3 or 4 sets)")
    fig, axes = plt.subplots(1, len(SVF), figsize=(7.5 * len(SVF), 7.2), squeeze=False)
    rows = []
    pal = (V.get("singles_vs_fused") or {}).get("colours") or {}
    for k, (ax, g) in enumerate(zip(axes[0], SVF)):
        smp = ctx.samples(g)
        nets = [f"single_{s}" for s in smp] + ["average"]
        names = [ctx.sample_label(s) for s in smp] + [f"{ctx.label(g)} fused average"]
        S = [set(edge_dict(ctx, g, n)) for n in nets]
        n = len(S)
        cols = pal.get(g) or [ctx.sample_colour(s, g) for s in smp] + [ctx.colour(g)]
        if len(cols) != n:
            fail("E592", f"figures.summary.venn.singles_vs_fused.colours[{g}]: {len(cols)} colours for {n} sets")
        if n == 4:
            M = np.array([in_ellipse(XS, YS, e) for e in ELLIPSES])
            pos = interior_points(M, XS, YS, n, 97)
            for (x, y, w, h, a), col in zip(ELLIPSES, cols):
                ax.add_patch(Ellipse((x, y), w, h, angle=a, facecolor=col, alpha=0.22, edgecolor=col, lw=2))
            name_pos = ELLIPSE_NAMES
        else:
            M = np.array([(XS - cx) ** 2 + (YS - cy) ** 2 <= r ** 2 for cx, cy, r in CIRCLES[3]])
            pos = interior_points(M, XS, YS, n, 53)
            for (cx, cy, r), col in zip(CIRCLES[3], cols):
                ax.add_patch(Circle((cx, cy), r, facecolor=col, alpha=0.22, edgecolor=col, lw=2))
            name_pos = CIRCLE_NAMES[3]
        cnt = region_counts(S)
        for c in codes(n):
            check(pos[c] is not None, f"Venn layout has no room for region {c}")
            x, y = pos[c]
            ax.text(x, y, f"{cnt[c]:,}", ha="center", va="center", fontsize=fs - 2,
                    fontweight="bold" if c == "1" * n else "normal")
            rows.append(dict(group=g, region=c, n_edges=cnt[c]))
        for nm, (x, y, ha), col, s in zip(names, name_pos, cols, S):
            ax.text(x, y, f"{nm}\n({len(s):,} edges)", ha=ha, va="center", fontsize=fs - 2, color=col, fontweight="bold")
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(f"{chr(97 + k)}   {ctx.label(g)}: single-sample networks vs fused average", loc="left",
                     fontsize=fs, fontweight="bold")
    plt.tight_layout(rect=(0, 0, 1, 0.95))
    save_fig(ctx, fig, "venn_singles_vs_fused", bbox_inches=None)
    plt.close(fig)
    write_tsv(ctx, pd.DataFrame(rows), "venn_singles_vs_fused_counts.tsv")
    caps.append("venn_singles_vs_fused: per group, called edges of each single-sample network and of the fused average "
                "network; region code = one 0/1 per sample (figure order) then the fused average. Not area-proportional.")

if not caps:
    fail("E592", "figures.summary.venn: both families are off (venn.fused.enabled false and no singles_vs_fused.groups)")
write_caption(ctx, "venn_caption.txt", "\n".join(caps))
done()
