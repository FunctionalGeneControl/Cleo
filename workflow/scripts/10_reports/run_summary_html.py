"""HTML for the run summary (rule report_run_summary). One self-contained file: inline CSS and inline SVG charts, no
JavaScript libraries, no CDN, no fonts to download; readable offline and in dark mode. Standard library only.
Chart colours: the dataviz reference palette (ordinal blue ramp for the steps, series blue / orange, status red
only for flagged values, always with a text label)."""
import html
import math

E = html.escape

CSS = """
:root{color-scheme:light;--page:#f9f9f7;--surface:#fcfcfb;--ink:#0b0b0b;--ink2:#52514e;--muted:#898781;
--grid:#e1e0d9;--axis:#c3c2b7;--border:rgba(11,11,11,.10);--s1:#2a78d6;--s2:#eb6834;--crit:#d03b3b;--warnbg:#fff4dc;
--st1:#86b6ef;--st2:#5598e7;--st3:#2a78d6;--st4:#1c5cab;--st5:#104281;--st6:#0d366b;--flagbg:#fdecea}
@media (prefers-color-scheme:dark){:root:not([data-theme=light]){color-scheme:dark;--page:#0d0d0d;--surface:#1a1a19;
--ink:#fff;--ink2:#c3c2b7;--muted:#898781;--grid:#2c2c2a;--axis:#383835;--border:rgba(255,255,255,.10);--s1:#3987e5;
--s2:#d95926;--crit:#e66767;--warnbg:#3a2f12;--st1:#184f95;--st2:#256abf;--st3:#3987e5;--st4:#6da7ec;--st5:#9ec5f4;
--st6:#cde2fb;--flagbg:#3b1d1d}}
*{box-sizing:border-box}
body{margin:0;background:var(--page);color:var(--ink);font:14px/1.45 system-ui,-apple-system,"Segoe UI",sans-serif}
main{max-width:1180px;margin:0 auto;padding:24px 16px 64px}
h1{font-size:24px;margin:0 0 4px}h2{font-size:18px;margin:36px 0 8px;padding-top:8px;border-top:1px solid var(--grid)}
h3{font-size:15px;margin:20px 0 6px}
p,li{color:var(--ink2);max-width:80ch}.sub{color:var(--ink2);margin:0 0 16px}
.card{background:var(--surface);border:1px solid var(--border);border-radius:8px;padding:12px 14px;margin:10px 0}
.tiles{display:flex;flex-wrap:wrap;gap:10px}.tile{background:var(--surface);border:1px solid var(--border);
border-radius:8px;padding:8px 12px;min-width:150px}.tile b{display:block;font-size:20px;color:var(--ink)}
.tile span{color:var(--ink2);font-size:12px}
.scroll{overflow-x:auto;border:1px solid var(--border);border-radius:8px;background:var(--surface)}
table{border-collapse:collapse;font-size:13px;width:100%}
th,td{padding:4px 8px;text-align:right;white-space:nowrap;border-bottom:1px solid var(--grid);font-variant-numeric:tabular-nums}
th{color:var(--ink2);font-weight:600;background:var(--surface);vertical-align:bottom}
th.grp{text-align:center;border-bottom:2px solid var(--axis)}
td.l,th.l{text-align:left}td.wrap{white-space:normal;min-width:260px;text-align:left}
table.trace td:first-child,table.trace th:first-child{position:sticky;left:0;background:var(--surface);text-align:left;z-index:1}
.na{color:var(--muted);font-style:italic}.off{color:var(--muted)}.bad{color:var(--crit);font-weight:600}
td.flag{background:var(--flagbg)}
ul.flags{padding-left:20px}ul.flags li{color:var(--ink);margin:3px 0}
.warn{background:var(--warnbg);border-radius:8px;padding:8px 12px}
.state-same{color:var(--ink2)}.state-differs{color:var(--crit);font-weight:600}
details{margin:4px 0}summary{cursor:pointer;color:var(--ink)}
svg{max-width:100%;height:auto;display:block}svg text{fill:var(--ink2);font:11px system-ui,-apple-system,"Segoe UI",sans-serif}
svg .lab{fill:var(--ink)}svg .grid{stroke:var(--grid)}svg .axis{stroke:var(--axis)}
.legend{display:flex;flex-wrap:wrap;gap:14px;font-size:12px;color:var(--ink2);margin:6px 0}
.legend i{display:inline-block;width:10px;height:10px;border-radius:50%;margin-right:5px;vertical-align:-1px}
code{font-size:12px}
"""


def fmt_int(v):
    return f"{v:,}" if isinstance(v, int) else (f"{v:,.0f}" if isinstance(v, float) else E(str(v)))


# ── per-sample table ─────────────────────────────────────────────────────────────────────────────────────────────────
def state_cell(state, title=""):
    if state in ("failed", "unreadable"):
        return f'<td class="bad" title="{E(title)}">{E(state)}</td>'
    if state == "incomplete":
        return f'<td class="bad" title="no FINISHED line: still running, or stopped">incomplete</td>'
    if state == "finished":
        return f'<td class="na" title="{E(title or "the log does not report this value (older log format, or the log could not be parsed)")}">not available</td>'
    if state is None:
        return '<td class="na">not available</td>'
    short = "off" if state.startswith("off") or state.startswith("not used") else (
        "waiting" if state.startswith("waiting") else state)
    return f'<td class="off" title="{E(state)}">{E(short)}</td>'


COLUMNS = [  # (group, header, stage key, fields that must be present, formatter, tooltip)
    ("RNA", "CellBender cells<br>found / expected", "ambient", ("found_cells",),
     lambda r: f"{fmt_int(r['found_cells'])} / {fmt_int(r.get('expected_cells')) if r.get('expected_cells') is not None else '?'}",
     "cells CellBender called (P(cell) > 0.5) / Expected_Cells from the metadata"),
    ("RNA", "RNA QC<br>part 1", "qc1", ("qc1_cells",), lambda r: fmt_int(r["qc1_cells"]), "cells after RNA QC part 1"),
    ("RNA", "SOLO<br>doublets", "solo", ("solo_doublets",),
     lambda r: f"{fmt_int(r['solo_doublets'])} ({r['solo_doublet_pct']:.1f} %)", "SOLO doublets (percent of the QC part 1 cells)"),
    ("RNA", "SOLO<br>singlets", "solo", ("singlets",), lambda r: fmt_int(r["singlets"]), "cells kept after SOLO"),
    ("RNA", "selected<br>cell types", "select", ("selected_cells",), lambda r: fmt_int(r["selected_cells"]),
     "cells in the chosen Leiden clusters (cell-type selection)"),
    ("RNA", "into<br>metacells", "assign", ("mc_cells_in",), lambda r: fmt_int(r["mc_cells_in"]), "cells given to SEACells"),
    ("ATAC", "in fragments<br>file", "arrow", ("in_fragments",), lambda r: fmt_int(r["in_fragments"]),
     "RNA QC part 1 barcodes found in the fragments file"),
    ("ATAC", "pass<br>ATAC QC", "arrow", ("atac_qc_pass",),
     lambda r: f"{fmt_int(r['atac_qc_pass'])} ({r['atac_pass_pct']:.0f} %)" if r.get("atac_pass_pct") is not None else fmt_int(r["atac_qc_pass"]),
     "cells passing ArchR QC (TSS and fragment cuts), percent of those in the fragments file"),
    ("ATAC", "ArchR<br>doublets", "arrow", ("archr_refused",),
     lambda r: ("refused" + (f" (r = {r['archr_r']:.3f})" if r.get("archr_r") is not None else "")) if r["archr_refused"]
     else fmt_int(r.get("archr_doublets")) if r.get("archr_doublets") is not None else "?",
     "ArchR filterDoublets; 'refused' = ArchR did not score doublets (UMAP re-projection r < 0.9): SOLO only"),
    ("ATAC", "median<br>TSS", "arrow", ("median_tss",), lambda r: f"{r['median_tss']:.1f}", "median TSS enrichment of the cells passing ATAC QC"),
    ("ATAC", "kept for<br>ATAC", "doublets", ("keep_atac",), lambda r: fmt_int(r["keep_atac"]),
     "cells passing ATAC QC and not a doublet by either caller"),
    ("ATAC", "metacell cells<br>with usable ATAC", "call_peaks", ("usable_atac_cells",),
     lambda r: fmt_int(r["usable_atac_cells"]), "cells in metacells that have a usable ATAC profile (mc_call_peaks)"),
    ("ATAC", "FRiP<br>median", "call_peaks", ("frip_median",), lambda r: f"{r['frip_median']:.2f}",
     "median fraction of fragments in peaks (ArchR)"),
    ("Metacells", "requested &rarr; with cells<br>&rarr; kept with ATAC", "assign", ("mc_requested",),
     lambda r: f"{fmt_int(r['mc_requested'])} &rarr; {fmt_int(r.get('mc_nonempty')) if r.get('mc_nonempty') is not None else '?'}"
               f" &rarr; {fmt_int(r['mc_final']) if r.get('mc_final') is not None else '&hellip;'}",
     "SEACells metacells requested, with at least one cell, and kept with RNA and ATAC (mc_build_multiome)"),
    ("Metacells", "SEACells<br>iterations", "assign", ("seacells_iterations",),
     lambda r: f"{r['seacells_converged_at']} + {r['seacells_extra_steps']}" if r.get("seacells_converged_at") is not None
     else fmt_int(r["seacells_iterations"]), "converged at iteration + extra steps (no convergence = the step stops, E302)"),
    ("Metacells", "RNA cells / metacell<br>min / median / max", "assign", ("rna_per_mc_median",),
     lambda r: f"{r['rna_per_mc_min']} / {r['rna_per_mc_median']:g} / {r['rna_per_mc_max']}", "cells per metacell (all metacells with cells)"),
    ("Metacells", "ATAC cells / metacell<br>min / median", "agg_atac", ("atac_per_mc_median",),
     lambda r: f"{r['atac_per_mc_min']:g} / {r['atac_per_mc_median']:g}", "member cells with ATAC per metacell, before the ATAC minimum"),
    ("Metacells", "dropped<br>(ATAC minimum)", "agg_atac", ("mc_dropped_atac",),
     lambda r: fmt_int(r["mc_dropped_atac"]), "metacells dropped for too little ATAC (0 ATAC cells, or below metacells.atac.min_atac_cells / min_atac_fraction)"),
    ("Features", "genes<br>detected", "rank_genes", ("genes_detected",),
     lambda r: f"{fmt_int(r['genes_detected'])}" + (f" ({r['genes_detected_pct']:.0f} %)" if r.get("genes_detected_pct") is not None else ""),
     "genes detected in >= min_detected_fraction of the metacells (percent of the genes in the object)"),
    ("Features", "peaks<br>detected", "rank_peaks", ("peaks_detected",),
     lambda r: f"{fmt_int(r['peaks_detected'])}" + (f" ({r['peaks_detected_pct']:.1f} %)" if r.get("peaks_detected_pct") is not None else ""),
     "peaks detected in >= min_detected_fraction of the metacells (percent of the peak set)"),
    ("Features", "selected genes in<br>own top list", "combine_genes", ("genes_selected_in_own",),
     lambda r: f"{r['genes_selected_in_own']:,} of {r['genes_selected']:,}", "of the variable genes chosen across samples, how many are in this sample's own top list"),
    ("Features", "selected peaks in<br>own top list", "combine_peaks", ("peaks_selected_in_own",),
     lambda r: f"{r['peaks_selected_in_own']:,} of {r['peaks_selected']:,}", "of the variable peaks (before the ENCODE filter), how many are in this sample's own top list"),
]


def trace_table(data):
    rows = data["rows"]
    gstate = {x["key"]: x["status"] for x in data["stages"] if x["sample"] == "(all samples)"}
    groups = []
    for g, *_ in COLUMNS:
        if groups and groups[-1][0] == g:
            groups[-1][1] += 1
        else:
            groups.append([g, 1])
    h = ['<div class="scroll"><table class="trace"><thead><tr><th rowspan="2" class="l">sample</th>'
         '<th rowspan="2" class="l">group</th>']
    h += [f'<th class="grp" colspan="{n}">{E(g)}</th>' for g, n in groups]
    h.append('<th rowspan="2" class="l" title="number of flags; hover a number for the sentences">flags</th></tr><tr>')
    h += [f'<th title="{E(tip)}">{head}</th>' for _, head, _, _, _, tip in COLUMNS]
    h.append("</tr></thead><tbody>")
    for r in rows:
        h.append(f'<tr><td class="l"><b>{E(r["sample"])}</b></td><td class="l">{E(str(r.get("group", "")))}</td>')
        for _, _, key, need, f, tip in COLUMNS:
            state = r["_state"].get(key, gstate.get(key))
            if all(r.get(x) is not None for x in need):
                try:
                    txt = f(r)
                except (TypeError, ValueError, KeyError):
                    h.append(state_cell("finished"))
                    continue
                cls = ' class="flag"' if any(x in r.get("_ff", ()) for x in need) else ""
                h.append(f'<td{cls}>{txt}</td>')
            else:
                h.append(state_cell(state, r["_na"].get(key, "")))
        n = len(r["flags"])   # the sentences are in "What to look at"; here a count, full text on hover
        h.append(f'<td class="l{" bad" if n else " off"}" title="{E("; ".join(r["flags"]))}">{n if n else "none"}</td></tr>')
    h.append("</tbody></table></div>")
    return "".join(h)


# ── charts (inline SVG; hover = <title>) ─────────────────────────────────────────────────────────────────────────────
def nice_max(v):
    if not v or v <= 0:
        return 1
    e = 10 ** math.floor(math.log10(v))
    for m in (1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10):
        if m * e >= v:
            return m * e
    return 10 * e


def x_axis(x0, x1, top, bottom, vmax, fmt=lambda t: f"{t:,.0f}", n=5):
    out = []
    for i in range(n + 1):
        t = vmax * i / n
        x = x0 + (x1 - x0) * i / n
        out.append(f'<line class="grid" x1="{x:.1f}" x2="{x:.1f}" y1="{top}" y2="{bottom}"/>')
        out.append(f'<text x="{x:.1f}" y="{bottom + 14}" text-anchor="middle">{fmt(t)}</text>')
    return "".join(out)


def chart_steps(data):
    """Cells kept at each step, one row per sample (dots on one axis, light -> dark = earlier -> later step)."""
    steps = [("found_cells", "CellBender"), ("qc1_cells", "RNA QC part 1"), ("singlets", "SOLO singlets")]
    if data["meta"]["sel_on"]:
        steps.append(("selected_cells", "selected cell types"))
    steps += [("mc_cells_in", "into metacells"), ("usable_atac_cells", "with usable ATAC")]
    rows = data["rows"]
    vals = [r.get(f) for r in rows for f, _ in steps if r.get(f) is not None]
    if not vals:
        return '<p class="na">No cell counts yet (no stage has finished).</p>'
    vmax = nice_max(max(vals))
    left, right, rh, top = 150, 800, 20, 10
    hgt = top + rh * len(rows) + 30
    s = [f'<svg viewBox="0 0 820 {hgt}" role="img" aria-label="cells kept at each step per sample">']
    s.append(x_axis(left, right, top, top + rh * len(rows), vmax))
    for i, r in enumerate(rows):
        y = top + rh * i + rh / 2
        s.append(f'<text class="lab" x="{left - 8}" y="{y + 4:.1f}" text-anchor="end">{E(r["sample"])}</text>')
        pts = [(f, lab, r.get(f)) for f, lab in steps]
        present = [v for _, _, v in pts if v is not None]
        if len(present) > 1:
            xa, xb = (left + (right - left) * v / vmax for v in (min(present), max(present)))
            s.append(f'<line class="axis" x1="{xa:.1f}" x2="{xb:.1f}" y1="{y:.1f}" y2="{y:.1f}" stroke-width="2"/>')
        for k, (f, lab, v) in enumerate(pts):
            if v is None:
                continue
            x = left + (right - left) * v / vmax
            s.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4.5" fill="var(--st{k + 1 if len(steps) == 6 else k + 2})" '
                     f'stroke="var(--surface)" stroke-width="2"><title>{E(r["sample"])}: {E(lab)} {v:,} cells</title></circle>')
    s.append("</svg>")
    legend = "".join(f'<span><i style="background:var(--st{k + 1 if len(steps) == 6 else k + 2})"></i>{E(lab)}</span>'
                     for k, (_, lab) in enumerate(steps))
    return f'<div class="legend">{legend}</div><div class="card">{"".join(s)}</div>'


def chart_metacell_sizes(data, th):
    rows = [r for r in data["rows"] if r.get("rna_per_mc_median") is not None]
    if not rows:
        return '<p class="na">No metacells yet.</p>'
    vmax = nice_max(max(r["rna_per_mc_max"] or 0 for r in rows))
    left, right, rh, top = 150, 800, 20, 10
    hgt = top + rh * len(rows) + 30
    s = [f'<svg viewBox="0 0 820 {hgt}" role="img" aria-label="cells per metacell per sample">',
         x_axis(left, right, top, top + rh * len(rows), vmax)]
    xt = left + (right - left) * th / vmax
    s.append(f'<line x1="{xt:.1f}" x2="{xt:.1f}" y1="{top}" y2="{top + rh * len(rows)}" stroke="var(--crit)" '
             f'stroke-dasharray="4 3"><title>flag threshold: median below {th:g} cells</title></line>')
    for i, r in enumerate(rows):
        y = top + rh * i + rh / 2
        X = lambda v: left + (right - left) * v / vmax  # noqa: E731
        s.append(f'<text class="lab" x="{left - 8}" y="{y + 4:.1f}" text-anchor="end">{E(r["sample"])}</text>')
        s.append(f'<line class="axis" x1="{X(r["rna_per_mc_min"]):.1f}" x2="{X(r["rna_per_mc_max"]):.1f}" y1="{y:.1f}" '
                 f'y2="{y:.1f}" stroke-width="2"><title>{E(r["sample"])}: RNA cells per metacell min {r["rna_per_mc_min"]}, '
                 f'max {r["rna_per_mc_max"]}</title></line>')
        if r.get("atac_per_mc_median") is not None:
            s.append(f'<circle cx="{X(r["atac_per_mc_median"]):.1f}" cy="{y:.1f}" r="4.5" fill="var(--s2)" stroke="var(--surface)" '
                     f'stroke-width="2"><title>{E(r["sample"])}: median ATAC cells per metacell {r["atac_per_mc_median"]:g}</title></circle>')
        s.append(f'<circle cx="{X(r["rna_per_mc_median"]):.1f}" cy="{y:.1f}" r="4.5" fill="var(--s1)" stroke="var(--surface)" '
                 f'stroke-width="2"><title>{E(r["sample"])}: median RNA cells per metacell {r["rna_per_mc_median"]:g}</title></circle>')
    s.append("</svg>")
    leg = ('<div class="legend"><span><i style="background:var(--s1)"></i>median RNA cells per metacell</span>'
           '<span><i style="background:var(--s2)"></i>median ATAC cells per metacell</span>'
           '<span>grey line = min to max RNA cells</span>'
           f'<span style="color:var(--crit)">- - - flag: median below {th:g}</span></div>')
    return leg + f'<div class="card">{"".join(s)}</div>'


def chart_detection(data, th):
    rows = [r for r in data["rows"] if r.get("peaks_detected_pct") is not None]
    if not rows:
        return '<p class="na">Peak ranking has not run yet.</p>'
    left, right, rh, top = 150, 760, 20, 10
    hgt = top + rh * len(rows) + 30
    s = [f'<svg viewBox="0 0 820 {hgt}" role="img" aria-label="percent of the peak set detected per sample">',
         x_axis(left, right, top, top + rh * len(rows), 100, fmt=lambda t: f"{t:.0f} %")]
    for i, r in enumerate(rows):
        y = top + rh * i
        v = r["peaks_detected_pct"]
        low = v < th
        w = (right - left) * v / 100
        s.append(f'<text class="lab" x="{left - 8}" y="{y + rh / 2 + 4:.1f}" text-anchor="end">{E(r["sample"])}</text>')
        s.append(f'<rect x="{left}" y="{y + 4}" width="{max(w, 1):.1f}" height="{rh - 8}" rx="3" '
                 f'fill="{"var(--crit)" if low else "var(--s1)"}"><title>{E(r["sample"])}: {r["peaks_detected"]:,} of '
                 f'{r.get("peaks_universe") or 0:,} peaks detected ({v:.1f} %)</title></rect>')
        s.append(f'<text x="{left + w + 6:.1f}" y="{y + rh / 2 + 4:.1f}">{v:.1f} %{"  &#9888; low" if low else ""}</text>')
    xt = left + (right - left) * th / 100
    s.append(f'<line x1="{xt:.1f}" x2="{xt:.1f}" y1="{top}" y2="{top + rh * len(rows)}" stroke="var(--crit)" '
             f'stroke-dasharray="4 3"><title>flag threshold {th:g} %</title></line></svg>')
    return f'<div class="card">{"".join(s)}</div>'


# ── sections ─────────────────────────────────────────────────────────────────────────────────────────────────────────
def progress(data):
    order, counts = [], {}
    for x in data["stages"]:
        st = x["status"]
        st = "off / not used" if st.startswith("off") or st.startswith("not used") else st
        if x["stage"] not in counts:
            order.append(x["stage"])
            counts[x["stage"]] = {}
        counts[x["stage"]][st] = counts[x["stage"]].get(st, 0) + 1
    cols = ["finished", "failed", "incomplete", "unreadable", "not run yet", "waiting for the clusters file", "off / not used"]
    cols = [c for c in cols if any(c in v for v in counts.values())]
    h = ['<div class="scroll"><table><thead><tr><th class="l">stage</th>'] + [f"<th>{E(c)}</th>" for c in cols]
    h.append("</tr></thead><tbody>")
    for st in order:
        c = counts[st]
        cells = []
        for k in cols:
            v = c.get(k, 0)
            cls = ' class="bad"' if v and k in ("failed", "incomplete", "unreadable") else (' class="off"' if not v else "")
            cells.append(f"<td{cls}>{v if v else '&middot;'}</td>")
        h.append(f'<tr><td class="l">{E(st)}</td>{"".join(cells)}</tr>')
    h.append("</tbody></table></div>")
    other = data["other_logs"]
    if other:
        by = {}
        for x in other:
            mod = x["log"].split("/")[0]
            by.setdefault(mod, {}).setdefault(x["status"], 0)
            by[mod][x["status"]] += 1
        h.append("<h3>Other logs (status only)</h3><ul>")
        for mod, st in sorted(by.items()):
            h.append(f"<li><code>{E(mod)}</code>: " + ", ".join(f"{n} {E(k)}" for k, n in sorted(st.items())) + "</li>")
        h.append("</ul>")
        bad = [x for x in other if x["status"] != "finished"]
        if bad:
            h.append("<details><summary>logs that did not finish</summary><ul>" +
                     "".join(f"<li><code>{E(x['log'])}</code>: {E(x['status'])}</li>" for x in bad) + "</ul></details>")
    return "".join(h)


def dataset_section(data):
    ds = data["dataset"]
    cp, cg, pk = ds.get("call_peaks"), ds.get("combine_genes"), ds.get("combine_peaks")
    th = data["meta"]["flags"]
    h = ["<h3>Peak set</h3>"]
    if cp:
        items = []
        if cp.get("n_peaks") is not None:
            items.append(f"<b>{cp['n_peaks']:,}</b> peaks in the final set (source: {E(str(cp.get('peaks_source')))})")
        if cp.get("blacklist_overlap") is not None:
            items.append(f"blacklist ({E(cp['blacklist_name'])}, {cp['blacklist_regions']:,} regions): "
                         f"{cp['blacklist_overlap']:,} of {cp['peaks_before_blacklist']:,} peaks overlap it ({E(cp['blacklist_action'])})")
        if cp.get("width_min") is not None:
            ok = cp["width_min"] == cp["width_max"] == (int(cp["width_expected"]) if str(cp["width_expected"]).isdigit() else None)
            items.append(f"peak widths: min {cp['width_min']} / median {cp['width_median']} / max {cp['width_max']} bp "
                         f"(expected {E(str(cp['width_expected']))}: {'all as expected' if ok else '<span class=bad>NOT all as expected</span>'})")
        pc = cp.get("project_cells") or (None, None)
        if pc[0] is not None:
            items.append(f"cells used for peak calling: {pc[0]:,} Arrow cells &rarr; {pc[1]:,} kept (in metacells, usable ATAC)")
        if not ds.get("frip_source") and cp.get("frip_unnamed"):
            items.append("FRiP medians as printed (no sample names in the log): " + ", ".join(f"{v:.3f}" for v in cp["frip_unnamed"]))
        elif ds.get("frip_source"):
            items.append(f"FRiP per sample: from the {E(ds['frip_source'])}")
        h.append("<ul>" + "".join(f"<li>{x}</li>" for x in items) + "</ul>")
    else:
        h.append('<p class="na">Peak calling (mc_call_peaks) has not run yet.</p>')
    h.append("<h3>Peak detection per sample</h3><p>Percent of the peak set detected (count &gt; 0) in at least "
             "<code>features.min_detected_fraction</code> of a sample's metacells. A low value means sparse ATAC in that "
             f"sample: it limits which peaks can be variable in every sample. Red bar = below {th['min_peak_detection_percent']:g} %.</p>")
    h.append(chart_detection(data, th["min_peak_detection_percent"]))
    h.append("<h3>Variable genes</h3>")
    if cg:
        e, a = cg.get("detected_every_any") or (None, None)
        items = []
        if e is not None:
            items.append(f"genes passing detection in every sample: <b>{e:,}</b> (in any sample: {a:,})")
        if cg.get("n_variable") is not None:
            items.append(f"variable genes (top <code>features.n_hvg</code> by the combined percentile): <b>{cg['n_variable']:,}</b>; "
                         f"written incl. forced genes and identity TFs: <b>{cg.get('n_written') or 0:,}</b>")
        if cg.get("lowest_percentile") is not None:
            items.append(f"lowest combined percentile kept: {cg['lowest_percentile']:.4f}" +
                         (f" ({cg['ties']} genes tie at the cut; C-locale name order decides)" if cg.get("ties") else ""))
        if cg.get("forced"):
            items.append("forced genes (<code>features.force_include</code>): " + ", ".join(
                f"{E(x['gene'])} (combined percentile {x['combined']:.3f}; "
                f"{'already variable' if x['already'] else 'added'})" for x in cg["forced"]))
        else:
            items.append("forced genes: none")
        if cg.get("identity_added") is not None:
            items.append(f"identity TFs added (<code>features.identity_tfs</code>): {E(cg['identity_added'])}")
        sp = cg.get("spearman")
        if sp:
            items.append(f"agreement between samples (Spearman rho of standardised variance, {sp['pairs']} pairs): median "
                         f"{sp['median']:.3f}, min {sp['min']:.3f} ({E(sp['min_pair'])}), max {sp['max']:.3f} ({E(sp['max_pair'])})")
        if cg.get("in_every_own_top") is not None:
            items.append(f"genes in EVERY sample's own top list: {cg['in_every_own_top']:,}")
        h.append("<ul>" + "".join(f"<li>{x}</li>" for x in items) + "</ul>")
    else:
        h.append('<p class="na">Not run yet.</p>')
    h.append("<h3>Variable peaks</h3>")
    if pk:
        e, a = pk.get("detected_every_any") or (None, None)
        items = []
        if e is not None:
            items.append(f"peaks passing detection in every sample: <b>{e:,}</b> (in any sample: {a:,}); this is the pool "
                         f"for <code>hvp_top_percent</code> ({E(str(pk.get('top_percent')))} %)")
        if pk.get("n_before_els") is not None:
            items.append(f"variable peaks: <b>{pk['n_before_els']:,}</b> &rarr; <b>{pk.get('n_after_els') or 0:,}</b> after "
                         f"keeping those that overlap an ENCODE enhancer-like cCRE (pELS / dELS)")
        mk = pk.get("makeup")
        if mk:
            items.append(f"ELS make-up of the {mk['kept']:,} kept peaks: overlap a dELS {mk['dELS']:,}; a pELS {mk['pELS']:,} "
                         f"(pELS but no dELS {mk['pELS_no_dELS']:,}); also overlap a promoter-like PLS {mk['PLS']:,}")
        if pk.get("els_all"):
            n, d = pk["els_all"]
            items.append(f"for comparison, all peaks detected in any sample that overlap an ELS: {n:,} of {d:,} ({100 * n / d:.0f} %)")
        if pk.get("lowest_percentile") is not None:
            items.append(f"lowest combined percentile kept: {pk['lowest_percentile']:.4f}")
        sp = pk.get("spearman")
        if sp:
            items.append(f"agreement between samples (Spearman rho, {sp['pairs']} pairs): median {sp['median']:.3f}, "
                         f"min {sp['min']:.3f} ({E(sp['min_pair'])}), max {sp['max']:.3f} ({E(sp['max_pair'])})")
        if pk.get("in_every_own_top") is not None:
            items.append(f"peaks in EVERY sample's own top list: {pk['in_every_own_top']:,}")
        h.append("<ul>" + "".join(f"<li>{x}</li>" for x in items) + "</ul>")
    else:
        h.append('<p class="na">Not run yet.</p>')
    return "".join(h)


def settings_section(data):
    m = data["meta"]
    h = [f'<p>Summary made with code <code>{E(m["code_version"])}</code> (git commit of the Cleo code folder when this '
         'page was made, NOT necessarily the code that made the results: the logs do not record a commit; "-dirty" = '
         'changed tracked files; "unknown" = not a git folder). <b>config now</b> is the config this summary was made with; '
         '<b>logs show</b> is what the finished steps printed as their PARAM lines, i.e. what the results on disk were '
         'made with. They should be the same.</p>',
         '<div class="scroll"><table><thead><tr><th class="l">setting</th><th class="l">config now</th>'
         '<th class="l">logs show</th><th class="l"></th></tr></thead><tbody>']
    for s in data["settings"]:
        st = {"same": "same", "differs": "DIFFERS", "not run yet": "not run yet", "config only": "config only"}[s["state"]]
        h.append(f'<tr><td class="l">{E(s["setting"])}</td><td class="l"><code>{E(s["config"])}</code></td>'
                 f'<td class="l"><code>{E(s["logs"])}</code></td><td class="l state-{s["state"].replace(" ", "-")}">{st}</td></tr>')
    h.append("</tbody></table></div>")
    f = m["flags"]
    h.append("<details><summary>flag thresholds used (config <code>run_summary.flags</code>)</summary><ul>" +
             "".join(f"<li><code>{E(k)}</code>: {E(str(v))}</li>" for k, v in f.items()) + "</ul></details>")
    return "".join(h)


def warnings_section(data):
    ws = data["warnings"]
    if not ws:
        return "<p>No coded warnings (CLEO-W...) or errors (CLEO-E...) in any log.</p>"
    by = {}
    for w in ws:
        by.setdefault((w["code"], w["message"]), []).append(w)
    h = ["<p>Every coded warning or error printed in a log. Warnings do not stop the run; the code is explained in "
         "<code>docs/ERRORS.md</code>.</p>"]
    for (code, msg), items in sorted(by.items(), key=lambda kv: (not kv[0][0].startswith("E"), kv[0][0])):
        samples = sorted({w["sample"] for w in items if w["sample"]})
        cls = ' class="bad"' if code.startswith("E") else ""
        h.append(f'<details><summary><b{cls}>CLEO-{E(code)}</b> &times;{len(items)}: {E(msg)} '
                 f'<span class="off">({E(", ".join(samples)) if samples else ""})</span></summary><ul>')
        for w in items:
            det = w["detail"]
            if len(det) > 400:
                det = det[:400] + " ..."
            h.append(f"<li><code>{E(w['rule'])}</code> {E(w['sample'])}: {E(det) or '(no detail line)'}</li>")
        h.append("</ul></details>")
    return "".join(h)


def render(data):
    m = data["meta"]
    rows = data["rows"]
    n_flag = sum(bool(r["flags"]) for r in rows)
    fin = [x for x in data["stages"] if x["status"] == "finished"]
    last = None
    for key in ("subset", "combine_peaks", "multiome", "assign", "doublets", "solo", "qc1", "ambient"):
        if any(x.get("key") == key for x in fin):
            last = key
            break
    tiles = [(m["n_samples"], "samples"), (n_flag, "samples with flags"), (len(data["dataset_flags"]), "dataset flags"),
             (len({w["code"] for w in data["warnings"]}), "warning / error codes"),
             (len(data["notes"]), "report notes")]
    b = [f"<!doctype html><html lang=en><head><meta charset=utf-8><meta name=viewport content='width=device-width,initial-scale=1'>"
         f"<title>Cleo run summary: {E(m['run_name'])}</title><style>{CSS}</style></head><body><main>",
         f"<h1>Cleo run summary: {E(m['run_name'])}</h1>",
         f"<p class='sub'>Made {E(m['generated'])} from the logs in <code>{E(m['output_dir'])}/logs</code> &middot; entry point "
         f"<code>{E(m['entry'])}</code> &middot; summary made with code <code>{E(m['code_version'])}</code> &middot; furthest finished step: "
         f"{E(last_label(last))}. It shows whatever has run so far; to refresh it after a new stage, run the "
         f"<code>run_summary_all</code> target again with <code>--forcerun report_run_summary</code>.</p>",
         '<div class="tiles">' + "".join(f'<div class="tile"><b>{v}</b><span>{E(t)}</span></div>' for v, t in tiles) + "</div>"]
    b.append("<h2>What to look at</h2>")
    if not any(r["flags"] for r in rows) and not data["dataset_flags"]:
        b.append("<p>Nothing flagged with the current thresholds.</p>")
    else:
        b.append("<p>Plain-language flags from the thresholds in <code>run_summary.flags</code> (Settings section). A flag "
                 "is a prompt to look, not a verdict.</p><ul class='flags'>")
        b += [f"<li><b>{E(r['sample'])}</b>: {E(', '.join(r['flags']))}</li>" for r in rows if r["flags"]]
        b += [f"<li><b>dataset</b>: {E(f)}</li>" for f in data["dataset_flags"]]
        b.append("</ul>")
    b.append("<h2>Every sample through every stage</h2><p>One row per sample. Hover a column header for its definition. "
             "<i>not run yet</i> = no log yet; <i>off</i> = switched off in the config; <i>not available</i> = the log "
             "exists but does not report the value. Shaded cells triggered a flag.</p>")
    b.append(trace_table(data))
    b.append("<h3>Cells kept at each step</h3><p>Each dot is one step; the grey line spans first to last. Hover a dot "
             "for the number.</p>")
    b.append(chart_steps(data))
    b.append("<h3>Cells per metacell</h3>")
    b.append(chart_metacell_sizes(data, m["flags"]["min_median_cells_per_metacell"]))
    b.append("<h2>Dataset</h2>")
    b.append(dataset_section(data))
    b.append("<h2>Settings used</h2>")
    b.append(settings_section(data))
    b.append("<h2>Warnings raised during the run</h2>")
    b.append(warnings_section(data))
    b.append("<h2>Progress: which logs exist</h2>")
    b.append(progress(data))
    if data["notes"]:
        b.append("<h2>Report notes</h2><div class='warn'><ul>" + "".join(f"<li>{E(n)}</li>" for n in data["notes"]) + "</ul></div>")
    b.append("<h2>Where the numbers come from</h2><p>Only from files the pipeline already wrote: the rule logs under "
             "<code>logs/</code> (lines COUNT, REPORT, PARAM, INFO and the CLEO-W/E codes), the CellBender metrics "
             "<code>.csv</code> (if its log lacks them), <code>{sample}.atac_qc_cells.tsv</code> (ArchR refusal in logs "
             "written before 14 Oct) and <code>atac_cells_final_qc.tsv</code> (FRiP). The same numbers are in "
             "<code>run_summary.tsv</code> (one row per sample) and <code>run_summary_stages.tsv</code> (status of every "
             "log).</p></main></body></html>")
    return "\n".join(b)


def last_label(key):
    return {"subset": "module 03 (features)", "combine_peaks": "module 03 (features)", "multiome": "module 02 (metacells)",
            "assign": "module 02 (SEACells)", "doublets": "module 01 (ATAC QC + doublets)", "solo": "module 01 (SOLO)",
            "qc1": "module 01 (RNA QC part 1)", "ambient": "module 01 (CellBender)", None: "none yet"}[key]
