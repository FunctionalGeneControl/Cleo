"""Rule report_run_summary: one HTML page + two TSVs that trace every sample through every stage run so far.

Reads ONLY the logs (and three small tables) the pipeline already writes; a stage that has not run is shown as
"not run yet", a log that cannot be read or parsed as "not available" plus a note. Never fails because of a log.
Standard library only (run_summary_lib.py, run_summary_html.py), so it runs in any Python >= 3.10.
Outputs (rule 10_run_summary.smk), in <output_dir>/results/10_reports/run_summary/: run_summary.html, run_summary.tsv
(one row per sample), run_summary_stages.tsv (one row per sample x stage: status + log path).
Its own log (logs/10_reports/run_summary/) is skipped when the log folder is scanned; results/ is never scanned."""
import datetime
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run_summary_lib as L  # noqa: E402

# ── stages: (key, label, module, rule, parser) ───────────────────────────────────────────────────────────────────────
SAMPLE_STAGES = [
    ("ambient", "CellBender", "01_preprocessing", "prep_remove_ambient_rna", L.parse_cellbender),
    ("convert", "RNA .h5 to h5ad", "01_preprocessing", "prep_convert_rna_to_h5ad", L.parse_convert),
    ("qc1", "RNA QC part 1", "01_preprocessing", "prep_rna_qc1_cells", L.parse_qc1),
    ("solo", "SOLO doublets", "01_preprocessing", "prep_remove_rna_doublets", L.parse_solo),
    ("arrow", "ATAC QC (ArchR)", "01_preprocessing", "prep_build_atac_arrow", L.parse_arrow),
    ("doublets", "Doublet calls combined", "01_preprocessing", "prep_combine_doublet_calls", L.parse_combine_doublets),
    ("qc2", "RNA QC part 2", "01_preprocessing", "prep_rna_qc2_genes", L.parse_qc2),
    ("embed", "RNA embedding", "01_preprocessing", "prep_embed_rna", L.parse_embed),
    ("select", "Cell-type selection", "01_preprocessing", "prep_select_celltypes", L.parse_select),
    ("embed_sel", "RNA embedding (selected cells)", "01_preprocessing", "prep_embed_rna_selected", L.parse_embed),
    ("assign", "SEACells metacells", "02_metacells", "mc_assign_metacells", L.parse_assign),
    ("agg_rna", "RNA summed per metacell", "02_metacells", "mc_aggregate_rna", None),
    ("embed_mc", "Metacell embedding", "02_metacells", "mc_embed_metacells_rna", None),
    ("count_peaks", "ATAC peak counts", "02_metacells", "mc_count_peaks", L.parse_count_peaks),
    ("agg_atac", "ATAC summed per metacell", "02_metacells", "mc_aggregate_atac", L.parse_aggregate_atac),
    ("multiome", "Metacell RNA + ATAC object", "02_metacells", "mc_build_multiome", L.parse_build_multiome),
    ("rank_genes", "Gene ranking", "03_features", "feat_rank_genes", "genes"),
    ("rank_peaks", "Peak ranking", "03_features", "feat_rank_peaks", "peaks"),
    ("subset", "Metacells on the variable features", "03_features", "feat_subset_metacells", L.parse_subset),
]
GLOBAL_STAGES = [
    ("clusters", "Cluster PDF for selection", "01_preprocessing", "prep_summarise_rna_clusters", None),
    ("call_peaks", "Peak calling (all samples)", "02_metacells", "mc_call_peaks", L.parse_call_peaks),
    ("combine_genes", "Variable genes (all samples)", "03_features", "feat_combine_genes", L.parse_combine_genes),
    ("combine_peaks", "Variable peaks (all samples)", "03_features", "feat_combine_peaks", L.parse_combine_peaks),
]
STAGE_LABEL = {k: lab for k, lab, *_ in SAMPLE_STAGES + GLOBAL_STAGES}

# Settings shown with the value in the config NOW and the value(s) the logs show were USED: (label, config keys,
# [(stage, PARAM name), ...]). A difference means the results on disk were made with other settings.
SETTINGS = [
    ("seed", ("seed",), "ALL"),
    ("entry point", ("entry_point",), []),
    ("ambient RNA removal (CellBender)", ("preprocessing", "ambient_rna_removal"), []),
    ("CellBender epochs", ("preprocessing", "cellbender", "epochs"), [("ambient", "epochs")]),
    ("CellBender fpr", ("preprocessing", "cellbender", "fpr"), [("ambient", "fpr")]),
    ("RNA QC: min genes per cell", ("preprocessing", "rna_qc", "min_genes"), [("qc1", "min_genes")]),
    ("RNA QC: max genes per cell", ("preprocessing", "rna_qc", "max_genes"), [("qc1", "max_genes")]),
    ("RNA QC: mito mode", ("preprocessing", "rna_qc", "mito", "mode"), [("qc1", "mito_mode")]),
    ("RNA QC: mito manual max %", ("preprocessing", "rna_qc", "mito", "manual_max_percent"), [("qc1", "mito_manual_max_percent")]),
    ("RNA embedding: n_pcs", ("preprocessing", "rna_embedding", "n_pcs"), [("embed", "n_pcs"), ("embed_sel", "n_pcs")]),
    ("cell-type selection", ("preprocessing", "celltype_selection", "enabled"), []),
    ("ATAC QC: min TSS enrichment", ("preprocessing", "atac_qc", "min_tss_enrichment"), [("arrow", "min_tss")]),
    ("ATAC QC: min fragments", ("preprocessing", "atac_qc", "min_fragments"), [("arrow", "min_frags")]),
    ("ATAC QC: max fragments", ("preprocessing", "atac_qc", "max_fragments"), [("arrow", "max_frags")]),
    ("metacells: requested per sample", ("metacells", "requested_metacells"), [("assign", "requested_metacells")]),
    ("metacells: rna_cells", ("metacells", "rna_cells"), [("doublets", "rna_cells")]),
    ("metacells: min_atac_cells", ("metacells", "atac", "min_atac_cells"), [("agg_atac", "min_atac_cells")]),
    ("metacells: min_atac_fraction", ("metacells", "atac", "min_atac_fraction"), [("agg_atac", "min_atac_fraction")]),
    ("metacell embedding: n_pcs", ("metacells", "embedding", "n_pcs"), [("embed_mc", "n_pcs")]),
    ("peaks: source", ("peaks", "source"), [("call_peaks", "peaks_source")]),
    ("features: n_hvg", ("features", "n_hvg"), [("combine_genes", "n_hvg")]),
    ("features: hvp_top_percent", ("features", "hvp_top_percent"), [("combine_peaks", "top_percent"), ("rank_peaks", "top_percent")]),
    ("features: rank_method", ("features", "rank_method"), [("combine_genes", "rank_method"), ("combine_peaks", "rank_method")]),
    ("features: min_detected_fraction", ("features", "min_detected_fraction"), [("rank_genes", "min_detected_fraction"), ("rank_peaks", "min_detected_fraction")]),
    ("features: force_include", ("features", "force_include"), [("combine_genes", "force_include")]),
]


def norm(v):
    """Comparable text for a config value or a PARAM value as R / Python printed it."""
    if v is None or (isinstance(v, str) and v.strip() in ("", "None", "NULL", "null", "NA")):
        return "none"
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, (list, tuple)):
        return ", ".join(norm(x) for x in v) if v else "none"
    s = str(v).strip()
    if s in ("TRUE", "True", "true"):
        return "true"
    if s in ("FALSE", "False", "false"):
        return "false"
    if re.fullmatch(r"\[.*\]", s):   # a Python list printed by cleo_log.py
        inner = [x.strip().strip("'\"") for x in s[1:-1].split(",") if x.strip()]
        return ", ".join(inner) if inner else "none"
    try:
        f = float(s)
        return f"{f:g}"
    except ValueError:
        return s


def get_path(d, keys):
    for k in keys:
        if not isinstance(d, dict) or k not in d:
            return None
        d = d[k]
    return d


def code_version(code_dir):
    """git commit of the code folder NOW, i.e. the code that makes this summary (+ '-dirty' if tracked files changed),
    else 'unknown'. Shown as 'summary made with code ...': no log records the commit that made the results."""
    try:
        sha = subprocess.run(["git", "-C", code_dir, "rev-parse", "--short=10", "HEAD"], capture_output=True,
                             text=True, timeout=20)
        if sha.returncode != 0:
            return "unknown"
        dirty = subprocess.run(["git", "-C", code_dir, "status", "--porcelain", "--untracked-files=no"],
                               capture_output=True, text=True, timeout=20)
        return sha.stdout.strip() + ("-dirty" if dirty.stdout.strip() else "")
    except (OSError, subprocess.SubprocessError):
        return "unknown"


# ── collection ───────────────────────────────────────────────────────────────────────────────────────────────────────
def applicable(key, p):
    """'' if the stage applies to this run, else the reason it is not run ('off ...')."""
    raw = p["entry"] == "raw"
    if key in ("ambient", "convert", "qc1", "solo", "arrow", "doublets", "qc2", "embed", "select", "embed_sel",
               "clusters") and not raw:
        return f"not used (entry point {p['entry']})"
    if key == "ambient" and not p["ambient_on"]:
        return "off (ambient_rna_removal: false)"
    if key in ("select", "embed_sel", "clusters") and not p["sel_on"]:
        return "off (cell-type selection off)"
    if key in ("assign", "agg_rna", "embed_mc", "count_peaks", "agg_atac", "multiome", "call_peaks") and p["entry"] == "h5mu_metacell":
        return f"not used (entry point {p['entry']})"
    return ""


def collect(p):
    """p: the rule's params as a dict (see 10_run_summary.smk). Returns everything the report needs."""
    out_dir, samples = p["output_dir"], list(p["samples"])
    logdir = os.path.join(out_dir, "logs")
    notes, logs, parsed, stages = [], {}, {}, []

    def status_of(key, log):
        if log is not None:
            return log.status
        why = applicable(key, p)
        if why:
            return why
        if key in ("select", "embed_sel") and p.get("sel_paused"):
            return "waiting for the clusters file"
        return "not run yet"

    def run_parser(key, parser, log, sample=None):
        if log is None or parser is None:
            return None
        if isinstance(parser, str):   # rank_genes / rank_peaks
            res = L.safe(L.parse_rank, log, sample=sample, what=parser)
        elif parser in (L.parse_arrow,):
            res = L.safe(parser, log, sample=sample)
        elif parser is L.parse_subset:
            res = L.safe(parser, log, sample=sample)
        else:
            res = L.safe(parser, log)
        if res and "_error" in res:
            notes.append(f"{sample + ': ' if sample else ''}{STAGE_LABEL[key]}: log not parsed ({res['_error']}); shown as not available")
        return res

    for key, label, module, rule, parser in GLOBAL_STAGES:
        path = os.path.join(logdir, module, "global", rule + ".log")
        log = L.read_log(path)
        logs[(key, None)] = log
        parsed[(key, None)] = run_parser(key, parser, log)
        stages.append({"key": key, "sample": "(all samples)", "stage": label, "rule": rule,
                       "status": status_of(key, log), "log": path if log is not None else ""})

    for s in samples:
        for key, label, module, rule, parser in SAMPLE_STAGES:
            path = os.path.join(logdir, module, "sample", s, rule + ".log")
            log = L.read_log(path)
            logs[(key, s)] = log
            parsed[(key, s)] = run_parser(key, parser, log, s)
            stages.append({"key": key, "sample": s, "stage": label, "rule": rule, "status": status_of(key, log),
                           "log": path if log is not None else ""})

    # Other logs (modules 00, 04 and later, ...): status only, so nothing that ran is invisible.
    known = {os.path.normpath(x.path) for x in logs.values() if x is not None}
    own_logs = os.path.normpath(os.path.join(logdir, "10_reports", "run_summary"))
    old_own_log = os.path.normpath(os.path.join(logdir, "10_reports", "run_summary.log"))   # name in older versions
    other = []
    if os.path.isdir(logdir):
        for root, dirs, files in os.walk(logdir):
            # Skip Slurm logs and the summary's own log folder (logs/10_reports/run_summary/).
            dirs[:] = sorted(d for d in dirs if d != "slurm" and os.path.normpath(os.path.join(root, d)) != own_logs)
            for f in sorted(files):
                full = os.path.normpath(os.path.join(root, f))
                if f.endswith(".log") and not re.search(r"\.attempt\d+\.log$", f) and full not in known \
                        and full != old_own_log:
                    lg = L.read_log(full)
                    other.append({"log": os.path.relpath(full, logdir), "status": lg.status})
                    logs[("other", full)] = lg

    rows = [build_row(s, p, parsed, logs, notes) for s in samples]
    for r in rows:
        r["_state"] = {x["key"]: x["status"] for x in stages if x["sample"] == r["sample"]}
    dataset = build_dataset(p, parsed, rows, notes)
    warnings = []
    for (key, where), lg in logs.items():
        if lg is None:
            continue
        rule = os.path.basename(lg.path)[:-4]
        sample = where if key != "other" and where else ("(all samples)" if key != "other" else "")
        for code, msg, detail in lg.warnings + lg.errors:
            warnings.append({"code": code, "message": msg, "detail": detail, "sample": sample, "rule": rule})
    return {"rows": rows, "dataset": dataset, "stages": stages, "other_logs": other, "warnings": warnings,
            "notes": notes, "logs": logs, "settings": settings_check(p, logs)}


def build_row(s, p, parsed, logs, notes):
    row = {"sample": s, "group": p["groups"].get(s, "")}
    row["_status"] = {k: (logs[(k, s)].status if logs[(k, s)] is not None else None) for k, *_ in SAMPLE_STAGES}
    row["_na"] = {}
    for key, *_ in SAMPLE_STAGES:
        res = parsed.get((key, s))
        if res and "_error" in res:
            row["_na"][key] = res["_error"]
        elif res:
            row.update({k: v for k, v in res.items() if not k.startswith("_")})
    # CellBender: the metrics .csv if the log has no metrics block (e.g. a log cut short).
    if row.get("found_cells") is None and logs.get(("ambient", s)) is not None:
        csv_path = os.path.join(p["output_dir"], "results", "01_preprocessing", "sample", s, "rna", "ambient",
                                f"{s}.ambient_removed_metrics.csv")
        met = L.metrics_from_csv(csv_path)
        if isinstance(met, L.Unreadable):
            notes.append(f"{s}: CellBender metrics: {met.note}")
            row["_na"]["ambient"] = met.note
        elif met is not None:
            row.update({"found_cells": L.to_int(met.get("found_cells")), "expected_cells": L.to_int(met.get("expected_cells")),
                        "found_to_expected": met.get("ratio_of_found_cells_to_expected_cells")})
    # ArchR refusal: logs written in older versions did not report it; the per-cell table does.
    if logs.get(("arrow", s)) is not None and not row.get("archr_refused"):
        tab = os.path.join(p["output_dir"], "results", "01_preprocessing", "sample", s, "atac", f"{s}.atac_qc_cells.tsv")
        refused = L.archr_refused_from_table(tab)
        if isinstance(refused, L.Unreadable):
            # Cannot tell whether ArchR refused (an older log does not say), so the ArchR doublets cell is not available.
            notes.append(f"{s}: ArchR doublets (refusal check in the per-cell table): {refused.note}")
            row["archr_refused"], row["archr_doublets"] = None, None
            row["_na"]["arrow"] = refused.note
        elif refused:
            row["archr_refused"], row["archr_doublets"] = True, None
            row["archr_refused_source"] = "per-cell table (log written before refusals were reported)"
    cp = parsed.get(("call_peaks", None)) or {}
    if s in cp.get("usable_atac", {}):
        row["mc_cells_for_peaks"], row["usable_atac_cells"] = cp["usable_atac"][s]
    cg = parsed.get(("combine_genes", None)) or {}
    if s in cg.get("own_top", {}):
        row["genes_own_top_list"], row["genes_selected_in_own"], row["genes_selected"] = cg["own_top"][s]
    if row.get("genes_detected") is None and s in cg.get("per_sample", {}) and len(cg["per_sample"][s]) == 2:
        row["genes_universe"], row["genes_detected"] = cg["per_sample"][s]
    pk = parsed.get(("combine_peaks", None)) or {}
    if s in pk.get("own_top", {}):
        row["peaks_own_top_list"], row["peaks_selected_in_own"], row["peaks_selected"] = pk["own_top"][s]
    if row.get("peaks_detected") is None and s in pk.get("per_sample", {}):
        row["peaks_detected"] = pk["per_sample"][s][0]
        row["peaks_universe"] = (pk.get("bed_vs_objects") or (None, None))[1]
    for what in ("genes", "peaks"):
        if row.get(f"{what}_detected") is not None and row.get(f"{what}_universe"):
            row[f"{what}_detected_pct"] = 100 * row[f"{what}_detected"] / row[f"{what}_universe"]
    if row.get("atac_qc_pass") is not None and row.get("in_fragments"):
        row["atac_pass_pct"] = 100 * row["atac_qc_pass"] / row["in_fragments"]
    if row.get("mc_dropped_atac") is not None and row.get("mc_atac_in"):
        row["mc_dropped_pct"] = 100 * row["mc_dropped_atac"] / row["mc_atac_in"]
    return row


def build_dataset(p, parsed, rows, notes):
    ds = {k: parsed.get((k, None)) for k in ("call_peaks", "combine_genes", "combine_peaks")}
    for k, v in list(ds.items()):
        if v and "_error" in v:
            ds[k] = None
    cp = ds["call_peaks"] or {}
    # FRiP per sample: the per-cell table if it exists, else the log line (names only when the order is certain).
    frip_tab = os.path.join(p["output_dir"], "results", "02_metacells", "global", "atac", "atac_cells_final_qc.tsv")
    frip = L.frip_from_table(frip_tab)
    if isinstance(frip, L.Unreadable):
        notes.append(f"FRiP per sample: {frip.note}; the mc_call_peaks log is used instead if it has the values")
    ds["frip_source"] = "atac_cells_final_qc.tsv" if frip else None
    if not frip and cp.get("frip_unnamed"):
        frip = L.frip_from_log(cp["frip_unnamed"], cp.get("samples_param") or [])
        if frip:
            ds["frip_source"] = ("mc_call_peaks log (the log prints the medians without names, in R's sorted sample "
                                 "order; the names are attached in that order)")
        else:
            notes.append("FRiP per sample: the mc_call_peaks log prints the medians without sample names and the "
                         "sorted order of these sample names is locale-dependent, so they are shown unnamed in the "
                         "dataset section only")
    for r in rows:
        if frip and r["sample"] in frip:
            r["frip_median"] = frip[r["sample"]]
    return ds


def settings_check(p, logs):
    cfg = p["config"]
    out = []
    for label, keys, sources in SETTINGS:
        cval = get_path(cfg, keys)
        seen = {}
        lgs = []
        if sources == "ALL":
            lgs = [(lg, "seed") for lg in logs.values() if lg is not None]
        else:
            for stage, param in sources:
                lgs += [(lg, param) for (k, _), lg in logs.items() if k == stage and lg is not None]
        for lg, param in lgs:
            if param in lg.params:
                seen.setdefault(norm(lg.params[param]), lg.params[param])
        if sources != "ALL" and not sources:
            state = "config only"
        elif not seen:
            state = "not run yet"
        elif set(seen) == {norm(cval)}:
            state = "same"
        else:
            state = "differs"
        out.append({"setting": label, "config": norm(cval), "logs": ", ".join(sorted(seen)) if seen else "", "state": state})
    return out


# ── flags ────────────────────────────────────────────────────────────────────────────────────────────────────────────
def make_flags(data, th):
    """Plain-language flags per sample and for the dataset. th = config run_summary.flags."""
    rows = data["rows"]
    for r in rows:
        f, ff = [], set()   # flag sentences; fields that triggered one (shaded in the table)
        s = r["sample"]
        if r.get("mc_cells_in") is not None and r["mc_cells_in"] < th["small_sample_cells"]:
            ff.add("mc_cells_in")
            f.append(f"small sample ({r['mc_cells_in']:,} cells into metacells)")
        if r.get("rna_per_mc_median") is not None and r["rna_per_mc_median"] < th["min_median_cells_per_metacell"]:
            ff.add("rna_per_mc_median")
            f.append(f"median {r['rna_per_mc_median']:g} cells per metacell")
        if r.get("found_to_expected") is not None and r["found_to_expected"] > th["max_found_to_expected"]:
            ff.add("found_cells")
            f.append(f"CellBender found {r['found_to_expected']:.2f}x the expected cells "
                     f"({r.get('found_cells') or 0:,} vs {r.get('expected_cells') or 0:,})")
        if r.get("solo_doublet_pct") is not None and r["solo_doublet_pct"] > th["max_solo_doublet_percent"]:
            ff.add("solo_doublets")
            f.append(f"SOLO called {r['solo_doublet_pct']:.1f} % of cells doublets")
        if r.get("archr_refused"):
            rr = f"r = {r['archr_r']:.3f} < 0.9" if r.get("archr_r") is not None else "r < 0.9"
            ff.add("archr_refused")
            f.append(f"ArchR doublet scoring refused ({rr}; doublets from SOLO only)")
        if r.get("atac_pass_pct") is not None and r["atac_pass_pct"] < th["min_atac_pass_percent"]:
            ff.add("atac_qc_pass")
            f.append(f"only {r['atac_pass_pct']:.0f} % of cells pass ATAC QC")
        if r.get("mc_dropped_pct") is not None and r["mc_dropped_pct"] > th["max_metacells_dropped_percent"]:
            why = "; ".join(f"{n} {k}" for k, n in sorted((r.get("drop_reasons") or {}).items()))
            ff.add("mc_dropped_atac")
            f.append(f"{r['mc_dropped_atac']} of {r['mc_atac_in']} metacells lost to the ATAC minimum" + (f" ({why})" if why else ""))
        if r.get("frip_median") is not None and r["frip_median"] < th["min_median_frip"]:
            ff.add("frip_median")
            f.append(f"low FRiP (median {r['frip_median']:.2f})")
        pd_ = r.get("peaks_detected_pct")
        if pd_ is not None and pd_ < th["min_peak_detection_percent"]:
            others = [x["peaks_detected_pct"] for x in rows if x is not r and x.get("peaks_detected_pct") is not None
                      and x["peaks_detected_pct"] >= th["min_peak_detection_percent"]]   # the range of the unflagged
            rng = f" (others {min(others):.0f}-{max(others):.0f} %)" if others else ""
            ff.add("peaks_detected")
            f.append(f"detects only {pd_:.1f} % of the peak set{rng}")
        if r.get("solo_attempt") and r["solo_attempt"] > 1:
            f.append(f"SOLO needed attempt {r['solo_attempt']}")
        for key, st in r["_status"].items():
            if st in ("failed", "incomplete", "unreadable"):
                f.append(f"{STAGE_LABEL[key]} log is {st}" + (" (no FINISHED line: still running or stopped)" if st == "incomplete" else ""))
        r["flags"], r["_ff"] = f, ff
        r["flag_text"] = f"{s}: " + ", ".join(f) if f else ""
    ds_flags = []
    for st in data["settings"]:
        if st["state"] == "differs":
            ds_flags.append(f"setting '{st['setting']}': the config now says {st['config']}, the logs show {st['logs']} "
                            f"(the results on disk were made with the log value)")
    cp = data["dataset"].get("call_peaks") or {}
    if cp.get("width_min") is not None and cp.get("width_expected") not in (None, "NA") and \
            not (cp["width_min"] == cp["width_max"] == L.to_int(cp["width_expected"])):
        ds_flags.append(f"peak widths {cp['width_min']}-{cp['width_max']} bp, expected all {cp['width_expected']} bp")
    pk = data["dataset"].get("combine_peaks") or {}
    bo = pk.get("bed_vs_objects") or (None, None)
    if bo[0] is not None and bo[0] != bo[1]:
        ds_flags.append(f"peak set BED has {bo[0]:,} peaks but the metacell objects {bo[1]:,}")
    for x in data["stages"]:
        if x["sample"] == "(all samples)" and x["status"] in ("failed", "incomplete", "unreadable"):
            ds_flags.append(f"{x['stage']} log is {x['status']}")
    for x in data["other_logs"]:
        if x["status"] in ("failed", "unreadable"):
            ds_flags.append(f"log {x['log']} is {x['status']}")
    data["dataset_flags"] = ds_flags


# ── TSV output ───────────────────────────────────────────────────────────────────────────────────────────────────────
TSV_COLUMNS = [
    "sample", "group", "expected_cells", "found_cells", "found_to_expected", "fraction_counts_removed", "raw_cells",
    "qc1_cells", "solo_doublets", "solo_doublet_pct", "singlets", "qc2_cells", "n_pcs_used", "n_clusters",
    "selected_cells", "valid_barcodes", "in_fragments", "atac_qc_pass", "atac_pass_pct", "archr_refused", "archr_r",
    "archr_doublets", "median_tss", "median_frags", "keep_atac", "mc_cells_in", "mc_requested", "mc_nonempty",
    "seacells_iterations", "seacells_converged_at", "seacells_extra_steps", "rna_per_mc_min", "rna_per_mc_median",
    "rna_per_mc_max", "mc_singletons", "rna_members", "atac_members", "atac_per_mc_min", "atac_per_mc_median",
    "mc_kept_atac", "mc_dropped_atac", "mc_final", "mc_cells_for_peaks", "usable_atac_cells", "frip_median",
    "genes_universe", "genes_detected", "genes_detected_pct", "peaks_universe", "peaks_detected", "peaks_detected_pct",
    "genes_selected_in_own", "genes_selected", "peaks_selected_in_own", "peaks_selected", "final_genes", "final_peaks",
    "final_metacells", "flags",
]


def tsv_value(v):
    if v is None:
        return "NA"
    if isinstance(v, bool):
        return "TRUE" if v else "FALSE"
    if isinstance(v, float):
        return f"{v:.4g}"
    if isinstance(v, list):
        return "; ".join(v)
    return str(v).replace("\t", " ")


def write_tsvs(data, tsv, stages_tsv):
    with open(tsv, "w") as fh:
        fh.write("\t".join(TSV_COLUMNS) + "\n")
        for r in data["rows"]:
            fh.write("\t".join(tsv_value(r.get(c)) for c in TSV_COLUMNS) + "\n")
    with open(stages_tsv, "w") as fh:
        fh.write("sample\tstage\trule\tstatus\tlog\n")
        for x in data["stages"]:
            fh.write("\t".join(tsv_value(x[c]) for c in ("sample", "stage", "rule", "status", "log")) + "\n")


def build(p, html_path, tsv_path, stages_path):
    """Everything except Snakemake: collect -> flags -> TSVs + HTML. Returns the collected data (tests use it)."""
    import run_summary_html as H

    data = collect(p)
    make_flags(data, p["flags"])
    data["meta"] = {"run_name": p["run_name"], "output_dir": p["output_dir"], "entry": p["entry"],
                    "code_version": code_version(p["code_dir"]), "n_samples": len(p["samples"]),
                    "generated": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"), "flags": p["flags"],
                    "sel_on": p["sel_on"]}
    for d in (html_path, tsv_path, stages_path):
        os.makedirs(os.path.dirname(os.path.abspath(d)), exist_ok=True)
    write_tsvs(data, tsv_path, stages_path)
    with open(html_path, "w", encoding="utf-8") as fh:
        fh.write(H.render(data))
    return data


def main(snakemake):
    sys.stdout = sys.stderr = open(snakemake.log[0], "w")
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
    from cleo_log import CleoLog

    log = CleoLog(snakemake)
    p = dict(snakemake.params.items())
    data = build(p, snakemake.output.html, snakemake.output.tsv, snakemake.output.stages)
    n_done = {}
    for x in data["stages"]:
        n_done.setdefault(x["stage"], [0, 0])
        n_done[x["stage"]][1] += 1
        n_done[x["stage"]][0] += x["status"] == "finished"
    for stage, (d, n) in n_done.items():
        log.counts(f"logs FINISHED: {stage}", n=f"{d} of {n}")
    log.counts("samples with flags", n=sum(bool(r["flags"]) for r in data["rows"]))
    for r in data["rows"]:
        if r["flag_text"]:
            log.info(f"FLAG   {r['flag_text']}")
    for f in data["dataset_flags"]:
        log.info(f"FLAG   dataset: {f}")
    for n in data["notes"]:
        log.info(f"NOTE   {n}")
    log.info(f"summary made with code: {data['meta']['code_version']}")
    log.done()


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
