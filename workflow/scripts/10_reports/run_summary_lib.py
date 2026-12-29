"""Run summary report (rule report_run_summary): read Cleo's own rule logs and a few tables it already writes.

Standard library only (runs in any Python >= 3.10). Nothing here raises on a bad log: a missing log gives None, an
unreadable or unexpected one gives a dict with "_error" (the report shows "not available" and a note), never a crash.

Log format (CONVENTIONS.md §6, cleo_log.py / cleo_log.R): a header line "======== CLEO | rule ...", then lines that
start with INPUT / PARAM / COUNT / INFO / REPORT / CHECK / NOTE / OUTPUT, coded warnings and errors
"[CLEO-W320] WARNING: ..." / "[CLEO-E302] ..." followed by "  Detail : ...", and "======== FINISHED ...".
COUNT lines are "COUNT  <what>: <n>" or "COUNT  <what>: <before> -> <after>"; module 03 prefixes <what> with
"<sample>: ". One parser per log type below; each returns a flat dict of the numbers the report needs.
"""
import csv
import gzip
import os
import re
import statistics
import zlib

FINISHED = re.compile(r"^=+ FINISHED")
CODED = re.compile(r"^\[CLEO-([EW]\d+)\]\s*(.*)$")
DETAIL = re.compile(r"^\s+Detail\s*:\s?(.*)$")
FAILED_TEXT = re.compile(r"^(Traceback \(most recent call last\)|Execution halted|Error in |Error: )")
NUM = r"-?[\d,]+(?:\.\d+)?(?:[eE][-+]?\d+)?"


# ── generic log reader ───────────────────────────────────────────────────────────────────────────────────────────────
class Log:
    """One rule log: its lines, status and coded warnings/errors, with lookups for PARAM / COUNT / REPORT / INFO."""

    def __init__(self, path, text):
        self.path = path
        self.lines = text.splitlines()
        self.warnings, self.errors = [], []   # (code, message, detail)
        for i, line in enumerate(self.lines):
            m = CODED.match(line)
            if not m:
                continue
            detail = ""
            for nxt in self.lines[i + 1:i + 4]:
                d = DETAIL.match(nxt)
                if d:
                    detail = d.group(1).strip()
                    break
            (self.warnings if m.group(1).startswith("W") else self.errors).append((m.group(1), m.group(2).strip(), detail))
        if any(FINISHED.match(x) for x in self.lines):
            self.status = "finished"
        elif self.errors or any(FAILED_TEXT.match(x) for x in self.lines):
            self.status = "failed"
        else:
            self.status = "incomplete"   # still running, killed (time / memory limit), or stopped before the FINISHED line
        self.params = {}
        for line in self.lines:
            if line.startswith("PARAM"):
                body = line[5:].strip()
                parts = body.split(" | ")
                if len(parts) > 1 and all(re.match(r"^\w+: ", p) for p in parts):   # CellBender: "a: 1 | b: 2"
                    for p in parts:
                        k, v = p.split(": ", 1)
                        self.params[k] = v.strip()
                elif ": " in body:
                    k, v = body.split(": ", 1)
                    self.params[k.strip()] = v.strip()
                elif body.endswith(":"):
                    self.params[body[:-1].strip()] = ""

    def tagged(self, tag):
        """Bodies of the lines starting with tag (COUNT, REPORT, INFO, CHECK, NOTE), tag and padding removed."""
        return [x[len(tag):].strip() for x in self.lines if x.startswith(tag)]

    def count(self, key, sample=None, regex=False):
        """Value of the first 'COUNT <key>: <value>' line (an optional '<sample>: ' prefix is skipped).
        key is literal text, or a regular expression with regex=True."""
        pat = re.compile("^" + (key if regex else re.escape(key)) + ": (.*)$")
        for body in self.tagged("COUNT"):
            if sample and body.startswith(sample + ": "):
                body = body[len(sample) + 2:]
            m = pat.match(body)
            if m:
                return m.group(1).strip()
        return None

    def first(self, tag, regex):
        """First match of regex against the bodies of the tag lines (a re.Match or None)."""
        pat = re.compile(regex)
        for body in self.tagged(tag):
            m = pat.search(body)
            if m:
                return m
        return None


def read_log(path):
    """Log object, or None if the file does not exist. An unreadable file gives a Log-like object with status
    'unreadable' (never an exception)."""
    if not path or not os.path.isfile(path):
        return None
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            return Log(path, fh.read())
    except OSError as e:
        log = Log(path, "")
        log.status = "unreadable"
        log.read_error = str(e)
        return log


class Unreadable:
    """A table that exists but cannot be read (binary, corrupt, not UTF-8, truncated .gz). False in a boolean test, so
    callers fall through to 'not available'; .note is the sentence for the page's notes (as for an unreadable log)."""

    def __init__(self, path, err):
        self.path = path
        self.note = f"could not read {path} ({type(err).__name__}: {err}); shown as not available"

    def __bool__(self):
        return False


# Errors a damaged table can raise while it is read: OSError (incl. gzip.BadGzipFile), csv.Error (e.g. NUL bytes),
# ValueError (incl. UnicodeDecodeError), EOFError (a cut-short .gz), zlib.error (corrupt .gz data).
TABLE_ERRORS = (OSError, csv.Error, ValueError, EOFError, zlib.error)


# ── value helpers ────────────────────────────────────────────────────────────────────────────────────────────────────
def to_num(s):
    """'7,241,352' -> 7241352 ; '0.403' -> 0.403 ; 'NA' / None / text -> None."""
    if s is None:
        return None
    s = str(s).strip().replace(",", "")
    try:
        f = float(s)
    except ValueError:
        return None
    return int(f) if f.is_integer() and "." not in s and "e" not in s.lower() else f


def to_int(s):
    v = to_num(s)
    return int(v) if v is not None else None


def before_after(s):
    """'6720 -> 3569' -> (6720, 3569); anything else -> (None, None)."""
    m = re.match(rf"^({NUM}) -> ({NUM})", s or "")
    return (to_int(m.group(1)), to_int(m.group(2))) if m else (None, None)


def pair(s, sep):
    """'7918 x 39587' (sep 'x') or '8959 / 19910' (sep '/') -> (7918, 39587)."""
    m = re.match(rf"^({NUM}) {re.escape(sep)} ({NUM})", s or "")
    return (to_int(m.group(1)), to_int(m.group(2))) if m else (None, None)


def per_sample_list(s):
    """'S1 27849 / 12437 | S2 28939 / 15947' -> {S1: [27849, 12437], ...}; 'S1 124202 | S2 ...' -> {S1: [124202]}."""
    out = {}
    for part in (s or "").split(" | "):
        bits = part.split()
        if bits:
            out[bits[0]] = [to_int(b) for b in bits[1:] if b != "/"]
    return out


def safe(parser, log, **kw):
    """Run one parser; None if the log is missing, {'_error': ...} if it fails (never raises)."""
    if log is None:
        return None
    if getattr(log, "status", "") == "unreadable":
        return {"_error": f"could not read {log.path}: {getattr(log, 'read_error', '')}"}
    try:
        return parser(log, **kw)
    except Exception as e:  # noqa: BLE001 - a report must never crash on an odd log
        return {"_error": f"{os.path.basename(log.path)}: {type(e).__name__}: {e}"}


# ── 01 preprocessing ─────────────────────────────────────────────────────────────────────────────────────────────────
def parse_metrics_lines(lines):
    """CellBender metrics ('found_cells,7918.000') from the log block after 'OUTPUT metrics' or from the .csv."""
    out = {}
    for line in lines:
        m = re.match(r"^([a-z_]+),(" + NUM + r")$", line.strip())
        if m:
            out[m.group(1)] = to_num(m.group(2))
    return out


def parse_cellbender(log):
    start = next((i for i, x in enumerate(log.lines) if x.startswith("OUTPUT metrics")), None)
    met = parse_metrics_lines(log.lines[start + 1:]) if start is not None else {}
    return {"expected_cells": to_int(met.get("expected_cells")) if met.get("expected_cells") is not None else None,
            "found_cells": to_int(met.get("found_cells")) if met.get("found_cells") is not None else None,
            "fraction_counts_removed": met.get("fraction_counts_removed"),
            "found_to_expected": met.get("ratio_of_found_cells_to_expected_cells"),
            "expected_cells_param": log.params.get("expected_cells")}


def parse_convert(log):
    return {"raw_cells": pair(log.count("cells x genes"), "x")[0]}


def parse_qc1(log):
    return {"qc1_in": pair(log.count("cells x genes in"), "x")[0],
            "qc1_cells": pair(log.count("cells x genes out"), "x")[0],
            "mito_mode": log.params.get("mito_mode")}


def parse_solo(log):
    m = re.match(rf"^({NUM}) of ({NUM}) cells \(({NUM}) %\)", log.count("SOLO doublets") or "")
    attempt = log.first("INFO", r"^JOB\s+attempt (\d+)")
    return {"solo_in": to_int(log.count("cells in (after RNA QC part 1)")),
            "solo_doublets": to_int(m.group(1)) if m else None,
            "solo_doublet_pct": to_num(m.group(3)) if m else None,
            "singlets": before_after(log.count("cells, SOLO singlets kept"))[1],
            "solo_attempt": int(attempt.group(1)) if attempt else None}


def parse_qc2(log):
    rc = log.count(r"cells, metacells\.rna_cells = \S+ \(rna_metacell_barcodes\.txt\)", regex=True)
    return {"qc2_in": pair(log.count("cells x genes in (SOLO singlets)"), "x")[0],
            "qc2_cells": pair(log.count("cells x genes out"), "x")[0],
            "qc2_rna_cells_kept": before_after(rc)[1]}


def parse_embed(log):
    pcs = re.match(rf"^({NUM}) -> (\S+) -> ({NUM})", log.count("PCs: computed -> elbow (raw) -> used (clamped)") or "")
    clusters = log.first("INFO", r"^cells per leiden cluster: (.*)$")
    return {"embed_cells": pair(log.count(r"cells x genes in \(\w+ cells\)", regex=True), "x")[0],
            "n_pcs_used": to_int(pcs.group(3)) if pcs else None,
            "n_clusters": len(clusters.group(1).split(", ")) if clusters else None}


def parse_select(log):
    b, a = before_after(log.count("cells, selected clusters"))
    keep = log.first("INFO", r"^clusters to keep: (.*)$")
    return {"select_in": b, "selected_cells": a, "selected_clusters": keep.group(1) if keep else None}


REFUSAL = re.compile(r"ArchR did not score doublets \(UMAP re-projection correlation (r = ([\d.]+) < 0\.9|r below 0\.9)\)")


def parse_arrow(log, sample=None):
    found = before_after(log.count("RNA valid barcodes found in the fragments file"))
    passed = before_after(log.count("cells passing ATAC QC (in the Arrow file)"))
    dbl = log.count(r"ArchR doublets(?: \(filterDoublets[^)]*\))?", regex=True)
    refused = bool(dbl and dbl.startswith("not scored")) or any(w[0] == "W223" for w in log.warnings)
    r_m = log.first("REPORT", REFUSAL.pattern)
    med = log.first("REPORT", rf"median TSS enrichment ({NUM}) \| median fragments ({NUM})")
    return {"valid_barcodes": to_int(log.count("RNA valid barcodes (QC part 1, before SOLO)")),
            "in_fragments": found[1],
            "atac_qc_pass": passed[1],
            "archr_refused": refused,
            "archr_r": to_num(r_m.group(2)) if (r_m and r_m.group(2)) else None,
            "archr_doublets": None if refused else to_int(dbl),
            "median_tss": to_num(med.group(1)) if med else None,
            "median_frags": to_num(med.group(2)) if med else None}


def archr_refused_from_table(path):
    """Older logs (in older versions) did not report ArchR's refusal. The per-cell table shows it: column
    archr_doublets_scored FALSE, or (older tables) DoubletScore -1 / NA for every cell that passed ATAC QC.
    Returns True / False, None if the table is missing or does not say, or an Unreadable (falsy) if it cannot be read."""
    if not os.path.isfile(path):
        return None
    try:
        with open(path, encoding="utf-8", newline="") as fh:
            rows = [r for r in csv.DictReader(fh, delimiter="\t") if r.get("atac_qc_pass") == "TRUE"]
    except TABLE_ERRORS as e:
        return Unreadable(path, e)
    if not rows:
        return None
    if "archr_doublets_scored" in rows[0]:
        return rows[0]["archr_doublets_scored"] == "FALSE"
    if "DoubletScore" in rows[0]:
        return all(r["DoubletScore"] in ("-1", "NA", "") for r in rows)
    return None


def parse_combine_doublets(log):
    dbl = log.count("ArchR doublets")
    return {"keep_atac": before_after(log.count("cells kept for ATAC (keep_atac)"))[1],
            "doublets_either": to_int(log.count("doublets by EITHER caller")),
            "rna_cells_setting": log.params.get("rna_cells"),
            "combine_archr_refused": bool(dbl and dbl.startswith("not scored"))}


# ── 02 metacells ─────────────────────────────────────────────────────────────────────────────────────────────────────
def parse_assign(log):
    it = re.match(rf"^({NUM}) \((\S+)\) \+ ({NUM})", log.count("SEACells iterations: fit (converged at) + extra steps") or "")
    req, nonempty = before_after(log.count("metacells requested -> with >= 1 cell"))
    sz = log.first("INFO", rf"^cells per metacell: min ({NUM}), median ({NUM}), mean ({NUM}), max ({NUM}); "
                           rf"metacells with 1 cell: ({NUM}) \(({NUM}) %\)")
    return {"mc_cells_in": to_int(log.count("cells in")),
            "kernel_pcs": to_int(log.count("kernel PCs (elbow, obsm['X_pca_elbow'])")),
            "mc_requested": req if req is not None else to_int(log.params.get("requested_metacells")),
            "mc_nonempty": nonempty,
            "seacells_iterations": to_int(it.group(1)) if it else None,
            "seacells_converged_at": to_int(it.group(2)) if it else None,
            "seacells_extra_steps": to_int(it.group(3)) if it else None,
            "rna_per_mc_min": to_int(sz.group(1)) if sz else None,
            "rna_per_mc_median": to_num(sz.group(2)) if sz else None,
            "rna_per_mc_max": to_int(sz.group(4)) if sz else None,
            "mc_singletons": to_int(sz.group(5)) if sz else None}


def parse_quantiles(text):
    """"{0.0: 1.0, 0.1: 1.0, 0.5: 4.0, 1.0: 12.0}" -> {0.0: 1.0, ...}."""
    return {float(k): float(v) for k, v in re.findall(rf"({NUM}):\s*({NUM})", text or "")}


def parse_aggregate_atac(log):
    q = log.first("INFO", r"^ATAC members per metacell, quantiles: (\{.*\})")
    q = parse_quantiles(q.group(1)) if q else {}
    b, a = before_after(log.count("metacells kept for ATAC"))
    reasons = {}
    for code, _, detail in log.warnings:
        if code == "W320":
            for why in re.findall(r"SEACell-\S+ \(([^)]*)\)", detail):
                reasons[why] = reasons.get(why, 0) + 1
    return {"mc_atac_in": to_int(log.count("metacells (from RNA)")),
            "rna_members": before_after(log.count("RNA member cells -> with ATAC"))[0],
            "atac_members": before_after(log.count("RNA member cells -> with ATAC"))[1],
            "atac_per_mc_min": q.get(0.0), "atac_per_mc_median": q.get(0.5),
            "mc_kept_atac": a, "mc_dropped_atac": (b - a) if (a is not None and b is not None) else None,
            "drop_reasons": reasons,
            "min_atac_cells": log.params.get("min_atac_cells"),
            "min_atac_fraction": log.params.get("min_atac_fraction")}


def parse_build_multiome(log):
    reasons = {}
    for body in log.tagged("INFO"):
        m = re.match(r"^dropped RNA metacell \S+: (.*)$", body)
        if m:
            reasons[m.group(1)] = reasons.get(m.group(1), 0) + 1
    rna_n, atac_n = pair(log.count("features: rna genes / atac peaks (CP10k + log1p of each modality is over exactly these)"), "/")
    return {"mc_final": before_after(log.count("metacells with RNA and ATAC (kept)"))[1],
            "mc_final_rna": before_after(log.count("metacells with RNA and ATAC (kept)"))[0],
            "final_drop_reasons": reasons, "mc_genes": rna_n, "mc_peaks": atac_n}


def parse_count_peaks(log):
    return {"atac_cells_counted": pair(log.count("cells x peaks"), "x")[0]}


def parse_call_peaks(log):
    usable = {}
    for body in log.tagged("COUNT"):
        m = re.match(rf"^(\S+): metacell cells -> with a usable ATAC profile[^:]*: ({NUM}) -> ({NUM})$", body)
        if m:
            usable[m.group(1)] = (to_int(m.group(2)), to_int(m.group(3)))
    bl = log.first("REPORT", rf"^blacklist: (.*?), ({NUM}) regions; peaks overlapping it: ({NUM}) of ({NUM}) \((.*)\)$")
    w = log.first("REPORT", rf"^peak widths: min ({NUM}) \| median ({NUM}) \| max ({NUM}) \(fixed width expected: (\S+)\)")
    frip = log.first("REPORT", r"^FRiP per sample \(median\): (.*)$")
    samples = [s.strip() for s in log.params.get("samples", "").split(",") if s.strip()]
    return {"usable_atac": usable,
            "project_cells": before_after(log.count("cells in the global project (all Arrow cells -> kept cells)")),
            "blacklist_name": bl.group(1) if bl else None,
            "blacklist_regions": to_int(bl.group(2)) if bl else None,
            "blacklist_overlap": to_int(bl.group(3)) if bl else None,
            "peaks_before_blacklist": to_int(bl.group(4)) if bl else None,
            "blacklist_action": bl.group(5) if bl else None,
            "n_peaks": to_int(log.count("peaks in the final set")),
            "width_min": to_int(w.group(1)) if w else None, "width_median": to_int(w.group(2)) if w else None,
            "width_max": to_int(w.group(3)) if w else None, "width_expected": w.group(4) if w else None,
            "frip_unnamed": [to_num(x) for x in frip.group(1).split(" | ")] if frip else None,
            "samples_param": samples,
            "peaks_source": log.params.get("peaks_source")}


# ── 03 features ─────────────────────────────────────────────────────────────────────────────────────────────────────
def parse_rank(log, sample, what):
    """what = 'genes' or 'peaks' (feat_rank_genes / feat_rank_peaks)."""
    n_mc, universe = pair(log.count(f"metacells x {what} in the object (= the feature universe)", sample=sample), "x")
    det = log.count(rf"{what} detected in >= \d+ metacells", sample=sample, regex=True)
    return {f"{what}_universe": universe, f"{what}_metacells": n_mc,
            f"{what}_detected": before_after(det)[1],
            f"{what}_own_top": to_int(log.count(rf"{what} in this sample's own top list \([^)]*\)", sample=sample, regex=True))}


def parse_subset(log, sample):
    return {"final_genes": before_after(log.count("genes", sample=sample))[1],
            "final_peaks": before_after(log.count("peaks", sample=sample))[1],
            "final_metacells": to_int(log.count("metacells (unchanged)", sample=sample))}


def _own_top(log, what):
    out = {}
    for body in log.tagged("REPORT"):
        m = re.match(rf"^{what}: (\S+) own top list ({NUM}) \| selected features also in it: ({NUM}) of ({NUM})$", body)
        if m:
            out[m.group(1)] = (to_int(m.group(2)), to_int(m.group(3)), to_int(m.group(4)))
    return out


def _spearman(log, what):
    m = log.first("REPORT", rf"^{what}: Spearman rho of standardised variance between samples \(shared features\), "
                            rf"({NUM}) pair\(s\): median ({NUM}) \| min ({NUM}) \((.*?)\) \| max ({NUM}) \((.*?)\)$")
    if not m:
        return None
    return {"pairs": to_int(m.group(1)), "median": to_num(m.group(2)), "min": to_num(m.group(3)), "min_pair": m.group(4),
            "max": to_num(m.group(5)), "max_pair": m.group(6)}


def parse_combine_genes(log):
    forced = []
    for body in log.tagged("REPORT"):
        m = re.match(rf"^(\S+): (.*) \| combined ({NUM}) \| already among the variable genes: (TRUE|FALSE)$", body)
        if m:
            forced.append({"gene": m.group(1), "combined": to_num(m.group(3)), "already": m.group(4) == "TRUE"})
    cut = log.first("REPORT", rf"^lowest combined percentile kept: ({NUM})$")
    every = log.first("REPORT", rf"^genes: features in EVERY sample's own top list: ({NUM})$")
    tie = log.first("REPORT", rf"^({NUM}) genes tie with the last kept gene")
    return {"per_sample": per_sample_list(log.count("genes per sample: in the object / passing detection")),
            "detected_every_any": pair(log.count("genes passing detection in EVERY sample / in any sample"), "/"),
            "n_variable": to_int(log.count(r"variable genes \(top features\.n_hvg by \w+ percentile across samples\)", regex=True)),
            # label "(incl. force_include)" before the identity-TF rule, "(incl. force_include and identity TFs)" after
            "n_written": to_int(log.count(r"variable genes written \(incl\. force_include(?: and identity TFs)?\)", regex=True)),
            "identity_added": log.count("identity TFs added (not already selected)"),
            "lowest_percentile": to_num(cut.group(1)) if cut else None,
            "forced": forced, "forced_added": log.count("force_include genes added (not already selected)"),
            "ties": to_int(tie.group(1)) if tie else None,
            "spearman": _spearman(log, "genes"), "own_top": _own_top(log, "genes"),
            "in_every_own_top": to_int(every.group(1)) if every else None}


def parse_combine_peaks(log):
    cut = log.first("REPORT", rf"^lowest combined percentile kept: ({NUM})$")
    mk = log.first("REPORT", rf"^make-up of the ({NUM}) kept peaks: overlap a dELS ({NUM}) \| a pELS ({NUM}) \| "
                             rf"pELS but no dELS ({NUM}) \| also a PLS ({NUM})$")
    els_all = log.first("REPORT", rf"^all peaks detected in any sample that overlap an ELS cCRE: ({NUM}) of ({NUM})$")
    every = log.first("REPORT", rf"^peaks \(before the ENCODE filter\): features in EVERY sample's own top list: ({NUM})$")
    els = before_after(log.count("variable peaks overlapping an ENCODE ELS cCRE (>= 1 base)"))
    return {"bed_vs_objects": pair(log.count("peaks: in the peak-set BED / in the metacell objects"), "/"),
            "per_sample": per_sample_list(log.count("peaks per sample passing detection")),
            "detected_every_any": pair(log.count(r"peaks passing detection in EVERY sample \([^)]*\) / in any sample", regex=True), "/"),
            "n_before_els": to_int(log.count(r"variable peaks before the ENCODE filter \([^)]*\)", regex=True)),
            "n_after_els": els[1],
            "lowest_percentile": to_num(cut.group(1)) if cut else None,
            "makeup": {"kept": to_int(mk.group(1)), "dELS": to_int(mk.group(2)), "pELS": to_int(mk.group(3)),
                       "pELS_no_dELS": to_int(mk.group(4)), "PLS": to_int(mk.group(5))} if mk else None,
            "els_all": (to_int(els_all.group(1)), to_int(els_all.group(2))) if els_all else None,
            "spearman": _spearman(log, "peaks"), "own_top": _own_top(log, r"peaks \(before the ENCODE filter\)"),
            "in_every_own_top": to_int(every.group(1)) if every else None,
            "top_percent": log.params.get("top_percent")}


# ── tables the pipeline writes ───────────────────────────────────────────────────────────────────────────────────────
def metrics_from_csv(path):
    """CellBender metrics from {sample}.ambient_removed_metrics.csv (used when the log has no metrics block).
    None if the file is missing, an Unreadable (falsy) if it cannot be read."""
    if not os.path.isfile(path):
        return None
    try:
        with open(path, encoding="utf-8") as fh:
            return parse_metrics_lines(fh.read().splitlines())
    except TABLE_ERRORS as e:
        return Unreadable(path, e)


def frip_from_table(path):
    """Median FRiP per sample from 02_metacells/global/atac/atac_cells_final_qc.tsv (columns Sample, FRIP).
    None if the table is missing, an Unreadable (falsy) if it cannot be read."""
    if not os.path.isfile(path):
        return None
    vals = {}
    try:
        opener = gzip.open if path.endswith(".gz") else open
        with opener(path, "rt", encoding="utf-8", newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                v = to_num(r.get("FRIP"))
                if v is not None and r.get("Sample"):
                    vals.setdefault(r["Sample"], []).append(v)
    except TABLE_ERRORS as e:
        return Unreadable(path, e)
    return {s: statistics.median(v) for s, v in vals.items()}


def frip_from_log(values, samples):
    """The mc_call_peaks log prints the per-sample medians WITHOUT names, in R's tapply order = sort(unique(Sample)) in
    R's locale. Names are attached only if that order is certain: the same under C (byte) order and under a
    case- and punctuation-insensitive order (the usual en_GB/en_US collation). Else None (shown unnamed)."""
    if not values or len(values) != len(samples):
        return None
    c_order = sorted(samples)
    loose = sorted(samples, key=lambda s: (re.sub(r"[^0-9a-z]", "", s.lower()), s))
    if c_order != loose:
        return None
    return dict(zip(c_order, values))
