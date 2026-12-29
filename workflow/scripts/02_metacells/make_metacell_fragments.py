"""Rule mc_make_metacell_fragments (metacell fragment files are a deliverable).

One sample: the Cell Ranger ARC fragments file, with only the cells that count on the ATAC side of a kept metacell,
and the barcode column replaced by the metacell, ArchR style "<sample>#<SEACell>" (the metacell_id column that
mc_call_peaks gives ArchR, call_peaks.R:96). Old DEV plan: rule mc_aggregate_fragments, "Relabel fragments by metacell
(sorted, bgzipped, tabix-indexed)" (a stub in the development version).
Which cells (exactly the cells mc_aggregate_atac summed, not re-derived):
  * usable ATAC = the barcodes of {sample}.atac_cell_barcodes.txt (mc_count_peaks: this sample's cells in the global
    ArchR project = metacell members with ATAC QC passed and no doublet by SOLO or ArchR, keep_atac; call_peaks.R:87-98).
    mc_aggregate_atac sums exactly these cells (aggregate_atac.py:140-142).
  * kept metacell = kept is True in {sample}.metacell_atac_coverage.tsv (aggregate_atac.py:81-100); the metacell MuData
    keeps exactly these metacells (build_multiome.py:40-48).
  Check: the ATAC cells per metacell counted here must equal n_atac_cells of the coverage table (else E303).
The fragments: one streaming pass (gzip -dc | gawk | bgzip, constant memory: only the barcode -> metacell map is held),
then tabix -p bed. Columns other than the barcode are written exactly as read (Cell Ranger: chrom, start, end, barcode,
count; the T2D files have a 6th column). Lines starting with '#' (Cell Ranger's header) are kept, after two Cleo lines.
Order: the input is tabix-indexed (input check E103), so it is sorted by chromosome blocks and start; the output keeps
the input order (a subset of sorted lines is sorted). The pass checks this anyway and stops with E330 otherwise.
Chromosome names (metacell_fragments.chrom_names): 'input' (default) keeps the file's own names (monocytes: chr1, T2D:
1; ArchR reads both, atac_helpers.R:60-66); 'ucsc' renames 1-22, X, Y, MT to chr1-chr22, chrX, chrY, chrM (other contigs
kept as they are, counted in the log).
Also written: the cell -> metacell table (every metacell member, with usable_atac / metacell_kept / in_fragments_file)
and a per-metacell table (cells, fragments, fragments on chr1-22, X, Y = the chromosomes of the bigWig tracks).
No randomness; the seed is set anyway (rows 26/31).
"""
import os
import subprocess
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from cleo_errors import cleo_fail  # noqa: E402
from cleo_log import CleoLog  # noqa: E402

# chr1-22, X, Y in both spellings = the chromosomes ArchR reads (atac_helpers.R:60-66) = the bigWig chromosomes
PRIMARY = [str(i) for i in range(1, 23)] + ["X", "Y"]
BIGWIG_CHROMS = ["chr" + c for c in PRIMARY] + PRIMARY
UCSC_RENAME = {**{c: "chr" + c for c in PRIMARY}, "MT": "chrM"}  # chrom_names: ucsc

# gawk program. File 1 = barcode -> metacell_id map; then the fragments stream (stdin). Exit codes: 3 = not sorted,
# 4 = a line with fewer than 4 columns. Per-metacell counts go to the file `stats`, run totals to `totals`.
AWK = r'''
BEGIN { FS = OFS = "\t"; n = split(bwchroms, b, ","); for (i = 1; i <= n; i++) bw[b[i]] = 1
        n = split(rename, r, ","); for (i = 1; i <= n; i++) { split(r[i], kv, "="); ren[kv[1]] = kv[2] }
        print "# cleo_metacell_fragments: sample " sample "; barcode column = <sample>#<metacell> (ArchR style); only cells of kept metacells with usable ATAC"
        print "# cleo_metacell_fragments: other columns as in " src "; chromosome names: " names }
NR == FNR { mc[$1] = $2; next }
/^#/ { print; next }
{ if (NF < 4) { bad = 4; exit 4 }
  if ($1 != chrom) { if ($1 in seen) { bad = 3; msg = "chromosome " $1 " occurs in two blocks (line " FNR ")"; exit 3 }
                     seen[$1] = 1; chrom = $1; last = -1 }
  if ($2 + 0 < last) { bad = 3; msg = "start " $2 " after " last " on " $1 " (line " FNR ")"; exit 3 }
  last = $2 + 0; nin++
  if (!($4 in mc)) next
  m = mc[$4]; nf[m]++; nout++; if ($1 in bw) nbw[m]++; else other[$1]++
  if ($1 in ren) $1 = ren[$1]
  $4 = m; print }
END { if (bad) { if (msg != "") print msg > "/dev/stderr"; exit bad }
      for (m in nf) print m, nf[m], nbw[m] + 0 > stats
      print "lines", nin + 0 > totals; print "written", nout + 0 > totals
      for (c in other) print "other_chrom", c, other[c] > totals }
'''


def cell_table(cell_map, atac_barcodes, cov, sample):
    """One row per metacell member (cell_to_metacell.tsv order). usable_atac = in mc_count_peaks' barcode list;
    metacell_kept = kept in the coverage table; in_fragments_file = both. Fails E303 if the three inputs disagree."""
    import pandas as pd

    if cell_map["barcode"].duplicated().any():
        cleo_fail("E303", f"{sample}: duplicated barcodes in cell_to_metacell")
    if len(set(atac_barcodes)) != len(atac_barcodes):
        cleo_fail("E303", f"{sample}: duplicated barcodes in the ATAC cell list")
    extra = set(atac_barcodes) - set(cell_map["barcode"])
    if extra:  # same check as aggregate_atac.py:65-67
        cleo_fail("E303", f"{sample}: {len(extra)} ATAC cells are not members of any metacell, e.g. {sorted(extra)[:3]}")
    if set(cov.index) != set(cell_map["SEACell"]):
        cleo_fail("E303", f"{sample}: the coverage table and cell_to_metacell list different metacells")
    t = pd.DataFrame({"barcode": cell_map["barcode"].values, "Sample_ID": sample,
                      "SEACell": cell_map["SEACell"].values})
    t["metacell_id"] = sample + "#" + t["SEACell"]  # ArchR style, as call_peaks.R:96
    t["usable_atac"] = t["barcode"].isin(set(atac_barcodes))
    t["metacell_kept"] = t["SEACell"].map(cov["kept"]).astype(bool)
    t["in_fragments_file"] = t["usable_atac"] & t["metacell_kept"]
    n_atac = t.groupby("SEACell")["usable_atac"].sum().reindex(cov.index)
    if (n_atac.values != cov["n_atac_cells"].values).any():  # the same cells as mc_aggregate_atac, checked
        bad = n_atac.index[n_atac.values != cov["n_atac_cells"].values]
        cleo_fail("E303", f"{sample}: ATAC cells per metacell differ from metacell_atac_coverage.tsv for {len(bad)} "
                          f"metacells, e.g. {list(bad[:3])}")
    return t


def read_coverage(path, sample):
    import pandas as pd

    cov = pd.read_csv(path, sep="\t", dtype={"SEACell": str}).set_index("SEACell")
    for col in ("kept", "n_atac_cells"):
        if col not in cov.columns:
            cleo_fail("E303", f"{sample}: metacell_atac_coverage.tsv has no column {col!r}")
    if cov["kept"].dtype != bool:
        cleo_fail("E303", f"{sample}: column kept of metacell_atac_coverage.tsv is not True/False")
    return cov


def stream_fragments(fragments, map_path, out_gz, stats_path, totals_path, sample, chrom_names, threads):
    """gzip -dc | gawk | bgzip, then tabix. Returns nothing; fails E330 (not sorted / malformed / tool failure)."""
    rename = ",".join(f"{k}={v}" for k, v in UCSC_RENAME.items()) if chrom_names == "ucsc" else ""
    names = "renamed to UCSC (1 -> chr1, MT -> chrM)" if chrom_names == "ucsc" else "as in the input"
    awk = ["gawk", "-v", f"sample={sample}", "-v", f"src={os.path.basename(fragments)}", "-v", f"names={names}",
           "-v", f"bwchroms={','.join(BIGWIG_CHROMS)}", "-v", f"rename={rename}",
           "-v", f"stats={stats_path}", "-v", f"totals={totals_path}", AWK, map_path, "-"]
    cmd = (f"set -o pipefail; gzip -dc {sh(fragments)} | {' '.join(sh(a) for a in awk)} "
           f"| bgzip -@ {int(threads)} -c > {sh(out_gz)}")
    r = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True)
    if r.returncode != 0:
        why = {3: "the fragments file is not sorted by chromosome blocks and start",
               4: "a line has fewer than 4 tab-separated columns"}
        # with pipefail the pipeline returns the LAST failing command's code: gawk's 3/4 unless bgzip failed after it
        cleo_fail("E330", f"{sample}: {why.get(r.returncode, f'gzip | gawk | bgzip failed (exit {r.returncode})')}; "
                          f"{os.path.basename(fragments)}; {r.stderr.strip()[:500]}")
    r = subprocess.run(["tabix", "-f", "-p", "bed", out_gz], capture_output=True, text=True)
    if r.returncode != 0:
        cleo_fail("E330", f"{sample}: tabix could not index {out_gz}: {r.stderr.strip()[:500]}")


def sh(x):
    import shlex

    return shlex.quote(str(x))


def main(snakemake):
    import numpy as np
    import pandas as pd

    sys.stdout = sys.stderr = open(snakemake.log[0], "w")
    log = CleoLog(snakemake)
    p = snakemake.params
    sample = snakemake.wildcards.sample
    np.random.seed(int(p.seed))
    out = snakemake.output

    cell_map = pd.read_csv(snakemake.input.cell_map, sep="\t", dtype=str)
    with open(snakemake.input.atac_barcodes) as fh:
        atac = [x.strip() for x in fh if x.strip()]
    cov = read_coverage(snakemake.input.coverage, sample)
    t = cell_table(cell_map, atac, cov, sample)
    keep = t[t["in_fragments_file"]]
    log.counts("metacell members (RNA) -> with usable ATAC", before=len(t), after=int(t["usable_atac"].sum()))
    log.counts("  ... in a kept metacell (= cells in the fragments file)", n=len(keep))
    log.counts("metacells -> kept (metacell_atac_coverage.tsv)", before=len(cov), after=int(cov["kept"].sum()))
    if keep.empty:
        cleo_fail("E202", f"{sample}: no cell with usable ATAC in a kept metacell")

    tmp = out.fragments + ".barcode_map.tmp.tsv"
    stats_tmp, totals_tmp = out.fragments + ".stats.tmp.tsv", out.fragments + ".totals.tmp.tsv"
    keep[["barcode", "metacell_id"]].to_csv(tmp, sep="\t", index=False, header=False)
    stream_fragments(snakemake.input.fragments, tmp, out.fragments, stats_tmp, totals_tmp, sample, p.chrom_names,
                     snakemake.threads)
    st = pd.read_csv(stats_tmp, sep="\t", header=None, names=["metacell_id", "n_fragments", "n_fragments_bigwig_chroms"],
                     dtype={"metacell_id": str})
    tot = pd.read_csv(totals_tmp, sep="\t", header=None, names=["what", "a", "b"], dtype=str)
    for f in (tmp, stats_tmp, totals_tmp):
        os.remove(f)

    # per-metacell table, kept metacells in coverage-table order; every kept metacell must have fragments
    per = (keep.groupby("metacell_id", sort=False).size().rename("n_cells").reset_index())
    per.insert(1, "SEACell", per["metacell_id"].str.slice(len(sample) + 1))
    per = per.merge(st, on="metacell_id", how="left").fillna({"n_fragments": 0, "n_fragments_bigwig_chroms": 0})
    per[["n_fragments", "n_fragments_bigwig_chroms"]] = per[["n_fragments", "n_fragments_bigwig_chroms"]].astype(np.int64)
    if (per["n_fragments"] == 0).any():
        cleo_fail("E330", f"{sample}: {int((per['n_fragments'] == 0).sum())} kept metacells got no fragments, e.g. "
                          f"{per.loc[per['n_fragments'] == 0, 'metacell_id'].head(3).tolist()} (barcodes of the "
                          f"fragments file and of the RNA side differ?)")
    n_lines = int(tot.loc[tot["what"] == "lines", "a"].iloc[0])
    n_written = int(tot.loc[tot["what"] == "written", "a"].iloc[0])
    if n_written != int(per["n_fragments"].sum()):
        cleo_fail("E901", f"{sample}: {n_written} lines written but {int(per['n_fragments'].sum())} counted per metacell")
    log.counts("fragment lines in the input -> written (cells of kept metacells)", before=n_lines, after=n_written)
    other = tot[tot["what"] == "other_chrom"]
    if len(other):
        log.info(f"fragments on chromosomes outside chr1-22, X, Y (kept in the file, left out of the bigWig tracks): "
                 + ", ".join(f"{c} {n}" for c, n in zip(other["a"], other["b"])))
    q = per["n_fragments"].quantile([0, 0.1, 0.5, 0.9, 1]).astype(int).to_dict()
    log.info(f"fragments per kept metacell, quantiles: {q}")

    t.to_csv(out.cells, sep="\t", index=False)
    per.to_csv(out.metacells, sep="\t", index=False)
    log.done()


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
