"""Rule mc_make_metacell_bigwigs (bigWig coverage per metacell).

One sample: one bigWig per kept metacell, read from the metacell fragments file (mc_make_metacell_fragments), one
chromosome at a time (tabix <file> <chrom>), so memory is bounded by the largest chromosome of one sample.
Chromosomes: chr1-22, X, Y (workflow/resources/hg38_primary.chrom.sizes = BSgenome.Hsapiens.UCSC.hg38 1.4.5, the
same 24 chromosomes and lengths as ArchR's getChromSizes() for hg38), spelled as in the fragments file: chr1 or 1
(T2D Cell Ranger files, atac_helpers.R:60-66). Other contigs and chrM stay in the fragments file but not in the tracks
(ArchR does not read them either).
Coverage (metacell_fragments.bigwig_coverage):
  * insertions (default): Tn5 insertion sites, 1 bp each, 2 per fragment: BED start and end - 1 (0-based), i.e. ArchR's
    fragment start + 1 and end in 1-based coordinates. This is the unit Cleo's ATAC counts use (ArchR PeakMatrix =
    insertions). Cell Ranger fragments are already shifted for the Tn5 offset, so nothing is shifted here.
  * fragments: every base from start to end (BED half-open) of each fragment.
  One line of the fragments file = one fragment (its read-count column is ignored), as ArchR counts them.
Normalisation (metacell_fragments.bigwig_normalisation): cpm (default) = value x 1e6 / N, N = the metacell's
insertions (2 x fragments) or fragments on chr1-22, X, Y; none = raw counts. N comes from mc_make_metacell_fragments'
per-metacell table and is re-counted here (E901 if different).
Resolution (metacell_fragments.bigwig_bin_bp): 1 (default) = exact per-base values; > 1 = per bin of that many bases
(insertions: the insertions in the bin; fragments: the bin's mean coverage), CPM as above. Smaller files (test on
random synthetic fragments: ~36 bytes per insertion at 1 bp, i.e. ~0.9 GB of bigWigs for 12.5 M fragments).
Values are written as runs of equal value (bases / bins without coverage are not written: they read as no data).
"""
import os
import subprocess
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from cleo_errors import cleo_fail  # noqa: E402
from cleo_log import CleoLog  # noqa: E402

CHUNK = 2_000_000          # fragment lines parsed at a time (pandas C parser)
MAX_OPEN = 256             # bigWig files open at once; more metacells = several passes (file-descriptor limits)


def read_chrom_sizes(path):
    sizes = []
    with open(path) as fh:
        for line in fh:
            if line.strip() and not line.startswith("#"):
                c, n = line.split()[:2]
                sizes.append((c, int(n)))
    return sizes


def match_chrom_names(sizes, file_chroms, sample):
    """sizes in UCSC names (chr1 ...). Returns sizes spelled as the fragments file spells them. E331 if the file
    uses neither spelling, or both."""
    ucsc = {c for c, _ in sizes}
    ens = {c[3:] for c in ucsc}
    has_u, has_e = bool(ucsc & set(file_chroms)), bool(ens & set(file_chroms))
    if has_u and has_e:
        cleo_fail("E331", f"{sample}: the fragments use both spellings (e.g. chr1 and 1): {sorted(file_chroms)[:10]}")
    if not (has_u or has_e):
        cleo_fail("E331", f"{sample}: none of chr1-22, X, Y (or 1-22, X, Y) in the fragments; found {sorted(file_chroms)[:10]}")
    return sizes if has_u else [(c[3:], n) for c, n in sizes]


def read_chrom(fragments, chrom, codes):
    """(start, end, metacell code) arrays of one chromosome. codes: dict metacell_id -> int (unknown id = E330)."""
    import numpy as np
    import pandas as pd

    proc = subprocess.Popen(["tabix", fragments, chrom], stdout=subprocess.PIPE, text=True)
    parts = []
    reader = pd.read_csv(proc.stdout, sep="\t", header=None, usecols=[1, 2, 3], names=["start", "end", "mc"],
                         dtype={"start": np.int64, "end": np.int64, "mc": str}, chunksize=CHUNK)
    try:
        for ch in reader:
            code = ch["mc"].map(codes)
            if code.isna().any():
                cleo_fail("E330", f"{chrom}: metacell ids not in the per-metacell table, e.g. {ch.loc[code.isna(), 'mc'].iloc[0]}")
            parts.append((ch["start"].to_numpy(), ch["end"].to_numpy(), code.to_numpy(np.int64)))
    except pd.errors.EmptyDataError:
        pass
    if proc.wait() != 0:
        cleo_fail("E330", f"tabix could not read {chrom} from {fragments}")
    if not parts:
        e = np.zeros(0, np.int64)
        return e, e, e
    return tuple(np.concatenate([p[i] for p in parts]) for i in range(3))


def coverage_runs(start, end, code, length, mode, bin_bp=1):
    """Per metacell, runs of equal coverage on one chromosome. Returns (code, run_start, run_end, value) sorted by code
    then position; zero-coverage bases are left out; adjacent bases (or bins) with the same value are one run.
    bin_bp > 1: values per bin of bin_bp bases (to_bins)."""
    import numpy as np

    span = np.int64(length + 1)
    if mode == "insertions":     # 1 bp at BED start and at end - 1
        pos = np.concatenate([start, end - 1])
        cc = np.concatenate([code, code])
        keys, n = np.unique(cc * span + pos, return_counts=True)
        c, s = keys // span, keys % span
        e, v = s + 1, n.astype(np.float64)
    else:                        # fragments: +1 at start, -1 at end; running sum = coverage of [pos_i, pos_i+1)
        keys = np.concatenate([code * span + start, code * span + end])
        w = np.concatenate([np.ones(len(start), np.int64), -np.ones(len(end), np.int64)])
        o = np.argsort(keys, kind="stable")
        keys, w = keys[o], w[o]
        first = np.r_[True, keys[1:] != keys[:-1]]
        uk = keys[first]
        uw = np.add.reduceat(w, np.flatnonzero(first))
        nz = uw != 0
        uk, uw = uk[nz], uw[nz]
        cov = np.cumsum(uw)      # back to 0 at the end of every metacell's block (each fragment adds +1 and -1)
        ok = cov[:-1] > 0
        c, s = (uk[:-1] // span)[ok], (uk[:-1] % span)[ok]
        e, v = (uk[1:] % span)[ok], cov[:-1][ok].astype(np.float64)
    if len(s) == 0:
        return c, s, e, v
    if int(bin_bp) > 1:
        c, s, e, v = to_bins(c, s, e, v, length, int(bin_bp), mode)
    new = np.r_[True, (c[1:] != c[:-1]) | (s[1:] != e[:-1]) | (v[1:] != v[:-1])]
    idx = np.flatnonzero(new)
    last = np.r_[idx[1:] - 1, len(s) - 1]
    return c[idx], s[idx], e[last], v[idx]


def to_bins(c, s, e, v, length, bin_bp, mode):
    """1 bp runs -> bins [k x bin_bp, (k + 1) x bin_bp) (the last bin ends at the chromosome end). insertions: the
    insertions in the bin (sum); fragments: the mean coverage of the bin's bases (bases without coverage count as 0).
    Bins with no data are left out."""
    import numpy as np

    k = (e - 1) // bin_bp - s // bin_bp + 1                  # bins each run touches (runs are a few hundred bp at most)
    run = np.repeat(np.arange(len(s)), k)
    b = s[run] // bin_bp + (np.arange(len(run)) - np.repeat(np.cumsum(k) - k, k))
    w = v[run] * (np.minimum(e[run], (b + 1) * bin_bp) - np.maximum(s[run], b * bin_bp))   # value x overlapping bases
    nb = np.int64(length // bin_bp + 1)
    keys, inv = np.unique(c[run] * nb + b, return_inverse=True)
    tot = np.bincount(inv, weights=w)
    cb, bs = keys // nb, (keys % nb) * bin_bp
    be = np.minimum(bs + bin_bp, length)
    return cb, bs, be, (tot if mode == "insertions" else tot / (be - bs))


def main(snakemake):
    import numpy as np
    import pandas as pd
    import pyBigWig

    sys.stdout = sys.stderr = open(snakemake.log[0], "w")
    log = CleoLog(snakemake)
    p = snakemake.params
    sample = snakemake.wildcards.sample
    np.random.seed(int(p.seed))
    frags = snakemake.input.fragments
    outdir = snakemake.output.bigwig_dir
    os.makedirs(outdir, exist_ok=True)

    per = pd.read_csv(snakemake.input.metacells, sep="\t", dtype={"metacell_id": str, "SEACell": str})
    r = subprocess.run(["tabix", "-l", frags], capture_output=True, text=True)
    if r.returncode != 0:
        cleo_fail("E330", f"{sample}: tabix -l failed on {frags}: {r.stderr.strip()[:300]}")
    sizes = match_chrom_names(read_chrom_sizes(snakemake.input.chrom_sizes), r.stdout.split(), sample)
    log.info(f"bigWig chromosomes ({len(sizes)}): {sizes[0][0]} .. {sizes[-1][0]}, names as in the fragments file")
    per_unit = 2 if p.coverage == "insertions" else 1
    per["n_units"] = per["n_fragments_bigwig_chroms"].astype(np.int64) * per_unit
    if (per["n_units"] == 0).any():
        cleo_fail("E330", f"{sample}: metacells with no fragments on chr1-22, X, Y: "
                          f"{per.loc[per['n_units'] == 0, 'metacell_id'].head(3).tolist()}")
    per["scale_factor"] = 1e6 / per["n_units"] if p.normalisation == "cpm" else 1.0
    per["file"] = [f"{sample}.{m}.bw" for m in per["SEACell"]]  # no '#' in file names (it breaks browser URLs)
    codes = {m: i for i, m in enumerate(per["metacell_id"])}
    seen = np.zeros(len(per), np.int64)
    sizes_d = dict(sizes)

    for b0 in range(0, len(per), MAX_OPEN):   # one pass for <= MAX_OPEN metacells (the usual case)
        batch = range(b0, min(b0 + MAX_OPEN, len(per)))
        bws = {}
        for i in batch:
            bw = pyBigWig.open(os.path.join(outdir, per["file"].iloc[i]), "w")
            bw.addHeader(sizes, maxZooms=10)
            bws[i] = bw
        for chrom, _ in sizes:                 # header order = the order entries must be added in
            start, end, code = read_chrom(frags, chrom, codes)
            if len(start) == 0:
                continue
            if b0 == 0:
                seen += np.bincount(code, minlength=len(per))
            if (start < 0).any() or (end <= start).any() or (end > sizes_d[chrom]).any():
                cleo_fail("E330", f"{sample}: {chrom}: fragments with start < 0, end <= start or end > {sizes_d[chrom]} "
                                  f"(chromosome length, hg38)")
            inb = (code >= batch.start) & (code < batch.stop)
            c, s, e, v = coverage_runs(start[inb], end[inb], code[inb], sizes_d[chrom], p.coverage, p.bin_bp)
            bounds = np.searchsorted(c, np.arange(batch.start, batch.stop + 1))
            for k, i in enumerate(batch):
                a, z = bounds[k], bounds[k + 1]
                if z > a:
                    # bedGraph-style entries: one chromosome name per entry (pyBigWig's "chrom + span" form is for
                    # fixed-width steps only); starts / ends / values as numpy arrays (pyBigWig built with numpy)
                    bws[i].addEntries([chrom] * int(z - a), s[a:z], ends=e[a:z],
                                      values=v[a:z] * float(per["scale_factor"].iloc[i]))
        for bw in bws.values():
            bw.close()

    if (seen != per["n_fragments_bigwig_chroms"].to_numpy()).any():
        cleo_fail("E901", f"{sample}: fragments on chr1-22, X, Y re-counted here differ from the per-metacell table")
    log.counts("bigWig files (one per kept metacell)", n=len(per))
    log.info(f"coverage = {p.coverage}; bin = {p.bin_bp} bp; normalisation = {p.normalisation}"
             + (" (x 1e6 / the metacell's " + ("insertions" if per_unit == 2 else "fragments") + " on chr1-22, X, Y)"
                if p.normalisation == "cpm" else " (raw counts)"))
    tab = per[["metacell_id", "SEACell", "file", "n_cells", "n_fragments_bigwig_chroms", "n_units", "scale_factor"]].copy()
    tab.insert(3, "coverage", p.coverage)
    tab.insert(4, "bin_bp", int(p.bin_bp))
    tab.insert(5, "normalisation", p.normalisation)
    tab.to_csv(snakemake.output.table, sep="\t", index=False)
    log.done()


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
