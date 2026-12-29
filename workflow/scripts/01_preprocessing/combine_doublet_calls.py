"""Rule prep_combine_doublet_calls (ATAC port).

One table per sample that says, for every RNA QC part-1 cell, what each doublet caller said and whether the cell is
kept for RNA and for ATAC. Design A (01_preprocessing.smk docstring of prep_rna_qc1_cells):
SOLO and ArchR flag doublets independently; a cell flagged by EITHER is removed.

Inputs (all keyed by the barcode as in the .h5, with "-1", no "sample#"):
  valid_barcodes  {sample}.valid_barcodes.txt   (prep_rna_qc1_cells; one per line)
  solo_calls      {sample}.doublet_calls.tsv    (prep_remove_rna_doublets; barcode, solo_prob_doublet,
                                                 solo_prob_singlet, solo_call in {doublet, singlet}) 
  atac_qc         {sample}.atac_qc_cells.tsv    (prep_build_atac_arrow; one row per valid barcode)

Outputs:
  {sample}.cell_calls.tsv: barcode, solo_call, solo_prob_doublet, atac_in_fragments, atac_qc_pass, archr_doublet,
    doublet_any, keep_atac, keep_rna.
    keep_atac = atac_qc_pass and not doublet_any (the cells whose ATAC is counted, every setting).
    keep_rna  = the cells eligible for the RNA metacells, set by config metacells.rna_cells:
      all                 solo_call == "singlet"   DEFAULT = old code: ArchR doublets leave the ATAC side only (old
                                                   AddMetadata.R:61-81 on a project that had run filterDoublets), and
                                                   RNA cells without a usable ATAC profile stay
      drop_atac_doublets  not doublet_any          ArchR doublets also leave the RNA side
      paired_only         keep_atac                only cells that count on both sides
  {sample}.rna_metacell_barcodes.txt: the keep_rna barcodes, one per line (same format as valid_barcodes.txt).
    The RNA side reads it only when rna_cells is not 'all' (the rule input is added only then), so with the default
    the RNA metacells never wait for ArchR.
The log prints the SOLO x ArchR overlap ("at least report the overlap") and how many cells each of the three
settings would keep. No randomness here; the seed is set anyway.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from cleo_errors import cleo_fail  # noqa: E402
from cleo_log import CleoLog  # noqa: E402

SOLO_LABELS = {"doublet", "singlet"}
RNA_CELLS = ("all", "drop_atac_doublets", "paired_only")  # config metacells.rna_cells


def read_valid(path):
    with open(path) as fh:
        bcs = [x.strip() for x in fh if x.strip()]
    return bcs


def rna_cells_mask(out, rna_cells):
    """Cells eligible for the RNA metacells under one metacells.rna_cells setting."""
    if rna_cells == "all":
        return out["solo_call"] == "singlet"
    if rna_cells == "drop_atac_doublets":
        return ~out["doublet_any"]
    if rna_cells == "paired_only":
        return out["keep_atac"]
    cleo_fail("E011", f"metacells.rna_cells must be one of {RNA_CELLS}; got {rna_cells!r}")


def combine(valid, solo, atac, rna_cells, sample="sample"):
    """valid: list of barcodes; solo, atac: DataFrames with a 'barcode' column. Returns the cell-calls DataFrame.
    Fails hard (E221) unless all three cover exactly the same barcodes."""
    import pandas as pd

    for name, df in (("SOLO calls", solo), ("ATAC QC table", atac)):
        if df["barcode"].duplicated().any():
            cleo_fail("E221", f"{sample}: duplicated barcodes in the {name}")
        a, b = set(valid), set(df["barcode"])
        if a != b:
            cleo_fail("E221", f"{sample}: {name} vs valid barcodes: {len(a - b)} missing, {len(b - a)} extra "
                              f"(e.g. {sorted(a ^ b)[:3]})")
    bad = set(solo["solo_call"].astype(str)) - SOLO_LABELS
    if bad:
        cleo_fail("E221", f"{sample}: unexpected solo_call values {sorted(bad)}")
    for col in ("atac_qc_pass", "archr_doublet", "in_fragments"):
        if atac[col].isna().any():
            cleo_fail("E221", f"{sample}: missing values in ATAC QC column {col}")

    s = solo.set_index("barcode").loc[valid]
    t = atac.set_index("barcode").loc[valid]
    out = pd.DataFrame({"barcode": valid})
    out["solo_call"] = s["solo_call"].astype(str).values
    out["solo_prob_doublet"] = s["solo_prob_doublet"].values
    out["atac_in_fragments"] = t["in_fragments"].astype(bool).values
    out["atac_qc_pass"] = t["atac_qc_pass"].astype(bool).values
    out["archr_doublet"] = t["archr_doublet"].astype(bool).values
    if (out["archr_doublet"] & ~out["atac_qc_pass"]).any():
        cleo_fail("E221", f"{sample}: ArchR doublet calls on cells that are not in the Arrow file")
    out["doublet_any"] = (out["solo_call"] == "doublet") | out["archr_doublet"]
    out["keep_atac"] = out["atac_qc_pass"] & ~out["doublet_any"]
    out["keep_rna"] = rna_cells_mask(out, rna_cells).values
    return out


def archr_scored_status(atac):
    """Did ArchR score doublets for this sample (W223)? Uses the column
    archr_doublets_scored when present; tables written before it existed are read from the scores themselves
    (ArchR writes -1 for every cell when it refuses). Returns True / False."""
    if "archr_doublets_scored" in atac.columns:
        v = atac["archr_doublets_scored"].astype(str).str.upper().unique().tolist()
        if len(v) != 1 or v[0] not in ("TRUE", "FALSE"):
            cleo_fail("E221", f"archr_doublets_scored must be one TRUE/FALSE value per sample; found {v}")
        return v[0] == "TRUE"
    scores = atac.loc[atac["atac_qc_pass"].astype(bool), "DoubletScore"]
    return not (scores.isna().all() or (scores == -1).all())


def overlap_table(out):
    """2 x 2 counts among cells that have an ATAC profile (ArchR can only call those)."""
    import pandas as pd

    w = out[out["atac_qc_pass"]]
    return pd.crosstab(w["solo_call"].rename("SOLO"), w["archr_doublet"].map({True: "ArchR doublet", False: "ArchR not doublet"}))


def main(snakemake):
    import numpy as np
    import pandas as pd

    sys.stdout = sys.stderr = open(snakemake.log[0], "w")
    log = CleoLog(snakemake)
    sample = snakemake.wildcards.sample
    np.random.seed(int(snakemake.params.seed))
    valid = read_valid(snakemake.input.valid_barcodes)
    solo = pd.read_csv(snakemake.input.solo_calls, sep="\t", dtype={"barcode": str})
    atac = pd.read_csv(snakemake.input.atac_qc, sep="\t", dtype={"barcode": str})
    rna_cells = str(snakemake.params.rna_cells)
    out = combine(valid, solo, atac, rna_cells, sample)

    n = len(out)
    log.counts("RNA QC part-1 cells", n=n)
    log.counts("SOLO doublets", n=int((out["solo_call"] == "doublet").sum()))
    log.counts("cells with an ATAC profile (pass ATAC QC)", n=int(out["atac_qc_pass"].sum()))
    if archr_scored_status(atac):
        log.counts("ArchR doublets", n=int(out["archr_doublet"].sum()))
    else:
        log.counts("ArchR doublets", n="not scored (ArchR refused, W223): doublets for this sample come from SOLO only")
    log.counts("doublets by EITHER caller", n=int(out["doublet_any"].sum()))
    log.info("SOLO x ArchR (cells with ATAC only):\n" + overlap_table(out).to_string())
    for setting in RNA_CELLS:  # what each setting would give; keep_rna uses the configured one
        chosen = "  <- CHOSEN (metacells.rna_cells)" if setting == rna_cells else ""
        log.counts(f"cells eligible for RNA metacells if rna_cells = {setting}{chosen}", before=n,
                   after=int(rna_cells_mask(out, setting).sum()))
    log.counts("cells kept for ATAC (keep_atac)", before=n, after=int(out["keep_atac"].sum()))
    out.to_csv(snakemake.output.cell_calls, sep="\t", index=False)
    with open(snakemake.output.rna_barcodes, "w") as fh:
        fh.write("".join(f"{b}\n" for b in out.loc[out["keep_rna"], "barcode"]))
    log.done()


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
