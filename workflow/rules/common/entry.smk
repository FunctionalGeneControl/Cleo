# ═══════════════════════════════════════════════════════════════════════════
#  COMMON — entry points
#    raw            Cell Ranger ARC outputs → full pipeline (01 preprocessing onwards)
#    h5mu_qc        ONE multi-sample .h5mu of QC'd cells (inputs.h5mu_qc) → split per sample (module 00/01),
#                   then Cleo's RNA embedding, SEACells and the ATAC summing (module 02) as for raw
#    matrices       ready feature matrices + feature table + prior → starts at 05 cleo
#    (test only: CLEO_TEST_METACELL_DIR = metacell objects → starts at 03 features; tests/README.md)
#  Each function returns where a stage's object comes from, so downstream rules
#  never need to know which entry point was used.
# ═══════════════════════════════════════════════════════════════════════════


def qc_multiome(sample: str) -> str:
    """QC'd cell-level MuData for a sample."""
    if ENTRY == "raw":
        return RES(f"01_preprocessing/sample/{sample}/{sample}.qc.h5mu")
    cleo_fail("E012", f"qc_multiome requested with entry_point={ENTRY!r} (metacell entry starts later)")


def metacell_multiome(sample: str) -> str:
    """Metacell-level MuData for a sample."""
    if ENTRY == "h5mu_metacell":
        return os.path.join(METACELL_DIR, f"{sample}.h5mu")
    return RES(f"02_metacells/sample/{sample}/{sample}.metacells.h5mu")


def peak_set() -> str:
    """Peak set used for the ATAC feature space (called by default).
    entry_point raw: ALWAYS the set that was counted, 02_metacells/global/atac/peaks.bed (mc_call_peaks), for both
    peaks.source values: with a user BED, that file is ArchR's sorted copy of it (blacklisted peaks removed
    only if peaks.user_bed_remove_blacklisted), so every later module reads exactly the peaks behind the counts.
    entry_point h5mu_qc: the object's own peaks (00_inputs/global/h5mu_qc/peaks.bed; names kept coordinates)."""
    if ENTRY == "raw":
        return RES("02_metacells/global/atac/peaks.bed")
    if ENTRY == "h5mu_qc":
        # the peaks of the object (atac var_names) as a BED, made by input_check_h5mu_qc (module 00); the per-cell
        # counts behind the metacells are on exactly these peaks (peaks.source user is refused at start-up, CLEO-E013).
        return RES("00_inputs/global/h5mu_qc/peaks.bed")
    if config["peaks"]["source"] == "user":
        return config["peaks"]["user_bed"]
    # Design note: with h5mu entry, peaks come from the object's ATAC var names.
    return RES("00_inputs/global/peaks_from_h5mu.bed")
