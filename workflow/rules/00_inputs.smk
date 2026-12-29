# ═══════════════════════════════════════════════════════════════════════════
#  00 INPUTS — check what the user gave us, before any heavy compute
#  results/00_inputs/  (input checks, h5mu peak set; entry_point matrices check; h5mu_qc entry check + peak set)
# ═══════════════════════════════════════════════════════════════════════════


# Where each sample's raw files are. Per-sample metadata columns (RNA_raw_h5, RNA_filtered_h5, ATAC_fragments)
# win when filled; otherwise the file is {Sample_ID}<suffix> inside inputs.raw.*_dir. Neither → coded error E101.
def _raw_path(sample, column, dir_key, suffix):
    if column in META.columns and META.loc[sample, column] != "":
        return META.loc[sample, column]
    folder = (config["inputs"]["raw"] or {}).get(dir_key)
    if not folder:
        cleo_fail("E101", f"sample {sample}: no {column} in the metadata and inputs.raw.{dir_key} is empty in the config")
    return os.path.join(folder, f"{sample}{suffix}")


def raw_rna_h5(w):
    return _raw_path(w.sample, "RNA_raw_h5", "matrix_h5_dir", "_raw_feature_bc_matrix.h5")


def filtered_rna_h5(w):
    return _raw_path(w.sample, "RNA_filtered_h5", "matrix_h5_dir", "_filtered_feature_bc_matrix.h5")


def atac_fragments(w):
    return _raw_path(w.sample, "ATAC_fragments", "fragments_dir", "_atac_fragments.tsv.gz")


def _raw_input_present(path, sample, what):
    """input_check_raw_sample: a raw file that does not exist stops with CLEO-E101 when the DAG is built (also in a
    dry run), before Snakemake's generic MissingInputException. Empty or malformed files are checked by the rule.
    Only while the check has not run yet: once its output exists, a raw file removed later (e.g. the raw .h5 after
    CellBender) must not stop the later steps, which no longer read it."""
    done = os.path.exists(RES(f"00_inputs/sample/{sample}/{sample}.input_check.tsv"))
    if not os.path.exists(path) and not done:
        cleo_fail("E101", f"{sample}: {what} not found: {path}")
    return path


rule input_check_raw_sample:
    """Every raw file exists, is non-empty and has the right format (HDF5 / gzip); fragments have a .tbi (E101–E103).
    Cheap (reads a few bytes per file), so it runs before any GPU time is spent.
    E104 (RNA/ATAC barcode match) is checked in prep_build_atac_arrow, before ArchR runs (needs the RNA QC barcodes)."""
    input:
        rna=lambda w: _raw_input_present(raw_rna_h5(w) if config["preprocessing"]["ambient_rna_removal"]
                                         else filtered_rna_h5(w), w.sample, "RNA matrix"),
        fragments=lambda w: _raw_input_present(atac_fragments(w), w.sample, "ATAC fragments"),
    output:
        RES("00_inputs/sample/{sample}/{sample}.input_check.tsv"),
    params:
        rna_kind=lambda w: "raw_feature_bc_matrix" if config["preprocessing"]["ambient_rna_removal"] else "filtered_feature_bc_matrix",
    log:
        LOG("00_inputs/sample/{sample}/input_check_raw_sample.log"),
    script:
        "../scripts/00_inputs/check_raw_inputs.py"


if ENTRY == "h5mu_metacell":       # test-only route (CLEO_TEST_METACELL_DIR); placeholders, not reachable otherwise

    rule input_check_h5mu_sample:
        """A provided .h5mu has the modalities/layers the chosen entry point needs (rna + atac, counts layer). E110–E112."""
        input:
            lambda w: os.path.join(METACELL_DIR, f"{w.sample}.h5mu"),
        output:
            RES("00_inputs/sample/{sample}/{sample}.h5mu_check.tsv"),
        log:
            LOG("00_inputs/sample/{sample}/input_check_h5mu_sample.log"),
        shell:
            STUB


    rule input_extract_peaks_from_h5mu:
        """With an h5mu entry and peaks.source=call, use the peak set stored in the objects (must be identical across samples: E113)."""
        input:
            [os.path.join(METACELL_DIR, f"{s}.h5mu") for s in SAMPLES],
        output:
            RES("00_inputs/global/peaks_from_h5mu.bed"),
        log:
            LOG("00_inputs/global/input_extract_peaks_from_h5mu.log"),
        shell:
            STUB


# ── entry_point h5mu_qc: ONE multi-sample .h5mu of QC'd cells (inputs.h5mu_qc; e.g. GRETA's skin object) ──
# The object is checked ONCE here (cells, layers, samples, peak names); prep_split_h5mu_qc (module 01) then writes each
# sample's cells in the formats module 02 reads. The peak-set BED made here is THE peak set of modules 03 / 04 (peak_set()).
H5Q = "00_inputs/global/h5mu_qc"
_H5Q_CFG = H5MU_QC or {}
H5MU_QC_PARAMS = dict(
    seed=config["seed"],
    sample_column=_H5Q_CFG.get("sample_column"),
    sample_map=_H5Q_CFG.get("sample_map"),
    rna_layer=_H5Q_CFG.get("rna_layer"),
    atac_layer=_H5Q_CFG.get("atac_layer"),
    atac_features=_H5Q_CFG.get("atac_features"),
    samples=SAMPLES,
)


def h5mu_qc_file(w=None):
    if ENTRY != "h5mu_qc":
        cleo_fail("E012", f"the h5mu_qc input was requested with entry_point={ENTRY!r}")
    return H5MU_QC["file"]


rule input_check_h5mu_qc:
    """entry_point h5mu_qc: the one multi-sample .h5mu, checked before any compute (fail hard): modalities rna + atac (E110,
    E114), the same cells in both (E115), counts layers present and whole numbers >= 0 (E111, E112), sample column (E116),
    object samples = metadata samples through inputs.h5mu_qc.sample_map (E117), peak names readable as chr-start-end and
    unique, gene names unique (E118). Writes the check table, cells per sample, the peak-set BED (chr, start = the first
    number in the name, end, name) and peaks.tsv (object peak order)."""
    input:
        h5mu=h5mu_qc_file,
    output:
        check=RES(H5Q + "/h5mu_qc_check.tsv"),
        samples=RES(H5Q + "/h5mu_qc_samples.tsv"),
        peaks_bed=RES(H5Q + "/peaks.bed"),
        peaks_tsv=RES(H5Q + "/peaks.tsv"),
    params:
        step="check",
        **H5MU_QC_PARAMS,
    resources:
        mem_mb=16000,  # GRETA skin: 5,349 cells x (16,384 genes + 65,536 peaks); UNVERIFIED on the real file
        runtime=60,
    conda:
        "../envs/scanpy_embed.yaml"  # scanpy 1.11.5 + mudata 0.3.10
    log:
        LOG("00_inputs/global/input_check_h5mu_qc.log"),
    script:
        "../scripts/00_inputs/h5mu_qc_entry.py"


# ── entry_point matrices: feature matrices + feature table + prior edge list (inputs.matrices) ───────────────────────
# Checked ONCE here, before anything is fitted (CLEO-E120 to E123); the import rules of module 05 (05_cleo.smk) then
# place them where modules 05 onwards read them. Modules 01-04 are not run.
MX_CHECK = RES("00_inputs/global/matrices/matrices_check.tsv")


def matrix_file(sample):
    return os.path.join(MATRICES["dir"], f"{sample}.feature_matrix.parquet")


if ENTRY == "matrices":

    rule input_check_matrices:
        """entry_point matrices: the feature table (columns feature, type; E121), the prior edge list (node_1, node_2 in
        the features, one row per pair; E123) and every sample's feature matrix (first column metacell, exactly the
        table's features, finite, not constant, z-scored when values is zscored, >= 0 when log1p; E122). A missing or
        empty file stops with E120. Writes one row per checked file."""
        input:
            features=MATRICES["features"],
            prior=[MATRICES["prior_edges"]] if MATRICES.get("prior_edges") and "real" in config["cleo"]["arms"]["priors"] else [],
            matrices=[matrix_file(s) for s in SAMPLES],
        output:
            MX_CHECK,
        params:
            step="check",
            features=MATRICES["features"],
            prior_edges=MATRICES.get("prior_edges"),
            real_prior="real" in config["cleo"]["arms"]["priors"],
            values=MATRICES["values"],
            samples=SAMPLES,
            matrix_paths=[matrix_file(s) for s in SAMPLES],
        log:
            LOG("00_inputs/global/matrices/input_check_matrices.log"),
        conda:
            "../envs/cleo.yaml"  # R + data.table + arrow (the module 05 env)
        script:
            "../scripts/00_inputs/import_matrices.R"


def input_checks():
    if ENTRY == "raw":
        return expand(RES("00_inputs/sample/{sample}/{sample}.input_check.tsv"), sample=SAMPLES)
    if ENTRY == "h5mu_qc":
        return [RES(H5Q + "/h5mu_qc_check.tsv")]
    if ENTRY == "h5mu_metacell":
        return expand(RES("00_inputs/sample/{sample}/{sample}.h5mu_check.tsv"), sample=SAMPLES)
    if ENTRY == "matrices":
        return [MX_CHECK]
    return []
