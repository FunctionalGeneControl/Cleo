# ═══════════════════════════════════════════════════════════════════════════
#  COMMON — config validation
#  The config is validated against workflow/schemas/config.schema.yaml BEFORE
#  any rule runs.
#  Cross-field checks that JSON Schema cannot express are done here, each with
#  a coded error. No silent defaults for anything that changes results.
# ═══════════════════════════════════════════════════════════════════════════

from snakemake.utils import validate

if "network_analysis" in config:
    # Module 11 was REMOVED: stop with a clear message before the schema's generic
    # "additional properties" error. Its kept parts are module 12 (network_summary).
    cleo_fail("E558", "config section network_analysis: (module 11) found; delete it (module 12 = network_summary:).")
if isinstance(config.get("demo_data"), dict) and "dir" in config["demo_data"]:
    # The demo / paper configs read metadata and inputs.matrices from demo_data/<dataset>/, so another folder for the
    # checked / downloaded copy would check one folder and run on another: a coded stop, not the schema's generic error.
    cleo_fail("E812", f"demo_data.dir is set ({config['demo_data']['dir']!r})")
validate(config, schema="../../schemas/config.schema.yaml")

ENTRY = config["entry_point"]
# Test-only route (never documented for users): the reproduction tests feed ready metacell objects
# (<dir>/<Sample_ID>.h5mu) into module 03 when the environment variable CLEO_TEST_METACELL_DIR is set (tests/README.md).
METACELL_DIR = os.environ.get("CLEO_TEST_METACELL_DIR") or None
if METACELL_DIR:
    ENTRY = "h5mu_metacell"
    print(f"[CLEO] NOTE: CLEO_TEST_METACELL_DIR is set: test route, metacell objects from {METACELL_DIR} "
          f"(config entry_point ignored).", file=sys.stderr)

if ENTRY == "raw" and config["inputs"]["raw"] is None:
    cleo_fail("E010", "entry_point is 'raw' but inputs.raw is empty.")
# entry_point h5mu_qc: ONE multi-sample .h5mu (inputs.h5mu_qc). Options that need ArchR / fragments / the RNA QC
# rules do not exist on this route: stop at start-up (CLEO-E013) instead of silently ignoring them.
H5MU_QC = config["inputs"].get("h5mu_qc") or None
if ENTRY == "h5mu_qc":
    if not H5MU_QC or not H5MU_QC.get("file"):
        cleo_fail("E010", "entry_point is 'h5mu_qc' but inputs.h5mu_qc (or inputs.h5mu_qc.file) is empty.")
    if config["peaks"]["source"] != "call":
        cleo_fail("E013", "peaks.source: user with entry_point h5mu_qc: the per-cell peak counts in the .h5mu fix the peak "
                          "set (nothing is counted again); set peaks.source: call (= use the object's peaks)")
    if config["preprocessing"]["celltype_selection"]["enabled"]:
        cleo_fail("E013", "preprocessing.celltype_selection.enabled with entry_point h5mu_qc (the object's cells are used "
                          "as they are); set it to false")
    if config["metacells"]["rna_cells"] != "all":
        cleo_fail("E013", f"metacells.rna_cells: {config['metacells']['rna_cells']} with entry_point h5mu_qc (it needs the "
                          f"ArchR doublet calls of entry_point raw; every cell of the object has ATAC); set it to all")
elif H5MU_QC and H5MU_QC.get("file"):
    print(f"[CLEO] NOTE: inputs.h5mu_qc.file is set but entry_point is {ENTRY!r}: it is not used.", file=sys.stderr)

# entry_point matrices: start at module 05 from ready feature matrices, a feature table and a prior edge list
# (inputs.matrices; the demo data). Options of modules 01-04 are not used on this route.
MATRICES = config["inputs"].get("matrices") or None
if ENTRY == "matrices":
    if not MATRICES:
        cleo_fail("E010", "entry_point is 'matrices' but inputs.matrices is empty.")
    if "real" in config["cleo"]["arms"]["priors"] and not MATRICES.get("prior_edges"):
        cleo_fail("E010", "entry_point matrices with the prior arm real in cleo.arms.priors, but inputs.matrices.prior_edges "
                          "is empty: give the prior edge list, or set cleo.arms.priors: [identity] (no prior)")
elif MATRICES:
    print(f"[CLEO] NOTE: inputs.matrices is set but entry_point is {ENTRY!r}: it is not used.", file=sys.stderr)

if config["peaks"]["source"] == "user" and not config["peaks"].get("user_bed"):
    cleo_fail("E011", "peaks.source is 'user' but peaks.user_bed is empty.")
if config["prior"]["source"] == "user" and not config["prior"].get("user_parquet"):
    cleo_fail("E011", "prior.source is 'user' but prior.user_parquet is empty.")
# Cell-type selection (CellTypist removed): enabled + no clusters_file is NOT an error; the run pauses after
# the cluster PDF (01_preprocessing.smk).
