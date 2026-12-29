#!/bin/bash
# Skin reproduction of the module 05 feature selection + feature matrices THROUGH THE SNAKEFILE (port
# tests 1-2): the REAL rules cleo_select_features + cleo_build_feature_matrix (and
# module 03's feat_subset_metacells, to carry the fixed fixture's X), then check_skin_selection.R vs the 245 reference.
# Laptop only; no conda (system R with GenomicRanges, data.table, rhdf5, arrow, Matrix; a venv with Snakemake 8.20.5 +
# mudata) unless USE_CONDA=1.
# Usage: SMK=<venv bin> bash run_skin_selection.sh <new run dir> <Skin module 03+04 run dir> <h5mu dir> <TSS table .tsv.gz> <eg_diag dir>
#   Skin run dir = a finished ../module04/run_skin_prior.sh run (its config + output/results/{03_features,04_prior} are COPIED;
#                  mtimes kept); h5mu dir = ../module03/build_skin_h5mu.py output (X = log1p CP10k fixture fix);
#   TSS table = workflow/scripts/05_cleo/builders/build_tss_annotation.R output; eg_diag = the REFERENCE (read only by the check).
# --allowed-rules: only the three rules run; module 03 / 04 global outputs are taken as they are (never recomputed).
set -euo pipefail
RUN="$1"; SKIN="$2"; H5MU="$3"; TSS="$4"; REF="$5"
HERE="$(cd "$(dirname "$0")" && pwd)"; CLEO="$(cd "$HERE/../../.." && pwd)"
SMK=${SMK:?set SMK to the bin folder of the test venv}
rm -rf "$RUN"; mkdir -p "$RUN/output/results" "$RUN/config"
cp -a "$SKIN/output/results/03_features" "$SKIN/output/results/04_prior" "$RUN/output/results/"
rm -f "$RUN"/output/results/03_features/sample/*/*.variable.h5mu      # remade from the fixed fixture (X = log1p)
cp -a "$SKIN/resources_cache" "$RUN/resources_cache"; cp "$TSS" "$RUN/resources_cache/tss_knownGene_hg38.tsv.gz"
cp "$SKIN/config/metadata.csv" "$RUN/config/metadata.csv"
"$SMK/python" - "$SKIN/config/config.yaml" "$HERE/skin_selection_run.yaml" "$CLEO/config/config.yaml" "$RUN/config/config.yaml" "$H5MU" <<'PY'
import sys, yaml
src, ov, default, dst, h5mu = sys.argv[1:6]
c = yaml.safe_load(open(src)); o = yaml.safe_load(open(ov)); d = yaml.safe_load(open(default))
c["features"].update(o["features"])
c["cleo"] = d["cleo"]; c["cleo"]["arms"] = o["cleo"]["arms"]          # module 05 keys of this code version
c["cleo"]["group_by"] = o["cleo"]["group_by"]                           # Skin: the one-column form
c["cleo"]["calibration"]["safety_mode"] = "lfdr"                       # Skin: the old local-FDR safety cut (not run here)
c["cleo"]["comparisons"]["k_vs_rest"] = True   # one-column group_by has one level; .test's named k_vs_rest levels stop with CLEO-E009
c.pop("network_analysis", None)                                        # module 11 removed (an older Skin run config may have it)
c["network_summary"] = d["network_summary"]; c["network_summary"]["enabled"] = o["network_summary"]["enabled"]   # module 12 keys of this version, off
yaml.safe_dump(c, open(dst, "w"), sort_keys=False, allow_unicode=True)
PY
EXTRA=(); [ "${USE_CONDA:-0}" = 1 ] && EXTRA=(--use-conda --conda-frontend conda)
TARGETS=("output/results/05_cleo/global/features/selected_features.tsv" "output/results/05_cleo/sample/KerS1/KerS1.feature_matrix.parquet"
         "output/results/05_cleo/sample/KerS2/KerS2.feature_matrix.parquet")
CLEO_TEST_METACELL_DIR="$(cd "$H5MU" && pwd)" "$SMK/snakemake" -s "$CLEO/workflow/Snakefile" -d "$RUN" --cores 2 --rerun-triggers mtime ${EXTRA[@]+"${EXTRA[@]}"} \
  --allowed-rules feat_subset_metacells cleo_select_features cleo_build_feature_matrix -- "${TARGETS[@]}"
Rscript "$HERE/check_skin_selection.R" "$RUN" "$REF"
