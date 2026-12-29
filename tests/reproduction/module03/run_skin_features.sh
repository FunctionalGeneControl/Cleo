#!/bin/bash
# Skin reproduction of module 03, step 3 of 3: run the REAL Cleo rules (features_all) through the Snakefile on Skin's
# metacells, then check the numbers (check_skin_features.R). Laptop only; no conda (system R with Seurat + rhdf5 +
# GenomicRanges; a Python venv with Snakemake 8.20.5 + mudata), unless USE_CONDA=1 (then --use-conda --conda-frontend conda).
# Usage: SMK=<venv bin> bash run_skin_features.sh <run_dir> <h5mu_dir from build_skin_h5mu.py> <export_dir> <cCRE .bed.gz> <245 selected_features.csv>
#   cCRE file = the resource GRCh38-cCREs.bed.gz (the full file; md5 of the unzipped content checked)
#   245 set    = the Skin analysis inputs' eg_diag/selected_features.csv (71 TF, 43 HVG, 131 enhancers)
set -euo pipefail
RUN="$1"; H5MU="$2"; EXPORT="$3"; CCRE="$4"; SEL="$5"
HERE="$(cd "$(dirname "$0")" && pwd)"; CLEO="$(cd "$HERE/../../.." && pwd)"
SMK=${SMK:?set SMK to the bin folder of the test venv}
test "$(gzip -dc "$CCRE" | md5 -q 2>/dev/null || gzip -dc "$CCRE" | md5sum | cut -d' ' -f1)" = 220dfa7f897a080ecb5bf7235c67cf89
mkdir -p "$RUN/config" "$RUN/resources_cache"
cp "$CCRE" "$RUN/resources_cache/GRCh38-cCREs.bed.gz"
printf 'Sample_ID,Condition,Donor,Batch,Timepoint,Expected_Cells\nKerS1,Healthy,S1,1,0,NA\nKerS2,Healthy,S2,1,0,NA\n' > "$RUN/config/metadata.csv"
"$SMK/python" - "$CLEO/.test/config/config.yaml" "$HERE/skin_features_run.yaml" "$RUN/config/config.yaml" "$H5MU" "$EXPORT/greta_peaks_skin_reading.bed" <<'PY'
import sys, yaml
src, ov, dst, h5mu, bed = sys.argv[1:6]
c = yaml.safe_load(open(src)); o = yaml.safe_load(open(ov))
c.update({"run_name": "skin_features_repro", "output_dir": "output", "metadata": "config/metadata.csv",
          "entry_point": o["entry_point"]})
c["peaks"]["source"] = o["peaks"]["source"]; c["peaks"]["user_bed"] = bed
c["features"].update(o["features"])
c["cleo"]["group_by"] = "Condition"      # Skin keeps the one-column form (.test has named levels)
c["cleo"]["comparisons"]["k_vs_rest"] = True   # one-column group_by has one level; .test's named k_vs_rest levels stop with CLEO-E009
c["network_summary"]["enabled"] = o["network_summary"]["enabled"]     # module 12 off (job lists unchanged)
c["prior"]["seed_sensitivity"] = o["prior"]["seed_sensitivity"]       # seed-sensitivity side target off
c["resources"]["cache_dir"] = "resources_cache"
yaml.safe_dump(c, open(dst, "w"), sort_keys=False)
PY
EXTRA=(); [ "${USE_CONDA:-0}" = 1 ] && EXTRA=(--use-conda --conda-frontend conda)
CLEO_TEST_METACELL_DIR="$(cd "$H5MU" && pwd)" "$SMK/snakemake" -s "$CLEO/workflow/Snakefile" -d "$RUN" --cores 4 --printshellcmds ${EXTRA[@]+"${EXTRA[@]}"} features_all
Rscript "$HERE/check_skin_features.R" "$RUN/output" "$EXPORT" "$CCRE" "$SEL" "$CLEO/workflow/scripts/03_features/features_lib.R"
