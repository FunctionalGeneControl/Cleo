#!/bin/bash
# Skin reproduction of module 04: run the REAL Cleo rules (prior_all, which also runs module 03 features_all) through the
# Snakefile on Skin's metacells, then check every number against Skin (check_skin_prior.R). Laptop only; no conda (system
# R with motifmatchr, TFBSTools, BSgenome.Hsapiens.UCSC.hg38, GenomicRanges, rtracklayer, arrow, RSQLite, data.table,
# Seurat + rhdf5 for module 03; a Python venv with Snakemake 8.20.5 + mudata), unless USE_CONDA=1.
# Usage: SMK=<venv bin> bash run_skin_prior.sh <run_dir> <h5mu_dir> <export_dir> <cCRE .bed.gz> <JASPAR2024.sqlite>
#   h5mu_dir / export_dir = from ../module03 (export_skin_counts.R, build_skin_h5mu.py)
#   JASPAR2024.sqlite      = https://jaspar.elixir.no/download/database/JASPAR2024.sqlite (md5 9b1bf9fd..., checked by the builder)
# Inputs (read-only; md5 checked in check_skin_prior.R), in $CLEO_SKIN_INPUTS:
#   {High_confidence_pchic_ready.rds, skin_genehancer_links_with_scores.rds, Lambert2018_DatabaseExtract_v1.01.csv,
#   eg_diag/selected_features.csv}, $CLEO_SKIN_GTF, and the REFERENCE $CLEO_SKIN_PRIOR_REF
#   (Prior_Network_selected_features.rds, read only by the final comparison).
set -euo pipefail
RUN="$1"; H5MU="$2"; EXPORT="$3"; CCRE="$4"; SQL="$5"
HERE="$(cd "$(dirname "$0")" && pwd)"; CLEO="$(cd "$HERE/../../.." && pwd)"
SMK=${SMK:?set SMK to the bin folder of the test venv}
# Input locations: environment variables (required):
#   CLEO_SKIN_INPUTS  folder with the Skin analysis input files (listed above)
#   CLEO_SKIN_GTF     hg38.ncbiRefSeq.gtf.gz
#   CLEO_SKIN_PRIOR_REF  reference Prior_Network_selected_features.rds (read by check_skin_prior.R)
W=${CLEO_SKIN_INPUTS:?set CLEO_SKIN_INPUTS to the Skin inputs folder}
GTF=${CLEO_SKIN_GTF:?set CLEO_SKIN_GTF to hg38.ncbiRefSeq.gtf.gz}
mkdir -p "$RUN/config" "$RUN/resources_cache" "$RUN/general_prior"
cp "$CCRE" "$RUN/resources_cache/GRCh38-cCREs.bed.gz"
cp "$W/Lambert2018_DatabaseExtract_v1.01.csv" "$RUN/resources_cache/DatabaseExtract_v_1.01.csv"
cp "$GTF" "$RUN/resources_cache/hg38.ncbiRefSeq.gtf.gz"
# 1. PWM resources from the sqlite (the builder), into the cache
Rscript "$CLEO/workflow/scripts/04_prior/builders/build_jaspar_pwms.R" "$SQL" "$RUN/resources_cache" | tee "$RUN/general_prior/build_jaspar_pwms.log"
# 2. the general prior from the laptop layer inputs (the builder; like General_Skin_PN_Sept2026 without ChIP-Atlas / intermediate)
cat > "$RUN/general_prior/skin_laptop.yaml" <<YML
tissue: skin
output: $RUN/general_prior/General_Skin_laptop_noChIP.parquet
layers:
  pchic_high: {file: $W/High_confidence_pchic_ready.rds, region_column: otherEnd_id, gene_column: bait_gene}
  genehancer: {links_table: $W/skin_genehancer_links_with_scores.rds, min_assoc_score: 1}
  tss: {gtf: $GTF}
YML
Rscript "$CLEO/workflow/scripts/04_prior/builders/build_general_prior.R" "$RUN/general_prior/skin_laptop.yaml" | tee "$RUN/general_prior/build_general_prior.log"
# 3. run config = .test config + module 03 Skin settings + module 04 Skin settings
printf 'Sample_ID,Condition,Donor,Batch,Timepoint,Expected_Cells\nKerS1,Healthy,S1,1,0,NA\nKerS2,Healthy,S2,1,0,NA\n' > "$RUN/config/metadata.csv"
"$SMK/python" - "$CLEO/.test/config/config.yaml" "$HERE/../module03/skin_features_run.yaml" "$HERE/skin_prior_run.yaml" "$RUN/config/config.yaml" "$H5MU" "$EXPORT/greta_peaks_skin_reading.bed" "$RUN/general_prior/General_Skin_laptop_noChIP.parquet" <<'PY'
import sys, yaml
src, ov3, ov4, dst, h5mu, bed, gp = sys.argv[1:8]
c = yaml.safe_load(open(src)); o3 = yaml.safe_load(open(ov3)); o4 = yaml.safe_load(open(ov4))
c.update({"run_name": "skin_prior_repro", "output_dir": "output", "metadata": "config/metadata.csv", "entry_point": o3["entry_point"]})
c["peaks"]["source"] = o3["peaks"]["source"]; c["peaks"]["user_bed"] = bed
c["features"].update(o3["features"])
c["cleo"]["group_by"] = "Condition"      # Skin keeps the one-column form (.test has named levels)
c["cleo"]["comparisons"]["k_vs_rest"] = True   # one-column group_by has one level; .test's named k_vs_rest levels stop with CLEO-E009
c["prior"].update(o4["prior"]); c["prior"]["user_parquet"] = gp
c["network_summary"]["enabled"] = o4["network_summary"]["enabled"]     # module 12 off (job lists unchanged)
c["resources"]["cache_dir"] = "resources_cache"
yaml.safe_dump(c, open(dst, "w"), sort_keys=False, allow_unicode=True)
PY
EXTRA=(); [ "${USE_CONDA:-0}" = 1 ] && EXTRA=(--use-conda --conda-frontend conda)
CLEO_TEST_METACELL_DIR="$(cd "$H5MU" && pwd)" "$SMK/snakemake" -s "$CLEO/workflow/Snakefile" -d "$RUN" --cores 4 --printshellcmds ${EXTRA[@]+"${EXTRA[@]}"} prior_all
Rscript "$HERE/check_skin_prior.R" "$RUN" "$CLEO"
