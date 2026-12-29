#!/bin/bash
# ATAC end-to-end test through the WIRED Cleo Snakefile (workflow/Snakefile), laptop only, synthetic data, no conda:
# R with ArchR 1.0.3 + BSgenome.Hsapiens.UCSC.hg38 + rtracklayer, macs2 on PATH, and a Snakemake 8.20.5 venv that
# also has pandas / scipy / anndata / scanpy (SMK below). The RNA side (RNA QC part 1, SOLO, RNA metacells) is not
# run: make_upstream.py writes its outputs in the real formats, and --allowed-rules limits the run to the ATAC rules.
#
# Usage: bash tests/atac/e2e/run_e2e.sh <run_dir> <data_dir> <rna_cells> [user_bed] [remove_blacklisted] [reuse_dir]
#   rna_cells          all | drop_atac_doublets | paired_only        (metacells.rna_cells)
#   user_bed           "-" (default) = peaks.source call; a BED path = peaks.source user
#   remove_blacklisted false (default) | true                       (peaks.user_bed_remove_blacklisted)
#   reuse_dir          a finished run_dir: its Arrow files / ATAC QC are copied (mtimes kept), so only the later
#                      steps run; cell_calls + rna_metacell_barcodes are deleted so prep_combine_doublet_calls reruns.
# Data: Rscript tests/atac/make_synthetic_atac.R <data_dir> 150
set -euo pipefail
RUN="$1"; DATA="$2"; RNA_CELLS="$3"; USER_BED="${4:--}"; REMOVE_BL="${5:-false}"; REUSE="${6:-}"
HERE="$(cd "$(dirname "$0")" && pwd)"
CLEO="$(cd "$HERE/../../.." && pwd)"
SMK=${SMK:?set SMK to the bin folder of a Python env with Snakemake 8.20.5}

mkdir -p "$RUN/config"
printf 'Sample_ID,Condition,Donor,Batch,Timepoint,Expected_Cells\nS1,Control,D1,1,0,NA\nS2,Control,D2,1,0,NA\n' > "$RUN/config/metadata.csv"
"$SMK/python" - "$CLEO/.test/config/config.yaml" "$RUN/config/config.yaml" "$DATA" "$RNA_CELLS" "$USER_BED" "$REMOVE_BL" <<'EOF'
import sys, yaml
src, dst, data, rna_cells, user_bed, remove_bl = sys.argv[1:7]
c = yaml.safe_load(open(src))
c.update({"run_name": "atac_e2e", "output_dir": "output", "metadata": "config/metadata.csv"})
c["inputs"]["raw"] = {"matrix_h5_dir": data, "fragments_dir": data}
c["archr"]["threads"] = 2
c["metacells"]["rna_cells"] = rna_cells
if user_bed != "-":
    c["peaks"]["source"], c["peaks"]["user_bed"] = "user", user_bed
c["peaks"]["user_bed_remove_blacklisted"] = remove_bl == "true"
yaml.safe_dump(c, open(dst, "w"), sort_keys=False)
EOF

RES="$RUN/output/results"
if [ -n "$REUSE" ]; then
  mkdir -p "$RES"
  cp -Rp "$REUSE/output/results/00_inputs" "$REUSE/output/results/01_preprocessing" "$RES/"
  rm -f "$RES"/01_preprocessing/sample/S*/S*.cell_calls.tsv "$RES"/01_preprocessing/sample/S*/S*.rna_metacell_barcodes.txt
else
  "$SMK/python" "$HERE/make_upstream.py" pre_atac "$DATA" "$RES" "$RNA_CELLS"
fi
SNAKE=("$SMK/snakemake" -s "$CLEO/workflow/Snakefile" -d "$RUN" --cores 2 --printshellcmds)
"${SNAKE[@]}" atac_qc_all --allowed-rules prep_build_atac_arrow prep_combine_doublet_calls atac_qc_all
"$SMK/python" "$HERE/make_upstream.py" metacells "$DATA" "$RES" "$RNA_CELLS"
"${SNAKE[@]}" metacells_atac_all --allowed-rules mc_call_peaks mc_count_peaks mc_aggregate_atac metacells_atac_all
echo "E2E DONE: $RUN (rna_cells=$RNA_CELLS, user_bed=$USER_BED, remove_blacklisted=$REMOVE_BL, reuse=${REUSE:-no})"
