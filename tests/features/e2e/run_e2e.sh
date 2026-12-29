#!/bin/bash
# Module 03 end-to-end test through the WIRED Cleo Snakefile, from the RAW entry (Cell Ranger-like .h5 + fragments) to
# the module 03 outputs (target features_all), on SYNTHETIC data. Laptop only, no conda: same set-up as
# tests/rna_part2/e2e/run_e2e.sh (selection off, CellBender off, 30 metacells) plus R with Seurat + rhdf5 +
# GenomicRanges for module 03. The ENCODE cCRE file is copied into the run's resource cache (no download).
# Usage: SMK=<venv bin> bash tests/features/e2e/run_e2e.sh <run_dir> <data_dir> <cCRE .bed.gz> [<Lambert csv> <JASPAR CORE PWM .rds>]
#   The two optional files (the Lambert table and the JASPAR CORE PWM resource) are the identity-TF rule's TF criteria (features.identity_tfs,
#   on in .test); without them the rule is switched off for this run.
# Data: Rscript tests/atac/make_synthetic_atac.R <data_dir> 150 && python tests/rna_part2/e2e/make_synthetic_rna_multiome.py <data_dir>
set -euo pipefail
RUN="$1"; DATA="$2"; CCRE="$3"
HERE="$(cd "$(dirname "$0")" && pwd)"
CLEO="$(cd "$HERE/../../.." && pwd)"
SMK=${SMK:?set SMK to the bin folder of the test venv}
mkdir -p "$RUN/config" "$RUN/resources_cache"
cp "$CCRE" "$RUN/resources_cache/GRCh38-cCREs.bed.gz"
IDTF=false
if [ -n "${4:-}" ]; then cp "$4" "$RUN/resources_cache/DatabaseExtract_v_1.01.csv"; cp "$5" "$RUN/resources_cache/JASPAR2024_CORE_pwm.rds"; IDTF=true; fi
printf 'Sample_ID,Condition,Donor,Batch,Timepoint,Expected_Cells\nS1,Control,D1,1,0,NA\nS2,Control,D2,1,0,NA\n' > "$RUN/config/metadata.csv"
"$SMK/python" - "$CLEO/.test/config/config.yaml" "$RUN/config/config.yaml" "$DATA" "$IDTF" <<'PY'
import sys, yaml
src, dst, data, idtf = sys.argv[1:5]
c = yaml.safe_load(open(src))
c.update({"run_name": "features_e2e", "output_dir": "output", "metadata": "config/metadata.csv"})
c["inputs"]["raw"] = {"matrix_h5_dir": data, "fragments_dir": data}
pp = c["preprocessing"]
pp["ambient_rna_removal"] = False
pp["rna_qc"]["mito"] = {"mode": "manual", "n_mads": 3, "manual_max_percent": 20}
pp["rna_doublets"].update({"require_gpu": False, "threads": 2})
pp["celltype_selection"] = {"enabled": False, "clusters_file": None, "marker_genes": ["INS", "GCG", "SST", "NOTAGENE"]}
c["archr"]["threads"] = 2
c["metacells"]["requested_metacells"] = 30
c["resources"]["cache_dir"] = "resources_cache"
# module 03 = the committed defaults of .test/config/config.yaml (n_hvg 1000, hvp_top_percent 10, min, 0.10, [],
# identity_tfs set here: on with 0.10 when the Lambert + CORE files were given, else off; the committed default is off)
c["features"]["identity_tfs"]["enabled"] = idtf == "true"
yaml.safe_dump(c, open(dst, "w"), sort_keys=False)
PY
"$SMK/snakemake" -s "$CLEO/workflow/Snakefile" -d "$RUN" --cores 4 --printshellcmds features_all
echo "E2E DONE: $RUN"
