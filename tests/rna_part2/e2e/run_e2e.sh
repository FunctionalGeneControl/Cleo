#!/bin/bash
# RNA part 2 + metacells end-to-end test through the WIRED Cleo Snakefile, from the RAW entry (Cell Ranger-like .h5 +
# fragments) to the metacell MuData, on SYNTHETIC data. Laptop only, no conda (one Python venv with Snakemake 8.20.5,
# scanpy 1.11.5, scvi-tools 1.3.3, SEACells 0.3.3, palantir 1.4.5, igraph, leidenalg, kneed, mudata; R with ArchR 1.0.3;
# macs2 on PATH). CellBender is switched off (no GPU): the synthetic .h5 is read through the Cell Ranger path.
#
# Usage: bash tests/rna_part2/e2e/run_e2e.sh <run_dir> <data_dir> <off|sel> [rna_cells]
#   off  cell-type selection off (monocytes-like): one run, target metacells_all
#   sel  selection on (T2D-like): run 1 with the DEFAULT target must stop after the cluster PDF + template (pause);
#        the harness then fills the template (clusters whose mean INS > 1, = type A) and run 2 builds metacells_all
#   rna_cells  all (default) | drop_atac_doublets | paired_only
# Data: Rscript tests/atac/make_synthetic_atac.R <data_dir> 150 && python tests/rna_part2/e2e/make_synthetic_rna_multiome.py <data_dir>
set -euo pipefail
RUN="$1"; DATA="$2"; MODE="$3"; RNA_CELLS="${4:-all}"
HERE="$(cd "$(dirname "$0")" && pwd)"
CLEO="$(cd "$HERE/../../.." && pwd)"
SMK=${SMK:?set SMK to the bin folder of the test venv}

mkdir -p "$RUN/config"
printf 'Sample_ID,Condition,Donor,Batch,Timepoint,Expected_Cells\nS1,Control,D1,1,0,NA\nS2,Control,D2,1,0,NA\n' > "$RUN/config/metadata.csv"
"$SMK/python" - "$CLEO/.test/config/config.yaml" "$RUN/config/config.yaml" "$DATA" "$MODE" "$RNA_CELLS" <<'EOF'
import sys, yaml
src, dst, data, mode, rna_cells = sys.argv[1:6]
c = yaml.safe_load(open(src))
c.update({"run_name": "rna_part2_e2e", "output_dir": "output", "metadata": "config/metadata.csv"})
c["inputs"]["raw"] = {"matrix_h5_dir": data, "fragments_dir": data}
pp = c["preprocessing"]
pp["ambient_rna_removal"] = False
pp["rna_qc"]["mito"] = {"mode": "manual", "n_mads": 3, "manual_max_percent": 20}
pp["rna_doublets"].update({"require_gpu": False, "threads": 2})
pp["celltype_selection"] = {"enabled": mode == "sel", "clusters_file": None, "marker_genes": ["INS", "GCG", "SST", "NOTAGENE"]}
c["archr"]["threads"] = 2
c["metacells"]["requested_metacells"] = 30 if mode == "off" else 15
c["metacells"]["rna_cells"] = rna_cells
yaml.safe_dump(c, open(dst, "w"), sort_keys=False)
EOF
SNAKE=("$SMK/snakemake" -s "$CLEO/workflow/Snakefile" -d "$RUN" --cores 4 --printshellcmds)
if [ "$MODE" = "off" ]; then
  "${SNAKE[@]}" metacells_all
else
  "${SNAKE[@]}"                                   # default target: must pause after the PDF
  G="$RUN/output/results/01_preprocessing/global/rna"
  test -s "$G/rna_clusters_for_selection.pdf" && test -s "$G/rna_clusters_selection_template.csv"
  test ! -e "$RUN/output/results/02_metacells" || { echo "PAUSE FAILED: module 02 ran"; exit 1; }
  "$SMK/python" - "$G" "$RUN/config" <<'EOF'
import sys, os, pandas as pd, yaml
g, cfg = sys.argv[1:3]
tab = pd.read_csv(os.path.join(g, "rna_clusters_for_selection.tsv"), sep="\t", dtype={"leiden": str})
tmpl = pd.read_csv(os.path.join(g, "rna_clusters_selection_template.csv"), dtype=str, keep_default_na=False)
for i, s in enumerate(tmpl["Sample_ID"]):
    t = tab[(tab["Sample_ID"] == s) & (tab["mean_INS"] > 1.0)]
    tmpl.loc[i, "Select_Clusters"] = ",".join(t["leiden"])
    print(s, "selected clusters (mean INS > 1):", tmpl.loc[i, "Select_Clusters"])
tmpl.to_csv(os.path.join(cfg, "selected_clusters.csv"), index=False)
c = yaml.safe_load(open(os.path.join(cfg, "config.yaml")))
c["preprocessing"]["celltype_selection"]["clusters_file"] = "config/selected_clusters.csv"
yaml.safe_dump(c, open(os.path.join(cfg, "config.yaml"), "w"), sort_keys=False)
EOF
  "${SNAKE[@]}" metacells_all
fi
echo "E2E DONE: $RUN (mode=$MODE, rna_cells=$RNA_CELLS)"
