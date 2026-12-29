#!/bin/bash
# Seed sensitivity of the DEFAULT motif-cap tie handling (prior.motifs.cap_ties: summit_then_accessibility).
# Optional; laptop only. Needs a finished Skin reproduction run (run_skin_prior.sh).
# For each seed 42, 1, 2: a copy of that run with the DEFAULT scan settings (cap_ties summit_then_accessibility, correct
# BED reading), the seed set with --config seed=N, prior_scan_motifs forced and everything after it rerun
# (--rerun-triggers mtime keeps the finished module 03 outputs: the seed changes nothing there on this entry point).
# Then compare_seeds.R counts the prior edges that differ between seeds (all peaks, the data level, the 245 features)
# and the tie totals of each scan log; and the seed-42 default vs the Skin (legacy_order) run. Counts only.
# Usage: SMK=<venv bin> bash seed_sensitivity.sh <finished skin run_dir> <out_dir>
set -euo pipefail
BASE="$1"; OUT="$2"
HERE="$(cd "$(dirname "$0")" && pwd)"; CLEO="$(cd "$HERE/../../.." && pwd)"
SMK=${SMK:?set SMK to the bin folder of the test venv}
mkdir -p "$OUT"
for seed in 42 1 2; do
  R="$OUT/seed_$seed"; rm -rf "$R"; cp -a "$BASE" "$R"
  sed -i.bak -e 's/cap_ties: legacy_order/cap_ties: summit_then_accessibility/' -e 's/legacy_coordinates: true/legacy_coordinates: false/' "$R/config/config.yaml"
  grep -q "cap_ties: summit_then_accessibility" "$R/config/config.yaml"; grep -q "legacy_coordinates: false" "$R/config/config.yaml"
  # target first: --forcerun takes several rule names and would swallow it
  "$SMK/snakemake" prior_all -s "$CLEO/workflow/Snakefile" -d "$R" --cores 4 --config seed=$seed --rerun-triggers mtime \
      --forcerun prior_scan_motifs > "$OUT/seed_$seed.snakemake.log" 2>&1
done
Rscript "$HERE/compare_seeds.R" "$OUT" "$BASE" "$CLEO" | tee "$OUT/seed_sensitivity.txt"
