#!/usr/bin/env bash
# Creates EMPTY placeholder input files so `snakemake -n` can build the DAG.
# They are not real data (the vignette's real test data will replace this).
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p data/rna data/atac
tail -n +2 config/metadata.csv | cut -d, -f1 | while read -r s; do
  touch "data/rna/${s}_raw_feature_bc_matrix.h5" "data/rna/${s}_filtered_feature_bc_matrix.h5"
  touch "data/atac/${s}_atac_fragments.tsv.gz" "data/atac/${s}_atac_fragments.tsv.gz.tbi"
done
echo "placeholders created for $(tail -n +2 config/metadata.csv | wc -l | tr -d ' ') samples"
