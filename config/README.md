# config/

- `config.yaml` — the only file you edit. Validated against `workflow/schemas/config.schema.yaml`.
- `metadata.example.csv` — sample sheet template. Copy to `metadata.csv`. Columns (exact spelling, no extra spaces):
  `Sample_ID, Condition, Donor, Batch, Timepoint, Expected_Cells` (+ any extra columns, e.g. a custom grouping column for `cleo.group_by`).
  `Expected_Cells` may be `NA` (CellBender then estimates it and a warning is printed).
- `celltypes.example.csv` — only for `preprocessing.celltype_selection.enabled: true`: the clusters to keep per sample.
  Do not write it by hand: copy the template Cleo writes next to the cluster PDF
  (`results/01_preprocessing/global/rna/rna_clusters_selection_template.csv`); its `Clusters_Fingerprint` column must stay as written
  (the run stops with CLEO-E212 if the clusters changed since). The fingerprints in the example are made up.
  Edit the CSV in a text editor, not Excel: Excel can turn a fingerprint (e.g. `123e45678901`) into a number.

Save CSVs as plain UTF-8 CSV. (If Excel adds an invisible BOM character, Cleo removes it and says so.)
