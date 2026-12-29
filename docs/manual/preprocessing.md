# 4. Preprocessing and metacells

With `entry_point: raw` Cleo turns each sample's Cell Ranger ARC output into metacells: optional ambient-RNA removal
(CellBender), RNA cell QC, SOLO doublets, gene QC and an RNA embedding (module 01); ATAC QC and doublet calls in ArchR
Arrow files (module 01); SEACells metacells, one peak set called on all samples, and RNA and peak counts summed per
metacell into one metacell `.h5mu` per sample (module 02). Already have QC'd cells or feature matrices? See
[Start from your own data](own_data.md).

| read | for |
|---|---|
| [Pipeline overview: 01 preprocessing](../guide/overview.md#01-preprocessing) and [02 metacells](../guide/overview.md#02-metacells) | rules, stage targets (`rna_qc_all`, `metacells_all`, ...), what each writes |
| [Configuration](../guide/configuration.md) | the settings that matter most (`preprocessing.*`, `metacells.*`, `peaks.*`) |
| [Methods](../METHODS.md) | how cells, doublets and metacells are chosen |
| [Output files](../OUTPUTS.md#01-preprocessing-results01_preprocessingsamplesample) | the QC tables and objects |
| [Error codes](../ERRORS.md) | CLEO-E2xx (preprocessing) and E3xx (metacells) |
| [Running on a cluster](../guide/cluster.md) | GPU rules (CellBender, SOLO) and memory |
