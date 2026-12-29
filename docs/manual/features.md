# 5. Features

Module 03 ranks genes and peaks within every sample (detection filter, then Seurat VST), combines the ranks across
samples and keeps the top genes and the ENCODE enhancer-like peaks. Module 05 then picks ONE feature set for the whole
run (every TF, target genes and their distal enhancers within a window, up to `features.max_features`) and writes one
centred and scaled feature matrix per sample: the columns of every network.

| read | for |
|---|---|
| [Pipeline overview: 03 features](../guide/overview.md#03-features) and [05 cleo](../guide/overview.md#05-cleo) | rules, targets (`features_all`), outputs |
| [Methods](../METHODS.md) | the ranking, the enhancer filter and the feature selection |
| [Config keys](../CONFIG.md) | `features.*` |
| [Output files](../OUTPUTS.md#03-features-results03_features) | `variable_genes.tsv`, `variable_peaks.tsv`, `selected_features.tsv` |
| [Input data: entry point matrices](../guide/inputs.md#entry-point-matrices-start-at-the-network-fit) | bring your own feature table and matrices |
