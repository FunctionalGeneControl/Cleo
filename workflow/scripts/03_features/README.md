# scripts/03_features

Scripts for module 03_features. Each script: starts with cleo_log, fails only via cleo_fail(code), never writes outside its declared outputs/log.

Ported (Skin = reference):
- `rank_features.R` — feat_rank_genes / feat_rank_peaks (param `modality`): detection filter, then Seurat VST on the counts.
- `combine_genes.R` — feat_combine_genes: min-rank across samples, top `n_hvg`, `force_include`.
- `combine_peaks.R` — feat_combine_peaks: min-rank across samples, top `hvp_top_percent` %, then ENCODE pELS/dELS overlap.
- `gene_expression.R` — feat_gene_expression (identity TFs): per-sample mean / variance of log1p CP10k of every gene, constant flag.
- `tf_candidates.R` — feat_tf_candidates (identity TFs): Lambert TFs + JASPAR CORE motif, with module 04's functions (`../04_prior/prior_lib.R`).
- `combine_genes.R` also adds the identity TFs (`features.identity_tfs`; `cleo_identity_tfs` in features_lib.R).
- `features_lib.R` — the shared functions (detection count, ranking, combining, cCRE reading + overlap, TSV I/O, plot).
- `subset_metacells.py` — feat_subset_metacells (mudata; X and counts unchanged).
- The h5mu reader for R is `../common/read_h5mu.R` (rhdf5; names unchanged).
