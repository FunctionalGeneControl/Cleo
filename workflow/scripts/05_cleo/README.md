# scripts/05_cleo

Scripts for module 05_cleo. Each script: starts with cleo_log, fails only via cleo_fail(code), never writes outside its declared outputs/log.

Ported: `select_features.R` (+ `select_lib.R`), `build_feature_matrix.R`, `prepare_real_prior.R`,
`calibrate_prior.R`, `choose_prior_strength.R`, `tune_ridge.R`, `fit_fusion.R`, `build_network.R`,
`build_sample_network.R`, `replicate_edges.R`, `fusion_effect.R`, `compare_arms.R`, `compare_groups.R` (+ `compare_lib.R`),
shared helpers `cleo_common.R`; network calling: DEFAULT `perm_noprior` (`perm_null.R` no-prior permutation null, `call_perm.R` the call + block-null direct call + paths, `perm_lib.R`); the older modes `call_network.R` (+ `call_lib.R`; global_fdr = estimated network FDR (mean local FDR of called edges) <= 0.15, Sun & Cai 2007 / Efron 2007, lfdr from fdrtool, Strimmer 2008; the strict network has its own call, `call_strict()`); `replicate_edges.R`, `fusion_effect.R`,
`compare_arms.R`, `compare_groups.R` read the CALLED networks (`compare_lib.R` `called_files()`, `called_path()`,
`read_called()`), never P cuts; `builders/build_tss_annotation.R` (run once, not a rule). `select_features.R` and
`build_feature_matrix.R` run in `envs/prior.yaml` (they need GenomicRanges / rhdf5), the others in `envs/cleo.yaml`.
