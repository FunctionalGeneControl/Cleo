# scripts/04_prior

Scripts for module 04_prior. Each script: starts with cleo_log, fails only via cleo_fail(code), never writes outside its declared outputs/log.

Ported (Skin = reference):
- `scan_motifs.R` — prior_scan_motifs: JASPAR 2024 CORE + UNVALIDATED on the variable ELS peaks; centre filter; 10 % cap with `prior.motifs.cap_ties`.
- `tss_links.R` — prior_tss_links: the TSS±25kb layer from the pinned RefSeq GTF.
- `build_network.R` — prior_build_network: general prior mapped onto ALL peaks + motif edges + TSS layer.
- `identify_tfs.R` — prior_identify_tfs: variable gene AND Lambert TF AND JASPAR CORE motif (+ `prior.extra_tfs`). Identity TFs added by module 03 (`identity_tf` in variable_genes.tsv) are labelled (column `identity_tf`, reason `identity_tf`); E414 if one has no CORE motif here.
- `restrict_to_data.R` — prior_restrict_to_data: both nodes in the variable genes / peaks (CreatePriorNet; no TF_n_E_PN).
- `prior_lib.R` — the shared functions (sources `../03_features/features_lib.R` for the cCRE reader and TSV I/O).
- `builders/` — NOT pipeline rules: `build_jaspar_pwms.R` (the two PWM resources from JASPAR2024.sqlite) and
  `build_general_prior.R` (a per-tissue general prior; see `builders/README.md`).
