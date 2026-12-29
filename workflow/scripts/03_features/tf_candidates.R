# Rule feat_tf_candidates: the TF criteria of the identity-TF rule (features.identity_tfs), written once.
# Every Lambert 2018 human TF ("Is TF?" = "Yes", with a symbol) and whether it has >= 1 motif in the JASPAR CORE PWM
# file. The SAME files and the SAME functions as module 04's prior_identify_tfs (prior_lib.R: cleo_read_lambert,
# cleo_read_pwms, cleo_motif_genes, cleo_lambert_tfs), so "TF" means the same in module 03 and module 04 (E414 in
# module 04 if they ever disagree). Run only when features.identity_tfs.enabled is true (TFBSTools: envs/prior.yaml).
# Output: tf_candidates.tsv (gene, up, dbd, tf_assessment, has_core_motif), read by feat_combine_genes.

log_path <- snakemake@log[[1]]
dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
con <- file(log_path, open = "wt")
sink(con, split = TRUE); sink(con, type = "message")
on.exit({ try(sink(type = "message"), silent = TRUE); try(sink(), silent = TRUE); try(close(con), silent = TRUE) }, add = TRUE)

common <- file.path(snakemake@scriptdir, "..", "common")
source(file.path(common, "cleo_errors.R")); source(file.path(common, "cleo_log.R"))
source(file.path(snakemake@scriptdir, "features_lib.R"))
source(file.path(snakemake@scriptdir, "..", "04_prior", "prior_lib.R"))
cleo_log_start(snakemake)
set.seed(as.integer(snakemake@params[["seed"]]))
suppressPackageStartupMessages(library(TFBSTools))

lambert <- cleo_read_lambert(snakemake@input[["lambert"]], as.character(snakemake@params[["lambert_md5"]]))
core <- cleo_read_pwms(snakemake@input[["core"]], "JASPAR CORE", snakemake@params[["core_fingerprint"]])
motif_genes <- unique(cleo_motif_genes(names(core), TFBSTools::name(core))$gene)
cleo_log_count("JASPAR CORE motifs -> genes", n = sprintf("%d -> %d", length(core), length(motif_genes)))
tc <- cleo_tf_candidates(lambert, motif_genes)
cleo_log_count("Lambert 2018 human TFs (Is TF? = Yes, with a symbol)", n = nrow(tc))
cleo_log_count("Lambert TFs with >= 1 JASPAR CORE motif (= the TF criteria of prior_identify_tfs)", n = sum(tc$has_core_motif))
cleo_write_tsv(tc, snakemake@output[[1]])
cleo_log_done(snakemake)
