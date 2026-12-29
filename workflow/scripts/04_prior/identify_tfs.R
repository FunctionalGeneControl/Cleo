# Rule prior_identify_tfs: the run's TF list (= Skin's rule, SKIN prune_prior_network/identifyTFs.R:30-68).
# TF = variable gene (module 03) AND Lambert et al. 2018 "Is TF?" == "Yes" AND >= 1 motif in the JASPAR CORE PWM file
# (motif AVAILABILITY, not motif hits: independent of the prior; UNVALIDATED not used, prune_prior_network.smk:22-23),
# + prior.extra_tfs (default []; each must also be a Lambert TF and a variable gene, otherwise ignored with W402).
# Identity TFs (features.identity_tfs): genes module 03 added with identity_tf TRUE in variable_genes.tsv
# are variable genes that pass this same rule; they are labelled (column identity_tf, reason "identity_tf: ...") and
# listed separately in the log. E414 if one of them has no CORE motif here (different resource files).
# Outputs: tfs.tsv (feature, dbd, tf_assessment, has_core_motif, extra, identity_tf) and tf_selection.tsv (every
# variable gene that is a Lambert TF, with selected + reason; = Skin's TF_selection_diagnostics.csv, identifyTFs.R:80).
# E408 if no TF.

log_path <- snakemake@log[[1]]
dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
con <- file(log_path, open = "wt")
sink(con, split = TRUE); sink(con, type = "message")
on.exit({ try(sink(type = "message"), silent = TRUE); try(sink(), silent = TRUE); try(close(con), silent = TRUE) }, add = TRUE)

common <- file.path(snakemake@scriptdir, "..", "common")
source(file.path(common, "cleo_errors.R")); source(file.path(common, "cleo_log.R"))
source(file.path(snakemake@scriptdir, "..", "03_features", "features_lib.R"))
source(file.path(snakemake@scriptdir, "prior_lib.R"))
cleo_log_start(snakemake)
set.seed(as.integer(snakemake@params[["seed"]]))
suppressPackageStartupMessages(library(TFBSTools))

lambert <- cleo_read_lambert(snakemake@input[["lambert"]], as.character(snakemake@params[["lambert_md5"]]))

gt <- cleo_read_tsv(snakemake@input[["genes"]], logical_cols = "identity_tf")
genes <- gt$feature
identity <- if ("identity_tf" %in% names(gt)) gt$feature[gt$identity_tf] else character(0)   # older tables: no column
cleo_log_count("variable genes (module 03)", n = length(genes))
cleo_log_count("identity TFs added by module 03 (features.identity_tfs)", n = if (length(identity)) paste(identity, collapse = ", ") else "0")
core <- cleo_read_pwms(snakemake@input[["core"]], "JASPAR CORE", snakemake@params[["core_fingerprint"]])
motif_genes <- unique(cleo_motif_genes(names(core), TFBSTools::name(core))$gene)
cleo_log_count("JASPAR CORE motifs -> genes", n = sprintf("%d -> %d", length(core), length(motif_genes)))
extra <- as.character(unlist(snakemake@params[["extra_tfs"]]))

r <- cleo_identify_tfs(lambert, genes, motif_genes, extra, identity)
cleo_log_count("Lambert 2018 human TFs (Is TF? = Yes, with a symbol)", n = r$n_lambert)
for (g in r$ignored_extra) cleo_warn("W402", sprintf("prior.extra_tfs: %s is not both a Lambert TF and a variable gene of this run; ignored", g))
s <- r$selection
cat(sprintf("REPORT variable genes that are Lambert TFs: %d | selected: %d (%d with a JASPAR CORE motif + %d listed exceptions) | excluded (no CORE motif): %d\n",
            nrow(s), sum(s$selected), sum(s$has_core_motif), sum(s$extra & !s$has_core_motif), sum(!s$selected)))
if (!nrow(r$tfs)) cleo_fail("E408", sprintf("%d variable genes, %d of them Lambert TFs, none with a JASPAR CORE motif", length(genes), nrow(s)))
cat("REPORT selected TFs:", paste(r$tfs$feature, collapse = ", "), "\n")
cat(sprintf("REPORT identity TFs among the selected TFs (added by module 03, features.identity_tfs): %d%s\n", sum(r$tfs$identity_tf),
            if (any(r$tfs$identity_tf)) paste0(" = ", paste(r$tfs$feature[r$tfs$identity_tf], collapse = ", ")) else ""))
cat("REPORT excluded Lambert TFs:", paste(s$feature[!s$selected], collapse = ", "), "\n")
cleo_write_tsv(r$tfs, snakemake@output[["tfs"]])
cleo_write_tsv(s, snakemake@output[["selection"]])
cleo_log_done(snakemake)
