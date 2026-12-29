# Rule prior_restrict_to_data: the prior restricted to the run's variable genes and variable ENCODE enhancer-like peaks.
# = Skin CreatePriorNet's rule only (SKIN prior_network/CreatePriorNet.R:46, 84-114): keep a row if BOTH
# nodes are variable genes or variable peaks; exact duplicates removed within each method; cross-method duplicates
# kept (module 05 collapses to unique 0/1 pairs, prepare_real_prior.R:16-17). Skin's TF_n_E_PN pruning is NOT applied
# (its output never reached the network fit, featureSelection.smk:40, 93; legacy-optional). tfs.tsv is read for the
# log only (TFs are a subset of the variable genes, so it is no filter). E402 if nothing is left.
# Output: prior_network.data.tsv.gz (node_1, node_2, method), module 05's input (prepare_real_prior.R:10-11).

log_path <- snakemake@log[[1]]
dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
con <- file(log_path, open = "wt")
sink(con, split = TRUE); sink(con, type = "message")
on.exit({ try(sink(type = "message"), silent = TRUE); try(sink(), silent = TRUE); try(close(con), silent = TRUE) }, add = TRUE)

common <- file.path(snakemake@scriptdir, "..", "common")
source(file.path(common, "cleo_errors.R")); source(file.path(common, "cleo_log.R")); source(file.path(common, "cleo_tables.R"))
source(file.path(snakemake@scriptdir, "..", "03_features", "features_lib.R"))
source(file.path(snakemake@scriptdir, "prior_lib.R"))
cleo_log_start(snakemake)
set.seed(as.integer(snakemake@params[["seed"]]))
suppressPackageStartupMessages(library(data.table))

genes <- cleo_read_tsv(snakemake@input[["genes"]])$feature
peaks <- cleo_read_tsv(snakemake@input[["peaks"]])$feature
tfs <- cleo_read_tsv(snakemake@input[["tfs"]])$feature
if (length(intersect(genes, peaks))) cleo_fail("E404", sprintf("a name is both a variable gene and a variable peak, e.g. %s", intersect(genes, peaks)[1]))
pn <- cleo_read_prior_tsv(snakemake@input[["network"]])
cleo_log_count("prior network rows (all peaks of the peak set)", n = nrow(pn))
out <- cleo_restrict_prior(pn, c(genes, peaks))
for (m in sort(unique(pn$method), method = "radix")) {
  cleo_log_count(sprintf("%s rows with both nodes in the data", m), before = sum(pn$method == m), after = sum(out$method == m))
  if (sum(out$method == m) == 0) cleo_warn("W401", sprintf("%s has 0 rows among the variable genes and peaks", m))
}
if (!nrow(out)) cleo_fail("E402", sprintf("none of the %d prior rows links two of the %d variable genes / %d variable peaks", nrow(pn), length(genes), length(peaks)))
tf_e <- out[(node_1 %in% tfs & node_2 %in% peaks) | (node_2 %in% tfs & node_1 %in% peaks)]
e_g <- out[(node_1 %in% peaks & node_2 %in% genes) | (node_2 %in% peaks & node_1 %in% genes)]
cat(sprintf("REPORT rows TF-enhancer %d | enhancer-gene (any gene, incl. TF genes) %d | unique pairs %d\n", nrow(tf_e), nrow(e_g),
            nrow(unique(out[, .(a = pmin(node_1, node_2), b = pmax(node_1, node_2))]))))
nodes <- unique(c(out$node_1, out$node_2))
cat(sprintf("REPORT with >= 1 edge: variable peaks %d of %d | TFs %d of %d | variable genes %d of %d\n", sum(peaks %in% nodes), length(peaks),
            sum(tfs %in% nodes), length(tfs), sum(genes %in% nodes), length(genes)))
out <- out[order(cleo_c_rank(method), cleo_c_rank(node_1), cleo_c_rank(node_2))]
fwrite(out, snakemake@output[[1]], sep = "\t")
cleo_log_done(snakemake)
