# cleo_prepare_real_prior — the real prior restricted to the selected features: one row per UNIQUE feature pair
# (node_1 < node_2 alphabetically), with every source that supports it (e.g. "ChIP-Atlas,JASPAR2024_CORE").
# The fit uses the prior as 0/1 (a pair counts once however many sources support it), exactly as before
# (old prunePriorNetwork + make_igraph + simplify()). Self-pairs are dropped and counted.
# Port of: Skin prior pruning to the selected features (prunePriorNetwork.R / make_igraph.R).
source(file.path(snakemake@scriptdir, "cleo_common.R"))
sm <- snakemake; cleo_open_log(sm)
feats <- fread(sm@input$features, sep = "\t")$feature
pn <- read_tsv_any(sm@input$prior)          # .tsv.gz without R.utils
need <- c("node_1", "node_2", "method")
if (!all(need %in% names(pn))) cleo_fail("E501", sprintf("prior network needs columns %s", paste(need, collapse = ", ")))
cleo_log_count("prior rows (all sources)", n = nrow(pn))
pn <- pn[node_1 %in% feats & node_2 %in% feats]
n_self <- sum(pn$node_1 == pn$node_2); pn <- pn[node_1 != node_2]
cleo_log_count("rows among selected features (self-pairs dropped)", n = sprintf("%d (%d dropped)", nrow(pn), n_self))
pn[, `:=`(a = pmin(node_1, node_2), b = pmax(node_1, node_2))]
out <- pn[, .(sources = paste(sort(unique(method)), collapse = ","), n_sources = uniqueN(method)), by = .(node_1 = a, node_2 = b)]
setorder(out, node_1, node_2)
cleo_log_count("unique prior pairs among selected features", n = nrow(out))
cleo_log_count("features with >= 1 prior edge", n = sprintf("%d of %d", uniqueN(c(out$node_1, out$node_2)), length(feats)))
fwrite(out, sm@output[[1]], sep = "\t")
cleo_log_done(sm)
