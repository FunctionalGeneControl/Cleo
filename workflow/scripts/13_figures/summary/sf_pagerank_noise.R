# PageRank movers with a local noise band (module 13 summary figures; port of the noise band of the approved preprint
# PageRank figures: the three-condition slope chart and the two-condition scatter use the same method).
#
# For every group: rank of each node among ALL nodes of the group's called network (pagerank.tsv of
# called/<call>/<network>/, ties = min; rank 1 = highest PageRank). For every PAIR of groups (a, b), in config order:
#   delta = rank_b - rank_a, m = (rank_a + rank_b) / 2,
#   sd_raw(node) = 1.4826 x MAD of delta over the k nearest-m nodes (k = --k, 41), ties of |m - m_i| broken by row order
#                  (--order node: rows sorted by node name, as the slope-chart preprint; mean_rank: rows sorted by m then
#                  node, as the scatter preprint),
#   sd = loess(sd_raw ~ m, span) evaluated --sd-eval at_nodes (predict at each node's m, floor 1; slope-chart preprint) or
#        rank_grid (predict on 1..n_nodes, ends extended with the nearest value, floor 1, linear interpolation at m;
#        scatter preprint), mover in that pair = |delta| > band x sd.
#   mover = mover in ANY pair.
# Writes <out>/pagerank_noise.tsv (one row per node: node, node_type, set_role, rank_<tag>, pagerank_<tag> per group;
# per pair delta_<a>_<b>, m_<a>_<b>, sd_raw_<a>_<b>, sd_<a>_<b>, move_<a>_<b>; mover).
# Run: Rscript sf_pagerank_noise.R --root <network root> --out <dir> --groups g1,g2[,g3] --tags t1,t2[,t3]
#        [--arm real] [--call perm0.15] [--network average] [--k 41] [--band 2] [--span 0.5]
#        [--sd-eval at_nodes|rank_grid] [--order node|mean_rank]
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
suppressPackageStartupMessages(library(data.table))

fail <- function(code, detail) {
  msg <- c(E590 = "A file a summary figure needs does not exist (module 13 summary figures).",
           E591 = "A table a summary figure reads lacks a column, or the run's tables disagree with each other.",
           E592 = "The figures.summary settings are not usable.")[[code]]
  if (code == "E591") detail <- paste(detail, "-- the run's tables disagree (files from different runs?): rerun the module that writes them")
  cat(sprintf("\n[CLEO-%s] %s\n  Detail : %s\n  Docs   : docs/ERRORS.md#%s\n", code, msg, detail, tolower(code)), file = stderr())
  quit(status = 1)
}
args <- commandArgs(trailingOnly = TRUE)
opt <- list(arm = "real", call = "perm0.15", network = "average", k = "41", band = "2", span = "0.5",
            `sd-eval` = "at_nodes", order = "node")
i <- 1
while (i <= length(args)) {
  if (!startsWith(args[i], "--") || i == length(args)) fail("E592", paste("bad argument", args[i]))
  opt[[sub("^--", "", args[i])]] <- args[i + 1]; i <- i + 2
}
for (k in c("root", "out", "groups", "tags")) if (is.null(opt[[k]])) fail("E592", paste0("--", k, " is required"))
G <- strsplit(opt$groups, ",", fixed = TRUE)[[1]]; TG <- strsplit(opt$tags, ",", fixed = TRUE)[[1]]
if (length(G) < 2 || length(G) != length(TG) || anyDuplicated(TG)) fail("E592", "pagerank groups: 2 or more groups, one distinct tag each")
if (!opt$`sd-eval` %in% c("at_nodes", "rank_grid")) fail("E592", paste("pagerank.noise.sd_eval", opt$`sd-eval`))
if (!opt$order %in% c("node", "mean_rank")) fail("E592", paste("pagerank.noise.neighbour_order", opt$order))
K_NB <- as.integer(opt$k); BAND_K <- as.numeric(opt$band); SPAN <- as.numeric(opt$span)
dir.create(opt$out, showWarnings = FALSE, recursive = TRUE)

ff <- file.path(opt$root, "global", "features", "selected_features.tsv")
if (!file.exists(ff)) fail("E590", ff)
feat <- fread(ff)
if (!"feature" %in% names(feat)) fail("E591", paste(ff, "lacks column feature"))
if (!"set_role" %in% names(feat)) feat[, set_role := NA_character_]

pr <- rbindlist(lapply(seq_along(G), function(j) {
  f <- file.path(opt$root, "group", G[j], opt$arm, "called", opt$call, opt$network, "pagerank.tsv")
  if (!file.exists(f)) fail("E590", f)
  x <- fread(f)
  miss <- setdiff(c("network", "node", "node_type", "pagerank"), names(x))
  if (length(miss)) fail("E591", paste(f, "lacks", paste(miss, collapse = ", ")))
  if (any(x$network != opt$network)) fail("E591", paste(f, ": network column is not", opt$network))
  if (anyDuplicated(x$node) || !setequal(x$node, feat$feature))
    fail("E591", sprintf("%s: %d nodes, must be exactly the %d selected features (PageRank over ALL nodes)", f, nrow(x), nrow(feat)))
  x[, rank := frank(-pagerank, ties.method = "min")][, tag := TG[j]][, .(node, node_type, tag, rank, pagerank)]
}))
ty <- dcast(pr, node ~ tag, value.var = "node_type")
if (any(apply(as.matrix(ty[, -1]), 1, function(v) length(unique(v)) != 1))) fail("E591", "a node has different node_type between groups")
w <- dcast(pr, node + node_type ~ tag, value.var = c("rank", "pagerank"))
w <- merge(w, feat[, .(node = feature, set_role)], by = "node", all.x = TRUE)
setorder(w, node)   # C-locale node order (data.table), as the slope-chart preprint's dcast/merge order

noise <- function(a, b, n_nodes) {
  d <- data.table(i = seq_along(a), delta = b - a, m = (a + b) / 2)
  if (opt$order == "mean_rank") setorder(d, m)    # stable: rows of equal m keep the node order
  d[, sd_raw := sapply(seq_len(.N), function(k) { j <- order(abs(m - m[k]))[seq_len(min(K_NB, .N))]
    1.4826 * median(abs(delta[j] - median(delta[j]))) })]
  lo <- loess(sd_raw ~ m, data = d, span = SPAN)
  if (opt$`sd-eval` == "at_nodes") {
    d[, sd := pmax(predict(lo, d), 1)]
  } else {
    mg <- seq_len(n_nodes); sdg <- predict(lo, data.frame(m = mg)); ok <- which(!is.na(sdg))
    sdg[seq_len(min(ok) - 1)] <- sdg[min(ok)]; sdg[seq(max(ok) + 1, length.out = length(sdg) - max(ok))] <- sdg[max(ok)]
    sdg <- pmax(sdg, 1); sd_at <- approxfun(mg, sdg, rule = 2)
    d[, sd := sd_at(m)]
  }
  if (anyNA(d$sd)) fail("E591", "noise band: loess gave NA (too few nodes for the span?)")
  d[, move := abs(delta) > BAND_K * sd]
  d[order(i)]
}
anym <- rep(FALSE, nrow(w))
for (p in combn(seq_along(TG), 2, simplify = FALSE)) {
  a <- TG[p[1]]; b <- TG[p[2]]; s <- paste0(a, "_", b)
  r <- noise(w[[paste0("rank_", a)]], w[[paste0("rank_", b)]], nrow(w))
  w[, (paste0("delta_", s)) := r$delta][, (paste0("m_", s)) := r$m][, (paste0("sd_raw_", s)) := r$sd_raw]
  w[, (paste0("sd_", s)) := r$sd][, (paste0("move_", s)) := r$move]
  anym <- anym | r$move
  cat(sprintf("pair %s: %d movers beyond %g x local SD\n", s, sum(r$move), BAND_K))
}
w[, mover := anym]
fwrite(w, file.path(opt$out, "pagerank_noise.tsv"), sep = "\t")
cat(sprintf("nodes %d, movers %d -> %s\n", nrow(w), sum(w$mover), file.path(opt$out, "pagerank_noise.tsv")))
