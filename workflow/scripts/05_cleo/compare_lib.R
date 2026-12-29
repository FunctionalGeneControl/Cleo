# Helpers shared by compare_arms.R, compare_groups.R, replicate_edges.R and fusion_effect.R (the 2 x 2 comparisons,
# on the called networks).
# Every number goes into ONE long table (group, section, prior, fit, network, call, edge_set, metric, value, detail) so that
# every comparison is kept: the report trims it, nothing has to be recomputed.
# Pairs are always matched by feature NAME ("node_1|node_2", node_1/node_2 in the feature-list order of the run).

source(file.path(snakemake@scriptdir, "..", "common", "cleo_networks.R"))   # called-network reading
pair_key <- function(d) paste(d$node_1, d$node_2, sep = "|")

# The REAL prior's pairs (global/prior/real/prior_edges.tsv), as unordered keys: the data-only arm's own prior file is
# empty, so its "prior" column is FALSE everywhere; the unbiased prior check uses these keys instead.
real_prior_keys <- function(path) {
  pe <- read_tsv_any(path)
  if (!nrow(pe)) return(character(0))
  c(paste(pe$node_1, pe$node_2, sep = "|"), paste(pe$node_2, pe$node_1, sep = "|"))
}

# Long-table rows (vectorised over value / network). call = the calling of cleo_call_network ("fdr0.15" = estimated
# network FDR <= 0.15; local_p: "p0.5", "p0.9"); edge_set = full (the called network) | strict (its strict network:
# global_fdr = the strict call, local_p = the strict filter). Replaces the old numeric `cut` column.
lrow <- function(group, section, prior, fit, network, call, metric, value, detail = "", edge_set = "full")
  data.table(group = group, section = section, prior = prior, fit = fit, network = as.character(network),
             call = as.character(call), edge_set = edge_set, metric = metric, value = as.numeric(value), detail = detail)

# ---- the CALLED networks (downstream comparisons read the called edge sets, never P cuts) ----------
# The rules pass every called file as input `called` and, in the same order, params `called_keys` =
# "<group>|<prior>|<network>|<call>|<file>" (05_cleo.smk called_entries()). Network names as cleo_call_network:
# fused_<s>, average, consensus, single_<s>; a 1-sample group has ONE called network, ridge_<s> (net_of()).
EDGE_SETS <- c("full", "strict")
called_files <- function(sm) {
  f <- unlist(sm@input$called); k <- unlist(sm@params$called_keys)
  if (length(f) != length(k) || anyDuplicated(k)) cleo_fail("E901", sprintf("called inputs (%d) and called_keys (%d) do not match", length(f), length(k)))
  setNames(f, k)
}
called_path <- function(cf, group, prior, network, call, what = "called_edges.tsv.gz") {
  k <- paste(group, prior, network, call, what, sep = "|")
  if (!k %in% names(cf)) cleo_fail("E901", sprintf("no called input for %s", k))
  cf[[k]]
}
# the called network name of fit (fused | single | average | consensus) for sample s in a group of G samples
net_of <- function(fit, s, G) if (G == 1) paste0("ridge_", s) else if (fit %in% c("average", "consensus")) fit else paste0(fit, "_", s)
# called_edges.tsv.gz -> named sign vectors (key -> +1 / -1) of the full network and of its strict network
# (common/cleo_networks.R: global_fdr = strict_called, REQUIRED (CLEO-E562; no silent fallback to the strict
# filter any more); local_p = the strict flag, unchanged; a consensus network's sign = consensus_sign, the members'
# agreed sign, not sign(pcor_average)); 0 rows (W512) -> empty vectors, stub = FALSE.
# A NOT-BUILT single-sample network (CLEO-W561 stub): stops the run (E561) unless allow_stub = TRUE; then empty vectors
# with stub = TRUE and stub_line = the reason. A caller that allows stubs must EXCLUDE that network and LABEL it, never
# count it as an empty network.
EMPTY_SIGNS <- setNames(numeric(0), character(0))
read_called <- function(path, call, network, allow_stub = FALSE) {
  if (cleo_is_stub(path)) {
    sl <- cleo_stub_line(path)
    if (!allow_stub) cleo_fail("E561", sprintf("%s is a NOT-BUILT network stub (W561) and this comparison cannot exclude it: %s", path, sl))
    return(list(full = EMPTY_SIGNS, strict = EMPTY_SIGNS, d = data.table(), stub = TRUE, stub_line = sl))
  }
  d <- read_tsv_any(path)
  cs <- cleo_called_signs(d, call, network, path)
  if (!nrow(d)) return(list(full = EMPTY_SIGNS, strict = EMPTY_SIGNS, d = d, stub = FALSE, stub_line = ""))
  keys <- pair_key(d)
  list(full = setNames(cs$sign, keys), strict = setNames(cs$sign[cs$strict], keys[cs$strict]), d = d, stub = FALSE, stub_line = "")
}
# the label written for a stub network in every comparison table (status + the stub's own line)
stub_label <- function(r) sprintf("%s: %s", CLEO_STUB_STATUS, sub("^# ", "", r$stub_line))
# strict pair TYPE (enhancer <-> TF / gene; types TF | HVG | Enhancer, call_lib.R call_edge_types): the universe of the
# strict network (chance expectations, enrichment denominators)
strict_pair <- function(t1, t2) xor(t1 == "Enhancer", t2 == "Enhancer")
calls_of <- function(sm) unlist(sm@params$calls)

# Overlap of two called-edge sign vectors: sizes, shared, shared with the same sign, Jaccard (same-sign shared / union)
overlap <- function(a, b) {
  sh <- intersect(names(a), names(b)); ss <- sum(a[sh] == b[sh]); un <- length(union(names(a), names(b)))
  c(n_a = length(a), n_b = length(b), shared = length(sh), shared_same_sign = ss, jaccard = if (un) ss / un else NA_real_)
}

# Edges called with the SAME sign in >= k of the given single-sample networks (named sign vector)
consensus_k <- function(nets, k) {
  if (!length(nets)) return(setNames(numeric(0), character(0)))
  all_keys <- unique(unlist(lapply(nets, names)))
  if (!length(all_keys)) return(setNames(numeric(0), character(0)))   # every network empty (crashed in rowSums)
  pos <- sapply(nets, function(n) all_keys %in% names(n)[n > 0]); neg <- sapply(nets, function(n) all_keys %in% names(n)[n < 0])
  if (is.null(dim(pos))) { pos <- matrix(pos, ncol = 1); neg <- matrix(neg, ncol = 1) }
  np <- rowSums(pos); nn <- rowSums(neg)
  keep <- np >= k | nn >= k
  setNames(ifelse(np[keep] >= nn[keep], 1, -1), all_keys[keep])        # both signs >= k (2k <= n): the majority sign
}
