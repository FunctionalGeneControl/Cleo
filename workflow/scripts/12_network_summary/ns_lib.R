# Helpers of module 12 (network summary), sourced by its R scripts:
#   source(file.path(snakemake@scriptdir, "ns_lib.R"))
# Self-contained on purpose: module 12 READS module 05 / 07 outputs but sources none of their code (module 05's
# compare_lib.R may change on another branch; the called-network format is read here from the files themselves).
# Pairs are matched by an UNORDERED key "a|b" (column pk): a sorts before b in C (byte) order, locale-free like module
# 05 (method = "radix"; in en_US "abc" < "B", in C not), so node_1 / node_2 and every sorted
# list are the same on the laptop and the cluster.
suppressPackageStartupMessages({ library(data.table); library(yaml) })
source(file.path(snakemake@scriptdir, "..", "common", "cleo_errors.R"))
source(file.path(snakemake@scriptdir, "..", "common", "cleo_log.R"))
source(file.path(snakemake@scriptdir, "..", "common", "cleo_tables.R"))   # tables that may have 0 rows; W561 stubs
source(file.path(snakemake@scriptdir, "..", "common", "cleo_networks.R"))  # called networks: strict B (E562), consensus sign (E563)
invisible(Sys.setlocale("LC_COLLATE", "C"))                                # locale-free ordering

ns_open_log <- function(sm) {
  con <- file(sm@log[[1]], open = "wt"); sink(con); sink(con, type = "message"); cleo_log_start(sm); invisible(con)
}

# Any Cleo table (plain or .gz, possibly written EMPTY with the "# CLEO: this step ran; 0 rows passed" line)
ns_read <- function(path) cleo_read_table(path, sep = "\t")

# C (byte) order without relying on the session locale: radix ranks of the two vectors together. radix needs strings
# marked UTF-8 / Latin-1 when they are not ASCII (fread leaves them "unknown"; e.g. the prior source "TSS±25kb" stopped the
# Skin smoke): valid UTF-8 strings are marked UTF-8 first (UTF-8 byte order = code point order = C order).
ns_utf8 <- function(x) {
  x <- as.character(x); u <- !is.na(x) & Encoding(x) == "unknown" & validUTF8(x)
  if (any(u)) { y <- x[u]; Encoding(y) <- "UTF-8"; x[u] <- y }
  x
}
ns_sort <- function(x) { x <- ns_utf8(x); x[order(x, method = "radix")] }   # locale-free sort
ns_key <- function(a, b) {
  a <- ns_utf8(a); b <- ns_utf8(b)
  if (!length(a)) return(character(0))
  u <- ns_sort(unique(c(a, b))); ra <- match(a, u); rb <- match(b, u)
  ifelse(ra < rb, paste(a, b, sep = "|"), paste(b, a, sep = "|"))
}

# ---- column dictionary (workflow/scripts/12_network_summary/columns.tsv): ONE description per column of every table --
NS_COLUMNS <- fread(file.path(snakemake@scriptdir, "columns.tsv"), sep = "\t", quote = "", na.strings = NULL)
# Calling-mode columns: a description starting "[perm_noprior only]" (q_perm_*) is a column of the
# perm_noprior calls only; "[global_fdr / local_p only]" (p_nonnull_*, lfdr_*, eta0_*: fdrtool values) of the other modes
# only. NS_PERM is set from the run's calls by ns_set_mode(); ns_write drops the other mode's columns.
NS_PERM <- FALSE
NS_TAG_PERM <- "[perm_noprior only]"; NS_TAG_FDR <- "[global_fdr / local_p only]"
ns_set_mode <- function(calls) {
  m <- vapply(unlist(calls), cleo_call_mode, "") == "perm_noprior"
  if (length(unique(m)) > 1) cleo_fail("E557", "the run's calls mix perm_noprior and fdrtool calling modes")
  NS_PERM <<- isTRUE(all(m)); invisible(NS_PERM)
}
ns_mode_excluded <- function(tab_name) {
  d <- NS_COLUMNS[NS_COLUMNS$table == tab_name]
  d$column[startsWith(d$description, if (NS_PERM) NS_TAG_FDR else NS_TAG_PERM)]
}
ns_columns <- function(tab_name) {
  x <- NS_COLUMNS$column[NS_COLUMNS$table == tab_name]       # (not inside [.data.table: `table` is a column there)
  if (!length(x)) cleo_fail("E901", sprintf("columns.tsv has no table '%s'", tab_name))
  setdiff(x, ns_mode_excluded(tab_name))
}
# every pair's q_perm of a perm call (pairs_q.tsv.gz, keyed "<prior>|<network>|<call>|pairs_q.tsv.gz"); fdrtool modes: none
ns_qall <- function(cf, pr, net, cc) {
  if (!NS_PERM) return(setNames(numeric(0), character(0)))
  d <- ns_read(ns_get(cf, paste(pr, net, cc, "pairs_q.tsv.gz", sep = "|")))
  setNames(d$q_perm, ns_key(d$node_1, d$node_2))
}
# Write one module 12 table: its columns must be EXACTLY the dictionary's (same order), else E901 (a column without a
# description, or a described column that is not written). 0 rows: cleo_write_table's "# CLEO: this step ran" line.
ns_write <- function(dt, path, table, empty_reason) {
  want <- ns_columns(table)
  drop <- intersect(names(dt), ns_mode_excluded(table))        # the other calling mode's columns
  if (length(drop)) dt <- dt[, setdiff(names(dt), drop), with = FALSE]
  if (!identical(names(dt), want))
    cleo_fail("E901", sprintf("%s: columns differ from columns.tsv table '%s': missing %s; not described %s; or another order", path, table,
                              paste(setdiff(want, names(dt)), collapse = ","), paste(setdiff(names(dt), want), collapse = ",")))
  cleo_write_table(dt, path, empty_reason, sep = "\t", na = "NA")
}

# ---- inputs passed as a flat list + keys (rules/12_network_summary.smk ns_called / ns_pairs) ------------------------
ns_keyed <- function(files, keys, what) {
  f <- unlist(files); k <- unlist(keys)
  if (length(f) != length(k) || anyDuplicated(k)) cleo_fail("E901", sprintf("%s: %d inputs but %d keys (or duplicated keys)", what, length(f), length(k)))
  setNames(f, k)
}
ns_get <- function(cf, pk) { if (!pk %in% names(cf)) cleo_fail("E901", sprintf("no input for %s", pk)); cf[[pk]] }

# ---- features and prior ------------------------------------------------------------------------------------------
NS_TYPES <- c("TF", "HVG", "Enhancer")
ns_features <- function(path) {
  ft <- fread(path, sep = "\t", na.strings = c("", "NA"))
  if (!all(c("feature", "type") %in% names(ft)) || anyDuplicated(ft$feature) || any(!ft$type %in% NS_TYPES))
    cleo_fail("E557", sprintf("%s: needs unique features with a type TF / HVG / Enhancer", path))
  setNames(ft$type, ft$feature)
}
# Undirected edge type as module 05 calls it (call_lib.R call_edge_types): TF-enhancer | enhancer-gene | other
ns_edge_type <- function(t1, t2) {
  e1 <- t1 == "Enhancer"; e2 <- t2 == "Enhancer"; other <- ifelse(e1, t2, t1); one <- xor(e1, e2)
  ifelse(one & other == "TF", "TF-enhancer", ifelse(one & other == "HVG", "enhancer-gene", "other"))
}
# 6 pair types + 3 edge classes (the rule of module 05 perm_lib.R edge_type6 / edge_class_of, copied
# because module 12 sources no module 05 code; tests/network_summary checks the two agree): enh-gene, enh-TF (direct
# regulatory (eGRN)), enh-enh (conditional co-accessibility), TF-gene, gene-gene, TF-TF (indirect regulatory).
NS_EDGE_TYPES6 <- c("enh-gene", "enh-TF", "enh-enh", "TF-gene", "gene-gene", "TF-TF")
NS_EDGE_CLASSES <- c("direct_regulatory", "indirect_regulatory", "conditional_coaccessibility")
NS_CLASS_OF <- c("enh-gene" = "direct_regulatory", "enh-TF" = "direct_regulatory", "enh-enh" = "conditional_coaccessibility",
                 "TF-gene" = "indirect_regulatory", "gene-gene" = "indirect_regulatory", "TF-TF" = "indirect_regulatory")
ns_edge_type6 <- function(t1, t2) {
  t1 <- unname(as.character(t1)); t2 <- unname(as.character(t2))
  if (anyNA(t1) || anyNA(t2) || any(!c(t1, t2) %in% NS_TYPES)) cleo_fail("E557", "node types must be TF / HVG / Enhancer")
  short <- c(TF = "TF", HVG = "gene", Enhancer = "enh"); rk <- c(enh = 1L, TF = 2L, gene = 3L)
  a <- short[t1]; b <- short[t2]; sw <- rk[a] > rk[b]
  unname(paste(ifelse(sw, b, a), ifelse(sw, a, b), sep = "-"))
}
ns_edge_class <- function(et6) unname(NS_CLASS_OF[et6])
# pairs of the universe per 6-type and per class
ns_universe6 <- function(ftype) {
  n <- table(factor(ftype, NS_TYPES)); T <- as.numeric(n["TF"]); H <- as.numeric(n["HVG"]); E <- as.numeric(n["Enhancer"])
  by6 <- c("enh-gene" = E * H, "enh-TF" = E * T, "enh-enh" = E * (E - 1) / 2, "TF-gene" = T * H, "gene-gene" = H * (H - 1) / 2, "TF-TF" = T * (T - 1) / 2)
  list(by_type6 = by6, by_class = vapply(NS_EDGE_CLASSES, function(cl) sum(by6[NS_CLASS_OF[names(by6)] == cl]), 0))
}
# Pair counts of the universe of a network (every pair of the features; strict = the strict TYPE pairs), per edge type
ns_universe <- function(ftype) {
  n <- table(factor(ftype, NS_TYPES)); tot <- length(ftype) * (length(ftype) - 1) / 2
  te <- as.numeric(n["TF"] * n["Enhancer"]); eg <- as.numeric(n["HVG"] * n["Enhancer"])
  list(full = tot, strict = te + eg, by_type = c(`TF-enhancer` = te, `enhancer-gene` = eg, other = tot - te - eg))
}
# The REAL prior's pairs (unordered keys) and their sources ("ChIP-Atlas,JASPAR2024_CORE"); empty file -> none
ns_prior <- function(path, ftype) {
  pe <- ns_read(path)
  if (!nrow(pe)) return(data.table(pk = character(0), sources = character(0), edge_type = character(0)))
  if (!all(c("node_1", "node_2") %in% names(pe))) cleo_fail("E557", sprintf("%s: needs columns node_1, node_2", path))
  miss <- setdiff(c(pe$node_1, pe$node_2), names(ftype))
  if (length(miss)) cleo_fail("E557", sprintf("%s: prior nodes not in the features: %s", path, paste(head(miss), collapse = ", ")))
  src <- if ("sources" %in% names(pe)) as.character(pe$sources) else rep("unknown", nrow(pe))
  out <- data.table(pk = ns_key(pe$node_1, pe$node_2), sources = src, edge_type = ns_edge_type(ftype[pe$node_1], ftype[pe$node_2]))
  out[, .(sources = paste(ns_sort(unique(unlist(strsplit(sources, ",", fixed = TRUE)))), collapse = ",")), by = .(pk, edge_type)]
}

# ---- called networks ---------------------------------------------------------------------------------------------
# called_edges.tsv.gz -> data.table(pk, sign, pcor, p_nonnull, lfdr, strict_called) (0 rows when written empty, W512).
# common/cleo_networks.R: the mode comes from the call name and is checked against the
# file: global_fdr -> strict_called REQUIRED (E562; no fallback to the strict filter), local_p -> the strict filter
# (`strict`), as module 05 reads it; a CONSENSUS network's sign = consensus_sign (the members' agreed sign), never
# sign(pcor_average) (E563 if missing).
# A NOT-BUILT network (CLEO-W561 stub): E561 unless allow_stub; then 0 rows with attribute "cleo_stub" = the stub line
# (ns_stub_of()); the caller must exclude and label that network, never count it as empty.
NS_EMPTY_CE <- function() data.table(pk = character(0), sign = numeric(0), pcor = numeric(0), p_nonnull = numeric(0), lfdr = numeric(0), q_perm = numeric(0), strict_called = logical(0))
ns_stub_of <- function(ce) { x <- attr(ce, "cleo_stub"); if (is.null(x)) "" else x }
ns_stub_label <- function(line) sprintf("%s: %s", CLEO_STUB_STATUS, sub("^# ", "", line))
ns_called_edges <- function(path, ftype, label, call, network, allow_stub = FALSE) {
  if (cleo_is_stub(path)) {
    sl <- cleo_stub_line(path)
    if (!allow_stub) cleo_fail("E561", sprintf("%s: %s is a NOT-BUILT network stub (W561) where none is allowed: %s", label, path, sl))
    out <- NS_EMPTY_CE(); setattr(out, "cleo_stub", sl); return(out)
  }
  d <- ns_read(path)
  need <- if (cleo_call_mode(call) == "perm_noprior") c("node_1", "node_2", "edge_class", "pcor", "q_perm")   #
          else c("node_1", "node_2", "strict", "pcor", "p_nonnull", "lfdr")
  if (!all(need %in% names(d))) cleo_fail("E557", sprintf("%s: %s lacks column(s) %s", label, path, paste(setdiff(need, names(d)), collapse = ", ")))
  cs <- cleo_called_signs(d, call, network, sprintf("%s (%s)", label, path))
  if (!nrow(d)) return(NS_EMPTY_CE())
  miss <- setdiff(c(d$node_1, d$node_2), names(ftype))
  if (length(miss)) cleo_fail("E557", sprintf("%s: called nodes not in the features: %s", label, paste(head(miss), collapse = ", ")))
  # perm_noprior: no lfdr (NA; the per-edge statistic is q_perm), strict_called = the DIRECT edges (edge_class)
  # perm_noprior: no fdrtool values; p_nonnull / lfdr are NA and q_perm is the call's q
  out <- data.table(pk = ns_key(d$node_1, d$node_2), sign = cs$sign, pcor = d$pcor, p_nonnull = if ("p_nonnull" %in% names(d)) d$p_nonnull else NA_real_,
                    lfdr = if ("lfdr" %in% names(d)) d$lfdr else NA_real_, q_perm = if ("q_perm" %in% names(d)) d$q_perm else NA_real_, strict_called = cs$strict)
  if (anyDuplicated(out$pk)) cleo_fail("E557", sprintf("%s: a pair is called twice in %s", label, path))
  out
}
# one edge set of a called network: full = every called edge; strict = strict_called
ns_set <- function(ce, edge_set) if (edge_set == "full") ce else ce[strict_called == TRUE]
ns_summary_row <- function(path, label) {
  if (cleo_is_stub(path)) cleo_fail("E561", sprintf("%s: %s is a W561 stub summary (check the called network first)", label, path))
  s <- fread(path, sep = "\t")
  if (nrow(s) != 1) cleo_fail("E557", sprintf("%s: %s must have one row", label, path))
  s
}
ns_col <- function(s, cn, na = NA_real_) if (cn %in% names(s)) s[[cn]][1] else na
# realised FDR of an edge set from a call's summary.tsv (estimated network FDR = mean lfdr of the called edges; consensus:
# the highest member value; NA for an empty network, or in local_p where no FDR is estimated)
ns_realised <- function(s, edge_set) ns_col(s, if (edge_set == "full") "realised_fdr" else "realised_fdr_strict")

# Which saved all-pairs table and columns a called network comes from (= module 05 call_spec: pcor_col / p_col)
ns_net_spec <- function(net) {
  if (net %in% c("average", "consensus")) return(list(source = "group", pcor = "pcor_average", p = paste0("p_nonnull_", net), fit = net, sample = ""))
  parts <- strsplit(net, "_", fixed = TRUE)[[1]]; fam <- parts[1]; s <- paste(parts[-1], collapse = "_")
  if (fam %in% c("fused", "ridge")) return(list(source = "group", pcor = paste0("pcor_", s), p = paste0("p_nonnull_", s),
                                                fit = if (fam == "fused") "fused" else "ridge_only", sample = s))
  if (fam == "single") return(list(source = s, pcor = "pcor", p = "p_nonnull", fit = "single", sample = s))
  cleo_fail("E557", sprintf("unknown network name '%s'", net))
}
# Saved pcor / P(non-null) of every pair of a network (named by the pair key), from its all-pairs table
ns_all_pairs <- function(tab, net, label) {
  sp <- ns_net_spec(net)
  if (!all(c("node_1", "node_2", sp$pcor, if (!NS_PERM) sp$p) %in% names(tab)))      # perm_noprior tables have no P (9b)
    cleo_fail("E557", sprintf("%s: the all-pairs table of %s lacks %s / %s", label, net, sp$pcor, sp$p))
  k <- if (".pk" %in% names(tab)) tab$.pk else ns_key(tab$node_1, tab$node_2)
  list(pcor = setNames(tab[[sp$pcor]], k), p = setNames(if (NS_PERM) rep(NA_real_, nrow(tab)) else tab[[sp$p]], k))
}
# every called pair must be a pair of the saved table, with the same pcor (the call never changes a pcor)
ns_check_called <- function(ce, ap, label) {
  if (!nrow(ce)) return(invisible(TRUE))
  m <- ap$pcor[ce$pk]
  if (anyNA(m)) cleo_fail("E557", sprintf("%s: %d called pair(s) are not in the saved all-pairs table", label, sum(is.na(m))))
  d <- max(abs(m - ce$pcor))
  if (d > 1e-9) cleo_fail("E557", sprintf("%s: called pcor differs from the saved all-pairs table by %.3g (the tables are from different runs)", label, d))
  invisible(TRUE)
}

# ---- statistics --------------------------------------------------------------------------------------------------
# Fisher exact test on prior pair x in-set, within a universe: a = in & prior, b = in & non-prior, n_prior / n_non =
# the universe's prior / non-prior pairs. Returns odds ratio (conditional MLE), two-sided and one-sided (greater) p.
# NA when a margin is empty (no prior pairs or no non-prior pairs in the universe).
ns_fisher <- function(a, b, n_prior, n_non) {
  na <- c(or = NA_real_, p_two_sided = NA_real_, p_greater = NA_real_)
  if (is.na(n_prior) || is.na(n_non) || n_prior <= 0 || n_non <= 0) return(na)
  if (a > n_prior || b > n_non || a < 0 || b < 0) cleo_fail("E901", sprintf("fisher counts out of range: %s %s %s %s", a, b, n_prior, n_non))
  m <- matrix(c(a, b, n_prior - a, n_non - b), 2)       # rows prior / non-prior, columns in / out
  f2 <- stats::fisher.test(m); fg <- stats::fisher.test(m, alternative = "greater")
  c(or = unname(f2$estimate), p_two_sided = f2$p.value, p_greater = fg$p.value)
}
ns_rate <- function(x, n) if (is.na(n) || n <= 0) NA_real_ else x / n
ns_med <- function(x) if (length(x)) as.numeric(stats::median(x)) else NA_real_
# Same-sign recurrence over networks (list of named sign vectors): per pair the number of networks with + and with -
ns_recurrence <- function(nets) {
  keys <- unique(unlist(lapply(nets, names)))
  if (!length(keys)) return(data.table(pk = character(0), n_pos = integer(0), n_neg = integer(0)))
  data.table(pk = keys, n_pos = rowSums(sapply(nets, function(n) keys %in% names(n)[n > 0]) |> matrix(nrow = length(keys))),
             n_neg = rowSums(sapply(nets, function(n) keys %in% names(n)[n < 0]) |> matrix(nrow = length(keys))))
}

# One labelled row of a columns.tsv table: every column NA except the ones given (a NOT-BUILT network, W561, etc.)
ns_na_row <- function(tab, ...) {
  cols <- ns_columns(tab); x <- as.list(setNames(rep(NA, length(cols)), cols)); v <- list(...)
  bad <- setdiff(names(v), cols); if (length(bad)) cleo_fail("E901", sprintf("ns_na_row: %s not in table %s", paste(bad, collapse = ","), tab))
  x[names(v)] <- v; as.data.table(x)
}
# enrichment = called rate of prior pairs / called rate of non-prior pairs is Inf when an arm calls prior pairs but no
# non-prior pair, NaN when it calls neither (or a universe margin is empty): say so in words
ns_enrichment_note <- function(in_prior, in_non, n_prior, n_non) {
  msg <- character(0)
  for (a in names(in_prior)) {
    p <- in_prior[[a]]; q <- in_non[[a]]
    w <- if (n_prior <= 0 || n_non <= 0) "NA (no prior or no non-prior pair in the universe)" else
      if (p == 0 && q == 0) "NaN (0 / 0: the arm calls no pair of this edge set)" else
      if (q == 0) "Inf (the arm calls prior pairs but no non-prior pair)" else ""
    if (nzchar(w)) msg <- c(msg, sprintf("enrichment_%s = %s", a, w))
  }
  paste(msg, collapse = "; ")
}
# join non-empty notes with "; " (NA when there is none, as before)
ns_note <- function(x) { x <- x[!is.na(x) & nzchar(x)]; if (length(x)) paste(x, collapse = "; ") else NA_character_ }
