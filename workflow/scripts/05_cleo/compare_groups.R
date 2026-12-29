# cleo_compare_groups — the comparisons of ONE grouping level (every comparison is
# computed once, the reports choose what to show; raw edge-set comparisons of the CALLED networks, never refits, never P cuts). Descriptive
# only: no formal test (module 11 is not in the workflow).
# DESIGN (grouping.py comparison_design, params$design; compare_views.R design_of): the groups are ORDERED (the
# Timepoint-0 reference first, then Timepoint, then Condition); a pair is compared only if cleo.comparisons.pairs
# keeps it (rule: the reference vs every group, a one-column level every pair, a multi-column level (replicate =
# Condition + Timepoint) pairs sharing a Condition OR a Timepoint), oriented A = the earlier group.
# Every kept and dropped pair is logged and listed with the reason (comparison_pairs.tsv).
# Outputs (README_comparisons.txt next to them explains every column):
#   comparisons_summary.tsv   every group's arms_summary.tsv (the 2 x 2) + group_sizes + group_order + pairs +
#                     arm_settings + within_group + the BETWEEN-GROUP rows of the kept pairs, per prior arm, fit, call
#                     and edge set (full | strict), each split into real-prior and other pairs. Group sizes differ
#                     (T2D 5 / 8 / 6, monocytes 1 / 3 / 3); every view uses ALL donors of each group (the pre-specified
#                     view; the size-matched subsampling view is removed, matching sizes to what came
#                     out bends the comparison) and the size-dependent views are LABELLED:
#     between_groups_headline  per-donor Jaccard (each donor of A vs each donor of B, single-sample networks; median /
#                     min / max) with the within-group medians of A and B as the yardstick: the size-fair number
#     single_per_donor   the same + medians over real-prior and other pairs
#     single_k<k>       SIZE-DEPENDENT: same sign in >= k single-sample networks (k = 1: the union; k = the smallest
#                     group size: all donors of the smallest group, k of n in bigger ones)
#     fused_average / fused_consensus   SIZE-DEPENDENT: the groups' average / consensus networks
#     metrics per pair: edges_A / edges_B, shared_same_sign, shared_opposite_sign (= SIGN FLIPS), A_only / B_only
#     (specific to one group), jaccard (same-sign shared / union)
#   between_group_edges.tsv.gz   LONG: per pair called in any group's view, per group and view (fused_average,
#                     fused_consensus, single_k<k>): called sign, strict A / strict B flags, pcor, lfdr (call, or 1 -
#                     saved P when not called: near-misses visible), q-value, prior-floor flag, consensus / single_k
#                     member counts per sign, real-prior flag, the cross-group pattern and sign flip
#   comparison_groups.tsv / comparison_pairs.tsv   the design
#   k_vs_rest_edges.tsv.gz / k_vs_rest_summary.tsv   k groups vs the rest, every subset size
#   donor_matrix.tsv / donor_recurrence.tsv.gz   donors of each group vs each other
#   README_comparisons.txt   every column of these files
# Every network is a called network of cleo_call_network (average, consensus, fused_<s> = the consensus members,
# single_<s>; a 1-sample group: ridge_<s> for all of them), per call of the run (fdr0.15; local_p p0.5 / p0.9 = the old
# P > cut sets exactly) and edge set (full | strict = the strict network: its own call in global_fdr).
source(file.path(snakemake@scriptdir, "cleo_common.R"))
source(file.path(snakemake@scriptdir, "compare_lib.R"))
source(file.path(snakemake@scriptdir, "compare_views.R"))
sm <- snakemake; cleo_open_log(sm)
invisible(Sys.setlocale("LC_COLLATE", "C"))
p <- sm@params
groups <- unlist(p$groups); priors <- unlist(p$priors); gs <- lapply(p$group_samples, unlist)[groups]
calls <- calls_of(sm); cf <- called_files(sm); single <- isTRUE(p$single_sample)
DS <- design_of(p$design, groups, gs); LV <- DS$level
CO <- do.call(rbind, lapply(calls, function(cl) data.frame(call = cl, edge_set = EDGE_SETS, stringsAsFactors = FALSE)))   # call x edge set
sizes <- sapply(gs, length); k_min <- min(sizes); ks <- unique(c(1L, k_min))
rp <- real_prior_keys(sm@input$real_prior)
pairs_ab <- lapply(which(DS$pairs$kept), function(i) c(DS$pairs$A[i], DS$pairs$B[i]))
cat(sprintf("Level %s | groups: %s | prior arms: %s | single_k view: k = %s (k = smallest group size %d, and 1)\n", LV,
            paste(sprintf("%s (n = %d)", groups, sizes), collapse = ", "), paste(priors, collapse = ", "), paste(ks, collapse = ", "), k_min))
design_print(DS)
if (!single) cat("NOTE   cleo.arms.single_sample is false: only the fused comparisons are made (size-dependent; no per-donor headline, no donor tables).\n")
cat("HEADLINE between groups = the per-donor Jaccard (size-fair). Every view uses ALL donors of each group; single_k / fused views depend on the group sizes (labelled).\n")

ge_f <- matrix(unlist(sm@input$group_edges), nrow = length(priors), dimnames = list(priors, groups))     # group-major input
st_f <- matrix(unlist(sm@input$strengths), nrow = length(priors), dimnames = list(priors, groups))
a_of <- sapply(groups, function(g) sapply(priors, function(pr) as.numeric(read_strength(st_f[pr, g])$a)))
if (is.null(dim(a_of))) a_of <- matrix(a_of, nrow = length(priors), dimnames = list(priors, groups))

L <- list(); ES <- "full"; add <- function(...) L[[length(L) + 1]] <<- lrow(..., edge_set = ES)
for (g in groups) add(g, "group_sizes", NA, "both", g, NA, "n_samples", sizes[[g]], paste(gs[[g]], collapse = ", "))
for (i in seq_len(nrow(DS$groups))) with(DS$groups[i], add(group, "group_order", NA, "both", group, NA, "order", order,
  sprintf("Timepoint %s; %s; reference %s; n = %d", timepoint, labels, if (is_reference) "yes (Timepoint 0 in every sample)" else "no", n_samples)))
for (i in seq_len(nrow(DS$pairs))) with(DS$pairs[i], add(paste(A, "vs", B), "pairs", NA, "both", "design", NA, "kept", as.numeric(kept),
  sprintf("%s; cleo.comparisons.pairs = %s", reason, DS$rule)))
for (pr in priors) for (g in groups) add(g, "arm_settings", pr, "both", "group", NA, "a", a_of[pr, g], "per-group prior strength")

PARTS <- c("all", "real_prior", "other")
part_of <- function(x, part) if (part == "all") x else if (part == "real_prior") x[names(x) %in% rp] else x[!names(x) %in% rp]
pair_metrics <- function(A, B) {   # one part: sizes, shared (same / opposite sign), A / B only, Jaccard (same-sign / union)
  sh <- intersect(names(A), names(B)); ss <- sh[A[sh] == B[sh]]; un <- length(union(names(A), names(B)))
  c(edges_A = length(A), edges_B = length(B), shared_same_sign = length(ss), shared_opposite_sign = length(sh) - length(ss),
    A_only = length(setdiff(names(A), names(B))), B_only = length(setdiff(names(B), names(A))), jaccard = if (un) length(ss) / un else NA)
}
msuffix <- function(part) if (part == "all") "" else paste0("_", part)
split_counts <- function(lab, pr, fit, nm, cc, A, B, detail) {
  for (part in PARTS) {
    m <- pair_metrics(part_of(A, part), part_of(B, part))
    for (i in seq_along(m)) add(lab, "between_groups", pr, fit, nm, cc, paste0(names(m)[i], msuffix(part)), m[[i]], detail)
  }
}

# ---- read every called network once: per prior arm, group and call -------------------------------------------------
# R[[pr]][[g]][[cc]] = list(avg, cons, mem (the consensus members fused_<s>; a 1-sample group: its ridge_<s>), sing
# (single_<s>, if single), bi = built-in prior pcor of the call (average), k = consensus k); each network = read_called()
# Every network may be a NOT-BUILT stub (CLEO-W561; fused donors, average / consensus,
# 1-sample groups' ridge_<s>, as single-sample ones before): read with allow_stub, then EXCLUDED and LABELLED below.
rd <- function(g, pr, fit, s, cc) { nm <- net_of(fit, s, sizes[[g]])
  read_called(called_path(cf, g, pr, nm, cc), cc, nm, allow_stub = TRUE) }
rd_sum <- function(g, pr, fit, cc) read_tsv_any(called_path(cf, g, pr, net_of(fit, gs[[g]][1], sizes[[g]]), cc, "summary.tsv"))
# perm_noprior calls: edge_type = the 6 pair types and edge_class (direct regulatory /
# indirect regulatory / conditional co-accessibility, perm_lib.R) on every row; strict_type = the direct-regulatory pair
# types (the same pairs as before). global_fdr / local_p: unchanged (edge_type TF-enhancer | enhancer-gene | other).
PERM_CMP <- any(vapply(calls, cleo_call_mode, "") == "perm_noprior")
if (PERM_CMP) source(file.path(snakemake@scriptdir, "perm_lib.R"))
pinfo_of <- function(d) { k <- pair_key(d)
  if (PERM_CMP) {
    et <- edge_type6(d$type_1, d$type_2)
    x <- data.table(pair = k, node_1 = d$node_1, node_2 = d$node_2, edge_type = et, edge_class = edge_class_of(et), real_prior = k %in% rp)
    x[, strict_type := edge_class == "direct_regulatory"]; setkey(x, pair); return(x)
  }
  x <- data.table(pair = k, node_1 = d$node_1, node_2 = d$node_2, edge_type = edge_type_of(d$type_1, d$type_2), real_prior = k %in% rp)
  x[, strict_type := edge_type != "other"]; setkey(x, pair); x }
# perm_noprior: every pair's q_perm of the view's network (pairs_q.tsv.gz); the fdrtool columns lfdr /
# lfdr_source / qval / p_nonnull_saved are dropped from between_group_edges (PERM_DROP below)
qall <- function(pr, g, cc, fit, keys) {
  d <- read_tsv_any(called_path(cf, g, pr, net_of(fit, gs[[g]][1], sizes[[g]]), cc, "pairs_q.tsv.gz"))
  unname(setNames(d$q_perm, pair_key(d))[keys])
}
PERM_DROP <- c("lfdr", "lfdr_source", "qval", "p_nonnull_saved")
PCOLS <- function(...) intersect(c(...), c("node_1", "node_2", "edge_type", if (PERM_CMP) "edge_class", "strict_type", "real_prior"))
se_all <- if (single) setNames(unlist(sm@input$sample_edges), unlist(lapply(groups, function(g) unlist(lapply(priors, function(pr) paste(g, pr, gs[[g]], sep = "|")))))) else character(0)
R <- list(); GE <- list(); PI <- list(); GSTUB <- list()
for (pr in priors) {
  R[[pr]] <- list(); GE[[pr]] <- list(); GSTUB[[pr]] <- list()
  for (g in groups) {
    GSTUB[[pr]][[g]] <- cleo_is_stub(ge_f[pr, g])          # no network of the group built (W561 group stub)
    if (GSTUB[[pr]][[g]]) {
      cat(sprintf("### CLEO WARNING W561 [%s, %s]: the group table is a NOT-BUILT stub (no fused / average / consensus / ridge network built): %s\n",
                  pr, g, sub("^# ", "", cleo_stub_line(ge_f[pr, g]))))
      GE[[pr]][g] <- list(NULL)
    } else {
      ge <- read_tsv_any(ge_f[pr, g]); keys <- pair_key(ge)
      if (!all(c("type_1", "type_2") %in% names(ge))) cleo_fail("E901", sprintf("%s %s: the group edge table has no type_1 / type_2 columns", g, pr))
      if (is.null(PI[[pr]])) {
        PI[[pr]] <- pinfo_of(ge)
      } else if (!setequal(keys, PI[[pr]]$pair)) cleo_fail("E501", sprintf("%s %s: the group edge table has other feature pairs than the first built group's", g, pr))
      GE[[pr]][[g]] <- ge[, pair := keys]
    }
    R[[pr]][[g]] <- lapply(setNames(calls, calls), function(cc) {
      x <- list(avg = rd(g, pr, "average", gs[[g]][1], cc), cons = rd(g, pr, "consensus", gs[[g]][1], cc),
                mem = lapply(setNames(gs[[g]], gs[[g]]), function(s) rd(g, pr, "fused", s, cc)),
                sing = if (single) lapply(setNames(gs[[g]], gs[[g]]), function(s) rd(g, pr, "single", s, cc)) else NULL)
      # NOT-BUILT fused networks: a stub average / consensus is a labelled view (NA, never 0 edges); a stub
      # member (fused_<s>) is EXCLUDED from the consensus member counts and named (mem_stub / mem_lab)
      x$avg_lab <- if (isTRUE(x$avg$stub)) stub_label(x$avg) else ""; x$cons_lab <- if (isTRUE(x$cons$stub)) stub_label(x$cons) else ""
      mst <- vapply(x$mem, function(r) isTRUE(r$stub), TRUE)
      x$mem_stub <- names(x$mem)[mst]; x$mem_lab <- vapply(x$mem[mst], stub_label, ""); x$mem <- x$mem[!mst]
      if (GSTUB[[pr]][[g]] && (!nzchar(x$avg_lab) || !nzchar(x$cons_lab) || length(x$mem)))
        cleo_fail("E561", sprintf("%s %s %s: the group table is a W561 stub but a called fused network is not", g, pr, cc))
      # NOT-BUILT single-sample networks (CLEO-W561 stub, prior floor): EXCLUDED from every single-sample view, LABELLED
      # (sing_stub = their samples, sing_lab = the reason); never counted as an empty network
      if (!is.null(x$sing)) {
        isst <- vapply(x$sing, function(r) isTRUE(r$stub), TRUE)
        x$sing_stub <- names(x$sing)[isst]; x$sing_lab <- vapply(x$sing[isst], stub_label, "")
        x$sing <- x$sing[!isst]
      }
      x$bi <- if (nzchar(x$avg_lab)) NA_real_ else as.numeric(rd_sum(g, pr, "average", cc)$builtin_prior_pcor[1])
      x$k <- if (nzchar(x$cons_lab)) NA_integer_ else if (sizes[[g]] >= 2) as.integer(rd_sum(g, pr, "consensus", cc)$k[1]) else 1L
      if (!is.null(GE[[pr]][[g]])) keys <- GE[[pr]][[g]]$pair else keys <- character(0)
      if (length(keys) && length(setdiff(unlist(lapply(c(list(x$avg$full, x$cons$full), lapply(x$mem, `[[`, "full"), lapply(x$sing, `[[`, "full")), names)), keys)))
        cleo_fail("E501", sprintf("%s %s %s: called pairs not in the group edge table", g, pr, cc))
      x
    })
  }
  if (is.null(PI[[pr]])) {                 # no built group table in this arm: the pair types from a built single-sample table
    ok <- se_all[vapply(strsplit(names(se_all), "|", fixed = TRUE), `[`, "", 2) == pr]
    ok <- ok[!vapply(ok, cleo_is_stub, TRUE)]
    PI[[pr]] <- if (length(ok)) pinfo_of(read_tsv_any(ok[[1]])) else
      setkey(data.table(pair = character(0), node_1 = character(0), node_2 = character(0), edge_type = character(0), real_prior = logical(0), strict_type = logical(0),
                        edge_class = if (PERM_CMP) character(0) else NULL), pair)
  }
}
# fused views NOT BUILT: label of a group's average / consensus view ("" = built)
fused_nb <- function(pr, g, v) { x <- R[[pr]][[g]][[calls[1]]]; if (v == "fused_average") x$avg_lab else x$cons_lab }
# single_k view: k = the smallest number of BUILT single-sample networks in a group (= the smallest group size unless a
# network was not built, W561); the stub donors are excluded, never counted as empty networks
n_built <- if (single) sapply(priors, function(pr) sapply(groups, function(g) length(R[[pr]][[g]][[calls[1]]]$sing))) else NULL
# a group with NO built single-sample network (every donor W561) has no single-sample view at all: it is labelled
# not-built in every single-sample row (value NA, called NA), never counted as 0 edges, and does not set k
k_single <- if (single) { nb <- as.integer(n_built); if (any(nb > 0)) min(nb[nb > 0]) else 1L } else k_min
none_built <- function(pr, g) single && length(R[[pr]][[g]][[calls[1]]]$sing) == 0L
nb_label <- function(pr, g) sprintf("%s: every single-sample network of %s (%s) NOT BUILT (CLEO-W561 prior floor): no single-sample view, NOT 0 edges",
                                    CLEO_STUB_STATUS, g, paste(R[[pr]][[g]][[calls[1]]]$sing_stub, collapse = ", "))
ks <- unique(c(1L, k_single))
stub_note <- function(pr, g) { x <- R[[pr]][[g]][[calls[1]]]
  paste0(if (!length(x$sing_stub)) "" else sprintf("; %s: %d donor(s) NOT BUILT, EXCLUDED (CLEO-W561 prior floor, %s): %s", g, length(x$sing_stub), CLEO_STUB_STATUS,
                                                   paste(x$sing_stub, collapse = ", ")),
         fused_note(pr, g)) }
# fused per-sample networks NOT BUILT (excluded from the group's average / consensus), or no fused view at all
fused_note <- function(pr, g) { x <- R[[pr]][[g]][[calls[1]]]
  if (nzchar(x$avg_lab) && nzchar(x$cons_lab)) return(sprintf("; %s: fused average and consensus NOT BUILT (CLEO-W561 prior floor, %s)", g, CLEO_STUB_STATUS))
  paste0(if (length(x$mem_stub) && sizes[[g]] >= 2) sprintf("; %s: fused donor(s) NOT BUILT, EXCLUDED from the average and consensus (CLEO-W561 prior floor, %s): %s",
                                                           g, CLEO_STUB_STATUS, paste(x$mem_stub, collapse = ", ")) else "",
         if (nzchar(x$cons_lab)) sprintf("; %s: fused consensus NOT BUILT (%s)", g, x$cons_lab) else "") }
for (pr in priors) for (g in groups) { x <- R[[pr]][[g]][[calls[1]]]
  for (i in seq_along(x$mem_stub)) cat(sprintf("### CLEO WARNING W561 [%s, %s]: fused per-sample network of %s NOT BUILT -> excluded from the consensus member counts and labelled: %s\n",
                                               pr, g, x$mem_stub[i], x$mem_lab[i]))
  for (v in c("fused_average", "fused_consensus")) if (nzchar(fused_nb(pr, g, v)))
    cat(sprintf("### CLEO WARNING W561 [%s, %s]: the %s view is NOT BUILT -> NA, labelled, never 0 edges: %s\n", pr, g, v, fused_nb(pr, g, v))) }
any_stub <- single && any(unlist(lapply(priors, function(pr) lapply(groups, function(g) length(R[[pr]][[g]][[calls[1]]]$sing_stub)))) > 0)
if (any_stub) {
  for (pr in priors) for (g in groups) { x <- R[[pr]][[g]][[calls[1]]]
    for (i in seq_along(x$sing_stub)) cat(sprintf("### CLEO WARNING W561 [%s, %s]: single-sample network of %s NOT BUILT -> excluded from every single-sample view and labelled: %s\n",
                                                  pr, g, x$sing_stub[i], x$sing_lab[i])) }
  cat(sprintf("single_k view: k = %d (the smallest number of BUILT single-sample networks of a group; smallest group size %d)\n", k_single, k_min))
}
vset <- function(pr, g, cc, view, es) {             # named sign vector of one view
  x <- R[[pr]][[g]][[cc]]
  switch(view, fused_average = x$avg[[es]], fused_consensus = x$cons[[es]],
         single = consensus_k(lapply(x$sing, `[[`, es), k_single))
}

# ---- between-group summary rows (kept pairs only) -------------------------------------------------------------------
for (pr in priors) for (ci in seq_len(nrow(CO))) {
  cc <- CO$call[ci]; ES <- CO$edge_set[ci]
  sing <- if (single) lapply(setNames(groups, groups), function(g) lapply(R[[pr]][[g]][[cc]]$sing, `[[`, ES)) else NULL
  wmed <- list()
  if (single) for (g in groups) {          # within-group donor pairs: the yardstick for between-group Jaccards
    nb <- length(sing[[g]])
    js <- if (nb >= 2) combn(seq_len(nb), 2, function(ij) overlap(sing[[g]][[ij[1]]], sing[[g]][[ij[2]]])[["jaccard"]]) else numeric(0)
    for (f in c("median", "min", "max")) add(g, "within_group", pr, "single", "single_per_donor", cc, paste0("jaccard_", f),
                                             if (length(js)) get(f)(js) else NA,
                                             paste0(if (length(js)) sprintf("%d donor pairs", length(js)) else if (sizes[[g]] >= 2) "fewer than 2 built single-sample networks: no pair" else "1 sample: no pair",
                                                    stub_note(pr, g)))
    wmed[[g]] <- if (length(js)) stats::median(js) else NA_real_
  }
  for (ab in pairs_ab) {
    A <- ab[1]; B <- ab[2]; lab <- paste(A, "vs", B)
    det <- sprintf("n %s = %d, n %s = %d; a %s = %g, a %s = %g; Timepoint %s = %s, %s = %s%s%s", A, sizes[[A]], B, sizes[[B]], A, a_of[pr, A], B, a_of[pr, B],
                   A, DS$tp[[A]], B, DS$tp[[B]], if (single) stub_note(pr, A) else "", if (single) stub_note(pr, B) else "")
    agg <- function(f, v) if (length(v) && !all(is.na(v))) get(f)(v) else NA_real_      # no built donor pair: NA (labelled in det)
    if (single) {
      js <- outer(seq_along(sing[[A]]), seq_along(sing[[B]]), Vectorize(function(i, j) overlap(sing[[A]][[i]], sing[[B]][[j]])[["jaccard"]]))
      hd <- sprintf("HEADLINE (size-fair): each donor of %s vs each donor of %s, %d donor pairs; %s", A, B, length(js), det)
      for (f in c("median", "min", "max")) add(lab, "between_groups_headline", pr, "single", "single_per_donor", cc, paste0("jaccard_", f), agg(f, js), hd)
      for (g in ab) add(lab, "between_groups_headline", pr, "single", "single_per_donor", cc, paste0("within_", if (g == A) "A" else "B", "_jaccard_median"),
                        wmed[[g]], if (sizes[[g]] >= 2) sprintf("yardstick: donor pairs within %s", g) else sprintf("%s has 1 sample: no within-group pair", g))
      for (f in c("median", "min", "max")) add(lab, "between_groups", pr, "single", "single_per_donor", cc, paste0("jaccard_", f), agg(f, js),
                                               paste("size-fair (the headline);", det))
      for (part in c("real_prior", "other")) {
        sel <- function(x) if (part == "real_prior") x[names(x) %in% rp] else x[!names(x) %in% rp]
        jp <- outer(seq_along(sing[[A]]), seq_along(sing[[B]]), Vectorize(function(i, j) overlap(sel(sing[[A]][[i]]), sel(sing[[B]][[j]]))[["jaccard"]]))
        add(lab, "between_groups", pr, "single", "single_per_donor", cc, paste0("jaccard_median_", part), agg("median", jp),
            paste("size-fair (the headline);", det))
      }
      nbg <- Filter(function(g) none_built(pr, g), ab)
      for (k in ks) {
        kd <- paste(if (k == 1) "SIZE-DEPENDENT: k = 1 is the union of each group's donors (grows with the group size);"
                    else sprintf("SIZE-DEPENDENT: k = %d is all %sdonors of the smallest group but %d of n in bigger ones;", k,
                                 if (k_single < k_min) "BUILT " else "", k), det)
        if (length(nbg)) {             # a group without any built single-sample network: NA rows, labelled
          lbl <- paste(vapply(nbg, function(g) nb_label(pr, g), ""), collapse = " | ")
          for (part in PARTS) for (mn in c("edges_A", "edges_B", "shared_same_sign", "shared_opposite_sign", "A_only", "B_only", "jaccard"))
            add(lab, "between_groups", pr, "single", paste0("single_k", k), cc, paste0(mn, msuffix(part)), NA, paste(lbl, kd, sep = "; "))
        } else split_counts(lab, pr, "single", paste0("single_k", k), cc, consensus_k(sing[[A]], k), consensus_k(sing[[B]], k), kd)
      }
    }
    for (v in c("fused_average", "fused_consensus")) {
      vd <- paste(if (v == "fused_average") "SIZE-DEPENDENT: fused averages (more donors average out more noise);" else
                    "SIZE-DEPENDENT: consensus networks (cleo.consensus_min_samples; a 1-sample group: its only network);", det)
      nbl <- vapply(ab, function(g) fused_nb(pr, g, v), "")
      if (any(nzchar(nbl))) {          # a NOT-BUILT view (W561): NA rows, labelled, never 0 edges
        for (part in PARTS) for (mn in c("edges_A", "edges_B", "shared_same_sign", "shared_opposite_sign", "A_only", "B_only", "jaccard"))
          add(lab, "between_groups", pr, "fused", v, cc, paste0(mn, msuffix(part)), NA, paste(paste(nbl[nzchar(nbl)], collapse = " | "), vd, sep = "; "))
      } else split_counts(lab, pr, "fused", v, cc, vset(pr, A, cc, v, ES), vset(pr, B, cc, v, ES), vd)
    }
  }
}
ES <- "full"

# ---- between_group_edges.tsv.gz (long) -------------------------------------------------------------------------------
VIEWS <- c("fused_average", "fused_consensus", if (single) "single")
vname <- function(v) if (v == "single") paste0("single_k", k_single) else v
lget <- function(v, k) unname(v[k])                              # named vector lookup (NA where absent)
dcol <- function(d, col, k) if (nrow(d) && col %in% names(d)) d[[col]][match(k, pair_key(d))] else rep(NA_real_, length(k))
edge_rows <- list()
for (pr in priors) for (cc in calls) {
  keys <- sort(unique(unlist(lapply(groups, function(g) unlist(lapply(VIEWS, function(v) names(vset(pr, g, cc, v, "full"))))))), method = "radix")
  if (!length(keys)) next
  pk <- PI[[pr]][J(keys)]
  per <- list()
  for (g in groups) {
    x <- R[[pr]][[g]][[cc]]; ge <- GE[[pr]][[g]]; G1 <- sizes[[g]] == 1
    if (is.null(ge)) { pc_avg <- p_avg <- rep(NA_real_, length(keys)) } else {        # a group stub (W561): no pcor / P
      m <- match(keys, ge$pair)
      pc_avg <- if (G1) ge[[paste0("pcor_", gs[[g]][1])]][m] else ge$pcor_average[m]
      p_avg <- if (PERM_CMP) rep(NA_real_, length(keys)) else if (G1) ge[[paste0("p_nonnull_", gs[[g]][1])]][m] else if ("p_nonnull_average_raw" %in% names(ge)) ge$p_nonnull_average_raw[m] else ge$p_nonnull_average[m]
    }
    for (v in VIEWS) {
      full <- vset(pr, g, cc, v, "full"); strict <- vset(pr, g, cc, v, "strict")
      called <- lget(full, keys); called[is.na(called)] <- 0
      sb <- lget(strict, keys); sb[is.na(sb)] <- 0
      nbv <- v == "single" && none_built(pr, g)          # no built single-sample network: NA, never "not called"
      nbf <- v != "single" && nzchar(fused_nb(pr, g, v))  # a NOT-BUILT fused view (W561): the same
      if (nbv || nbf) { called[] <- NA_real_; sb[] <- NA_real_ }
      d <- switch(v, fused_average = x$avg$d, fused_consensus = x$cons$d, single = data.table())
      lf <- dcol(d, "lfdr", keys); qv <- dcol(d, "qval", keys)
      src <- ifelse(called != 0 & !is.na(lf), "call", NA_character_)
      # not-called pairs: 1 - the saved P of the view's own network (average; and a 1-sample group's consensus view, which
      # IS ridge_<s> with its own saved P); lfdr_source says which
      z <- which(called == 0)                              # (NA = not built: no saved P either)
      if (v == "fused_average" || (v == "fused_consensus" && G1)) { src[z] <- "saved_P"; lf[z] <- 1 - p_avg[z] }
      else lf[z] <- NA_real_
      qv[z] <- NA_real_
      mem <- if (v == "fused_consensus") x$mem else if (v == "single") x$sing else NULL
      cnt <- function(es, sg) if (is.null(mem) || !length(mem)) NA_integer_ else as.integer(rowSums(matrix(sapply(mem, function(n) { s <- lget(n[[es]], keys); !is.na(s) & s == sg }), nrow = length(keys))))
      per[[length(per) + 1]] <- data.table(
        level = LV, prior_arm = pr, call = cc, pair = keys, group = g, group_order = DS$ord[[g]], timepoint = DS$tp[[g]],
        is_reference = DS$ref[[g]], n_samples = sizes[[g]], view = vname(v),
        network = if (v == "single") paste0("single_k", k_single, " of ", if (length(x$sing)) paste0(if (G1) "ridge_" else "single_", names(x$sing), collapse = ",") else "none",
                                            if (length(x$sing_stub)) paste0(" (NOT BUILT, excluded, W561: ", paste(x$sing_stub, collapse = ","), ")") else "",
                                            if (nbv) paste0(" [", CLEO_STUB_STATUS, ": no single-sample view, called = NA]") else "")
                  else paste0(net_of(if (v == "fused_average") "average" else "consensus", gs[[g]][1], sizes[[g]]),
                              if (nbf) paste0(" [", CLEO_STUB_STATUS, ": NOT BUILT, called = NA]") else
                              if (length(x$mem_stub) && !G1) paste0(" (NOT BUILT, excluded, W561: ", paste(x$mem_stub, collapse = ","), ")") else ""),
        called = as.integer(called), strict_A = called != 0 & pk$strict_type, strict_B = sb != 0,   # NA when not built
        pcor = if (v == "single") NA_real_ else pc_avg, lfdr = lf, lfdr_source = src, qval = qv,
        q_perm = if (PERM_CMP && v != "single") qall(pr, g, cc, if (v == "fused_average") "average" else "consensus", keys) else NA_real_,
        p_nonnull_saved = if (v == "fused_average") p_avg else NA_real_,
        below_prior_floor = if (v == "single" || G1) NA else if (PERM_CMP) pk$real_prior & abs(pc_avg) <= x$bi else abs(pc_avg) <= x$bi,   # perm: the floor acts on prior pairs only
        k = if (v == "fused_consensus") x$k else if (v == "single") k_single else NA_integer_,
        n_members = if (is.null(mem)) NA_integer_ else length(mem),
        n_members_pos = cnt("full", 1), n_members_neg = cnt("full", -1), n_members_strict_pos = cnt("strict", 1), n_members_strict_neg = cnt("strict", -1))
    }
  }
  d <- rbindlist(per)
  # across the level's groups, per pair and view: pattern (design order), strict pattern, groups called, sign flip
  # a group without any built single-sample network shows "NB" (not built) in the patterns and is not counted
  nbc <- function(s) ifelse(is.na(s), "NB", s)
  d[, `:=`(pattern = paste(sprintf("%s:%s", group, nbc(sign_chr(called))), collapse = "|"),
           pattern_strict = paste(sprintf("%s:%s", group, nbc(sign_chr(ifelse(strict_B, called, 0L)))), collapse = "|"),
           n_groups_called = sum(called != 0, na.rm = TRUE), sign_flip = any(called > 0, na.rm = TRUE) && any(called < 0, na.rm = TRUE)), by = .(pair, view)]
  d <- cbind(d, pk[match(d$pair, pk$pair), .SD, .SDcols = PCOLS("node_1", "node_2", "edge_type", "edge_class", "strict_type", "real_prior")])
  edge_rows[[length(edge_rows) + 1]] <- d
}
ed <- if (length(edge_rows)) rbindlist(edge_rows) else NULL
if (!is.null(ed)) ed[, (if (PERM_CMP) PERM_DROP else "q_perm") := NULL]     # perm: q_perm only; other modes: unchanged columns
if (!is.null(ed)) {
  setorderv(ed, c("prior_arm", "call", "node_1", "node_2", "view", "group_order"))
  ed[, pair := NULL]
  setcolorder(ed, c("level", "prior_arm", "call", "node_1", "node_2", "edge_type", if (PERM_CMP) "edge_class", "strict_type", "real_prior", "view", "group_order",
                    "group", "timepoint", "is_reference", "n_samples", "network", "called", "strict_A", "strict_B"))
  for (v in unique(ed$view)) for (pr in priors) {
    e1 <- ed[view == v & prior_arm == pr & call == calls[1] & group_order == 1]
    cat(sprintf("EDGES  [%s, %s, %s]: %d pairs called in >= 1 group; sign flips across groups %d\n", pr, calls[1], v, nrow(e1), sum(e1$sign_flip)))
  }
}

# ---- k groups vs the rest ---------------------------------------------------------------------------------------------
KE <- list(); KS <- list()
if (DS$kvr && length(groups) >= 2) for (pr in priors) for (ci in seq_len(nrow(CO))) for (v in c("fused_average", "fused_consensus")) {
  cc <- CO$call[ci]; es <- CO$edge_set[ci]
  # a group whose view is NOT BUILT (W561) is left out (never "absent" = 0) and named in groups_not_built
  gnb <- Filter(function(g) nzchar(fused_nb(pr, g, v)), groups); gk <- setdiff(groups, gnb)
  if (length(gnb)) cat(sprintf("K-VS-REST [%s, %s, %s, %s]: group(s) %s NOT BUILT (W561) -> left out, k-vs-rest over %d group(s)\n", pr, cc, es, v,
                               paste(gnb, collapse = ", "), length(gk)))
  if (length(gk) < 2) next
  sets <- lapply(setNames(gk, gk), function(g) vset(pr, g, cc, v, es))
  keys <- sort(unique(unlist(lapply(sets, names))), method = "radix")
  M <- matrix(0, length(keys), length(gk), dimnames = list(keys, gk))
  for (g in gk) { s <- lget(sets[[g]], keys); M[, g] <- ifelse(is.na(s), 0, s) }
  base <- data.table(level = LV, prior_arm = pr, call = cc, edge_set = es, view = v)
  kv <- kvr_tables(M, gk, DS$tp, base, PI[[pr]][J(keys), .SD, .SDcols = PCOLS("node_1", "node_2", "edge_type", "edge_class", "real_prior")], sizes[gk])
  if (length(gnb)) { lb <- sprintf("%s: %s", CLEO_STUB_STATUS, paste(gnb, collapse = ","))
    kv$edges[, groups_not_built := lb]; kv$summary[, groups_not_built := lb] }
  KE[[length(KE) + 1]] <- kv$edges; KS[[length(KS) + 1]] <- kv$summary
  s <- kv$summary[row_type == "subset" & n_same_sign > 0]
  cat(sprintf("K-VS-REST [%s, %s, %s, %s]: %d pairs called in >= 1 group; specific to a subset (same sign) %d; sign flips %d; shared by all groups %d%s\n",
              pr, cc, es, v, nrow(kv$edges), sum(kv$edges$class == "specific_same_sign"), sum(grepl("sign_flip", kv$edges$class)),
              sum(kv$edges$class == "all_groups_same_sign"), if (nrow(s)) paste0(" | ", paste(sprintf("{%s} %d", s$subset, s$n_same_sign), collapse = ", ")) else ""))
}
kvr_why <- if (!DS$kvr) sprintf("k-vs-rest is switched off for level %s (cleo.comparisons.k_vs_rest)", LV) else
  if (length(groups) < 2) sprintf("level %s has %d group: no subset to compare", LV, length(groups)) else
  sprintf("no pair is called in any group's fused average or consensus network of level %s%s", LV,
          if (any(unlist(lapply(priors, function(pr) lapply(groups, function(g) nzchar(fused_nb(pr, g, "fused_average")) || nzchar(fused_nb(pr, g, "fused_consensus")))))))
            sprintf(" (groups whose fused view is NOT BUILT, %s / CLEO-W561, are left out; fewer than 2 built groups: no k-vs-rest)", CLEO_STUB_STATUS) else "")

# ---- donors of each group vs each other -------------------------------------------------------------------------------
DM <- list(); DR <- list()
if (single) for (pr in priors) for (ci in seq_len(nrow(CO))) for (g in groups) {
  cc <- CO$call[ci]; es <- CO$edge_set[ci]
  base <- data.table(level = LV, group = g, timepoint = DS$tp[[g]], n_samples = sizes[[g]], prior_arm = pr, call = cc, edge_set = es)
  x <- R[[pr]][[g]][[cc]]
  dt <- donor_tables(lapply(x$sing, `[[`, es), base, PI[[pr]], setNames(x$sing_lab, x$sing_stub), gs[[g]])
  DM[[length(DM) + 1]] <- dt$matrix; if (!is.null(dt$recurrence)) DR[[length(DR) + 1]] <- dt$recurrence
}

# ---- write --------------------------------------------------------------------------------------------------------
out <- rbindlist(c(lapply(unlist(sm@input$arms), function(f) fread(f, sep = "\t", na.strings = "NA")), list(rbindlist(L))), use.names = TRUE)
cat(sprintf("comparisons summary: %d rows | sections: %s\n", nrow(out), paste(unique(out$section), collapse = ", ")))
cat(sprintf("HEADLINE (size-fair) between-group per-donor Jaccard, call %s, full networks:\n", calls[1]))
print(out[section == "between_groups_headline" & call == calls[1] & edge_set == "full"], digits = 4)
cat("Other between-group views (single_k / fused_average / fused_consensus are SIZE-DEPENDENT):\n")
print(out[section == "between_groups" & call == calls[1] & edge_set == "full" & metric %in% c("edges_A", "edges_B", "shared_same_sign", "shared_opposite_sign", "jaccard")], digits = 4)
fwrite(out, sm@output$summary, sep = "\t", na = "NA")
# 0 rows: cleo_write_table writes "# CLEO: this step ran; 0 rows passed (...)" + the header
cleo_write_table(if (!is.null(ed)) ed else data.table(level = character(0), prior_arm = character(0), call = character(0), node_1 = character(0), node_2 = character(0)),
                 sm@output$edges, sprintf("no pair is called in any group's fused average, consensus%s network of level %s, in any prior arm or call (%s)",
                                         if (single) sprintf(" or single_k%d", k_single) else "", LV, paste(calls, collapse = ", ")), sep = "\t", na = "NA")
fwrite(DS$groups[, .(level = LV, order, group, timepoint, timepoint_min, condition, labels, is_reference, n_samples, samples)], sm@output$groups, sep = "\t", na = "NA")
fwrite(DS$pairs[, .(level = LV, A, B, kept, reason, pair_rule = DS$rule)], sm@output$pairs, sep = "\t", na = "NA")
cleo_write_table(if (length(KE)) rbindlist(KE, fill = TRUE) else data.table(level = character(0), prior_arm = character(0), node_1 = character(0)),
                 sm@output$kvr_edges, kvr_why, sep = "\t", na = "NA")
cleo_write_table(if (length(KS)) rbindlist(KS, fill = TRUE) else data.table(level = character(0), prior_arm = character(0), row_type = character(0)),
                 sm@output$kvr_summary, kvr_why, sep = "\t", na = "NA")
cleo_write_table(if (length(DM)) rbindlist(DM) else data.table(level = character(0), group = character(0), sample_i = character(0)),
                 sm@output$donor_matrix, "cleo.arms.single_sample is false: no single-sample networks to compare", sep = "\t", na = "NA")
cleo_write_table(if (length(DR)) rbindlist(DR) else data.table(level = character(0), group = character(0), node_1 = character(0)),
                 sm@output$donor_recurrence, if (single) sprintf("no pair is called in any single-sample network of level %s", LV) else
                   "cleo.arms.single_sample is false: no single-sample networks to compare", sep = "\t", na = "NA")
writeLines(COMPARE_README, sm@output$readme)
cat("Calls in between_group_edges.tsv.gz: +1 / -1 = called with that sign, 0 = not called (README_comparisons.txt explains every column).\n")
cleo_log_done(sm)
