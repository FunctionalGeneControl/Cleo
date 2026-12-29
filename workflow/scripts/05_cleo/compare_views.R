# Helpers of compare_groups.R for the comparison DESIGN and the per-edge views. Raw edge-set comparisons of the CALLED networks: nothing
# is refitted or recalled here.
#   design_of()        the level's design from grouping.py comparison_design() (params$design): group ORDER (reference
#                      first, then Timepoint, then Condition), Timepoint labels, the Timepoint-0 reference,
#                      the pairs kept / dropped by cleo.comparisons.pairs with the reason, k-vs-rest on
#                      / off
#   kvr_tables()       k groups vs the rest: every edge's subset S = the groups that call it; same sign
#                      in all of S -> specific to S (k = |S| < n) or shared by all; mixed signs -> a sign flip pattern
#   donor_tables()     donor x donor matrix and per-edge recurrence inside a group
#   edge_type_of()     TF-enhancer | enhancer-gene | other (the rule of call_lib.R call_edge_types)
#   COMPARE_README     the column guide written next to the tables (README_comparisons.txt)

design_of <- function(dp, groups, gs) {
  if (is.null(dp) || is.null(dp$group)) cleo_fail("E901", "params$design is missing (grouping.py comparison_design)")
  u <- function(x, f) f(unlist(x))
  g <- data.table(group = u(dp$group, as.character), order = u(dp$group_order, as.integer),
                  timepoint = u(dp$group_timepoint, as.character), timepoint_min = u(dp$group_timepoint_min, as.numeric),
                  condition = u(dp$group_condition, as.character), labels = u(dp$group_labels, as.character),
                  is_reference = u(dp$group_is_reference, as.logical), n_samples = u(dp$group_n_samples, as.integer),
                  samples = u(dp$group_samples, as.character))
  if (!identical(g$group, groups))
    cleo_fail("E901", sprintf("design groups (%s) differ from the rule's groups (%s)", paste(g$group, collapse = ", "), paste(groups, collapse = ", ")))
  if (!identical(g$n_samples, unname(sapply(gs, length))))
    cleo_fail("E901", "design group sizes differ from params$group_samples")
  pr <- data.table(A = u(dp$pair_a, as.character), B = u(dp$pair_b, as.character), kept = u(dp$pair_kept, as.logical),
                   reason = u(dp$pair_reason, as.character))
  if (nrow(pr) != choose(length(groups), 2)) cleo_fail("E901", sprintf("design lists %d pairs for %d groups", nrow(pr), length(groups)))
  list(level = as.character(dp$level), columns = u(dp$columns, as.character), multi = isTRUE(dp$multi_column),
       rule = as.character(dp$pair_rule), kvr = isTRUE(dp$k_vs_rest), groups = g, pairs = pr,
       tp = setNames(g$timepoint, g$group), ord = setNames(g$order, g$group), ref = setNames(g$is_reference, g$group),
       reference = g$group[g$is_reference])
}

design_print <- function(DS) {
  cat(sprintf("DESIGN level %s (columns %s): groups in order (reference first, then Timepoint, then Condition): %s\n", DS$level,
              paste(DS$columns, collapse = ", "),
              paste(sprintf("%d %s (Timepoint %s, n = %d%s)", DS$groups$order, DS$groups$group, DS$groups$timepoint, DS$groups$n_samples,
                            ifelse(DS$groups$is_reference, ", REFERENCE", "")), collapse = " | ")))
  cat(sprintf("DESIGN pairs: cleo.comparisons.pairs = %s; k-vs-rest: %s\n", DS$rule, if (DS$kvr) "on" else "off (cleo.comparisons.k_vs_rest)"))
  if (!length(DS$reference)) cat("NOTE   no group of this level has Timepoint 0 in every sample: no reference group\n")
  for (i in seq_len(nrow(DS$pairs)))
    cat(sprintf("PAIR   %s %s vs %s: %s\n", if (DS$pairs$kept[i]) "kept   " else "DROPPED", DS$pairs$A[i], DS$pairs$B[i], DS$pairs$reason[i]))
}

edge_type_of <- function(t1, t2) {
  enh1 <- t1 == "Enhancer"; enh2 <- t2 == "Enhancer"; other <- ifelse(enh1, t2, t1); one <- xor(enh1, enh2)
  ifelse(one & other == "TF", "TF-enhancer", ifelse(one & other == "HVG", "enhancer-gene", "other"))
}

sign_chr <- function(x) ifelse(x > 0, "+", ifelse(x < 0, "-", "0"))
# M: keys x groups matrix of -1 / 0 / +1 (columns in design order) -> "g1:+|g2:0|g3:-"
pattern_of <- function(M, groups) {
  if (!nrow(M)) return(character(0))
  do.call(paste, c(lapply(seq_along(groups), function(j) paste0(groups[j], ":", sign_chr(M[, j]))), sep = "|"))
}

# ---- k groups vs the rest ----------------------------------------------------------------
# M: keys x groups (design order) of -1 / 0 / +1 called signs of one view (fused_average or fused_consensus), one prior
# arm, call and edge set. Every edge called in >= 1 group has ONE subset S (the groups calling it):
#   specific_same_sign   |S| < n, the same sign in every group of S  (= "called in S, absent from every other group")
#   specific_sign_flip   |S| < n, both signs inside S
#   all_groups_same_sign / all_groups_sign_flip   S = every group
# Summary: one row per subset S of size 1..n-1 (all 2^n - 2 subsets listed, zeros included, while n <= KVR_MAX_ENUM;
# above that only the subsets seen), one row for S = all groups, and one row per sign-flip pattern seen.
KVR_MAX_ENUM <- 12L
kvr_tables <- function(M, groups, tp, base, info, nsz = setNames(rep(NA_integer_, length(groups)), groups)) {
  n <- length(groups)
  called <- M != 0; nc <- rowSums(called); keep <- nc > 0
  M <- M[keep, , drop = FALSE]; called <- called[keep, , drop = FALSE]; nc <- nc[keep]; info <- info[keep]
  sub_of <- function(x) paste(groups[x], collapse = ",")
  subset <- if (nrow(M)) apply(called, 1, sub_of) else character(0)
  rest <- if (nrow(M)) apply(!called, 1, sub_of) else character(0)
  npos <- rowSums(M > 0); nneg <- rowSums(M < 0); same <- npos == 0 | nneg == 0
  cls <- ifelse(nc == n, ifelse(same, "all_groups_same_sign", "all_groups_sign_flip"), ifelse(same, "specific_same_sign", "specific_sign_flip"))
  tps <- if (nrow(M)) apply(called, 1, function(x) paste(tp[groups[x]], collapse = ",")) else character(0)
  nss <- if (nrow(M)) apply(called, 1, function(x) paste(nsz[groups[x]], collapse = ",")) else character(0)
  ed <- cbind(base[rep(1L, nrow(M))], info,
              data.table(k = as.integer(nc), n_groups = n, subset = subset, rest = rest, subset_timepoints = tps, subset_n_samples = nss,
                         sign = ifelse(same, ifelse(npos > 0, 1L, -1L), NA_integer_), pattern = pattern_of(M, groups), class = cls))
  subsets <- if (n <= KVR_MAX_ENUM && n >= 2) unlist(lapply(seq_len(n - 1), function(k) combn(n, k, function(ix) sub_of(seq_len(n) %in% ix), simplify = TRUE)))
             else unique(subset[nc < n])
  allg <- sub_of(rep(TRUE, n))
  srow <- function(S, type) {
    ix <- groups %in% strsplit(S, ",", fixed = TRUE)[[1]]; hit <- subset == S
    data.table(row_type = type, k = sum(ix), n_groups = n, subset = S, rest = sub_of(!ix), subset_timepoints = paste(tp[groups[ix]], collapse = ","),
               subset_n_samples = paste(nsz[groups[ix]], collapse = ","),
               n_same_sign = sum(hit & same), n_same_sign_pos = sum(hit & same & npos > 0), n_same_sign_neg = sum(hit & same & nneg > 0),
               n_sign_flip = sum(hit & !same), pattern = NA_character_, n_edges = sum(hit))
  }
  sm <- rbindlist(c(lapply(subsets, srow, type = "subset"), if (n >= 1) list(srow(allg, "all_groups"))))
  fl <- ed[!same, .N, by = .(pattern, subset, k)]
  if (nrow(fl)) sm <- rbind(sm, data.table(row_type = "sign_flip_pattern", k = fl$k, n_groups = n, subset = fl$subset,
                                          rest = sapply(fl$subset, function(S) sub_of(!groups %in% strsplit(S, ",", fixed = TRUE)[[1]])),
                                          subset_timepoints = sapply(fl$subset, function(S) paste(tp[groups[groups %in% strsplit(S, ",", fixed = TRUE)[[1]]]], collapse = ",")),
                                          subset_n_samples = sapply(fl$subset, function(S) paste(nsz[groups[groups %in% strsplit(S, ",", fixed = TRUE)[[1]]]], collapse = ",")),
                                          n_same_sign = NA_integer_, n_same_sign_pos = NA_integer_, n_same_sign_neg = NA_integer_,
                                          n_sign_flip = NA_integer_, pattern = fl$pattern, n_edges = fl$N))
  sm[, enumerated := n <= KVR_MAX_ENUM]
  list(edges = ed, summary = cbind(base[rep(1L, nrow(sm))], sm))
}

# ---- donors of one group ---------------------------------------------------------------------------------
# sets: named list (sample -> named sign vector of its CALLED single-sample network), BUILT networks only. Matrix: every
# ordered pair (i, j) of all_samples, diagonal included; recurrence: every edge called in >= 1 built donor with the
# donors of each sign. stubs: named labels (sample -> "not_built_prior_floor: ...") of the donors whose single-sample
# network was NOT BUILT (CLEO-W561): their matrix rows are kept with NA counts and status = that label (never counted as
# an empty network); the recurrence is over the built donors and names the excluded ones (donors_not_built).
donor_tables <- function(sets, base, pinfo, stubs = setNames(character(0), character(0)), all_samples = names(sets)) {
  smps <- names(sets)
  one <- function(i, j) {
    if (!i %in% smps || !j %in% smps)
      return(data.table(sample_i = i, sample_j = j, n_i = NA_integer_, n_j = NA_integer_, shared = NA_integer_, shared_same_sign = NA_integer_,
                        sign_flips = NA_integer_, i_only = NA_integer_, j_only = NA_integer_, jaccard = NA_real_,
                        status = paste(unique(c(stubs[intersect(c(i, j), names(stubs))])), collapse = " | ")))
    a <- sets[[i]]; b <- sets[[j]]; sh <- intersect(names(a), names(b)); ss <- sum(a[sh] == b[sh]); un <- length(union(names(a), names(b)))
    data.table(sample_i = i, sample_j = j, n_i = length(a), n_j = length(b), shared = length(sh), shared_same_sign = ss,
               sign_flips = length(sh) - ss, i_only = length(setdiff(names(a), names(b))), j_only = length(setdiff(names(b), names(a))),
               jaccard = if (un) ss / un else NA_real_, status = "ok")
  }
  mx <- rbindlist(lapply(all_samples, function(i) rbindlist(lapply(all_samples, function(j) one(i, j)))))
  mx <- cbind(base[rep(1L, nrow(mx))], mx)
  nb <- paste(names(stubs), collapse = ",")
  keys <- unique(unlist(lapply(sets, names)))
  if (!length(keys)) return(list(matrix = mx, recurrence = NULL))    # also: every donor NOT BUILT (no set)
  keys <- sort(keys, method = "radix")
  S <- sapply(sets, function(v) { x <- v[keys]; ifelse(is.na(x), 0, x) })
  if (is.null(dim(S))) S <- matrix(S, nrow = length(keys), dimnames = list(keys, smps))
  np <- rowSums(S > 0); nn <- rowSums(S < 0)
  rc <- data.table(node_1 = sub("\\|.*$", "", keys), node_2 = sub("^.*\\|", "", keys))
  rc <- cbind(base[rep(1L, nrow(rc))], rc, pinfo[J(keys), .SD, .SDcols = intersect(c("edge_type", "edge_class", "real_prior"), names(pinfo))],
              data.table(n_called = np + nn, n_pos = np, n_neg = nn, recurrence = pmax(np, nn),
                         majority_sign = ifelse(np > nn, 1L, ifelse(nn > np, -1L, 0L)), sign_conflict = np > 0 & nn > 0,
                         samples_pos = apply(S > 0, 1, function(x) paste(smps[x], collapse = ",")),
                         samples_neg = apply(S < 0, 1, function(x) paste(smps[x], collapse = ",")),
                         n_donors_built = length(smps), donors_not_built = nb))
  list(matrix = mx, recurrence = rc)
}

COMPARE_README <- c(
"Cleo between-group comparisons (module 05 cleo_compare_groups).",
"Written by workflow/scripts/05_cleo/compare_groups.R. Raw edge-set comparisons of the CALLED networks (cleo_call_network):",
"nothing is refitted or recalled. Groups are compared WITHIN one grouping level (cleo.group_by). Plain-language guide:",
"docs/OUTPUTS.md.",
"",
"Common columns: level = grouping level; prior_arm = real (prior-informed) | identity (data-only); call = the calling of",
"the run (fdr0.15 = estimated network FDR <= 0.15; local_p: p0.5 / p0.9); edge_set = full (the called network) |",
"strict (its strict network = strict B, see below); node_1 / node_2 = the pair (feature names); edge_type = TF-enhancer |",
"enhancer-gene | other; real_prior = the pair is in the REAL prior (also flagged in the data-only arm); timepoint = the",
"group's metadata Timepoint value(s); group_order = 1 for the first group (reference first, then Timepoint, then Condition).",
"",
"comparison_groups.tsv  one row per group of the level: order, group, timepoint, timepoint_min, condition, labels (the",
"  level's columns), is_reference (every sample has Timepoint 0: compared with every group), n_samples, samples.",
"comparison_pairs.tsv  every pair of groups of the level: A (the earlier group / the reference), B, kept (TRUE = compared),",
"  reason (why kept or dropped; cleo.comparisons.pairs), pair_rule.",
"comparisons_summary.tsv  long table (group, section, prior, fit, network, call, edge_set, metric, value, detail): each",
"  group's arms_summary rows, group_sizes, group_order, pairs, arm_settings (a), within_group (donor-pair Jaccards) and,",
"  for the KEPT pairs only, between_groups_headline (per-donor Jaccard, size-fair) and between_groups (single_per_donor;",
"  single_k<k> and fused_average / fused_consensus, all SIZE-DEPENDENT and labelled so). Group sizes are in every detail.",
"  JACCARD (the between_groups / between_groups_headline / within_group metrics, arm_overlap, donor_matrix) = same-sign",
"  shared / union = shared_same_sign / |A u B|: a pair called in both networks with OPPOSITE signs counts in the union",
"  only, so it lowers the Jaccard (NOT the plain set Jaccard |A n B| / |A u B|; module 12 reports that one as",
"  jaccard_any_sign). Exception: the fusion_effect rows (fusion_effect.tsv jaccard) = kept / union, any sign.",
"between_group_edges.tsv.gz  LONG: one row per pair x group x view, for every pair called (full network) in any group's",
"  view, per prior arm and call. view = fused_average (the group's average network) | fused_consensus (its consensus) |",
"  single_k<k> (same sign in >= k of the group's single-sample networks, k = the smallest group size). network = the",
"  called network read (a 1-sample group: ridge_<sample> for every view). called = +1 / -1 (called with that sign) | 0",
"  (not called); for fused_consensus the sign is consensus_sign, the sign its members agree on (29 Oct 2026), which can",
"  differ from the sign of its pcor column (the AVERAGE pcor) when consensus_min_samples < all. strict_type = the pair",
"  is enhancer <-> TF / gene. strict_A = called AND strict_type (the strict filter",
"  of the called network). strict_B = in the network's STRICT network (global_fdr: its own strict call; local_p: =",
"  strict_A); strict_B is the strict network used for comparisons and PageRank. pcor = the network's partial",
"  correlation (fused_average / fused_consensus: the average pcor; NA for single_k). lfdr = local FDR: from the call",
"  when called (consensus: the k-th member lfdr), else 1 - the saved P(non-null) of the network's edge table (the",
"  build step's own null fit; the call refits it within 1e-3, CLEO-E514) so near-misses are visible (fused_average, and",
"  the fused_consensus view of a 1-sample group, which is its ridge_<sample> network); NA where the network has no",
"  single lfdr (a consensus of >= 2 samples or a single_k pair that is not called). lfdr_source = call | saved_P | NA.",
"  qval = fdrtool's tail-area q-value from the call (reported, never used to call; NA if not called or local_p",
"  consensus). p_nonnull_saved = the saved P(non-null) (average: before the prior floor). below_prior_floor = |pcor| <=",
"  the built-in prior pcor of the call (average / consensus only: such a pair is removed by the prior floor, CLEO-W511;",
"  NA for a 1-sample group). k = consensus k (fused_consensus) or the single_k k. n_members = members of the view",
"  (consensus: the group's fused per-sample networks; single_k: its single-sample networks); n_members_pos,",
"  n_members_neg = members calling the pair + / -; n_members_strict_pos, n_members_strict_neg = the same in the",
"  members' strict networks.",
"  Per pair and view, across the level's groups (repeated on each group's row): pattern = 'g1:+|g2:0|g3:-' in group",
"  order (called signs), pattern_strict = the same for strict_B, n_groups_called, sign_flip = + in one group and - in",
"  another (C6-116).",
"k_vs_rest_edges.tsv.gz  (cleo.comparisons.k_vs_rest) per prior arm, call, edge set and view (fused_average |",
"  fused_consensus): every pair called in >= 1 group: k = number of groups calling it, subset = those groups, rest = the",
"  others, subset_timepoints / subset_n_samples = their Timepoints and sizes, sign = the common sign (NA if mixed),",
"  pattern, class = specific_same_sign (called with the same sign in every",
"  group of the subset and in NO other group: the 'k vs rest' edges) | specific_sign_flip | all_groups_same_sign |",
"  all_groups_sign_flip.",
"k_vs_rest_summary.tsv  row_type subset = one row per subset of size 1..n-1 (every subset while n <= 12, zeros included;",
"  enumerated = TRUE): n_same_sign (+ _pos / _neg) = the k-vs-rest edges, n_sign_flip = called in exactly that subset",
"  with both signs; row_type all_groups = the same for every group; row_type sign_flip_pattern = one row per pattern",
"  with mixed signs, n_edges = how many pairs show it.",
"donor_matrix.tsv  per group, prior arm, call and edge set: every ordered pair of the group's single-sample CALLED",
"  networks (diagonal included): n_i, n_j, shared, shared_same_sign, sign_flips (shared with opposite signs), i_only,",
"  j_only, jaccard = shared_same_sign / union (C6-136). status = ok, or not_built_prior_floor: ... when a donor's",
"  single-sample network was NOT BUILT (CLEO-W561, prior floor): that row has NA counts (never an empty network).",
"donor_recurrence.tsv.gz  per group, prior arm, call and edge set: every pair called in >= 1 donor: n_called, n_pos,",
"  n_neg, recurrence = max(n_pos, n_neg), majority_sign (0 = tie), sign_conflict, samples_pos, samples_neg,",
"  n_donors_built (the built single-sample networks counted), donors_not_built (NOT BUILT, CLEO-W561: excluded).",
"NOT-BUILT single-sample networks (CLEO-W561, prior floor; results/05_cleo/global/WARNINGS_prior_floor.tsv) are",
"  EXCLUDED from every single-sample view (headline, within_group, single_k, donor tables) and LABELLED in the detail",
"  column / network / status / donors_not_built; single_k then uses k = the smallest number of BUILT networks.",
"A table with no rows starts with '# CLEO: this step ran; 0 rows passed (<reason>)' and then the header",
"(workflow/scripts/common/cleo_tables.R; read with cleo_read_table() in R or cleo_tables.read_table() in Python)."
)
