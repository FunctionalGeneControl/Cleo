# cleo_replicate_edges — the INDEPENDENT replication evidence: each sample of the group fitted completely separately
# (ridge only, no fusion: ridgeP on all metacells at its own lambda_min with the group's target), edges selected by
# local FDR, and how many edges separately fitted samples share, with the same sign, versus chance.
#   * every PAIR of samples: overlap, same-sign overlap, expected by chance n1*n2/N, fold over chance,
#     hypergeometric p, binomial p for sign agreement  (for 2 samples = exactly the old table)
#   * ALL samples together (only when the group has >= 3): edges kept in every sample with one common sign;
#     expected by chance N * prod(n_s / N); Poisson p (approximation, stated in the output)
# Fused networks are NOT used here: fusion pulls samples together, so their agreement is not independent evidence.
# the separate fits are no longer made here. They are the single-sample networks of
# cleo_build_sample_network (the same fit: build_sample_network.R), read from sample_network/{sample}/edges.tsv.gz and
# matched by feature NAME (node_1, node_2). The table and ridge_edges.tsv.gz keep their columns.
# Port of: Skin fit/ridge_network.R (lines 26-80: separate fit + local FDR) and fit/donor_replication.R
# (lines 18-38: replication table), generalised from KerS1/KerS2 to N samples. Figures move to the reports module.
# Comparisons on the CALLED networks, never P cuts: the edges of each sample are its CALLED
# single-sample network (cleo_call_network single_<sample>, every call of the run: fdr0.15, or p0.5 / p0.9 in local_p
# = the old P > cut sets exactly), for the full network and its strict network (edge_set; the strict network's chance
# expectation uses the number of strict-type pairs as N). Column `cut` -> `call` + `edge_set`. ridge_edges.tsv.gz
# (every pair, pcor + saved P) is unchanged.
source(file.path(snakemake@scriptdir, "cleo_common.R"))
source(file.path(snakemake@scriptdir, "compare_lib.R"))
sm <- snakemake; cleo_open_log(sm)
calls <- calls_of(sm); cf <- called_files(sm)
smps <- unlist(sm@params$samples); G <- length(smps); grp <- sm@wildcards$group; prior <- sm@wildcards$prior
if (G < 2) cleo_fail("E502", "replication needs >= 2 samples")
sn <- setNames(unlist(sm@input$sample_edges), smps)
# NOT-BUILT single-sample networks (CLEO-W561 stub, prior floor): EXCLUDED from every replication row and
# LABELLED (their pair rows: NA numbers, the reason in p_method; the all-samples row is over the BUILT samples and names
# the excluded ones; ridge_edges.tsv.gz keeps their columns, NA). Never counted as an empty network.
is_stub <- vapply(smps, function(s) cleo_is_stub(sn[[s]]), TRUE)
built <- smps[!is_stub]; stubbed <- smps[is_stub]
stub_lab <- setNames(vapply(stubbed, function(s) sprintf("%s: %s", CLEO_STUB_STATUS, sub("^# ", "", cleo_stub_line(sn[[s]]))), ""), stubbed)
for (s in stubbed) cat(sprintf("### CLEO WARNING W561: single-sample network of %s NOT BUILT -> excluded from replication, labelled: %s\n", s, stub_lab[[s]]))
if (!length(built)) cleo_warn("W561", sprintf("group %s, arm %s: NO single-sample network was built (all %d hit the prior floor): every replication row is NA, labelled", grp, prior, G))
fits <- lapply(built, function(s) read_tsv_any(sn[[s]])); names(fits) <- built
ref <- if (length(built)) fits[[1]][, .(node_1, node_2, type_1, type_2)] else NULL
for (s in built) {
  if (nrow(fits[[s]]) != nrow(ref) || !identical(fits[[s]]$node_1, ref$node_1) || !identical(fits[[s]]$node_2, ref$node_2)) {
    m <- match(paste(ref$node_1, ref$node_2), paste(fits[[s]]$node_1, fits[[s]]$node_2))
    if (anyNA(m) || nrow(fits[[s]]) != nrow(ref)) cleo_fail("E501", sprintf("the feature pairs of %s and %s differ", built[1], s))
    fits[[s]] <- fits[[s]][m]                                     # same pairs, other order: align by name
  }
}
keys <- if (!is.null(ref)) pair_key(ref) else character(0)
N_of <- if (!is.null(ref)) c(full = nrow(ref), strict = sum(strict_pair(ref$type_1, ref$type_2))) else c(full = NA_real_, strict = NA_real_)   # the universe of each edge set
# called sets: per call, edge set and sample, the named sign vector of the sample's called single-sample network
CS <- lapply(setNames(calls, calls), function(cl) lapply(setNames(smps, smps), function(s) {
  nm <- paste0("single_", s)
  r <- read_called(called_path(cf, grp, prior, nm, cl), cl, nm, allow_stub = TRUE)
  if (isTRUE(r$stub) != (s %in% stubbed))
    cleo_fail("E561", sprintf("%s, call %s: the single-sample network and its call disagree on being a W561 stub", s, cl))
  if (!isTRUE(r$stub) && length(setdiff(names(r$full), keys))) cleo_fail("E501", sprintf("%s: called pairs not in the single-sample edge table", s))
  r }))
for (cl in calls) cat(sprintf("%-12s called single-sample networks, call %s: %s (strict: %s)\n", "", cl,
                              paste(sprintf("%s %s", smps, sapply(smps, function(s) if (s %in% stubbed) "NOT BUILT" else as.character(length(CS[[cl]][[s]]$full)))), collapse = ", "),
                              paste(sapply(smps, function(s) if (s %in% stubbed) "NOT BUILT" else as.character(length(CS[[cl]][[s]]$strict))), collapse = ", ")))

na_row <- function(comparison, n, cl, es, edges, why)
  data.table(comparison = comparison, n_samples = n, call = cl, edge_set = es, edges = edges, overlap = NA_integer_, same_sign = NA_integer_,
             same_sign_pct = NA_real_, expected_by_chance = NA_real_, fold_over_chance = NA_real_, p_overlap = NA_real_,
             p_method = why, p_sign = NA_real_)
pair_row <- function(a, b, cl, es) {
  if (a %in% stubbed || b %in% stubbed) {
    ss_ <- intersect(c(a, b), stubbed)
    return(na_row(paste(a, b, sep = " vs "), 2L, cl, es,
                  paste(sapply(c(a, b), function(x) if (x %in% stubbed) CLEO_STUB_STATUS else as.character(length(CS[[cl]][[x]][[es]]))), collapse = " / "),
                  sprintf("NOT BUILT (CLEO-W561 prior floor), pair excluded: %s", paste(stub_lab[ss_], collapse = " | "))))
  }
  A <- CS[[cl]][[a]][[es]]; B <- CS[[cl]][[b]][[es]]; N <- N_of[[es]]
  n1 <- length(A); n2 <- length(B); both <- intersect(names(A), names(B)); ss <- sum(A[both] == B[both]); ex <- n1 * n2 / N
  data.table(comparison = paste(a, b, sep = " vs "), n_samples = 2L, call = cl, edge_set = es, edges = paste(n1, n2, sep = " / "),
             overlap = length(both), same_sign = ss, same_sign_pct = if (length(both)) 100 * ss / length(both) else NA_real_,
             expected_by_chance = ex, fold_over_chance = if (ex > 0) ss / ex else NA_real_,
             p_overlap = phyper(length(both) - 1, n1, N - n1, n2, lower.tail = FALSE), p_method = "hypergeometric",
             p_sign = if (length(both)) binom.test(ss, length(both), 0.5, alternative = "greater")$p.value else NA_real_)
}
all_row <- function(cl, es) {
  if (length(stubbed)) {
    excl <- sprintf("; NOT BUILT (CLEO-W561 prior floor), excluded: %s", paste(stubbed, collapse = ", "))
    if (length(built) < 2) return(na_row(sprintf("all %d built of %d samples", length(built), G), length(built), cl, es,
                                          paste(sapply(smps, function(x) if (x %in% stubbed) CLEO_STUB_STATUS else as.character(length(CS[[cl]][[x]][[es]]))), collapse = " / "),
                                          paste0("fewer than 2 built single-sample networks", excl)))
  }
  sets <- lapply(built, function(s) CS[[cl]][[s]][[es]]); N <- N_of[[es]]; Gb <- length(built)
  inall <- Reduce(intersect, lapply(sets, names))
  ss <- sum(vapply(inall, function(k) length(unique(vapply(sets, function(v) v[[k]], 0))) == 1, TRUE))
  ns <- sapply(sets, length); ex <- N * prod(ns / N)
  data.table(comparison = if (length(stubbed)) sprintf("all %d built of %d samples", Gb, G) else paste0("all ", G, " samples"), n_samples = Gb,
             call = cl, edge_set = es, edges = paste(ns, collapse = " / "),
             overlap = length(inall), same_sign = ss, same_sign_pct = if (length(inall)) 100 * ss / length(inall) else NA_real_,
             expected_by_chance = ex, fold_over_chance = if (ex > 0) ss / ex else NA_real_,
             p_overlap = ppois(length(inall) - 1, ex, lower.tail = FALSE),
             p_method = paste0("Poisson approximation", if (length(stubbed)) sprintf("; NOT BUILT (CLEO-W561 prior floor), excluded: %s", paste(stubbed, collapse = ", ")) else ""),
             p_sign = if (length(inall)) binom.test(ss, length(inall), 2 * 0.5^Gb, alternative = "greater")$p.value else NA_real_)
}
prs <- combn(smps, 2, simplify = FALSE)
rep_tab <- rbindlist(c(lapply(calls, function(cl) rbindlist(lapply(EDGE_SETS, function(es) rbindlist(lapply(prs, function(pp) pair_row(pp[1], pp[2], cl, es)))))),
                       if (G >= 3) unlist(lapply(calls, function(cl) lapply(EDGE_SETS, function(es) all_row(cl, es))), recursive = FALSE) else list()))
cat("\n==== REPLICATION ACROSS SEPARATELY FITTED SAMPLES (called networks) ====\n"); print(rep_tab, digits = 3)
fwrite(rep_tab, sm@output$table, sep = "\t")

if (!is.null(ref)) {
  re <- copy(ref)[, .(node_1, node_2)]
  for (s in smps) {           # a NOT-BUILT network (W561): its columns are kept, NA (it has no pcor table)
    re[[paste0("pcor_", s)]] <- if (s %in% stubbed) NA_real_ else fits[[s]]$pcor
    if (cleo_call_mode(calls[1]) == "perm_noprior") {   # the call's q_perm of every pair (pairs_q.tsv.gz, call calls[1]), no fdrtool P
      d <- read_tsv_any(called_path(cf, grp, prior, paste0("single_", s), calls[1], "pairs_q.tsv.gz"))
      re[[paste0("q_perm_", s)]] <- unname(setNames(d$q_perm, pair_key(d))[pair_key(re)])
    } else re[[paste0("p_nonnull_", s)]] <- if (s %in% stubbed) NA_real_ else fits[[s]]$p_nonnull
  }
  fwrite(re, sm@output$ridge_edges, sep = "\t")
} else {
  cleo_write_table(data.table(node_1 = character(0), node_2 = character(0)), sm@output$ridge_edges,
                   sprintf("no single-sample network of group %s, arm %s was built (all NOT BUILT, CLEO-W561 prior floor)", grp, prior))
}
cleo_log_done(sm)
