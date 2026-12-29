# cleo_build_network — partial correlations -> empirical-null local FDR -> the group's networks.
# FUSED groups (>= 2 samples), from the saved fusion fit (nothing refitted):
#   * per-sample networks: each sample's fused precision matrix -> partial correlations -> local FDR
#   * AVERAGE network: per-sample partial correlations FIRST, then their mean (precision matrices are never averaged)
#   * CONSENSUS network (generalised to N samples; config cleo.consensus_min_samples = "all" | "majority" | k):
#     an edge is in the consensus if it passes the cut WITH THE SAME SIGN in >= k samples of the group
#     ("all" = every sample, the default). Its P = the k-th largest per-sample P among samples sharing a sign
#     (so "P > cut" <=> >= k same-sign samples pass); its pcor = the average network's pcor.
#     With "all" (and for N = 2) this is exactly the old definition (both samples pass + same sign).
# SINGLE-SAMPLE groups: ridge-only network (ridgeP on all metacells at the sample's lambda_min and the group target);
#   average and consensus columns then equal that sample (marked in network_summary.tsv).
# Every pair is written (edges.tsv.gz) with pcor and P(non-null) per network; in_* flags use the highest cut.
# Safety is re-checked at every cut: the largest built-in prior pcor must be below the weakest kept |pcor| (the E510
# condition). Average/consensus: prior floor first (W510), so they pass by construction (a failure there still stops: E510).
# A PER-SAMPLE network that fails ("sure upgrade it"; was the hard stop E510) is NOT BUILT,
# as build_sample_network.R does for single-sample networks (CLEO-W561, common/cleo_tables.R):
#   * fused group, some donors fail: those donors are EXCLUDED from the average and the consensus (both made from the
#     BUILT donors only; consensus k = cleo.consensus_min_samples over the built donors, an integer k larger than that
#     -> the consensus is not built either); their pcor_ / p_nonnull_ / in_ columns are NA; network_summary.tsv gets the
#     columns status (ok | not_built_prior_floor), builtin_prior_pcor, prior_floor_ok, members_excluded,
#     not_built_reason; the calling step writes the stub of fused_<s> (and reads the exclusions from this summary).
#   * no network of the group is built (a 1-sample group's ridge-only network, or EVERY fused donor): the three outputs
#     are W561 stubs (0 edge rows, the stub line first; the summary keeps its per-cut rows + those columns).
#   A loud ### block in the log and CLEO-W561 per not-built network; WARNINGS_prior_floor.tsv lists them.
#   With every network built, the outputs are exactly what they were (no new column).
# Port of: Skin fit/fusion_networks.R (lines 14-99) and fit/ridge_network.R (lines 26-80, local-FDR part).
source(file.path(snakemake@scriptdir, "cleo_common.R"))
sm <- snakemake; cleo_open_log(sm)
p <- sm@params
cuts <- sort(as.numeric(unlist(p$p_cuts))); top <- max(cuts)
smps <- unlist(p$samples); G <- length(smps)
ck <- consensus_k(p$consensus_min_samples, G, sm@wildcards$group)   # "all" | "majority" | k (cleo_common.R)
k_cons <- ck$k; cm <- ck$spec
cat(sprintf("Consensus: same sign in >= %d of %d samples (cleo.consensus_min_samples = %s)\n", k_cons, G, cm))
ftab <- fread(sm@input$features, sep = "\t"); ftype <- setNames(ftab$type, ftab$feature)
st <- read_strength(sm@input$strength)

if (G >= 2) {
  fus <- readRDS(sm@input$fit)
  if (!identical(fus$samples, smps)) cleo_fail("E502", "fusion fit samples do not match the group")
  feats <- fus$features
  pcs <- lapply(fus$Plist[smps], to_pcor)
  mode <- "fused"
} else {
  Y <- read_feature_matrix(unlist(sm@input$matrices)[1], label = smps[1]); feats <- colnames(Y)
  lam <- fread(unlist(sm@input$ridge)[1], sep = "\t")$lambda_min[1]
  A0 <- read_prior_adjacency(sm@input$prior, feats)
  P <- fit_ridge(covML(Y), lam, target_for(st, A0, S = covML(Y)))
  if (is.null(P)) cleo_fail("E502", sprintf("%s: ridge-only fit failed at lambda %g", smps[1], lam))
  pcs <- setNames(list(to_pcor(P)), smps)
  mode <- "ridge_only"
}
A <- read_prior_adjacency(sm@input$prior, feats)
Q <- target_for(st, A, S = diag(length(feats)))   # for daie the target is diagonal -> built-in prior pcor 0
missing_type <- setdiff(feats, names(ftype)); if (length(missing_type)) cleo_fail("E501", paste("features without type:", paste(head(missing_type), collapse = ", ")))
cat(sprintf("Mode: %s | samples: %s | %d features | target %s a = %g\n", mode, paste(smps, collapse = ", "),
            length(feats), st$target_type, as.numeric(st$a)))

ut <- upper.tri(A); idx <- which(ut, arr.ind = TRUE)
W <- sapply(pcs, function(m) m[ut]); if (is.null(dim(W))) W <- matrix(W, ncol = 1, dimnames = list(NULL, smps))
# ---- perm_noprior: no fdrtool here and no "not built" gate --------------------------------
# Every network of the group is built (no W561 from fdrtool P cuts; every donor is in the average); the only prior
# protection is the calling step's floor on prior pairs (call_perm.R), whose evidence column is q_perm. The table holds
# the pcors only: pcor_<s>, pcor_average (mean over ALL donors), consensus_same_sign; no P / floor / in_ columns.
if (identical(p$calling_mode, "perm_noprior")) {
  bi <- builtin_prior_pcor(Q, A)
  edges <- data.table(node_1 = feats[idx[, 1]], node_2 = feats[idx[, 2]], type_1 = unname(ftype[feats[idx[, 1]]]),
                      type_2 = unname(ftype[feats[idx[, 2]]]), prior = A[ut] > 0)
  for (s in smps) edges[[paste0("pcor_", s)]] <- W[, s]
  edges[, pcor_average := rowMeans(W)]
  edges[, consensus_same_sign := if (G >= 2) apply(sign(W), 1, function(v) all(v == v[1])) else TRUE]
  edges <- edges[order(-abs(pcor_average))]
  fwrite(edges, sm@output$edges, sep = "\t")
  fwrite(data.table(network = c(smps, "average", "consensus"), calling_mode = "perm_noprior", mode = mode, n_pairs = nrow(edges),
                    n_prior_pairs = sum(edges$prior), n_members = c(rep(1L, G), G, G), builtin_prior_pcor = bi),
         sm@output$summary, sep = "\t")
  g <- igraph::make_empty_graph(n = 0, directed = FALSE) + igraph::vertices(feats, type = unname(ftype[feats]))
  igraph::write_graph(g, sm@output$graph, format = "graphml")     # nodes only: the called networks are under called/<call>/
  cat(sprintf("perm_noprior: %d pairs, %d networks written (no fdrtool, no prior-floor gate; built-in prior pcor %.4f)\n", nrow(edges), G + 2, bi))
  cleo_log_count("group table pairs (perm_noprior: called by cleo_call_network)", n = nrow(edges))
  cleo_log_done(sm)
  quit(save = "no", status = 0)
}
cat("Local FDR (eta0 = estimated share of null pairs):\n")
Pn <- sapply(smps, function(s) { r <- p_nonnull(W[, s]); cat(sprintf("  %-12s eta0 %.3f\n", s, r$eta0)); r$p })
if (is.null(dim(Pn))) Pn <- matrix(Pn, ncol = 1, dimnames = list(NULL, smps))
bi <- builtin_prior_pcor(Q, A)

# ---- per-sample prior floor (the E510 condition) BEFORE the average: a failing network is NOT BUILT (W561) --
grp <- sm@wildcards$group; arm <- sm@wildcards$prior; vs <- sm@wildcards[["vset"]]
vs_txt <- if (is.null(vs)) "" else sprintf(", variant set %s", vs)
floor_fail <- function(w, pp) {             # the failing cuts: weakest kept |pcor| <= built-in prior pcor
  r <- lapply(cuts, function(cc) { keep <- pp > cc; mk <- if (any(keep)) min(abs(w[keep])) else NA_real_
    if (!is.na(mk) && bi >= mk) data.table(cut = cc, weakest = mk, n = sum(keep)) })
  r <- rbindlist(r); if (!nrow(r)) data.table(cut = numeric(0), weakest = numeric(0), n = integer(0)) else r
}
US <- setNames(lapply(smps, function(s) floor_fail(W[, s], Pn[, s])), smps)
nb <- smps[vapply(US, nrow, 0L) > 0]; built <- setdiff(smps, nb); Gb <- length(built)
net_name <- function(s) paste0(if (G >= 2) "fused_" else "ridge_", s)
nums_of <- function(s) cleo_floor_numbers(US[[s]]$cut, bi, US[[s]]$weakest, US[[s]]$n)
reason_of <- function(s) sprintf("%s (%s), prior arm %s (group %s%s): %s", net_name(s),
                                 if (G >= 2) sprintf("the fused per-sample network of %s", s) else "the ridge-only network of this 1-sample group",
                                 arm, grp, vs_txt, nums_of(s))
bar <- strrep("#", 118)
for (s in nb) {
  cat(paste0("\n", bar, "\n",
             sprintf("###  CLEO WARNING W561: NETWORK NOT BUILT - prior floor (CLEO-E510 condition): %s\n", net_name(s)),
             sprintf("###  %s | sample %s | prior arm %s | group %s%s\n", if (G >= 2) "FUSED per-sample network" else "ridge-only network of a 1-sample group",
                     s, arm, grp, if (is.null(vs)) "" else paste(" | variant set", vs)),
             paste(sprintf("###  P > %s: built-in prior pcor %.4f >= weakest kept |pcor| %.4f (%d edges at this cut)\n", US[[s]]$cut, bi,
                           US[[s]]$weakest, US[[s]]$n), collapse = ""),
             "###  The prior ALONE could pass an edge of this network, so it is NOT BUILT: its columns of edges.tsv.gz are NA,\n",
             "###  network_summary.tsv says status not_built_prior_floor, and the calling step writes a labelled STUB for it\n",
             "###  (0 edge rows, first line '# CLEO WARNING W561: NETWORK NOT BUILT ...'). This is NOT \"0 edges called\".\n",
             if (G >= 2) sprintf("###  It is EXCLUDED from the group's average and consensus (built from %d of %d samples: %s).\n", Gb, G,
                                 if (Gb) paste(built, collapse = ", ") else "none -> NOT BUILT either") else "",
             "###  Run-level list: results/05_cleo/global/WARNINGS_prior_floor.tsv.\n",
             bar, "\n\n"))
  cleo_warn("W561", reason_of(s))
}
cons_ok <- Gb >= 1
if (length(nb) && Gb >= 1) {                # consensus over the BUILT samples: k from cleo.consensus_min_samples and Gb
  if (grepl("^[0-9]+$", cm) && k_cons > Gb) cons_ok <- FALSE else k_cons <- consensus_k(cm, Gb, grp)$k
  cat(sprintf("Consensus over the %d BUILT samples (%s): %s\n", Gb, paste(built, collapse = ", "),
              if (cons_ok) sprintf("same sign in >= %d of %d", k_cons, Gb) else
                sprintf("NOT BUILT: cleo.consensus_min_samples = %s needs more built samples than %d", cm, Gb)))
}
use <- if (Gb) built else smps               # no built network: the numbers are computed only for the stub's summary rows
Wb <- W[, use, drop = FALSE]; Pb <- Pn[, use, drop = FALSE]; Gu <- length(use)
wa <- rowMeans(Wb)
if (G >= 2 && Gu >= 2) cat(sprintf("Agreement of per-sample pcors (mean pairwise r): %.4f\n", mean(cor(Wb)[upper.tri(diag(Gu))])))
pa <- if (G >= 2) { r <- p_nonnull(wa); cat(sprintf("  %-12s eta0 %.3f\n", "average", r$eta0)); r$p } else Pn[, 1]
same_sign <- if (G >= 2) apply(sign(Wb), 1, function(v) all(v == v[1])) else rep(TRUE, nrow(W))
# k-th largest P among the samples of each sign; the better sign wins (0 if fewer than k samples share a sign)
kth_same_sign <- function(pr, sg) max(sapply(c(-1, 1), function(s) { v <- sort(pr[sg == s], decreasing = TRUE); if (length(v) >= k_cons) v[k_cons] else 0 }))
p_cons <- if (cons_ok) sapply(seq_len(nrow(W)), function(i) kth_same_sign(Pb[i, ], sign(Wb[i, ]))) else rep(0, nrow(W))

# Prior floor: the prior strength is calibrated per sample, and every per-sample network keeps the
# floor check above (E510 condition -> not built, W561). The AVERAGE is made after fusion: averaging pulls pcors towards 0, so it can keep edges
# weaker than the prior's own pcor. Those get P = 0 in the average and consensus networks (whose pcor is the average's),
# so no cut keeps them; they are flagged, the raw P is kept, and the counts are logged (W510).
# Average and consensus are floored SEPARATELY: an edge is floored in a network only if that
# network would keep it at the lowest cut, so a consensus P that no cut keeps is never zeroed because of the average.
pa_raw <- pa; pc_raw <- p_cons
weak <- G >= 2 & abs(wa) <= bi
fa <- weak & pa > min(cuts)        # only edges a cut would keep, per network
fc <- weak & p_cons > min(cuts)
pa[fa] <- 0; p_cons[fc] <- 0
floored <- fa | fc
if (G >= 2 && Gb >= 1) {
  for (cc in cuts) cat(sprintf("PRIOR FLOOR [P > %s]: |pcor| <= built-in prior pcor %.4f -> removed from average %d, consensus %d\n",
                               cc, bi, sum(fa & pa_raw > cc), sum(fc & pc_raw > cc)))
  if (any(floored)) cleo_warn("W510", sprintf("group %s: edges at P > %s weaker than the prior's own pcor (%.4f) were removed: average %d, consensus %d",
                                              sm@wildcards$group, min(cuts), bi, sum(fa), sum(fc)))
}

edges <- data.table(node_1 = feats[idx[, 1]], node_2 = feats[idx[, 2]],
                    type_1 = unname(ftype[feats[idx[, 1]]]), type_2 = unname(ftype[feats[idx[, 2]]]),
                    prior = A[ut] > 0)
for (s in smps) { edges[[paste0("pcor_", s)]] <- W[, s]; edges[[paste0("p_nonnull_", s)]] <- Pn[, s] }
edges[, `:=`(pcor_average = wa, p_nonnull_average = pa, consensus_same_sign = same_sign, p_nonnull_consensus = p_cons,
             prior_floor = floored, prior_floor_average = fa, prior_floor_consensus = fc,
             p_nonnull_average_raw = pa_raw, p_nonnull_consensus_raw = pc_raw)]
# the networks NOT BUILT: failing samples; with no built sample also the average and consensus; the consensus when too
# few samples are built for an integer cleo.consensus_min_samples
NBN <- c(nb, if (!Gb) c("average", "consensus") else if (!cons_ok) "consensus")
safety <- function(w, keep, label, may_fail = TRUE) {
  mk <- if (any(keep)) min(abs(w[keep])) else NA
  ok <- is.na(mk) || bi < mk
  cat(sprintf("SAFETY [%s]: built-in prior pcor %.4f vs weakest kept |pcor| %s -> %s\n", label, bi,
              if (is.na(mk)) "NA (no edges)" else sprintf("%.4f", mk), if (ok) "OK" else if (may_fail) "UNSAFE" else "UNSAFE -> NOT BUILT (W561)"))
  if (!ok && may_fail) cleo_fail("E510", sprintf("%s: the prior alone could pass an edge", label))
}
summ <- rbindlist(lapply(cuts, function(cc) {
  nets <- c(setNames(lapply(smps, function(s) list(w = W[, s], keep = Pn[, s] > cc)), smps),
            list(average = list(w = wa, keep = pa > cc),
                 consensus = list(w = wa, keep = p_cons > cc)))
  rbindlist(lapply(names(nets), function(nm) {
    n <- nets[[nm]]; safety(n$w, n$keep, sprintf("%s, P > %s", nm, cc), may_fail = !nm %in% NBN)
    data.table(network = nm, cut = cc, mode = mode, edges = sum(n$keep), prior_edges = sum(n$keep & edges$prior),
               min_abs_pcor = if (any(n$keep)) min(abs(n$w[n$keep])) else NA_real_,
               prior_enrichment = mean(n$keep[edges$prior]) / mean(n$keep[!edges$prior]))
  }))
}))
for (s in smps) edges[[paste0("in_", s)]] <- Pn[, s] > top
edges[, in_average := pa > top]
edges[, in_consensus := p_cons > top]

if (length(NBN)) {
  # ---- not-built networks: label the summary rows ----------------------------------------------------
  excl <- if (G >= 2 && length(nb)) paste(sprintf("%s:%s", nb, CLEO_STUB_EXCLUDED), collapse = ";") else NA_character_
  agg_reason <- function(nm) {
    if (G == 1) return(reason_of(smps))     # a 1-sample group: average / consensus are copies of its only network
    if (!Gb) return(sprintf("%s of group %s, prior arm %s%s: NOT BUILT because EVERY member's fused per-sample network fails the prior floor: %s",
                            nm, grp, arm, vs_txt, paste(sprintf("%s: %s", net_name(nb), vapply(nb, nums_of, "")), collapse = " | ")))
    sprintf("consensus of group %s, prior arm %s%s: NOT BUILT because only %d of %d member networks are built (cleo.consensus_min_samples = %s; not built, prior floor: %s)",
            grp, arm, vs_txt, Gb, G, cm, paste(sprintf("%s: %s", net_name(nb), vapply(nb, nums_of, "")), collapse = " | "))
  }
  fail_cut <- function(nm, cc) nm %in% nb && cc %in% US[[nm]]$cut || (G == 1 && nm %in% NBN && cc %in% US[[smps]]$cut)
  summ[, `:=`(status = ifelse(network %in% NBN, CLEO_STUB_STATUS, "ok"), builtin_prior_pcor = bi,
              prior_floor_ok = !mapply(fail_cut, network, cut, USE.NAMES = FALSE),
              members_excluded = ifelse(G >= 2 & network %in% c("average", "consensus"), excl, NA_character_),
              not_built_reason = vapply(network, function(nm) if (!nm %in% NBN) NA_character_ else if (nm %in% nb) reason_of(nm) else agg_reason(nm), "", USE.NAMES = FALSE))]
  # an aggregate network that is not built has no numbers of its own (a 1-sample group's are copies of its network: kept)
  if (G >= 2) summ[network %in% intersect(NBN, c("average", "consensus")), `:=`(edges = NA_integer_, prior_edges = NA_integer_, min_abs_pcor = NA_real_, prior_enrichment = NA_real_)]
  for (s in nb) { set(edges, j = paste0("pcor_", s), value = NA_real_); set(edges, j = paste0("p_nonnull_", s), value = NA_real_)
                  set(edges, j = paste0("in_", s), value = NA) }
  if (!cons_ok) for (cn in c("consensus_same_sign", "p_nonnull_consensus", "p_nonnull_consensus_raw", "prior_floor_consensus", "in_consensus"))
    set(edges, j = cn, value = if (cn %in% c("consensus_same_sign", "prior_floor_consensus", "in_consensus")) NA else NA_real_)
  if (G >= 2 && Gb) cat(sprintf("EXCLUDED from the average%s (NOT BUILT, W561): %s -> members_excluded %s\n",
                                if (cons_ok) " and the consensus" else "", paste(net_name(nb), collapse = ", "), excl))
}
print(summ, digits = 4)
edges <- edges[order(-abs(pcor_average))]

if (!Gb) {
  # ---- NO network of this group is built: the three outputs are W561 stubs (0 edge rows; the summary keeps its rows) ---
  sl <- cleo_floor_stub_line(if (G == 1) reason_of(smps) else
    sprintf("every network of group %s (%s, average, consensus), prior arm %s%s: %s", grp, paste(net_name(smps), collapse = ", "), arm, vs_txt,
            paste(sprintf("%s: %s", net_name(smps), vapply(smps, nums_of, "")), collapse = " | ")))
  cat(sprintf("\n%s\n###  CLEO WARNING W561: NO NETWORK OF GROUP %s (prior arm %s) IS BUILT: edges.tsv.gz, network_summary.tsv and network.graphml are STUBS\n###  %s\n%s\n\n",
              bar, grp, arm, sub("^# ", "", sl), bar))
  cleo_write_stub(edges[0], sm@output$edges, sl)
  cleo_write_stub(summ, sm@output$summary, sl)
  g <- igraph::make_empty_graph(n = 0, directed = FALSE) + igraph::vertices(feats, type = unname(ftype[feats]))
  igraph::write_graph(g, sm@output$graph, format = "graphml")
  gl <- readLines(sm@output$graph)
  writeLines(c(gl[1], sprintf("<!-- %s -->", gsub("--", "- -", sub("^# ", "", sl), fixed = TRUE)), gl[-1]), sm@output$graph)
  cleo_log_count("group networks NOT BUILT (W561 stub, prior floor)", n = 0)
  cleo_log_done(sm)
  quit(save = "no", status = 0)
}
fwrite(edges, sm@output$edges, sep = "\t")
fwrite(summ, sm@output$summary, sep = "\t")

# graph of the AVERAGE network at the highest cut (for viewers; all pairs stay in edges.tsv.gz)
ke <- edges[in_average == TRUE]
g <- igraph::graph_from_data_frame(ke[, .(node_1, node_2, pcor = pcor_average, p_nonnull = p_nonnull_average, prior)],
                                   directed = FALSE, vertices = data.frame(name = feats, type = unname(ftype[feats])))
igraph::write_graph(g, sm@output$graph, format = "graphml")
cleo_log_count(sprintf("average-network edges at P > %s", top), n = nrow(ke))
cleo_log_done(sm)
