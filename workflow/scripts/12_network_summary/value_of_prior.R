# ns_value_of_prior / ns_var_value_of_prior — VALUE OF THE PRIOR of one group on the CALLED networks
# (kept from module 11, recomputed on the FDR-called networks; nothing refitted).
# For every called network of the group (fused_<s>, average, consensus, single_<s>; a 1-sample group: ridge_<s>), every
# call (cleo.calling: fdr0.15, or p<cut> in local_p) and edge set (full = the called network; strict = its strict call,
# global_fdr column strict_called, or the strict filter in local_p), the REAL arm (prior-informed) is compared with the
# SAME network of the IDENTITY arm (data-only: target I, a = 0) on the same samples and features:
#   summary.tsv    one row per network x call x edge set: edges in each arm, shared (same sign / sign flip), real-only
#                  (gained with the prior), identity-only (lost), Jaccard; real prior pairs in each set and their share;
#                  prior-pair enrichment of each arm's network (Fisher exact test, prior pair x called, in the universe
#                  of the edge set: every feature pair, or every strict-TYPE pair) - the identity arm never saw the
#                  prior, so its row is the unbiased check; enrichment of the GAINED edges (among pairs the identity
#                  arm did not call) and of the LOST edges (among pairs it called); pcor of the arm-specific edges in
#                  the other arm (saved all-pairs tables); realised FDRs (estimated network FDR) of both arms side by
#                  side; the held-out gain of the chosen a (module 05 calibration, prior_strength.yaml; shown, not
#                  recomputed).
#   breakdown.tsv  the same counts per edge type (the 6 pair types), per edge class (direct regulatory / indirect
#                  regulatory / conditional co-accessibility) and per prior source (each
#                  method of prior_edges.tsv `sources`; prior / non-prior pairs).
#   edges.tsv.gz   one row per pair called in either arm (full network; strict_called_* flags): class, both arms'
#                  saved pcor / P(non-null) (every pair has them) and lfdr (called pairs only).
# Columns: columns.tsv (tables value_of_prior_summary / _breakdown / _edges). Errors: E557 (inputs not usable).
source(file.path(snakemake@scriptdir, "ns_lib.R"))
sm <- snakemake; ns_open_log(sm); p <- sm@params
grp <- sm@wildcards$group; nset <- p$network_set; smps <- unlist(p$samples); nets <- unlist(p$networks); calls <- unlist(p$calls)
G <- length(smps); ARMS2 <- c("real", "identity")
cf <- ns_keyed(sm@input$called, p$called_keys, "called"); pf <- ns_keyed(sm@input$pairs, p$pairs_keys, "pairs")
ns_set_mode(calls)          # perm_noprior: q_perm_* instead of the fdrtool columns
ftype <- ns_features(sm@input$features); U <- ns_universe(ftype); U6 <- ns_universe6(ftype)
pri <- ns_prior(sm@input$real_prior, ftype)
pkeys <- pri$pk; pstrict <- pri[edge_type != "other", pk]
src_map <- if (nrow(pri)) pri[, .(source = unlist(strsplit(sources, ",", fixed = TRUE))), by = pk] else data.table(pk = character(0), source = character(0))
sources <- ns_sort(unique(src_map$source))
st <- yaml::read_yaml(sm@input$strength_real); sti <- yaml::read_yaml(sm@input$strength_identity)
num <- function(x) if (is.null(x)) NA_real_ else as.numeric(x)
a_real <- num(st$a)
cat(sprintf("Group %s (%s) | %d sample(s) | networks %s | calls %s | features %d (TF %d, HVG %d, Enhancer %d) | real prior pairs %d (strict type %d) | sources %s\n",
            grp, nset, G, paste(nets, collapse = ", "), paste(calls, collapse = ", "), length(ftype), sum(ftype == "TF"), sum(ftype == "HVG"),
            sum(ftype == "Enhancer"), length(pkeys), length(pstrict), paste(sources, collapse = ", ")))
cat(sprintf("Real arm: a = %s (a_cv %s) | identity arm: target %s, a = %s\n", a_real, num(st$a_cv), sti$target_type, num(sti$a)))
note_a0 <- if (!is.na(a_real) && a_real == 0) "the real arm chose a = 0: its networks equal the data-only (identity) arm's" else ""
if (nzchar(note_a0)) cat("NOTE   ", note_a0, "\n")

# saved all-pairs tables, read once each
AP <- new.env()
all_pairs <- function(pr, net) {
  src <- ns_net_spec(net)$source; k <- paste(pr, src, sep = "|")
  if (!exists(k, envir = AP, inherits = FALSE)) { d <- ns_read(ns_get(pf, k)); d[, .pk := ns_key(node_1, node_2)]; assign(k, d, envir = AP) }
  ns_all_pairs(get(k, envir = AP), net, sprintf("%s/%s %s", grp, pr, net))
}

S <- list(); B <- list(); E <- list()
for (cc in calls) for (net in nets) {
  sp <- ns_net_spec(net); lab <- sprintf("%s %s %s", grp, net, cc)
  ce <- list(); sm_ <- list(); ap <- list()
  for (pr in ARMS2) ce[[pr]] <- ns_called_edges(ns_get(cf, paste(pr, net, cc, "called_edges.tsv.gz", sep = "|")), ftype, paste(lab, pr),
                                                cc, net, allow_stub = TRUE)   # every network kind may be a W561 stub
  stb <- vapply(ARMS2, function(pr) ns_stub_of(ce[[pr]]), "")
  if (any(nzchar(stb))) {
    # NOT BUILT in >= 1 arm (CLEO-W561 stub, prior floor): this network is EXCLUDED (no counts, no breakdown,
    # no edge rows) and LABELLED: one row per edge set, every count NA, network_status + note say which arm and why
    st_lab <- paste(sprintf("%s arm %s", ARMS2[nzchar(stb)], CLEO_STUB_STATUS), collapse = "; ")
    why <- paste(sprintf("%s arm: %s", ARMS2[nzchar(stb)], vapply(stb[nzchar(stb)], ns_stub_label, "")), collapse = " | ")
    cat(sprintf("### CLEO WARNING W561 [%s]: NOT BUILT (%s) -> excluded, labelled rows only\n", lab, why))
    for (es in c("full", "strict")) S[[length(S) + 1]] <- ns_na_row("value_of_prior_summary",
      network_set = nset, group = grp, n_samples_group = G, call = cc, network = net, fit = sp$fit, sample = sp$sample, edge_set = es,
      n_universe_pairs = if (es == "full") U$full else U$strict, n_universe_prior_pairs = if (es == "full") length(pkeys) else length(pstrict),
      k_consensus = NA_real_, a_real = a_real, a_cv_real = num(st$a_cv), note = why, network_status = st_lab)
    next
  }
  for (pr in ARMS2) {
    sm_[[pr]] <- ns_summary_row(ns_get(cf, paste(pr, net, cc, "summary.tsv", sep = "|")), paste(lab, pr))
    ap[[pr]] <- all_pairs(pr, net); ns_check_called(ce[[pr]], ap[[pr]], paste(lab, pr))
  }
  if (!setequal(names(ap$real$pcor), names(ap$identity$pcor)) || length(ap$real$pcor) != U$full)
    cleo_fail("E557", sprintf("%s: the two arms' all-pairs tables do not hold the same %d feature pairs (%d / %d)", lab, U$full,
                              length(ap$real$pcor), length(ap$identity$pcor)))
  k_cons <- if (net == "consensus") ns_col(sm_$real, "k") else NA_real_
  for (es in c("full", "strict")) {
    r <- ns_set(ce$real, es); i <- ns_set(ce$identity, es)
    rs <- setNames(r$sign, r$pk); is <- setNames(i$sign, i$pk)
    sh <- intersect(r$pk, i$pk); same <- sh[rs[sh] == is[sh]]; flip <- setdiff(sh, same)
    ro <- setdiff(r$pk, i$pk); io <- setdiff(i$pk, r$pk); un <- length(union(r$pk, i$pk))
    pset <- if (es == "full") pkeys else pstrict
    nU <- if (es == "full") U$full else U$strict; nP <- length(pset); nN <- nU - nP
    rp <- sum(r$pk %in% pset); ip <- sum(i$pk %in% pset)
    fr <- ns_fisher(rp, nrow(r) - rp, nP, nN); fi <- ns_fisher(ip, nrow(i) - ip, nP, nN)
    # gained = called in real among the pairs the identity arm did NOT call; lost = not called in real among those it did
    ga_p <- sum(ro %in% pset); ga_n <- length(ro) - ga_p
    fg <- ns_fisher(ga_p, ga_n, nP - ip, nN - (nrow(i) - ip))
    lo_p <- sum(io %in% pset); lo_n <- length(io) - lo_p
    fl <- ns_fisher(lo_p, lo_n, ip, nrow(i) - ip)
    pr_i <- ap$identity$pcor; pr_r <- ap$real$pcor
    S[[length(S) + 1]] <- data.table(
      network_set = nset, group = grp, n_samples_group = G, call = cc, mode = ns_col(sm_$real, "mode", NA_character_),
      threshold = ns_col(sm_$real, "threshold"), network = net, fit = sp$fit, sample = sp$sample, edge_set = es,
      n_universe_pairs = nU, n_universe_prior_pairs = nP,
      edges_real = nrow(r), edges_identity = nrow(i), shared = length(sh), shared_same_sign = length(same), shared_sign_flip = length(flip),
      real_only = length(ro), identity_only = length(io),
      jaccard_any_sign = if (un) length(sh) / un else NA_real_, jaccard_same_sign = if (un) length(same) / un else NA_real_,
      real_prior_edges = rp, identity_prior_edges = ip, share_prior_real = ns_rate(rp, nrow(r)), share_prior_identity = ns_rate(ip, nrow(i)),
      shared_prior = sum(sh %in% pset), real_only_prior = ga_p, identity_only_prior = lo_p,
      called_rate_prior_real = ns_rate(rp, nP), called_rate_nonprior_real = ns_rate(nrow(r) - rp, nN),
      enrichment_real = ns_rate(rp, nP) / ns_rate(nrow(r) - rp, nN), fisher_or_real = fr[["or"]], fisher_p_real = fr[["p_two_sided"]],
      fisher_p_greater_real = fr[["p_greater"]],
      called_rate_prior_identity = ns_rate(ip, nP), called_rate_nonprior_identity = ns_rate(nrow(i) - ip, nN),
      enrichment_identity = ns_rate(ip, nP) / ns_rate(nrow(i) - ip, nN), fisher_or_identity = fi[["or"]], fisher_p_identity = fi[["p_two_sided"]],
      fisher_p_greater_identity = fi[["p_greater"]],
      gained_rate_prior = ns_rate(ga_p, nP - ip), gained_rate_nonprior = ns_rate(ga_n, nN - (nrow(i) - ip)),
      fisher_or_gained = fg[["or"]], fisher_p_gained = fg[["p_two_sided"]], fisher_p_greater_gained = fg[["p_greater"]],
      lost_rate_prior = ns_rate(lo_p, ip), lost_rate_nonprior = ns_rate(lo_n, nrow(i) - ip),
      fisher_or_lost = fl[["or"]], fisher_p_lost = fl[["p_two_sided"]],
      real_only_same_sign_in_identity = sum(sign(pr_i[ro]) == rs[ro]),
      real_only_median_abs_pcor_real = ns_med(abs(pr_r[ro])), real_only_median_abs_pcor_identity = ns_med(abs(pr_i[ro])),
      identity_only_same_sign_in_real = sum(sign(pr_r[io]) == is[io]),
      identity_only_median_abs_pcor_identity = ns_med(abs(pr_i[io])), identity_only_median_abs_pcor_real = ns_med(abs(pr_r[io])),
      shared_median_delta_pcor = ns_med(pr_r[sh] - pr_i[sh]),
      realised_fdr_real = ns_realised(sm_$real, es), realised_fdr_identity = ns_realised(sm_$identity, es),
      eta0_real = ns_col(sm_$real, "eta0"), eta0_identity = ns_col(sm_$identity, "eta0"),
      n_floored_real = ns_col(sm_$real, "n_floored"), n_floored_identity = ns_col(sm_$identity, "n_floored"),
      member_realised_fdr_real = ns_col(sm_$real, if (es == "full") "member_realised_fdr" else "member_realised_fdr_strict", NA_character_),
      member_realised_fdr_identity = ns_col(sm_$identity, if (es == "full") "member_realised_fdr" else "member_realised_fdr_strict", NA_character_),
      k_consensus = k_cons,
      a_real = a_real, a_cv_real = num(st$a_cv), heldout_paired_delta_nll = num(st$paired_delta_mean), heldout_paired_se = num(st$paired_se),
      heldout_paired_p = num(st$paired_p), heldout_mean_delta_nll_vs_noprior = num(st$mean_delta_nll_vs_noprior),
      builtin_prior_pcor_real = ns_col(sm_$real, "builtin_prior_pcor"), note = note_a0,
      enrichment_note = ns_enrichment_note(c(real = rp, identity = ip), c(real = nrow(r) - rp, identity = nrow(i) - ip), nP, nN),
      network_status = "built")
    # ---- breakdown: per edge type and per prior source ----
    # edge_type = the 6 pair types and edge_class = the 3 classes (the prior acts on direct pairs
    # only, so the indirect / co-accessibility rows show its knock-on effect); strict edge set: the direct types only
    et_of <- function(keys) { if (!length(keys)) return(character(0)); ab <- tstrsplit(keys, "|", fixed = TRUE); ns_edge_type6(ftype[ab[[1]]], ftype[ab[[2]]]) }
    etr <- et_of(r$pk); eti <- et_of(i$pk); etro <- et_of(ro); etio <- et_of(io); etsh <- et_of(sh); etsame <- et_of(same)
    strata <- if (es == "full") NS_EDGE_TYPES6 else c("enh-gene", "enh-TF")
    brow <- function(kind, s, nu, in_r, in_i, in_sh, in_same, in_ro, in_io)
      data.table(network_set = nset, group = grp, call = cc, network = net, fit = sp$fit, sample = sp$sample, edge_set = es,
                 stratum_kind = kind, stratum = s, n_universe_pairs = nu, edges_real = in_r, edges_identity = in_i, shared = in_sh,
                 shared_same_sign = in_same, real_only = in_ro, identity_only = in_io, called_rate_real = ns_rate(in_r, nu),
                 called_rate_identity = ns_rate(in_i, nu))
    for (s in strata) B[[length(B) + 1]] <- brow("edge_type", s, U6$by_type6[[s]], sum(etr == s), sum(eti == s), sum(etsh == s),
                                                 sum(etsame == s), sum(etro == s), sum(etio == s))
    ccl <- function(x) ns_edge_class(x)
    for (s in if (es == "full") NS_EDGE_CLASSES else "direct_regulatory")
      B[[length(B) + 1]] <- brow("edge_class", s, U6$by_class[[s]], sum(ccl(etr) == s), sum(ccl(eti) == s), sum(ccl(etsh) == s),
                                 sum(ccl(etsame) == s), sum(ccl(etro) == s), sum(ccl(etio) == s))
    cnt <- function(set) c(sum(r$pk %in% set), sum(i$pk %in% set), sum(sh %in% set), sum(same %in% set), sum(ro %in% set), sum(io %in% set))
    v <- cnt(pset); B[[length(B) + 1]] <- brow("prior", "prior_pair", nP, v[1], v[2], v[3], v[4], v[5], v[6])
    B[[length(B) + 1]] <- brow("prior", "non_prior_pair", nN, nrow(r) - v[1], nrow(i) - v[2], length(sh) - v[3], length(same) - v[4],
                               length(ro) - v[5], length(io) - v[6])
    for (so in sources) {
      ks <- intersect(src_map[source == so, pk], pset)
      v <- cnt(ks); B[[length(B) + 1]] <- brow("prior_source", so, length(ks), v[1], v[2], v[3], v[4], v[5], v[6])
    }
  }
  # ---- per-edge table: every pair called in either arm (full network) ----
  rk <- ce$real; ik <- ce$identity; keys <- union(rk$pk, ik$pk)
  if (length(keys)) {
    ab <- tstrsplit(keys, "|", fixed = TRUE); t1 <- unname(ftype[ab[[1]]]); t2 <- unname(ftype[ab[[2]]])
    mr <- match(keys, rk$pk); mi <- match(keys, ik$pk)
    inr <- !is.na(mr); ini <- !is.na(mi)
    cls <- ifelse(inr & ini, ifelse(rk$sign[mr] == ik$sign[mi], "shared_same_sign", "shared_sign_flip"), ifelse(inr, "real_only", "identity_only"))
    et <- ns_edge_type6(t1, t2)
    E[[length(E) + 1]] <- data.table(
      network_set = nset, group = grp, call = cc, network = net, fit = sp$fit, sample = sp$sample, node_1 = ab[[1]], node_2 = ab[[2]],
      type_1 = t1, type_2 = t2, edge_type = et, edge_class = ns_edge_class(et), strict_type = ns_edge_class(et) == "direct_regulatory", prior_pair = keys %in% pkeys,
      prior_sources = pri$sources[match(keys, pri$pk)], in_real = inr, in_identity = ini,
      strict_called_real = inr & rk$strict_called[mr] %in% TRUE, strict_called_identity = ini & ik$strict_called[mi] %in% TRUE,
      class = cls, pcor_real = unname(ap$real$pcor[keys]), pcor_identity = unname(ap$identity$pcor[keys]),
      delta_pcor = unname(ap$real$pcor[keys] - ap$identity$pcor[keys]),
      p_nonnull_real = unname(ap$real$p[keys]), p_nonnull_identity = unname(ap$identity$p[keys]),
      lfdr_real = rk$lfdr[mr], lfdr_identity = ik$lfdr[mi],
      q_perm_real = unname(ns_qall(cf, "real", net, cc)[keys]), q_perm_identity = unname(ns_qall(cf, "identity", net, cc)[keys]))
  }
}
summ <- rbindlist(S); brk <- rbindlist(B)
if (!length(B)) {   # every network of the group excluded (all NOT BUILT, W561; e.g. a 1-sample group's ridge_<s>): 0 rows, its columns
  cols <- ns_columns("value_of_prior_breakdown")
  brk <- as.data.table(setNames(replicate(length(cols), character(0), simplify = FALSE), cols))
}
edges <- if (length(E)) rbindlist(E) else NULL
if (is.null(edges)) {
  cols <- ns_columns("value_of_prior_edges")
  edges <- as.data.table(setNames(replicate(length(cols), character(0), simplify = FALSE), cols))
}
cat("Per network (first call, full / strict): edges real | identity | shared same sign | real-only | identity-only | prior share real / identity | Fisher p real / identity | realised FDR real / identity\n")
print(summ[call == calls[1], .(network, edge_set, edges_real, edges_identity, shared_same_sign, real_only, identity_only,
                                share_prior_real = signif(share_prior_real, 3), share_prior_identity = signif(share_prior_identity, 3),
                                p_real = signif(fisher_p_real, 3), p_identity = signif(fisher_p_identity, 3),
                                fdr_real = signif(realised_fdr_real, 4), fdr_identity = signif(realised_fdr_identity, 4))])
cat(sprintf("Held-out gain of a = %s (module 05 calibration, real arm): paired delta NLL %s (SE %s, p %s)\n", a_real,
            format(num(st$paired_delta_mean)), format(num(st$paired_se)), format(num(st$paired_p))))
cleo_log_count("summary rows", n = nrow(summ)); cleo_log_count("breakdown rows", n = nrow(brk)); cleo_log_count("edge rows", n = nrow(edges))
ns_write(summ, sm@output$summary, "value_of_prior_summary", "no network to compare (internal: a group always has one)")
nb_all <- !length(B) && length(S)
ns_write(brk, sm@output$breakdown, "value_of_prior_breakdown",
         if (nb_all) sprintf("every network of group %s is NOT BUILT in >= 1 arm (CLEO-W561 prior floor; listed in summary.tsv with network_status): nothing to break down, NOT 0 edges", grp) else
           "no network to compare (internal: a group always has one)")
ns_write(edges, sm@output$edges, "value_of_prior_edges",
         if (nb_all) sprintf("every network of group %s is NOT BUILT in >= 1 arm (CLEO-W561 prior floor; listed in summary.tsv with network_status): no edge rows, NOT 0 edges", grp) else
           sprintf("no edge is called in either arm of any network of group %s (every called network is empty, CLEO-W512 in module 05)", grp))
cleo_log_done(sm)
