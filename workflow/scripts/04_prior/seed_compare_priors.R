# Rule prior_seed_compare_priors (checkpoint; opt-in side target prior_seed_sensitivity_all
# "plus seed sensitivity check (2-3 seeds) reported").
# Each extra seed's prior (rules prior_seed_*: scan_motifs.R, build_network.R, restrict_to_data.R, select_features.R,
# prepare_real_prior.R, all UNCHANGED, seed = the extra seed) vs the MAIN prior (the run's seed), at five levels:
#   motif_hits               TF -> peak rows of the motif scan (key tf, peak, method)       04_prior/global/motif_hits.parquet
#   prior_all_peaks          the prior over all peaks (key node_1, node_2, method)          prior_network.tsv.gz
#   prior_data               restricted to the variable genes / peaks (same key)            prior_network.data.tsv.gz
#   prior_selected_features  unique feature pairs among the MAIN selected features          05_cleo/global/prior/real/prior_edges.tsv
#                            (what the fit uses, 0/1; a pair counts once; per source: pairs with that source)
#   selected_features        the feature set module 05 would select with the seed's prior   selected_features.tsv
# Per level: n_ref, n_seed, identical, added (seed only), dropped (main only), jaccard = identical / union (NA when both
# are empty), changed_values (key in both, other values: motif_ids / best_score, or the pair's sources), by source (prior
# method) and by edge type; + the seed's tie counts (tied peaks that reached the random step).
# Tie counts: parsed from each side scan's log (scan_motifs.R REPORT lines and W403 lines; the scan writes them only to
# its log). They are the same for every seed (the steps before the random one do not use it), checked.
# FAIL HARD (CLEO-E582) when a difference cannot come from the random tie step: a non-motif prior row differs; a motif
# row differs whose motifs left no tied peak to the random step; the tie counts differ between seeds; a scan log is
# unreadable.
# Outputs: prior_comparison.tsv, tie_counts.tsv, refit_plan.tsv (refit = yes when the prior among the selected features
# differs: then the network check refits the single-sample networks with that seed's prior).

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
suppressPackageStartupMessages(library(data.table))

inp <- snakemake@input; p <- snakemake@params
seeds <- as.integer(unlist(p$seeds)); ref_seed <- as.integer(p$ref_seed)
per_seed <- function(k) { x <- as.character(unlist(inp[[k]])); if (length(x) != length(seeds)) cleo_fail("E901", sprintf("input %s: %d files for %d seeds", k, length(x), length(seeds))); x }
f_motifs <- per_seed("motifs"); f_prior <- per_seed("prior"); f_data <- per_seed("data"); f_edges <- per_seed("edges")
f_feat <- per_seed("features"); f_log <- per_seed("scan_logs")
COLL <- c(CORE = "JASPAR2024_CORE", UNVALIDATED = "JASPAR2024_UNVALIDATED")
is_motif_method <- function(m) m %in% COLL

# ── readers ──────────────────────────────────────────────────────────────────────────────────────────────────────
read_motifs <- function(f) {
  d <- as.data.table(arrow::read_parquet(f))
  if (!all(c("tf", "peak", "method", "motif_ids", "best_score") %in% names(d))) cleo_fail("E901", sprintf("%s: not a motif_hits table", f))
  d[, kk := paste(tf, peak, method, sep = "|")][, value := paste(motif_ids, format(best_score, digits = 15), sep = "|")][]
}
read_prior <- function(f) {
  d <- cleo_read_prior_tsv(f)
  d[, kk := paste(node_1, node_2, method, sep = "|")][, value := ""][]
}
read_edges <- function(f) {                         # prepare_real_prior.R output: node_1 < node_2, sources, n_sources
  d <- fread(f, sep = "\t", colClasses = "character", na.strings = NULL)   # fread, as prepare_real_prior.R (quoted fields)
  if (!all(c("node_1", "node_2", "sources") %in% names(d))) cleo_fail("E901", sprintf("%s: not a prior_edges table", f))
  d[, kk := paste(node_1, node_2, sep = "|")][, value := sources][]
}
read_features <- function(f) {
  d <- fread(f, sep = "\t", colClasses = "character", na.strings = NULL)   # select_features.R writes quoted fields
  d[, kk := feature][, value := type][]
}
tfs <- fread(inp$tfs, sep = "\t", colClasses = "character", na.strings = NULL)$feature
main_feat <- read_features(inp$main_features)
ftype <- setNames(main_feat$type, main_feat$feature)

# edge type of a prior row: every prior row links one region (peak) to one gene; TF-enhancer = a motif row or a TF gene.
# Peak names: chr-start-end (general prior, ArchR) or chr_start_end / chr:start-end
PEAK_RE <- "^chr[^[:space:]]*[-_:][0-9]+[-_][0-9]+$"
prior_edge_type <- function(d) {
  pk1 <- grepl(PEAK_RE, d$node_1); pk2 <- grepl(PEAK_RE, d$node_2)
  gene <- ifelse(pk1, d$node_2, d$node_1)
  ifelse(xor(pk1, pk2), ifelse(is_motif_method(d$method) | gene %in% tfs, "TF-enhancer", "enhancer-gene"), "other")
}
# edge type of a selected-feature pair (= module 05 call_lib.R call_edge_types, from the MAIN feature types)
pair_edge_type <- function(d) {
  t1 <- unname(ftype[d$node_1]); t2 <- unname(ftype[d$node_2])
  if (anyNA(t1) || anyNA(t2)) cleo_fail("E582", "a prior pair among the selected features has a node that is not a selected feature")
  e1 <- t1 == "Enhancer"; e2 <- t2 == "Enhancer"; other <- ifelse(e1, t2, t1); one <- xor(e1, e2)
  ifelse(one & other == "TF", "TF-enhancer", ifelse(one & other == "HVG", "enhancer-gene", "other"))
}

# ── one comparison row ───────────────────────────────────────────────────────────────────────────────────────────
cmp_row <- function(r, s) {
  rk <- unique(r$kk); sk <- unique(s$kk)
  both <- intersect(rk, sk); un <- union(rk, sk)
  rv <- r[!duplicated(kk)][match(both, kk), value]; sv <- s[!duplicated(kk)][match(both, kk), value]
  data.table(n_ref = length(rk), n_seed = length(sk), identical = length(both), added = length(setdiff(sk, rk)),
             dropped = length(setdiff(rk, sk)), jaccard = if (length(un)) length(both) / length(un) else NA_real_,
             changed_values = sum(rv != sv))
}
# all + per source + per edge type; `src` = function(d) -> list of (row index, source) pairs
compare_level <- function(level, r, s, sources_of, etype_of) {
  r[, etype := etype_of(r)]; s[, etype := etype_of(s)]
  out <- list(cbind(data.table(level = level, source = "all", edge_type = "all"), cmp_row(r, s)))
  rs <- sources_of(r); ss <- sources_of(s)
  for (m in sort(unique(c(rs$source, ss$source)), method = "radix"))
    out[[length(out) + 1]] <- cbind(data.table(level = level, source = m, edge_type = "all"),
                                    cmp_row(r[rs[source == m, i]], s[ss[source == m, i]]))
  for (e in sort(unique(c(r$etype, s$etype)), method = "radix"))
    out[[length(out) + 1]] <- cbind(data.table(level = level, source = "all", edge_type = e), cmp_row(r[etype == e], s[etype == e]))
  rbindlist(out)
}
src_method <- function(d) data.table(i = seq_len(nrow(d)), source = d$method)
src_split <- function(d) {                          # prior_edges: "ChIP-Atlas,JASPAR2024_CORE" -> one row per source
  sp <- strsplit(d$sources, ",", fixed = TRUE)
  data.table(i = rep(seq_len(nrow(d)), lengths(sp)), source = unlist(sp))
}
src_all <- function(d) data.table(i = integer(0), source = character(0))

# ── tie counts from a scan log ───────────────────────────────────────────────────────────────────────────────────
parse_scan_log <- function(f, seed) {
  x <- readLines(f, warn = FALSE, encoding = "UTF-8")
  if (!any(grepl("^======== FINISHED", x))) cleo_fail("E582", sprintf("seed %d: the scan log %s is not a finished prior_scan_motifs log", seed, f))
  st <- regmatches(x, regexec("^REPORT settings: .* cap ties: ([a-z_]+) \\|", x)); st <- unique(unlist(lapply(Filter(length, st), `[`, 2)))
  if (length(st) != 1 || st != p$cap_ties) cleo_fail("E582", sprintf("seed %d: %s ran with cap ties %s, the config says %s", seed, f, paste(st, collapse = "/"), p$cap_ties))
  rows <- list(); rnd <- list()
  for (cl in names(COLL)) {
    none <- grep(sprintf("^REPORT %s cap: no motif over", cl), x, value = TRUE)
    capd <- regmatches(x, regexec(sprintf("^REPORT %s capped motifs: ([0-9]+) \\| cut inside a score tie: ([0-9]+) \\|", cl), x))
    capd <- Filter(length, capd)
    tot <- regmatches(x, regexec(sprintf("^REPORT %s tie totals over the ([0-9]+) motifs cut inside a tie: tied peaks ([0-9]+) \\| resolved by summit distance ([0-9]+) \\| by accessibility ([0-9]+) \\| left to random ([0-9]+) \\(in ([0-9]+) motifs\\) \\| places filled from ties ([0-9]+)", cl), x))
    tot <- Filter(length, tot)
    nk <- Filter(length, regmatches(x, regexec(sprintf("^REPORT %s cap \\([^ ]+ x [0-9]+ peaks = ([0-9]+)\\)", cl), x)))
    if (!length(none) && !length(tot)) {
      if (cl == "CORE" || any(grepl(sprintf("^── %s: scanning", cl), x)))
        cleo_fail("E582", sprintf("seed %d: no %s cap line in the scan log %s (format changed?)", seed, cl, f))
      next
    }
    if (length(none)) {
      rows[[cl]] <- data.table(seed = seed, collection = COLL[[cl]], n_keep = NA_integer_, motifs_capped = 0L, motifs_cut_in_tie = 0L,
                               tied_peaks = 0L, resolved_by_summit = 0L, resolved_by_accessibility = 0L, left_to_random = 0L,
                               motifs_with_random_ties = 0L, places_filled_from_ties = 0L)
    } else {
      v <- as.integer(tot[[1]][-1]); cp <- as.integer(capd[[1]][-1])
      rows[[cl]] <- data.table(seed = seed, collection = COLL[[cl]], n_keep = as.integer(nk[[1]][2]), motifs_capped = cp[1],
                               motifs_cut_in_tie = cp[2], tied_peaks = v[2], resolved_by_summit = v[3], resolved_by_accessibility = v[4],
                               left_to_random = v[5], motifs_with_random_ties = v[6], places_filled_from_ties = v[7])
    }
    # per motif (W403 Detail lines; each warning is printed twice, to the log and to stderr -> unique)
    w <- regmatches(x, regexec(sprintf("Detail : %s motif ([^ ]+) \\(.*\\): [0-9]+ hits, .* ([0-9]+) left to random; kept [0-9]+$", cl), x))
    w <- unique(do.call(rbind, lapply(Filter(length, w), function(m) data.frame(motif = m[2], n_random = as.integer(m[3])))))
    rnd[[cl]] <- if (is.null(w)) character(0) else w$motif[w$n_random > 0]
    if (sum(if (is.null(w)) 0L else w$n_random) != rows[[cl]]$left_to_random)
      cleo_fail("E582", sprintf("seed %d, %s: the per-motif W403 lines (%d left to random) do not add up to the tie total (%d) in %s",
                                seed, cl, sum(if (is.null(w)) 0L else w$n_random), rows[[cl]]$left_to_random, f))
  }
  list(table = rbindlist(rows), random_motifs = rnd)
}

# ── main ─────────────────────────────────────────────────────────────────────────────────────────────────────────
M <- list(motif_hits = read_motifs(inp$main_motifs), prior_all_peaks = read_prior(inp$main_prior),
          prior_data = read_prior(inp$main_data), prior_selected_features = read_edges(inp$main_edges))
cat(sprintf("REPORT main prior (seed %d): %d motif rows | %d prior rows (all peaks) | %d prior rows (data) | %d prior pairs among the %d selected features\n",
            ref_seed, nrow(M$motif_hits), nrow(M$prior_all_peaks), nrow(M$prior_data), nrow(M$prior_selected_features), nrow(main_feat)))
tables <- list(); ties <- list(); plan <- list(); changed <- list()
for (k in seq_along(seeds)) {
  sd <- seeds[k]
  cat(sprintf("\n── seed %d vs %d ──\n", sd, ref_seed))
  tl <- parse_scan_log(f_log[k], sd); ties[[k]] <- tl$table
  S <- list(motif_hits = read_motifs(f_motifs[k]), prior_all_peaks = read_prior(f_prior[k]), prior_data = read_prior(f_data[k]),
            prior_selected_features = read_edges(f_edges[k]))
  sf <- read_features(f_feat[k])
  # E582 guards: only the random tie step may differ
  for (lv in c("prior_all_peaks", "prior_data")) {
    a <- M[[lv]][!is_motif_method(method), kk]; b <- S[[lv]][!is_motif_method(method), kk]
    if (length(setdiff(a, b)) || length(setdiff(b, a)))
      cleo_fail("E582", sprintf("seed %d, %s: %d non-motif prior rows only in the main prior, %d only in the seed's (e.g. %s)", sd, lv,
                                length(setdiff(a, b)), length(setdiff(b, a)), c(setdiff(a, b), setdiff(b, a))[1]))
  }
  mh <- rbind(M$motif_hits[, .(kk, value, method, motif_ids, side = "main")], S$motif_hits[, .(kk, value, method, motif_ids, side = "seed")])
  diff_keys <- mh[, .(n = .N, nv = uniqueN(value)), by = kk][n == 1 | nv > 1, kk]
  if (length(diff_keys)) {
    rm_all <- unlist(tl$random_motifs)
    bad <- mh[kk %in% diff_keys, .(ok = any(strsplit(paste(motif_ids, collapse = ";"), ";", fixed = TRUE)[[1]] %in% rm_all)), by = kk][ok == FALSE]
    if (nrow(bad)) cleo_fail("E582", sprintf("seed %d: %d motif rows differ although none of their motifs left a tied peak to the random step (e.g. %s)", sd, nrow(bad), bad$kk[1]))
  }
  et <- list(motif_hits = function(d) rep("TF-enhancer", nrow(d)), prior_all_peaks = prior_edge_type, prior_data = prior_edge_type,
             prior_selected_features = pair_edge_type)
  so <- list(motif_hits = src_method, prior_all_peaks = src_method, prior_data = src_method, prior_selected_features = src_split)
  tb <- rbindlist(lapply(names(M), function(lv) compare_level(lv, copy(M[[lv]]), copy(S[[lv]]), so[[lv]], et[[lv]])))
  tb <- rbind(tb, compare_level("selected_features", copy(main_feat), copy(sf), src_all, function(d) d$type))
  tt <- tl$table
  # tie counts (fix S3): a motif collection's row = that collection's; a source = "all" row = the total over
  # the collections; any other source (ChIP-Atlas, PCHi-C, TSS links, ...) has no motif cap, so NA (not the JASPAR total)
  tie_of <- function(col) {
    v <- as.numeric(tt[[col]][match(tb$source, tt$collection)])     # NA unless the source is a motif collection
    v[tb$source == "all"] <- sum(as.numeric(tt[[col]]))
    v
  }
  tb[, `:=`(ties_left_to_random = tie_of("left_to_random"), motifs_with_random_ties = tie_of("motifs_with_random_ties"))]
  tables[[k]] <- cbind(data.table(seed = sd, ref_seed = ref_seed), tb)
  for (lv in names(M)) {                             # keys for the union over seeds (plain summary line)
    a_k <- unique(M[[lv]]$kk); b_k <- unique(S[[lv]]$kk)
    changed[[length(changed) + 1]] <- data.table(level = lv, kk = c(setdiff(a_k, b_k), setdiff(b_k, a_k)),
                                                 what = c(rep("dropped", length(setdiff(a_k, b_k))), rep("added", length(setdiff(b_k, a_k)))))
  }
  a <- tb[level == "prior_selected_features" & source == "all" & edge_type == "all"]
  f <- tb[level == "selected_features" & source == "all" & edge_type == "all"]
  feat_changed <- f$added + f$dropped + f$changed_values > 0
  refit <- a$added + a$dropped > 0
  reason <- if (refit) sprintf("prior among the selected features differs: %d pairs added, %d dropped of %d", a$added, a$dropped, a$n_ref) else
    if (a$changed_values > 0) sprintf("prior identical for seed %d (same %d pairs; %d pairs list other sources, which the fit does not use: it reads the prior as 0/1), no refit needed", sd, a$n_ref, a$changed_values) else
    sprintf("prior identical for seed %d, no refit needed", sd)
  plan[[k]] <- data.table(seed = sd, ref_seed = ref_seed, prior_pairs_ref = a$n_ref, prior_pairs_seed = a$n_seed, pairs_added = a$added,
                          pairs_dropped = a$dropped, features_changed = feat_changed, refit = if (refit) "yes" else "no", reason = reason)
  for (lv in unique(tb$level)) {
    r <- tb[level == lv & source == "all" & edge_type == "all"]
    cat(sprintf("REPORT seed %d vs %d, %-24s: %d vs %d | identical %d | added %d | dropped %d | Jaccard %s | changed values %s\n", sd, ref_seed, lv,
                r$n_ref, r$n_seed, r$identical, r$added, r$dropped, format(round(r$jaccard, 6)), format(r$changed_values)))
  }
  cat(sprintf("REPORT seed %d: tied peaks left to the random step %d (in %d motifs) | refit %s: %s\n", sd, sum(tt$left_to_random),
              sum(tt$motifs_with_random_ties), plan[[k]]$refit, reason))
  if (feat_changed)
    cleo_warn("W580", sprintf("seed %d: the selection would keep %d other features (%d added, %d dropped, %d with another type); the network check keeps the main feature set",
                              sd, f$added + f$dropped, f$added, f$dropped, f$changed_values))
}
ties <- rbindlist(ties)
chk <- unique(ties[, !"seed"])
if (nrow(chk) != uniqueN(ties$collection))
  cleo_fail("E582", sprintf("the tie counts differ between the seeds (they cannot: the steps before the random one do not use the seed):\n%s",
                            paste(capture.output(print(ties)), collapse = "\n")))
cat("\nREPORT tie counts (identical for every seed, checked):\n"); print(ties[seed == seeds[1], !"seed"], row.names = FALSE)

# plain summary lines: "seeds 1, 2, 3 change X of Y prior edges (Z %)" per level (X = main edges missing in >= 1 seed)
changed <- unique(rbindlist(changed))
lab <- c(motif_hits = "motif (TF -> peak) rows", prior_all_peaks = "prior rows over all peaks", prior_data = "prior rows on the variable genes / peaks",
         prior_selected_features = "prior pairs among the selected features (what the fit uses)")
seeds_txt <- if (length(seeds) > 1) sprintf("seeds %s", paste(seeds, collapse = ", ")) else sprintf("seed %d", seeds)
lines <- sprintf("The motif cap's random tie step: %d tied peak(s) in %d motif(s) reached it (cap_ties %s; the same for every seed).",
                 sum(ties[seed == seeds[1]]$left_to_random), sum(ties[seed == seeds[1]]$motifs_with_random_ties), p$cap_ties)
for (lv in names(M)) {
  n_ref <- uniqueN(M[[lv]]$kk); x <- changed[level == lv & what == "dropped", uniqueN(kk)]; ad <- changed[level == lv & what == "added", uniqueN(kk)]
  lines <- c(lines, sprintf("%s change %d of %d %s of seed %d (%s %%)%s", seeds_txt, x, n_ref, lab[[lv]], ref_seed,
                            if (n_ref) formatC(100 * x / n_ref, format = "f", digits = 2) else "NA",
                            if (x + ad) sprintf(": %d are missing in at least one seed, %d others appear in at least one seed instead", x, ad) else ""))
}
fc <- rbindlist(plan)[features_changed == TRUE, seed]
lines <- c(lines, if (length(fc)) sprintf("The feature selection would change with seed(s) %s (CLEO-W580; see level selected_features); the network check keeps the main feature set.", paste(fc, collapse = ", "))
                  else sprintf("The selected feature set is the same for every seed (%d features).", nrow(main_feat)))
cat("\n", paste0("SUMMARY ", lines, "\n"), sep = "")
writeLines(lines, snakemake@output[["summary"]])

cleo_write_table(rbindlist(tables), snakemake@output[["table"]], "no seed compared", sep = "\t", na = "NA", quote = FALSE)
cleo_write_table(ties, snakemake@output[["ties"]], "no scan log parsed", sep = "\t", na = "NA", quote = FALSE)
cleo_write_table(rbindlist(plan), snakemake@output[["plan"]], "no seed compared", sep = "\t", na = "NA", quote = FALSE)
cleo_log_done(snakemake)
