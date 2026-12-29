# LOCAL reproduction test for module 05 on the keratinocyte data (KerS1, KerS2; group "Healthy").
# Usage: Rscript run_keratinocytes.R <work_dir> <eg_diag_dir> <prior_rds> [quick|full] [pipeline_05_dir]
#   eg_diag_dir: KerS1/KerS2_centred_matrix.csv, selected_features.csv, *_Real_Perm1_all_edges.tsv,
#                Real_Perm1_fused_all_edges.tsv (the reference outputs)
#   pipeline_05_dir (optional): output/results/05_cleo of a run_skin_selection.sh run: its selected_features.tsv
#                and sample/{s}/{s}.feature_matrix.parquet are used INSTEAD of the reference CSVs (the drift test)
# Runs the ported scripts in pipeline order through run_step.R and compares with the reference.
# + cleo_build_sample_network per sample (replicate_edges reads those), cleo_fusion_effect,
# cleo_compare_arms and cleo_compare_groups (real arm only, one group). fusion_effect reads the real prior.
# the downstream steps read the CALLED networks: every network is first called by call_network.R in local_p at
# p_cuts (P > 0.5 / 0.8 / 0.9 = the reference networks exactly) into results/called/p<cut>/<network>/.
# compare_groups gets the comparison design (one Timepoint-0 group, no pair), the consensus
# members fused_<s> + the average / consensus summaries, and writes every comparison table (none is checked here).
# calibration pinned to cleo.calibration.safety_mode lfdr (the old local-FDR safety cut; the default is now perm).
suppressPackageStartupMessages({ library(data.table); library(arrow) })
a <- commandArgs(trailingOnly = TRUE); W <- normalizePath(a[1], mustWork = FALSE); IN <- a[2]; PRIOR <- a[3]
dir.create(W, recursive = TRUE, showWarnings = FALSE)
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
SCR <- normalizePath(file.path(here, "..", "..", "..", "workflow", "scripts", "05_cleo"))
cfg <- list(a_grid = list(0, 0.0025, 0.005, 0.01, 0.015, 0.02, 0.025, 0.03, 0.05, 0.1, 0.15, 0.2, 0.3),
            k_fold = 10, lfdr_cut = 0.5, safety_margin = 0.9, safety_mode = "lfdr", lambda_grid = list(min = 0.001, max = 1e10, n = 100),
            lambda_fusion_range = list(min = 0.01, max = 1e4), maxit = 1000, p_cuts = list(0.5, 0.8, 0.9))
QUICK <- length(a) >= 4 && a[4] == "quick"
PIPE <- if (length(a) >= 5) a[5] else NA     # smoke test only: tiny grids, NOT a reproduction
if (QUICK) { cfg$a_grid <- list(0, 0.025); cfg$lambda_grid$n <- 15; cfg$lambda_fusion_range <- list(min = 5000, max = 15000); cfg$maxit <- 100 }
step <- function(script, input, output, params = list(), wildcards = list(), rule = script) {
  spec <- list(script = file.path(SCR, paste0(script, ".R")), input = input, output = output, params = params,
               wildcards = wildcards, log = list(file.path(W, "logs", paste0(rule, ".log"))), rule = rule)
  f <- tempfile(fileext = ".rds"); saveRDS(spec, f)
  t0 <- Sys.time(); rc <- system2("Rscript", c(file.path(here, "run_step.R"), f))
  cat(sprintf("[%s] %s (%.1f min)\n", if (rc == 0) "ok" else "FAILED", rule, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  if (rc != 0) { cat(tail(readLines(spec$log[[1]]), 25), sep = "\n"); stop("step failed: ", rule) }
}
# ---- inputs in the release formats -------------------------------------------------------------------------------
D <- file.path(W, "inputs"); dir.create(D, showWarnings = FALSE)
if (!is.na(PIPE)) {                              # the pipeline's own features + matrices (drift test)
  file.copy(file.path(PIPE, "global/features/selected_features.tsv"), file.path(D, "selected_features.tsv"), overwrite = TRUE)
  for (s in c("KerS1", "KerS2")) file.copy(file.path(PIPE, "sample", s, paste0(s, ".feature_matrix.parquet")), file.path(D, paste0(s, ".feature_matrix.parquet")), overwrite = TRUE)
} else {
sf <- fread(file.path(IN, "selected_features.csv")); sf[type == "Enhancer_new", type := "Enhancer"]
fwrite(sf, file.path(D, "selected_features.tsv"), sep = "\t")
for (s in c("KerS1", "KerS2")) {
  m <- read.csv(file.path(IN, paste0(s, "_centred_matrix.csv")), row.names = 1, check.names = FALSE)
  colnames(m) <- gsub(".", "-", colnames(m), fixed = TRUE)
  write_parquet(cbind(data.frame(metacell = rownames(m)), m), file.path(D, paste0(s, ".feature_matrix.parquet")))
}
}
pn <- as.data.frame(readRDS(PRIOR)); fwrite(pn[, c("node_1", "node_2", "method")], file.path(D, "prior_network.data.tsv.gz"), sep = "\t")
G <- "Healthy"; PR <- "real"; R <- file.path(W, "results")
smps <- c("KerS1", "KerS2")
mat <- function(s) file.path(D, paste0(s, ".feature_matrix.parquet"))
pe  <- file.path(R, "prior_edges.tsv")
step("prepare_real_prior", list(prior = file.path(D, "prior_network.data.tsv.gz"), features = file.path(D, "selected_features.tsv")),
     list(pe), rule = "cleo_prepare_real_prior")
for (s in smps) step("calibrate_prior", list(matrix = mat(s), prior = pe), list(file.path(R, paste0(s, ".calibration.tsv"))),
                     cfg[c("a_grid", "k_fold", "lfdr_cut", "safety_margin", "safety_mode", "lambda_grid")], list(group = G, prior = PR, sample = s),
                     rule = paste0("cleo_calibrate_prior_", s))
step("choose_prior_strength", list(tables = as.list(file.path(R, paste0(smps, ".calibration.tsv")))),
     list(strength = file.path(R, "prior_strength.yaml"), summary = file.path(R, "calibration_summary.tsv")),
     list(choice_rule = "best"), list(group = G, prior = PR), rule = "cleo_choose_prior_strength")
for (s in smps) step("tune_ridge", list(matrix = mat(s), prior = pe, strength = file.path(R, "prior_strength.yaml")),
                     list(lam = file.path(R, paste0(s, ".ridge.tsv")), folds = file.path(R, paste0(s, ".folds.tsv"))),
                     cfg[c("k_fold", "lambda_grid")], list(group = G, prior = PR, sample = s), rule = paste0("cleo_tune_ridge_", s))
step("fit_fusion", list(matrices = as.list(sapply(smps, mat)), ridge = as.list(file.path(R, paste0(smps, ".ridge.tsv"))),
                        folds = as.list(file.path(R, paste0(smps, ".folds.tsv"))), prior = pe, strength = file.path(R, "prior_strength.yaml")),
     list(fit = file.path(R, "fusion_fit.rds"), cv = file.path(R, "fusion_cv.tsv"), cv_per_sample = file.path(R, "fusion_cv_per_sample.tsv")),   # as the rule
     c(cfg[c("lambda_fusion_range", "maxit")], list(samples = as.list(smps))), list(group = G, prior = PR), rule = "cleo_fit_fusion")
step("build_network", list(fit = file.path(R, "fusion_fit.rds"), matrices = as.list(sapply(smps, mat)),
                           ridge = as.list(file.path(R, paste0(smps, ".ridge.tsv"))), prior = pe,
                           strength = file.path(R, "prior_strength.yaml"), features = file.path(D, "selected_features.tsv")),
     list(edges = file.path(R, "edges.tsv.gz"), summary = file.path(R, "network_summary.tsv"), graph = file.path(R, "network.graphml")),
     list(p_cuts = cfg$p_cuts, samples = as.list(smps), consensus_min_samples = "all"), list(group = G, prior = PR),
     rule = "cleo_build_network")   # explicit now: NULL is CLEO-E504
se <- function(s, f = "edges.tsv.gz") file.path(R, "sample_network", s, f)
for (s in smps) step("build_sample_network", list(matrix = mat(s), ridge = file.path(R, paste0(s, ".ridge.tsv")), prior = pe,
                                                  strength = file.path(R, "prior_strength.yaml"), features = file.path(D, "selected_features.tsv")),
                     list(edges = se(s), summary = se(s, "network_summary.tsv"), graph = se(s, "network.graphml")),
                     list(p_cuts = cfg$p_cuts, group_samples = as.list(smps)), list(group = G, prior = PR, sample = s),
                     rule = paste0("cleo_build_sample_network_", s))
# ---- calling (local_p at p_cuts: the reference networks) + the downstream steps on the called networks ----
calls <- paste0("p", unlist(cfg$p_cuts))
nets <- c(paste0("fused_", smps), "average", "consensus", paste0("single_", smps))
cspec <- function(net) {        # = 05_cleo.smk call_spec()
  if (net %in% c("average", "consensus"))
    return(list(kind = net, pcor_col = "pcor_average", p_col = paste0("p_nonnull_", net), p_raw_col = paste0("p_nonnull_", net, "_raw"),
                members = as.list(smps), floor = TRUE, summary_network = net))
  s <- sub("^(fused|single)_", "", net)
  if (startsWith(net, "fused_")) return(list(kind = "sample", pcor_col = paste0("pcor_", s), p_col = paste0("p_nonnull_", s),
                                             p_raw_col = paste0("p_nonnull_", s), members = list(), floor = FALSE, summary_network = s))
  list(kind = "sample", pcor_col = "pcor", p_col = "p_nonnull", p_raw_col = "p_nonnull", members = list(), floor = FALSE, summary_network = s)
}
cdir <- function(net) if (startsWith(net, "single_")) file.path(R, "sample_network", sub("^single_", "", net)) else R
cf <- function(net, cl, what = "called_edges.tsv.gz") file.path(R, "called", cl, net, what)
for (cl in calls) for (net in nets)
  step("call_network", list(edges = file.path(cdir(net), "edges.tsv.gz"), summary = file.path(cdir(net), "network_summary.tsv"),
                            features = file.path(D, "selected_features.tsv"), prior = pe, strength = file.path(R, "prior_strength.yaml")),
       list(edges = cf(net, cl), pagerank = cf(net, cl, "pagerank.tsv"), summary = cf(net, cl, "summary.tsv")),
       list(spec = cspec(net), mode = "local_p", threshold = as.numeric(sub("^p", "", cl)), consensus_min_samples = "all",
            lfdr_cut = cfg$lfdr_cut, safety_margin = cfg$safety_margin, damping = 0.85),
       list(group = G, prior = PR, call = cl, network = net), rule = paste0("cleo_call_network_", cl, "_", net))
called <- function(nn, whats = "called_edges.tsv.gz") {      # = 05_cleo.smk called_entries(): files + keys
  g <- expand.grid(w = whats, c = calls, n = nn, stringsAsFactors = FALSE)
  list(f = as.list(mapply(function(n, c, w) cf(n, c, w), g$n, g$c, g$w, USE.NAMES = FALSE)),
       k = as.list(sprintf("%s|%s|%s|%s|%s", G, PR, g$n, g$c, g$w)))
}
c_rep <- called(paste0("single_", smps)); c_fe <- called(c(rbind(paste0("fused_", smps), paste0("single_", smps))))
c_arm <- called(nets); c_sum <- called(c("average", "consensus"), "summary.tsv"); c_grp <- called(c("average", "consensus", paste0("fused_", smps), paste0("single_", smps)))   # + the consensus members
step("replicate_edges", list(sample_edges = as.list(sapply(smps, se)), called = c_rep$f),
     list(table = file.path(R, "replication.tsv"), ridge_edges = file.path(R, "ridge_edges.tsv.gz")),
     list(calls = as.list(calls), called_keys = c_rep$k, samples = as.list(smps)), list(group = G, prior = PR), rule = "cleo_replicate_edges")
step("fusion_effect", list(group_edges = file.path(R, "edges.tsv.gz"), group_summary = file.path(R, "network_summary.tsv"),
                           sample_edges = as.list(sapply(smps, se)), real_prior = pe, called = c_fe$f),
     list(file.path(R, "fusion_effect.tsv")), list(calls = as.list(calls), called_keys = c_fe$k, samples = as.list(smps)), list(group = G, prior = PR),
     rule = "cleo_fusion_effect")
step("compare_arms", list(group_edges = list(file.path(R, "edges.tsv.gz")), strengths = list(file.path(R, "prior_strength.yaml")),
                          real_prior = pe, replication = list(file.path(R, "replication.tsv")), fusion_effect = list(file.path(R, "fusion_effect.tsv")),
                          sample_edges = as.list(sapply(smps, se)), called = c(c_arm$f, c_sum$f)),
     list(file.path(R, "arms_summary.tsv")), list(priors = list(PR), samples = as.list(smps), single_sample = TRUE, calls = as.list(calls),
                                                  called_keys = c(c_arm$k, c_sum$k)),
     list(group = G), rule = "cleo_compare_arms")
step("compare_groups", list(group_edges = list(file.path(R, "edges.tsv.gz")), strengths = list(file.path(R, "prior_strength.yaml")),
                            sample_edges = as.list(sapply(smps, se)), arms = list(file.path(R, "arms_summary.tsv")), real_prior = pe, called = c(c_grp$f, c_sum$f)),
     list(summary = file.path(R, "comparisons_summary.tsv"), edges = file.path(R, "between_group_edges.tsv.gz"),
          groups = file.path(R, "comparison_groups.tsv"), pairs = file.path(R, "comparison_pairs.tsv"),
          kvr_edges = file.path(R, "k_vs_rest_edges.tsv.gz"), kvr_summary = file.path(R, "k_vs_rest_summary.tsv"),
          donor_matrix = file.path(R, "donor_matrix.tsv"), donor_recurrence = file.path(R, "donor_recurrence.tsv.gz"),
          readme = file.path(R, "README_comparisons.txt")),
     # one group, one level: the comparison design of grouping.py comparison_design (Skin = one Timepoint-0 group)
     list(groups = list(G), priors = list(PR), group_samples = setNames(list(as.list(smps)), G), single_sample = TRUE, calls = as.list(calls),
          called_keys = c(c_grp$k, c_sum$k),
          design = list(level = "Condition", columns = "Condition", multi_column = FALSE, pair_rule = "rule", k_vs_rest = TRUE,
                        group = G, group_order = 1L, group_timepoint = "0", group_timepoint_min = 0, group_condition = G,
                        group_labels = paste0("Condition=", G), group_is_reference = TRUE, group_n_samples = length(smps),
                        group_samples = paste(smps, collapse = ","), pair_a = character(0), pair_b = character(0),
                        pair_kept = logical(0), pair_reason = character(0))),
     list(), rule = "cleo_compare_groups")
cat("ALL STEPS DONE\n")
