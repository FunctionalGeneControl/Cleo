# Counts for seed_sensitivity.sh (no rows printed). Usage: Rscript compare_seeds.R <out_dir> <legacy skin run_dir> <cleo_repo>
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); OUT <- a[1]; BASE <- a[2]; CLEO <- a[3]
cleo_fail <- function(code, detail = "") stop(paste0("CLEO-", code, " ", detail), call. = FALSE)
source(file.path(CLEO, "workflow/scripts/03_features/features_lib.R")); source(file.path(CLEO, "workflow/scripts/04_prior/prior_lib.R")); source(file.path(CLEO, "workflow/scripts/common/cleo_tables.R"))
feats <- fread(file.path(Sys.getenv("CLEO_SKIN_INPUTS"), "eg_diag", "selected_features.csv"))$feature   # env CLEO_SKIN_INPUTS
rd <- function(run, f) cleo_read_prior_tsv(file.path(run, "output/results/04_prior/global", f))
runs <- c(seed42 = file.path(OUT, "seed_42"), seed1 = file.path(OUT, "seed_1"), seed2 = file.path(OUT, "seed_2"), skin_legacy = BASE)
net <- lapply(runs, rd, "prior_network.tsv.gz"); dat <- lapply(runs, rd, "prior_network.data.tsv.gz")
f245 <- lapply(dat, function(d) d[node_1 %in% feats & node_2 %in% feats & node_1 != node_2])
for (r in names(runs)[1:3]) {
  tot <- grep("tie totals", readLines(file.path(runs[[r]], "output/logs/04_prior/global/prior_scan_motifs.log")), value = TRUE)
  cat(r, "|", paste(unique(sub("^REPORT ", "", tot)), collapse = "\n          "), "\n")
}
dif <- function(x, y) nrow(fsetdiff(x, y)) + nrow(fsetdiff(y, x))
cat("\nedges differing (rows in one and not the other, both directions), motif methods only (the other layers do not depend on the scan)\n")
cat(sprintf("%-26s %14s %14s %14s %14s\n", "pair", "all peaks", "data level", "245 features", "245 CORE rows"))
for (pr in list(c("seed42", "seed1"), c("seed42", "seed2"), c("seed1", "seed2"), c("seed42", "skin_legacy"))) {
  m <- function(l, k) l[[k]][grepl("^JASPAR", method)]
  cat(sprintf("%-26s %14d %14d %14d %14d\n", paste(pr, collapse = " vs "), dif(m(net, pr[1]), m(net, pr[2])), dif(m(dat, pr[1]), m(dat, pr[2])),
              dif(m(f245, pr[1]), m(f245, pr[2])), dif(f245[[pr[1]]][method == "JASPAR2024_CORE"], f245[[pr[2]]][method == "JASPAR2024_CORE"])))
}
cat(sprintf("\nrows (motif methods): all peaks %s | data level %s | 245 features %s (seed 42)\n", nrow(net$seed42[grepl("^JASPAR", method)]),
            nrow(dat$seed42[grepl("^JASPAR", method)]), nrow(f245$seed42[grepl("^JASPAR", method)])))
same_other <- all(sapply(names(runs)[2:3], function(r) dif(net$seed42[!grepl("^JASPAR", method)], net[[r]][!grepl("^JASPAR", method)]) == 0))
cat("non-motif layers identical across seeds:", same_other, "\n")
