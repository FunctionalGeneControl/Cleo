# Builds the two JASPAR 2024 PWM resources of module 04 from the official JASPAR 2024 sqlite.
# NOT a pipeline rule: run once, then put the files on Zenodo / into resources.cache_dir (resources/manifest.yaml).
#
#   Rscript workflow/scripts/04_prior/builders/build_jaspar_pwms.R <JASPAR2024.sqlite> <out_dir>
#
# Input: https://jaspar.elixir.no/download/database/JASPAR2024.sqlite (md5 9b1bf9fd405e8b7b3d5c2d010fe21109, 10,440,704
# bytes, checked; JASPAR licence CC BY 4.0, wording UNVERIFIED).
# Recipe (the one that reproduces every count Skin logged and the 245 prior; prep tests/RESULTS.txt):
#   JASPAR2024_CORE_pwm.rds         collection CORE, species 9606 (human, 720) + 10090 (mouse, 153), latest version of
#                                   each matrix (all_versions = FALSE), de-duplicated by matrix ID -> 872 PWMs
#   JASPAR2024_UNVALIDATED_pwm.rds  collection UNVALIDATED, species 9606 -> 303 PWMs
#   TFBSTools::toPWM() defaults (log2 probability ratio, pseudocount 0.8, uniform background); names() = matrix IDs.
# Prints the md5 of each .rds (depends on the R version that wrote it) and its content fingerprint
# (cleo_pwm_fingerprint, independent of the R version), which prior_scan_motifs checks (E406).
suppressPackageStartupMessages({ library(TFBSTools); library(RSQLite) })
a <- commandArgs(TRUE); if (length(a) != 2) stop("usage: Rscript build_jaspar_pwms.R <JASPAR2024.sqlite> <out_dir>")
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
cleo_c_rank <- function(x) match(x, sort(unique(x), method = "radix"))
source(file.path(here, "..", "prior_lib.R"))
SQLITE_MD5 <- "9b1bf9fd405e8b7b3d5c2d010fe21109"
md5 <- unname(tools::md5sum(a[1]))
cat("sqlite", a[1], "md5", md5, "\n")
if (!identical(md5, SQLITE_MD5)) stop(sprintf("JASPAR2024.sqlite md5 %s, expected %s (another release or a damaged download)", md5, SQLITE_MD5))
dir.create(a[2], recursive = TRUE, showWarnings = FALSE)
con <- dbConnect(SQLite(), a[1])
h <- getMatrixSet(con, list(collection = "CORE", species = 9606, all_versions = FALSE))
m <- getMatrixSet(con, list(collection = "CORE", species = 10090, all_versions = FALSE))
core <- c(h, m); core <- core[!duplicated(ID(core))]
unval <- getMatrixSet(con, list(collection = "UNVALIDATED", species = 9606, all_versions = FALSE))
dbDisconnect(con)
cat(sprintf("CORE: human %d + mouse %d -> %d after de-duplication | UNVALIDATED human %d\n", length(h), length(m), length(core), length(unval)))
for (x in list(list(core, "JASPAR2024_CORE_pwm.rds", 872L), list(unval, "JASPAR2024_UNVALIDATED_pwm.rds", 303L))) {
  pwm <- toPWM(x[[1]]); names(pwm) <- ID(pwm)
  if (length(pwm) != x[[3]]) stop(sprintf("%s: %d PWMs, expected %d", x[[2]], length(pwm), x[[3]]))
  f <- file.path(a[2], x[[2]]); saveRDS(pwm, f)
  cat(sprintf("%s  %d PWMs  md5 %s  fingerprint \"%s\"\n", x[[2]], length(pwm), unname(tools::md5sum(f)), cleo_pwm_fingerprint(pwm)))
}
cat("R", R.version.string, "| TFBSTools", as.character(packageVersion("TFBSTools")), "\n")
