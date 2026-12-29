#!/usr/bin/env bash
# Post-deploy step for workflow/envs/cleo.yaml.
# Snakemake runs <env>.post-deploy.sh automatically, with the new env activated, right after it creates the env
# (--use-conda; Snakemake docs "Providing post-deployment scripts"). If this script fails, Snakemake deletes the
# half-built env and stops, so a broken rags2ridges install can never be used.
# Why: rags2ridges is not on conda-forge or bioconda, and gRbase (one of its imports) is not on conda-forge.
# Both come from CRAN at fixed versions. Needs internet access to https://cloud.r-project.org.
# Everything else they need is already in cleo.yaml, so dependencies are NOT upgraded or pulled from CRAN.
set -euo pipefail

: "${CONDA_PREFIX:?cleo.post-deploy.sh must run inside the activated cleo env}"
# Install into the env's own R library only; never into or from a personal R library.
export R_LIBS_USER="${CONDA_PREFIX}/lib/R/library"
export R_LIBS=""

# Every later activation of this env (Snakemake activates it for each rule) must also ignore a personal R library:
# R searches R_LIBS_USER (e.g. ~/R/x86_64-pc-linux-gnu-library/4.4) BEFORE the env library, so an old rags2ridges
# there would be loaded instead of 2.2.9. Fusion's parallel workers inherit these variables.
mkdir -p "${CONDA_PREFIX}/etc/conda/activate.d" "${CONDA_PREFIX}/etc/conda/deactivate.d"
cat > "${CONDA_PREFIX}/etc/conda/activate.d/cleo_r_libs.sh" <<'ACT'
export CLEO_OLD_R_LIBS_USER="${R_LIBS_USER-}"
export CLEO_OLD_R_LIBS="${R_LIBS-}"
export R_LIBS_USER="${CONDA_PREFIX}/lib/R/library"
export R_LIBS=""
ACT
cat > "${CONDA_PREFIX}/etc/conda/deactivate.d/cleo_r_libs.sh" <<'DEACT'
export R_LIBS_USER="${CLEO_OLD_R_LIBS_USER-}"
export R_LIBS="${CLEO_OLD_R_LIBS-}"
unset CLEO_OLD_R_LIBS_USER CLEO_OLD_R_LIBS
DEACT

Rscript --vanilla - <<'RSCRIPT'
repos <- "https://cloud.r-project.org"
lib <- .Library                                   # <CONDA_PREFIX>/lib/R/library
options(warn = 1)
inst <- function(pkg, version) {
  cat(sprintf("[cleo post-deploy] installing %s %s from CRAN into %s\n", pkg, version, lib))
  remotes::install_version(pkg, version = version, repos = repos, lib = lib,
                           upgrade = "never", dependencies = NA, quiet = FALSE)
  got <- tryCatch(as.character(packageVersion(pkg, lib.loc = lib)), error = function(e) "not installed")
  if (got != version) {
    message(sprintf("[cleo post-deploy] ERROR: %s %s needed, found %s. See the install output above.", pkg, version, got))
    quit(status = 1)
  }
}
inst("gRbase", "2.0.3")
inst("rags2ridges", "2.2.9")
ok <- tryCatch({ suppressPackageStartupMessages(library(rags2ridges, lib.loc = lib)); TRUE },
               error = function(e) { message("[cleo post-deploy] ERROR: library(rags2ridges) failed: ", conditionMessage(e)); FALSE })
if (!ok || packageVersion("rags2ridges") != "2.2.9") {
  message("[cleo post-deploy] ERROR: rags2ridges 2.2.9 does not load in this env.")
  quit(status = 1)
}
cat(sprintf("[cleo post-deploy] OK: rags2ridges %s and gRbase %s load (R %s)\n",
            packageVersion("rags2ridges"), packageVersion("gRbase"), getRversion()))
RSCRIPT
