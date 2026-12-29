# Coded, human-readable failures for Cleo R scripts (see error_registry.yaml).
# Usage inside a script run by Snakemake (scripts live in workflow/scripts/<module>/):
#   source(file.path(snakemake@scriptdir, "..", "common", "cleo_errors.R"))
#   if (any(sds == 0)) cleo_fail("E501", paste("constant features:", paste(names(sds)[sds == 0], collapse = ", ")))
.cleo_registry <- yaml::read_yaml(file.path(snakemake@scriptdir, "..", "common", "error_registry.yaml"))

cleo_fail <- function(code, detail = "") {
  e <- .cleo_registry[[code]]
  if (is.null(e)) e <- .cleo_registry[["E999"]]
  msg <- sprintf("\n[CLEO-%s] %s\n  Detail : %s\n  Fix    : %s\n  Docs   : docs/ERRORS.md#%s\n",
                 code, e$message, detail, e$fix, tolower(code))
  cat(msg)                     # stdout: the scripts sink it into the rule log (stderr alone did not reach it)
  cat(msg, file = stderr())
  quit(save = "no", status = 1)
}

# Coded WARNING (W-codes): printed to the log and stderr, the run continues; reports collect these.
#   if (n_floored > 0) cleo_warn("W511", sprintf("%d called prior pair(s) removed by the prior floor", n_floored))
cleo_warn <- function(code, detail = "") {
  e <- .cleo_registry[[code]]
  if (is.null(e)) e <- .cleo_registry[["E999"]]
  msg <- sprintf("\n[CLEO-%s] %s\n  Detail : %s\n  Note   : %s\n  Docs   : docs/ERRORS.md#%s\n",
                 code, e$message, detail, e$fix, tolower(code))
  cat(msg)                     # stdout: the scripts sink it into the rule log (stderr alone did not reach it)
  cat(msg, file = stderr())
  invisible(NULL)
}
