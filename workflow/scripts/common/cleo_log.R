# Standard logging for Cleo R scripts (CONVENTIONS.md §6): header, inputs,
# params, counts, outputs, FINISHED. Mirrors cleo_log.py.
cleo_log_start <- function(sm) {
  .t0 <<- Sys.time()
  cat(sprintf("======== CLEO | rule %s | %s ========\n", sm@rule,
              paste(names(sm@wildcards), unlist(sm@wildcards), sep = "=", collapse = ", ")))
  for (k in names(sm@input))  if (nzchar(k)) cat(sprintf("INPUT  %s: %s\n", k, paste(sm@input[[k]], collapse = ", ")))
  for (k in names(sm@params)) if (nzchar(k)) cat(sprintf("PARAM  %s: %s\n", k, paste(format(sm@params[[k]]), collapse = ", ")))
}
cleo_log_count <- function(what, before = NULL, after = NULL, n = NULL) {
  if (!is.null(n)) cat(sprintf("COUNT  %s: %s\n", what, n)) else cat(sprintf("COUNT  %s: %s -> %s\n", what, before, after))
}
cleo_log_done <- function(sm) {
  for (k in names(sm@output)) if (nzchar(k)) cat(sprintf("OUTPUT %s: %s\n", k, paste(sm@output[[k]], collapse = ", ")))
  cat(sprintf("======== FINISHED in %.1f s ========\n", as.numeric(difftime(Sys.time(), .t0, units = "secs"))))
}
