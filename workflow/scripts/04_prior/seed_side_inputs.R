# Wrapper of every rule of the seed-sensitivity SIDE target (prior_seed_*; fix S1).
# The side rules must not declare any MAIN-run file as a Snakemake input: an input links the side DAG to the main rule
# that makes the file, so an out-of-date main file (by mtime) would make the side target rebuild the MAIN prior / features.
# So a side rule hands its main-run files to this wrapper as params:
#   params$main_input   named list: the main-run files, under the input names the module script reads
#   params$input_order  the input names in the order of the main rule's input (side and main names together)
#   params$script       the module script to run, relative to this file's folder (run UNCHANGED)
# The wrapper rebuilds snakemake@input exactly as Snakemake would have written it had the main files been inputs
# (the positional entries, flattened, then the named entries, in input_order), removes its own three params (named and
# positional entries) and sets snakemake@scriptdir to the module script's folder. It then runs the module script in a
# NEW Rscript process, exactly as Snakemake runs a script: Snakemake's own preamble (copied from this file), then
# `snakemake <- readRDS(<the rebuilt object>)`, then the script text, all at top level. (Not source(): source() runs each
# top-level expression inside a function call, so a script's top-level on.exit(sink() ...) would fire at once and the
# log would stay empty.) The exit status is passed on. The existence of every main file (CLEO-E583) is checked at DAG
# time by the rule's input function (04_prior_seed_sensitivity.smk).
.cleo_seed_target <- local({
  own <- c("main_input", "input_order", "script")
  p <- snakemake@params; pn <- names(p); if (is.null(pn)) pn <- rep("", length(p))
  pos <- which(pn == ""); nam <- which(pn != "")
  if (!all(own %in% pn[nam]) || length(pos) != length(nam))
    stop("seed_side_inputs.R: the rule must give params main_input, input_order and script, all params named")
  main <- p[["main_input"]]; ord <- as.character(unlist(p[["input_order"]])); target <- as.character(p[["script"]])
  if (is.null(main)) main <- list()
  inp <- snakemake@input; inn <- names(inp); if (is.null(inn)) inn <- rep("", length(inp))
  side <- inp[inn != ""]
  both <- intersect(names(main), names(side))
  if (length(both)) stop(sprintf("seed_side_inputs.R: %s given both as a main file and as a side input", paste(both, collapse = ", ")))
  miss <- setdiff(c(names(main), names(side)), ord)
  if (length(miss)) stop(sprintf("seed_side_inputs.R: input_order lacks %s", paste(miss, collapse = ", ")))
  vals <- list()
  for (nm in ord) {
    if (nm %in% names(main)) vals[nm] <- list(main[[nm]])
    else if (nm %in% names(side)) vals[nm] <- list(side[[nm]])
    else stop(sprintf("seed_side_inputs.R: input %s is neither a main file nor a side input", nm))
  }
  flat <- unlist(lapply(vals, function(v) as.character(unlist(v))), use.names = FALSE)
  if (sum(inn == "") != sum(vapply(side, function(v) length(unlist(v)), 0L)))
    stop("seed_side_inputs.R: a side rule must not have unnamed inputs that return files")
  k <- match(own, pn[nam])                       # the wrapper's own params: drop the named and the positional entries
  snakemake@params <<- p[-c(pos[k], nam[k])]
  snakemake@input <<- c(as.list(flat), vals)
  target <- normalizePath(file.path(snakemake@scriptdir, target), mustWork = TRUE)
  snakemake@scriptdir <<- dirname(target)
  target
})
local({
  me <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(me) != 1) stop("seed_side_inputs.R: cannot find this script's file (Rscript --file=)")
  own <- readLines(me, warn = FALSE)
  end <- grep("^######## snakemake preamble end #########", own)
  if (length(end) != 1) stop("seed_side_inputs.R: Snakemake's preamble end line not found in ", me)
  obj <- tempfile("cleo_seed_snakemake_", fileext = ".rds"); run <- tempfile("cleo_seed_script_", fileext = ".R")
  on.exit(unlink(c(obj, run)), add = TRUE)
  saveRDS(snakemake, obj)
  writeLines(c(own[seq_len(end)], sprintf("snakemake <- readRDS(%s)", deparse(obj)), readLines(.cleo_seed_target, warn = FALSE)), run, useBytes = TRUE)
  rc <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(run)))
  if (!identical(as.integer(rc), 0L)) quit(save = "no", status = if (is.numeric(rc) && rc > 0) rc else 1L)
})
