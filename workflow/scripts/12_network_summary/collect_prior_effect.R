# ns_collect_prior_effect — every (group, sample) summary.tsv of ns_prior_effect_sample in one table, in
# the rule's input order (groups as in the run, samples within a group). Columns must be exactly columns.tsv's table
# prior_effect_sample_summary (E901). A sample whose single-sample network was NOT BUILT (W561) keeps its labelled row (status).
source(file.path(snakemake@scriptdir, "ns_lib.R"))
sm <- snakemake; ns_open_log(sm)
tab <- "prior_effect_sample_summary"; cols <- ns_columns(tab); fs <- unlist(sm@input)
parts <- lapply(fs, function(f) {
  d <- ns_read(f)
  if (!identical(names(d), cols)) cleo_fail("E901", sprintf("%s: columns differ from columns.tsv table '%s'", f, tab))
  d[, (cols) := lapply(.SD, as.character)]       # one type per column (an all-NA column reads as logical)
  d
})
out <- if (length(parts)) rbindlist(parts) else as.data.table(setNames(replicate(length(cols), character(0), simplify = FALSE), cols))
nc <- if (nrow(out)) sum(out$status[!duplicated(out[, .(group, sample)])] != "ok") else 0L
cleo_log_count("per-sample summaries -> rows", before = length(fs), after = nrow(out))
cat(sprintf("samples not computed (single-sample network NOT BUILT, labelled rows): %d\n", nc))
ns_write(out, sm@output[[1]], tab, "no sample: network_summary.prior_effect_sample produced no per-sample table")
cleo_log_done(sm)
