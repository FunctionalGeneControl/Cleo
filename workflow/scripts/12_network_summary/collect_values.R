# ns_collect_values — every group's value-of-prior and value-of-fusion tables in one
# table per kind (rows in input order; column network_set says which network set), and
# README_columns.tsv = every column of every module 12 table with its description (columns.tsv, the one source of
# truth the writers are checked against). The tables of one kind must have exactly the dictionary's columns (E901).
# A kind with no input (value of the prior needs both arms real and identity) is written EMPTY with the reason.
source(file.path(snakemake@scriptdir, "ns_lib.R"))
sm <- snakemake; ns_open_log(sm)
if (!is.null(sm@params$calls)) ns_set_mode(sm@params$calls)   # perm_noprior: the q_perm_* column set
FILES <- c(vop_summary = "value_of_prior_summary", vop_breakdown = "value_of_prior_breakdown",
           vof_summary = "value_of_fusion_summary", vof_recurrence = "value_of_fusion_recurrence")
for (k in names(FILES)) {
  fs <- unlist(sm@input[[k]]); tab <- FILES[[k]]; cols <- ns_columns(tab)
  parts <- lapply(fs, function(f) {
    d <- ns_read(f)
    if (!identical(names(d), cols)) cleo_fail("E901", sprintf("%s: columns differ from columns.tsv table '%s'", f, tab))
    d[, (cols) := lapply(.SD, as.character)]       # one type per column across groups (an all-NA column reads as logical)
    d
  })
  out <- if (length(parts)) rbindlist(parts) else as.data.table(setNames(replicate(length(cols), character(0), simplify = FALSE), cols))
  if (!nrow(out)) out <- as.data.table(setNames(replicate(length(cols), character(0), simplify = FALSE), cols))
  why <- if (!length(fs) && k %in% c("vop_summary", "vop_breakdown"))
    "the value of the prior needs both prior arms real and identity in cleo.arms.priors" else
    "every input table of this kind was empty"
  cleo_log_count(sprintf("%s: tables -> rows", tab), before = length(fs), after = nrow(out))
  ns_write(out, sm@output[[k]], tab, why)
}
rd <- copy(NS_COLUMNS)
FILE_OF <- c(tf_annotation = "global/tf_annotation.tsv", feature_summary_sample = "sample/<sample>/feature_summary.tsv",
             feature_summary_by_sample = "global/feature_summary_by_sample.tsv.gz", feature_summary_by_group = "global/feature_summary_by_group.tsv.gz",
             value_of_prior_summary = "group/<group>/value_of_prior/summary.tsv + global/value_of_prior_summary.tsv",
             value_of_prior_breakdown = "group/<group>/value_of_prior/breakdown.tsv + global/value_of_prior_breakdown.tsv",
             value_of_prior_edges = "group/<group>/value_of_prior/edges.tsv.gz",
             value_of_fusion_summary = "group/<group>/<prior>/value_of_fusion/summary.tsv + global/value_of_fusion_summary.tsv",
             value_of_fusion_recurrence = "group/<group>/<prior>/value_of_fusion/recurrence.tsv + global/value_of_fusion_recurrence.tsv",
             value_of_fusion_edges = "group/<group>/<prior>/value_of_fusion/edges.tsv.gz",
             prior_effect_sample_summary = "group/<group>/prior_effect_sample/<sample>/summary.tsv + global/prior_effect_sample_summary.tsv",
             prior_effect_sample_edges = "group/<group>/prior_effect_sample/<sample>/edges.tsv.gz",
             # network modules (communities.py)
             communities_membership = "group/<group>/<prior>/communities/communities_membership.tsv",
             communities_modules = "group/<group>/<prior>/communities/communities_modules.tsv + global/communities_modules.tsv",
             communities_module_enhancers = "group/<group>/<prior>/communities/communities_module_enhancers.tsv",
             communities_summary = "group/<group>/<prior>/communities/communities_summary.tsv + global/communities_summary.tsv",
             communities_stability_runs = "group/<group>/<prior>/communities/communities_stability_runs.tsv + global/communities_stability_runs.tsv",
             communities_matching = "global/communities_matching.tsv")
if (length(setdiff(unique(rd$table), names(FILE_OF)))) cleo_fail("E901", sprintf("columns.tsv tables without a file: %s", paste(setdiff(unique(rd$table), names(FILE_OF)), collapse = ", ")))
rd[, files := paste0("results/12_network_summary/", FILE_OF[table])]
setcolorder(rd, c("table", "files", "column", "description"))
fwrite(rd, sm@output$readme, sep = "\t", quote = FALSE)
cleo_log_count("described columns", n = nrow(rd))
cleo_log_done(sm)
