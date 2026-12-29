# ns_annotate_tfs — join the versioned TF annotation table (resource tf_annotation, resources/manifest.yaml; built once
# by build_tf_annotation.py from Lambert 2018 v1.01 + UniProt) to every TF of the run's networks: module 05's features
# (input features, params feature_sets; the script accepts several feature sets).
# Offline. TFs missing from the table are LISTED with empty fields and is_tf_lambert = not_in_table (W551), never
# dropped. Ported from module 11 na_annotate_tfs (module 11 was removed); new: the union over the network sets and the
# columns in_cleo_features / variant_sets. Columns: columns.tsv table tf_annotation (the resource's columns after them).
source(file.path(snakemake@scriptdir, "ns_lib.R"))
sm <- snakemake; ns_open_log(sm)
sets <- unlist(sm@params$feature_sets); files <- unlist(sm@input$features)
if (length(sets) != length(files) || sets[1] != "cleo") cleo_fail("E901", "feature_sets must start with 'cleo' and match the feature files")
tf_of <- lapply(files, function(f) { ft <- ns_features(f); names(ft)[ft == "TF"] }); names(tf_of) <- sets
tfs <- ns_sort(unique(unlist(tf_of)))       # locale-free
tab <- fread(sm@input$table, sep = "\t", quote = "", na.strings = NULL)
need <- c("gene", "is_tf_lambert", "dbd_family_lambert")
if (!all(need %in% names(tab)))
  cleo_fail("E553", sprintf("%s: not a Cleo TF annotation table (needs columns %s)", sm@input$table, paste(need, collapse = ", ")))
if (anyDuplicated(tab$gene)) cleo_fail("E553", sprintf("%s: genes listed twice: %s", sm@input$table, paste(head(tab$gene[duplicated(tab$gene)]), collapse = ", ")))
vs <- setdiff(sets, "cleo")
base <- data.table(gene = tfs, in_cleo_features = tfs %in% tf_of[["cleo"]],
                   variant_sets = vapply(tfs, function(g) paste(sub("^variants/", "", vs[vapply(vs, function(v) g %in% tf_of[[v]], TRUE)]), collapse = ","), ""))
out <- merge(base, tab, by = "gene", all.x = TRUE, sort = TRUE)
setcolorder(out, c("gene", "in_cleo_features", "variant_sets"))   # then the resource's columns, in its order (columns.tsv)
miss <- out[is.na(is_tf_lambert), gene]
cleo_log_count("TFs of the networks (all network sets)", n = sprintf("%d (module 05 %d%s)", length(tfs), length(tf_of[["cleo"]]),
               if (length(vs)) paste0("; ", paste(sprintf("%s %d", vs, lengths(tf_of[vs])), collapse = ", ")) else ""))
cleo_log_count("annotated (in the table)", n = length(tfs) - length(miss))
if (length(miss)) cleo_warn("W551", paste(miss, collapse = ", "))
out[is.na(is_tf_lambert), is_tf_lambert := "not_in_table"]
cat("TF families (Lambert 2018 DBD):\n"); print(out[, .N, by = dbd_family_lambert][order(-N)])
cleo_write_table(out, sm@output[[1]], "the networks have no TF", sep = "\t", na = "NA")
cleo_log_done(sm)
