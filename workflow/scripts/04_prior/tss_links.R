# Rule prior_tss_links: the TSS±25kb prior layer, built inside the pipeline.
# Port of the fixed Skin prior builder (build_skin_prior_Sept2026.R:59-81): strand-aware transcript
# TSSs of the pinned RefSeq annotation (hg38.ncbiRefSeq.gtf.gz, release tag ncbiRefSeq.2022-10-28; md5 checked, E410),
# window TSS +/- 25 kb (50,001 bp, both ends included), linked to EVERY peak of the peak set that shares >= 1 base
# with it (all peaks, restricted later in prior_restrict_to_data). NOT the old V1/V2 gene-body overlap
# (V1MISC/2_TSS.R:25-35). Method label exactly "TSS±25kb" (module 05 reads it literally).
# Output: tss_links.tsv.gz (node_1 = peak, node_2 = gene, method), the orientation of Skin's general-prior TSS layer.

log_path <- snakemake@log[[1]]
dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
con <- file(log_path, open = "wt")
sink(con, split = TRUE); sink(con, type = "message")
on.exit({ try(sink(type = "message"), silent = TRUE); try(sink(), silent = TRUE); try(close(con), silent = TRUE) }, add = TRUE)

common <- file.path(snakemake@scriptdir, "..", "common")
source(file.path(common, "cleo_errors.R")); source(file.path(common, "cleo_log.R")); source(file.path(common, "cleo_tables.R"))
source(file.path(snakemake@scriptdir, "..", "03_features", "features_lib.R"))
source(file.path(snakemake@scriptdir, "prior_lib.R"))
cleo_log_start(snakemake)
set.seed(as.integer(snakemake@params[["seed"]]))
suppressPackageStartupMessages({ library(GenomicRanges); library(data.table) })

gtf <- snakemake@input[["gtf"]]; want <- as.character(snakemake@params[["gtf_md5"]])
if (!file.exists(gtf) || file.info(gtf)$size == 0)
  cleo_fail("E410", sprintf("%s is missing or empty. The automatic download is not ported yet: copy hg38.ncbiRefSeq.gtf.gz (md5 in resources/manifest.yaml) into resources.cache_dir", gtf))
md5 <- unname(tools::md5sum(gtf))
cat(sprintf("INFO   RefSeq annotation %s: md5 %s (expected %s from resources/manifest.yaml)\n", gtf, md5, want))
if (!identical(md5, want)) cleo_fail("E410", sprintf("%s: md5 %s, resources/manifest.yaml records %s (cut off, damaged or another release)", gtf, md5, want))
first <- readLines(gzfile(gtf), n = 1)
cat(sprintf("INFO   first line of the annotation: %s\n", first))

tx <- tryCatch(cleo_read_refseq_transcripts(gtf), error = function(e) cleo_fail("E410", sprintf("%s cannot be read as GTF: %s", gtf, conditionMessage(e))))
if (!nrow(tx)) cleo_fail("E410", sprintf("%s has no rows of type 'transcript'", gtf))
cleo_log_count("RefSeq transcripts (all chromosomes)", n = nrow(tx))
win <- cleo_tss_windows(tx, flank = 25000)
cleo_log_count("TSS +/- 25 kb windows (standard chromosomes, no chrM; one per distinct window x gene)",
               n = sprintf("%d | genes %d | width median %g", nrow(win), length(unique(win$gene)), stats::median(win$end - win$start + 1)))

peaks <- cleo_read_peak_bed(snakemake@input[["peaks"]])
links <- cleo_tss_links(win, peaks)
cleo_log_count("peaks of the peak set / with >= 1 TSS window", n = sprintf("%d / %d", nrow(peaks), length(unique(links$node_1))))
cleo_log_count("TSS±25kb peak -> gene links (unique pairs)", n = sprintf("%d | genes %d", nrow(links), length(unique(links$node_2))))
if (!nrow(links)) cleo_warn("W401", "TSS +/- 25 kb layer: no peak lies within 25 kb of a RefSeq TSS")
cleo_write_table(links, snakemake@output[[1]], "no peak of the peak set lies within 25 kb of a RefSeq TSS, CLEO-W401", sep = "\t")   # 0 rows: "# CLEO: ..." line
cleo_log_done(snakemake)
