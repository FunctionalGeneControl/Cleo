# Runs ONE module-05 script outside Snakemake with a mock `snakemake` object (spec = an .rds list).
# Used only by the local reproduction tests in this folder.
args <- commandArgs(trailingOnly = TRUE)
spec <- readRDS(args[1])
setClass("MockSnakemake", representation(input = "list", output = "list", params = "list", wildcards = "list",
                                         log = "list", rule = "character", scriptdir = "character"))
for (f in c(unlist(spec$output), unlist(spec$log))) dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
snakemake <- new("MockSnakemake", input = spec$input, output = spec$output, params = spec$params,
                 wildcards = spec$wildcards, log = spec$log, rule = spec$rule, scriptdir = dirname(spec$script))
source(spec$script)
