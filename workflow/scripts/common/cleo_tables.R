# Tables that may have 0 rows. ONE helper for every R writer whose output can be empty.
#   source(file.path(snakemake@scriptdir, "..", "common", "cleo_tables.R"))
# Why: data.table 1.17.8 fwrite() writes a broken 20-byte .gz for a 0-row table (Python's gzip cannot read it), and a
# header-only file does not tell the user whether the step ran. So an EMPTY table is written as
#   # CLEO: this step ran; 0 rows passed (<reason, with the CLEO-W code if there is one>)
#   <the header line>
# through a plain or gzip connection. A NON-empty table is written by the same fwrite() call as before (byte-identical,
# no # line). Readers: cleo_read_table() (R; also cleo_table_skip() for read.delim), workflow/scripts/common/
# cleo_tables.py read_table() (Python); both skip the first line only when it starts with CLEO_EMPTY_MARK.
CLEO_EMPTY_MARK <- "# CLEO: "

cleo_write_table <- function(dt, path, empty_reason, sep = "\t", ...) {
  if (missing(empty_reason) || length(empty_reason) != 1 || is.na(empty_reason) || !nzchar(empty_reason) ||
      grepl("[\r\n]", empty_reason))
    stop("cleo_write_table: empty_reason must be one line of text (why a 0-row table would be empty)", call. = FALSE)
  if (nrow(dt) > 0) {
    data.table::fwrite(dt, path, sep = sep, ...)
    return(invisible(FALSE))
  }
  if (!ncol(dt)) stop(sprintf("cleo_write_table: %s: a 0-row table needs its columns", path), call. = FALSE)
  con <- if (grepl("\\.gz$", path)) gzfile(path, "w") else file(path, "w")
  on.exit(close(con))
  writeLines(c(sprintf("%sthis step ran; 0 rows passed (%s)", CLEO_EMPTY_MARK, empty_reason),
               paste(names(dt), collapse = sep)), con)
  invisible(TRUE)
}

# ---- NOT-BUILT network stubs (CLEO-W561) -------------------------------------------------------
# A single-sample network whose prior floor fails (the old hard stop CLEO-E510 in build_sample_network.R) is written as
# a labelled STUB: every output of the rule exists, the tables have 0 edge rows and start with ONE line
#   # CLEO WARNING W561: NETWORK NOT BUILT - prior floor (E510): <sample>, <arm>, <numbers>. This is NOT "0 edges called".
# The calling step passes it through (stub called_edges.tsv.gz / pagerank.tsv / summary.tsv, the same first line), and
# every downstream reader must detect it (cleo_is_stub), EXCLUDE that network and LABEL it (status
# CLEO_STUB_STATUS), never count it as an empty network. A reader that does not check first stops with CLEO-E561
# (cleo_read_table / cleo_table_skip refuse a stub), so no reader can silently read a stub as "0 edges".
# Python: cleo_tables.py is_network_stub() / stub_line(); its read_table() refuses a stub the same way.
CLEO_STUB_MARK <- "# CLEO WARNING W561: NETWORK NOT BUILT"
CLEO_STUB_STATUS <- "not_built_prior_floor"
# Fix round 3 ("sure upgrade it"): the same stub for the networks of cleo_build_network: a donor's
# FUSED per-sample network (fused_<s>) and a 1-sample group's ridge-only network (ridge_<s>). One build job makes every
# network of a group in one table, so a not-built fused donor is marked in the group's network_summary.tsv (status,
# not_built_reason) and its columns of edges.tsv.gz are NA; the calling step writes its stub. It is EXCLUDED from the
# group's average and consensus (a consensus member is listed "<s>:not_built_prior_floor_excluded"). When no network of
# the group is built (a 1-sample group, or every fused donor), the group's three outputs are stubs themselves.
CLEO_STUB_EXCLUDED <- paste0(CLEO_STUB_STATUS, "_excluded")
# the per-cut numbers of a failing prior floor, one text (the format build_sample_network.R writes)
cleo_floor_numbers <- function(cut, builtin, weakest, n_edges)
  paste(sprintf("P > %s: built-in prior pcor %.4f >= weakest kept |pcor| %.4f (%d edges at this cut)", cut, builtin, weakest,
                as.integer(n_edges)), collapse = "; ")
# the stub's first line from a reason "<network>, <arm> (group ...): <numbers>"
cleo_floor_stub_line <- function(reason) {
  if (length(reason) != 1 || is.na(reason) || !nzchar(reason) || grepl("[\r\n\t]", reason))
    stop("cleo_floor_stub_line: reason must be one line of text", call. = FALSE)
  sprintf('%s - prior floor (E510): %s. This is NOT "0 edges called".', CLEO_STUB_MARK, reason)
}
# the group's network_summary.tsv (a stub or not) and the rows of its NOT-BUILT networks. A summary without
# a status column (every network built; the files of every run in older versions) has none.
cleo_group_summary <- function(path) {
  st <- cleo_is_stub(path)
  d <- if (st) cleo_read_stub_table(path, sep = "\t") else data.table::fread(path, sep = "\t")
  if (st && !"status" %in% names(d)) cleo_fail("E561", sprintf("%s: a W561 stub summary without a status column", path))
  nb <- if ("status" %in% names(d)) unique(as.character(d$network[d$status == CLEO_STUB_STATUS])) else character(0)
  list(table = d, stub = st, not_built = nb)
}
# the reason (not_built_reason) of a not-built network of a group summary; E561 if it has none
cleo_group_reason <- function(gs, network, path) {
  r <- unique(as.character(gs$table$not_built_reason[as.character(gs$table$network) == network]))
  r <- r[!is.na(r) & nzchar(r)]
  if (length(r) != 1) cleo_fail("E561", sprintf("%s: network %s is not built but has %d not_built_reason value(s)", path, network, length(r)))
  r
}
cleo_first_line <- function(path) {
  con <- gzfile(path, "rt")                    # gzfile() also reads a plain file unchanged
  on.exit(close(con))
  x <- readLines(con, n = 1, warn = FALSE)
  if (length(x)) x else ""
}
cleo_is_stub <- function(path) startsWith(cleo_first_line(path), CLEO_STUB_MARK)
# the stub's first line (the reason, with the numbers); E561 if the file is not a stub
cleo_stub_line <- function(path) {
  x <- cleo_first_line(path)
  if (!startsWith(x, CLEO_STUB_MARK)) cleo_fail("E561", sprintf("%s: expected a W561 stub, the first line is: %s", path, substr(x, 1, 120)))
  x
}
.cleo_refuse_stub <- function(path, first) {
  if (length(first) == 1 && startsWith(first, CLEO_STUB_MARK))
    cleo_fail("E561", sprintf("%s is a NOT-BUILT network stub (CLEO-W561), read by a step that does not handle it (it must check cleo_is_stub() first and exclude + label the network). Stub line: %s", path, first))
}
# the table of a stub (after its first line; the stub's own columns), e.g. the per-cut numbers of a stub network_summary.tsv
cleo_read_stub_table <- function(path, sep = "\t", ...) {
  con <- gzfile(path, "rt"); on.exit(close(con))
  lines <- readLines(con, warn = FALSE)
  if (!length(lines) || !startsWith(lines[1], CLEO_STUB_MARK)) cleo_fail("E561", sprintf("%s: not a W561 stub", path))
  lines <- lines[-1]
  if (!length(lines)) cleo_fail("E561", sprintf("%s: a W561 stub without its header line", path))
  data.table::fread(text = lines, sep = sep, ...)
}
# write a stub table: the W561 line, then the header of `dt` and its rows (0 rows for an edge table), plain or .gz
cleo_write_stub <- function(dt, path, stub_line, sep = "\t") {
  if (length(stub_line) != 1 || !startsWith(stub_line, CLEO_STUB_MARK) || grepl("[\r\n]", stub_line))
    stop("cleo_write_stub: stub_line must be one line starting with CLEO_STUB_MARK", call. = FALSE)
  if (!ncol(dt)) stop(sprintf("cleo_write_stub: %s: the stub table needs its columns", path), call. = FALSE)
  con <- if (grepl("\\.gz$", path)) gzfile(path, "w") else file(path, "w")
  on.exit(close(con))
  writeLines(c(stub_line, paste(names(dt), collapse = sep)), con)
  if (nrow(dt)) utils::write.table(dt, con, sep = sep, quote = FALSE, row.names = FALSE, col.names = FALSE, na = "NA")
  invisible(TRUE)
}

# Number of lines to skip before the header: 1 if the file starts with the CLEO empty-table line, else 0.
# A W561 stub stops the run (CLEO-E561): the caller must handle stubs first (cleo_is_stub).
cleo_table_skip <- function(path) {
  con <- gzfile(path, "rt")                    # gzfile() also reads a plain file unchanged
  on.exit(close(con))
  first <- readLines(con, n = 1, warn = FALSE)
  .cleo_refuse_stub(path, first)
  as.integer(length(first) == 1 && startsWith(first, CLEO_EMPTY_MARK))
}

# Any tab-separated table, plain or .gz, written by cleo_write_table (or not): fread() of the text after the CLEO
# empty-table line. Not fread()'s own .gz route (it needs R.utils, which the conda envs do not have). A header-only
# table gives 0 rows with its columns.
cleo_read_table <- function(path, sep = "\t", ...) {
  con <- gzfile(path, "rt")
  on.exit(close(con))
  lines <- readLines(con, warn = FALSE)
  if (length(lines)) .cleo_refuse_stub(path, lines[1])            # a W561 stub is never read as a table (E561)
  if (length(lines) && startsWith(lines[1], CLEO_EMPTY_MARK)) lines <- lines[-1]
  if (!length(lines)) stop(sprintf("%s: no header line", path), call. = FALSE)
  data.table::fread(text = lines, sep = sep, ...)
}
