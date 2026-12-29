# Reading a CALLED network (called_edges.tsv.gz of cleo_call_network) the same way in every reader
# (module 05 compare_lib.R, module 12 ns_lib.R).
# Needs cleo_errors.R and cleo_tables.R.
#   source(file.path(<scripts>/common, "cleo_networks.R"))
#
# CALLING MODE of a call (cleo_call_mode): read from the CALL NAME, which rules/05_cleo.smk builds from the config
# (CALLS: "fdr<network_fdr>" when cleo.calling.mode is global_fdr, "p<cut>" per cleo.network.p_cuts when local_p), and
# CHECKED against the file itself: a global_fdr call always writes the column strict_called (also in a 0-row table:
# call_network.R puts it in the header), a local_p call never does. If the two disagree the run stops (CLEO-E562):
#   * global_fdr and no strict_called = a called file made in older versions (before the strict network got its own
#     call). Before this fix the readers silently fell back to the strict FILTER (strict A) and labelled it strict B.
#   * local_p and a strict_called column = a file from another calling mode.
# STRICT network (cleo_called_signs()$strict): global_fdr = strict_called (strict B, its own call); local_p = the strict
# filter `strict` (unchanged, byte-identical to before). perm_noprior (call "perm<network_fdr>", the strict
# call is retired): the DIRECT edges of the called network = edge_class == "direct_regulatory" (enhancer <-> TF / gene,
# the same pair types as the strict filter); readers keep their "strict" slot / edge_set name for them (old-run
# readers) and a perm file must have edge_class and no strict_called (E562).
# EDGE SIGN: the network's pcor sign, EXCEPT for a CONSENSUS network: there the sign is consensus_sign = the sign the
# members agree on (called with the same sign in >= k members; call_lib.R call_consensus). pcor of a consensus row is
# pcor_average, whose sign can differ when k < all members (T2D: majority): e.g. 3 of 5 donors called +, the 2 others
# strongly - and not called -> average -, consensus +. Every read of a consensus network logs how many called edges
# have sign(pcor_average) != consensus_sign (line "CONSENSUS SIGN [...]"). A consensus file without consensus_sign, or
# with a sign that is not +1 / -1, stops the run (CLEO-E563).

cleo_call_mode <- function(call) {
  call <- as.character(call)
  if (length(call) != 1 || is.na(call)) cleo_fail("E901", "cleo_call_mode: one call name is needed")
  if (grepl("^(perm|block)[0-9]", call)) return("perm_noprior")   # block<fdr>: the block-null direct call (block_null.downstream), read as perm
  if (grepl("^fdr[0-9]", call)) return("global_fdr")
  if (grepl("^p[0-9]", call)) return("local_p")
  cleo_fail("E901", sprintf("call name '%s' is neither perm<network_fdr> (perm_noprior), fdr<network_fdr> (global_fdr) nor p<cut> (local_p)", call))
}

# d: a called_edges.tsv.gz table (already read; 0 rows allowed), its call name and network name, a label for messages.
# Returns list(sign = per-row edge sign (+1 / -1), strict = per-row logical (in the strict network), mode).
cleo_called_signs <- function(d, call, network, label) {
  mode <- cleo_call_mode(call)
  has_sc <- "strict_called" %in% names(d)
  if (mode == "global_fdr" && !has_sc)
    cleo_fail("E562", sprintf("%s (call %s = global_fdr): no strict_called column. The file was called by an older Cleo version (before 28 Oct 2026); rerun cleo_call_network (--forcerun) for this call", label, call))
  if (mode == "perm_noprior" && (has_sc || !"edge_class" %in% names(d)))
    cleo_fail("E562", sprintf("%s (call %s = perm_noprior): a perm_noprior call writes edge_class and never strict_called; the file is from another calling mode or an older Cleo version", label, call))
  if (mode == "local_p" && has_sc)
    cleo_fail("E562", sprintf("%s (call %s = local_p): has a strict_called column, which only a global_fdr call writes; the file is from another calling mode", label, call))
  is_cons <- identical(as.character(network), "consensus")
  if (is_cons && !"consensus_sign" %in% names(d))
    cleo_fail("E563", sprintf("%s: a consensus network without the consensus_sign column (called by an older Cleo version); rerun its call", label))
  if (!nrow(d)) {
    if (is_cons) cat(sprintf("CONSENSUS SIGN [%s]: 0 called edges\n", label))
    return(list(sign = numeric(0), strict = logical(0), mode = mode))
  }
  sg <- sign(as.numeric(d$pcor))
  if (is_cons) {
    cs <- suppressWarnings(as.numeric(d$consensus_sign))
    if (anyNA(cs) || any(!cs %in% c(-1, 1)))
      cleo_fail("E563", sprintf("%s: consensus_sign must be +1 / -1 for every called edge (%d other values)", label, sum(is.na(cs) | !cs %in% c(-1, 1))))
    cat(sprintf("CONSENSUS SIGN [%s]: %d of %d called edge(s) have sign(pcor_average) != consensus_sign (the members' agreed sign; consensus_sign is used)\n",
                label, sum(sg != cs), length(cs)))
    sg <- cs
  }
  st <- if (mode == "perm_noprior") d$edge_class == "direct_regulatory" else as.logical(if (mode == "global_fdr") d$strict_called else d$strict)
  if (anyNA(st)) cleo_fail("E562", sprintf("%s: NA in the %s column", label, if (mode == "perm_noprior") "edge_class" else if (mode == "global_fdr") "strict_called" else "strict"))
  list(sign = sg, strict = st, mode = mode)
}
