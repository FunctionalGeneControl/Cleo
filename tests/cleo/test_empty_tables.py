"""Tables that may have 0 rows: workflow/scripts/common/cleo_tables.R (writer + R reader),
cleo_tables.py (Python reader), read_tsv_any() (cleo_common.R), and cleo_compare_groups' between_group_edges.tsv.gz.
An EMPTY table = "# CLEO: this step ran; 0 rows passed (<reason>)" + the header; a non-empty table = fwrite() exactly as
before (byte-identical, no # line). data.table 1.17.8 fwrite() of a 0-row table to .gz wrote a broken 20-byte file."""
import gzip
import os

import numpy as np
import pandas as pd
import pytest

from cleo_helpers import compare_outputs, read_table, run_r_rule
from test_compare_groups import CUTS, GROUPS, ins, make_inputs, order_inputs, pars, write_called

MARK = "# CLEO: this step ran; 0 rows passed ("


def r(tmp, body, tag):
    return run_r_rule("x", os.path.join(tmp, "tmp"), tag, {}, [os.path.join(tmp, "o", tag)], {},
                      src='source(file.path(snakemake@scriptdir, "cleo_common.R"))\n' + body)


@pytest.mark.parametrize("ext", ["tsv", "tsv.gz"])
def test_writer_and_readers(tmp_path, ext):
    d = str(tmp_path)
    rc, out = r(d, f"""
x <- data.table(node_1 = c("a", "b"), node_2 = c("c", "d"), pcor = c(0.1234567890123, -0.5), ok = c(TRUE, NA))
fwrite(x, "{d}/ref.{ext}", sep = "\\t", na = "NA")
cleo_write_table(x, "{d}/full.{ext}", "unused reason", sep = "\\t", na = "NA")
cleo_write_table(x[0], "{d}/empty.{ext}", "no pair passed, CLEO-W512", sep = "\\t", na = "NA")
for (f in c("full", "empty")) {{
  fn <- paste0("{d}/", f, ".{ext}"); a <- cleo_read_table(fn); b <- read_tsv_any(fn)
  cat(sprintf("READ %s rows=%d cols=%s same=%s\\n", f, nrow(a), paste(names(a), collapse = ","), isTRUE(all.equal(a, b))))
}}
cat("SKIP", cleo_table_skip("{d}/full.{ext}"), cleo_table_skip("{d}/empty.{ext}"), "\\n")
r <- try(cleo_write_table(x[0], "{d}/bad.{ext}", ""), silent = TRUE); cat("NOREASON", inherits(r, "try-error"), "\\n")
""", "w")
    assert rc == 0, out
    # non-empty: byte-identical to the plain fwrite() call (decompressed for .gz), no # line
    op = gzip.open if ext.endswith("gz") else open
    assert op(f"{d}/full.{ext}", "rb").read() == op(f"{d}/ref.{ext}", "rb").read()
    assert "READ full rows=2 cols=node_1,node_2,pcor,ok same=TRUE" in out
    # empty: the marker line, then the header; Python's gzip reads it (the old 20-byte file did not)
    lines = op(f"{d}/empty.{ext}", "rt").read().splitlines()
    assert lines == [MARK + "no pair passed, CLEO-W512)", "node_1\tnode_2\tpcor\tok"]
    assert "READ empty rows=0 cols=node_1,node_2,pcor,ok same=TRUE" in out
    assert "SKIP 0 1" in out and "NOREASON TRUE" in out
    e = read_table(f"{d}/empty.{ext}")
    assert len(e) == 0 and list(e.columns) == ["node_1", "node_2", "pcor", "ok"]
    f = read_table(f"{d}/full.{ext}")
    pd.testing.assert_frame_equal(f, pd.read_csv(f"{d}/ref.{ext}", sep="\t"))


def test_compare_groups_empty_between_group_edges(tmp_path):
    """compare_groups.R wrote a broken .gz when no pair is kept anywhere: every P(non-null) set to 0.1
    (below both cuts) -> every per-edge table of the level (between_group_edges, k_vs_rest_edges, k_vs_rest_summary is
    still filled with zero counts, donor_recurrence) = marker + header, a valid gzip, read as 0 rows."""
    d = str(tmp_path)
    files = make_inputs(d)
    for f in files["group_edges"] + files["sample_edges"]:
        e = pd.read_csv(f, sep="\t")
        for c in [c for c in e.columns if c.startswith("p_nonnull")]:
            e[c] = 0.1
        e.to_csv(f, sep="\t", index=False, compression="gzip")
    write_called(d, files)                                     # the called networks are then empty (0 rows) too
    out = compare_outputs(os.path.join(d, "o"))
    rc, log = run_r_rule("compare_groups.R", os.path.join(d, "o", "run"), "cleo_compare_groups", ins(order_inputs(files)), out, pars(files))
    assert rc == 0, log
    lines = gzip.open(out["edges"], "rt").read().splitlines()
    assert len(lines) == 2 and lines[0].startswith(MARK + "no pair is called in any group's fused average, consensus or single_k1 network of level replicate")
    assert lines[1] == "level\tprior_arm\tcall\tnode_1\tnode_2"
    ed = read_table(out["edges"])
    assert len(ed) == 0 and list(ed.columns) == ["level", "prior_arm", "call", "node_1", "node_2"]
    for k, why in (("kvr_edges", "no pair is called in any group's fused average or consensus network of level replicate"),
                   ("donor_recurrence", "no pair is called in any single-sample network of level replicate")):
        first = gzip.open(out[k], "rt").readline()
        assert first.startswith(MARK + why), first
        assert len(read_table(out[k])) == 0
    ks = pd.read_csv(out["kvr_summary"], sep="\t")
    assert len(ks) > 0 and (ks[ks.row_type == "subset"].n_edges == 0).all()             # zero counts are written, not hidden
    assert len(pd.read_csv(out["summary"], sep="\t")) > 0      # the summary itself is never empty


def test_compare_groups_nonempty_has_no_marker(tmp_path):
    d = str(tmp_path)
    files = make_inputs(d)
    out = compare_outputs(os.path.join(d, "o"))
    rc, log = run_r_rule("compare_groups.R", os.path.join(d, "o", "run"), "cleo_compare_groups", ins(order_inputs(files)), out, pars(files))
    assert rc == 0, log
    for k in ("edges", "kvr_edges", "donor_recurrence"):
        first = gzip.open(out[k], "rt").readline()
        assert first.startswith("level\t") and len(read_table(out[k])) > 0
