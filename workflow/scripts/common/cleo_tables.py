"""Reading Cleo tables that may have 0 rows; the writer is cleo_tables.R.

An EMPTY table is written as two lines: "# CLEO: this step ran; 0 rows passed (<reason>)" and the header. A non-empty
table has no such line. read_table() skips the first line only when it starts with CLEO_EMPTY_MARK (not every line
starting with "#", so a value can never be dropped), and returns 0 rows with the right columns for an empty table.
    from cleo_tables import read_table
    edges = read_table("results/05_cleo/group/G/real/called/fdr0.15/consensus/called_edges.tsv.gz")
write_table() (module 12 communities, the first Python writer that can write 0 rows) is the Python twin of
cleo_tables.R cleo_write_table(): the SAME "# CLEO: this step ran; 0 rows passed (<reason>)" line + header.
"""
import gzip

import pandas as pd

CLEO_EMPTY_MARK = "# CLEO: "
# NOT-BUILT network stub (CLEO-W561, the R side is cleo_tables.R): the first line of every output of a
# single-sample network whose prior floor failed (and of its calls). Readers must check is_network_stub() first,
# EXCLUDE that network and LABEL it (status STUB_STATUS); read_table() refuses a stub (StubError), never reads it as
# "0 rows".
CLEO_STUB_MARK = "# CLEO WARNING W561: NETWORK NOT BUILT"
STUB_STATUS = "not_built_prior_floor"


class StubError(RuntimeError):
    """A W561 stub was given to a reader that does not handle it (CLEO-E561)."""


def first_line(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        return fh.readline().rstrip("\n")


def is_network_stub(path):
    """True if the file is a NOT-BUILT network stub (first line starts with CLEO_STUB_MARK)."""
    return first_line(path).startswith(CLEO_STUB_MARK)


def stub_line(path):
    """The stub's first line (the reason, with the numbers)."""
    x = first_line(path)
    if not x.startswith(CLEO_STUB_MARK):
        raise StubError(f"CLEO-E561: {path}: not a W561 stub")
    return x


def read_stub_table(path, sep="\t", **kw):
    """The table after a stub's first line (the stub's own columns)."""
    stub_line(path)
    return pd.read_csv(path, sep=sep, skiprows=1, **kw)


def table_skip(path):
    """1 if the file starts with the CLEO empty-table line, else 0 (plain or .gz). A W561 stub raises StubError."""
    first = first_line(path)
    if first.startswith(CLEO_STUB_MARK):
        raise StubError(f"CLEO-E561: {path} is a NOT-BUILT network stub (CLEO-W561); the reader must check "
                        f"is_network_stub() first and exclude + label the network. Stub line: {first}")
    return int(first.startswith(CLEO_EMPTY_MARK))


def read_table(path, sep="\t", **kw):
    """pandas.read_csv of a Cleo table, skipping the CLEO empty-table line if present."""
    return pd.read_csv(path, sep=sep, skiprows=table_skip(path), **kw)


def write_table(df, path, empty_reason, sep="\t", na_rep="NA"):
    """Write a table; 0 rows -> the CLEO empty-table line + the header (= cleo_tables.R cleo_write_table). Returns True
    if the table was written empty. empty_reason: one line of text (why the table would be empty)."""
    if not isinstance(empty_reason, str) or not empty_reason or "\n" in empty_reason or "\r" in empty_reason:
        raise ValueError("write_table: empty_reason must be one line of text (why a 0-row table would be empty)")
    comp = "gzip" if str(path).endswith(".gz") else None
    if len(df):
        df.to_csv(path, sep=sep, index=False, na_rep=na_rep, compression=comp)
        return False
    if not len(df.columns):
        raise ValueError(f"write_table: {path}: a 0-row table needs its columns")
    opener = gzip.open if comp else open
    with opener(path, "wt") as fh:
        fh.write(f"{CLEO_EMPTY_MARK}this step ran; 0 rows passed ({empty_reason})\n" + sep.join(map(str, df.columns)) + "\n")
    return True


def is_empty_marked(path):
    """True if the table was written empty by cleo_write_table (the step ran, 0 rows passed)."""
    return bool(table_skip(path))


def collect_call_tables(summary_files, pagerank_files):
    """cleo_collect_calls / var_collect_calls: every network's call summary row and PageRank in one table.

    Returns (summary, pagerank, stubs, bad):
      summary   one row per network in input order, the built networks' columns + `status` (ok | not_built_prior_floor);
                a NOT-BUILT network (W561 stub) keeps its row, NA in every number, so it is listed, never dropped.
      pagerank  the built networks' PageRank tables concatenated (a stub has no PageRank; it is left out, see stubs).
      stubs     [(file, stub line)] of the stub networks (for the log).
      bad       files whose columns differ from the first built table (the caller stops with CLEO-E901).
    """
    built, rows, stubs, bad = [], [], [], []
    for f in summary_files:
        if is_network_stub(f):
            stubs.append((f, stub_line(f)))
            rows.append(("stub", read_stub_table(f)))
        else:
            x = pd.read_csv(f, sep="\t")
            built.append((f, x))
            rows.append(("ok", x))
    cols = list(built[0][1].columns) if built else [c for c in rows[0][1].columns if c != "status"]
    bad = [f for f, x in built if list(x.columns) != cols]
    out = []
    for kind, x in rows:
        if kind == "stub":
            extra = [c for c in x.columns if c not in cols + ["status"]]
            if extra:
                bad.append(f"stub summary with columns not in the built tables: {extra}")
            y = x.reindex(columns=cols)
            y["status"] = STUB_STATUS
        else:
            y = x.copy()
            y["status"] = "ok"
        out.append(y)
    summary = pd.concat(out, ignore_index=True)
    stub_set = {f.rsplit("/", 1)[0] for f, _ in stubs}
    prs = [(f, pd.read_csv(f, sep="\t")) for f in pagerank_files if f.rsplit("/", 1)[0] not in stub_set]
    for f in pagerank_files:
        if f.rsplit("/", 1)[0] in stub_set and not is_network_stub(f):
            bad.append(f"{f}: the network's summary is a W561 stub but its PageRank table is not")
    pcols = list(prs[0][1].columns) if prs else ["network", "node", "node_type", "pagerank", "degree", "strength"]
    bad += [f for f, x in prs if list(x.columns) != pcols]
    pagerank = pd.concat([x for _, x in prs], ignore_index=True) if prs else pd.DataFrame(columns=pcols)
    return summary, pagerank, stubs, bad
