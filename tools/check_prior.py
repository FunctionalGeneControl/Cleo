#!/usr/bin/env python3
"""Check a general prior file before a run: the same checks module 04 makes when it reads it (CLEO-E407), plus a
summary of what is in it.

    python tools/check_prior.py my_prior.parquet

Needs Python 3 with pandas and pyarrow. Checks (each failure prints `[CLEO-E407]` and exits 1):
  * a parquet file with the columns node_1, node_2, method (other columns are ignored by Cleo);
  * no empty node or method;
  * every row links exactly ONE region, written chr-start-end with plain whole numbers (e.g. chr1-915239-938701), to
    ONE gene or TF (the other node); either column may hold the region;
  * no region with end < start.
Reported, not failures: rows with a zero-length region (they map to no peak), duplicated (node_1, node_2, method) rows
(Cleo removes them), a GeneHancer layer (licence: only with your own licence; `prior.drop_methods` leaves it out).
Printed: rows per method, and per method how many rows are TF/gene -> region (node_1 = gene) and region -> gene
(node_1 = region), regions and genes per method.
"""
import re
import sys

REGION = re.compile(r"^chr[A-Za-z0-9_]+-[0-9]+-[0-9]+$")


def fail(detail):
    print(f"[CLEO-E407] The general prior file is not usable.\n  Detail : {detail}\n  Docs   : docs/ERRORS.md#e407")
    sys.exit(1)


def main(path):
    try:
        import pandas as pd
        d = pd.read_parquet(path)
    except Exception as e:  # noqa: BLE001
        fail(f"{path} cannot be read as parquet: {e}")
    need = ["node_1", "node_2", "method"]
    miss = [c for c in need if c not in d.columns]
    if miss:
        fail(f"{path}: columns {', '.join(need)} needed, found {', '.join(map(str, d.columns))}")
    if len(d) == 0:
        fail(f"{path}: the prior has no rows")
    d = d[need].astype("string")
    empty = d.isna().any(axis=1) | (d.apply(lambda c: c.str.len()) == 0).any(axis=1)
    if empty.any():
        fail(f"{path}: {int(empty.sum())} rows with an empty node or method")
    r1 = d.node_1.str.match(REGION.pattern).fillna(False)
    r2 = d.node_2.str.match(REGION.pattern).fillna(False)
    bad = ~(r1 ^ r2)
    if bad.any():
        i = int(bad.to_numpy().nonzero()[0][0])
        row = d.iloc[i]
        shown = "<GeneHancer row not shown (licence)>" if "genehancer" in row.method.lower() else f"{row.node_1} | {row.node_2}"
        fail(f"{path}: {int(bad.sum())} rows do not link exactly one region (chr-start-end, plain integers) to one "
             f"gene/TF, e.g. row {i + 1} ({row.method}): {shown}")
    reg = d.node_1.where(r1, d.node_2)
    gene = d.node_2.where(r1, d.node_1)
    parts = reg.str.split("-", expand=True)
    big = (parts[1].str.len() > 12) | (parts[2].str.len() > 12)
    if big.any():
        fail(f"{path}: {int(big.sum())} regions with a coordinate longer than 12 digits (not a genome position)")
    start, end = parts[1].astype("int64"), parts[2].astype("int64")
    if (end < start).any():
        i = int((end < start).to_numpy().nonzero()[0][0])
        shown = ("<GeneHancer row not shown (licence)>" if "genehancer" in d.method.iloc[i].lower() else reg.iloc[i])
        fail(f"{path}: {int((end < start).sum())} regions with end < start, e.g. row {i + 1}: {shown}")
    print(f"OK     {path}: {len(d):,} rows, columns node_1, node_2, method; every row links one region to one gene / TF")
    n0 = int((end == start).sum())
    if n0:
        print(f"NOTE   {n0:,} rows with a zero-length region (start = end): they share no base with any peak and are not mapped")
    ndup = int(d.duplicated().sum())
    if ndup:
        print(f"NOTE   {ndup:,} duplicated (node_1, node_2, method) rows: Cleo removes them")
    if d.method.str.lower().str.contains("genehancer").any():
        print("NOTE   a GeneHancer layer: use it only under your own licence (prior.drop_methods: [Genehancer] leaves it out)")
    print(f"{'method':<34}{'rows':>14}{'gene -> region':>16}{'region -> gene':>16}{'regions':>12}{'genes / TFs':>13}")
    for m in sorted(d.method.unique()):
        k = d.method == m
        print(f"{m:<34}{int(k.sum()):>14,}{int((k & r2).sum()):>16,}{int((k & r1).sum()):>16,}"
              f"{reg[k].nunique():>12,}{gene[k].nunique():>13,}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: python tools/check_prior.py <prior.parquet>")
    main(sys.argv[1])
