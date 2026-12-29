"""tools/check_prior.py: the E407 checks of module 04 on a user's general prior, and its summary (pandas + pyarrow).

Run:  python -m pytest tests/tools -q
"""
import os
import subprocess
import sys

import pandas as pd

TOOL = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools", "check_prior.py")


def run(tmp_path, df, name="p.parquet"):
    p = tmp_path / name
    df.to_parquet(p, index=False)
    r = subprocess.run([sys.executable, TOOL, str(p)], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


GOOD = pd.DataFrame({"node_1": ["CTCF", "chr1-100-200", "chr2-5-5", "CTCF"],
                     "node_2": ["chr1-100-200", "GENE1", "GENE2", "chr1-100-200"],
                     "method": ["ChIP-Atlas", "PCHi-C_high_confidence", "PCHi-C_high_confidence", "ChIP-Atlas"]})


def test_good_prior_passes_with_summary(tmp_path):
    rc, out = run(tmp_path, GOOD)
    assert rc == 0, out
    assert "OK" in out and "4 rows" in out
    assert "1 rows with a zero-length region" in out and "1 duplicated" in out
    line = [l for l in out.splitlines() if l.startswith("ChIP-Atlas")][0].split()
    assert line[1:4] == ["2", "2", "0"], line                  # rows, gene -> region, region -> gene
    line = [l for l in out.splitlines() if l.startswith("PCHi-C_high_confidence")][0].split()
    assert line[1:4] == ["2", "0", "2"], line


def test_missing_column_is_e407(tmp_path):
    rc, out = run(tmp_path, GOOD.drop(columns=["method"]))
    assert rc == 1 and "[CLEO-E407]" in out and "columns node_1, node_2, method needed" in out


def test_row_without_exactly_one_region_is_e407(tmp_path):
    for bad in ({"node_1": ["CTCF"], "node_2": ["GENE1"], "method": ["X"]},                # no region
                {"node_1": ["chr1-1-2"], "node_2": ["chr1-3-4"], "method": ["X"]},         # two regions
                {"node_1": ["CTCF"], "node_2": ["chr1-1.5e3-2000"], "method": ["X"]}):     # not plain integers
        rc, out = run(tmp_path, pd.DataFrame(bad))
        assert rc == 1 and "[CLEO-E407]" in out and "exactly one region" in out, out


def test_empty_node_and_end_before_start_are_e407(tmp_path):
    rc, out = run(tmp_path, pd.DataFrame({"node_1": ["", "x"], "node_2": ["chr1-1-2", "chr1-1-2"], "method": ["M", "M"]}))
    assert rc == 1 and "empty node or method" in out
    rc, out = run(tmp_path, pd.DataFrame({"node_1": ["TF1"], "node_2": ["chr1-200-100"], "method": ["M"]}))
    assert rc == 1 and "end < start" in out


def test_genehancer_rows_are_never_printed(tmp_path):
    rc, out = run(tmp_path, pd.DataFrame({"node_1": ["SECRETGENE"], "node_2": ["OTHERGENE"], "method": ["Genehancer"]}))
    assert rc == 1 and "SECRETGENE" not in out and "licence" in out



def test_empty_prior_fails(tmp_path):
    rc, out = run(tmp_path, GOOD.iloc[0:0])
    assert rc != 0 and "no rows" in out, out


def test_huge_coordinate_is_a_clean_error(tmp_path):
    bad = pd.DataFrame({"node_1": ["chr1-1-99999999999999999999"], "node_2": ["GENE1"], "method": ["PCHi-C_high_confidence"]})
    rc, out = run(tmp_path, bad)
    assert rc != 0 and "Traceback" not in out and "12 digits" in out, out
