"""The paper seed tables (config/demo/paper_*_seeds.tsv) through the REAL perm_seed() of perm_lib.R:
- every key's seed from the table is the cleo seed + its offset (no key falls through to the hash);
- T2D: every table seed equals the seed the paper run had under its old key root (the earlier folder layout of the
  paper's T2D networks), i.e. the table reproduces the old seeds for all 72 nulls."""
import os
import subprocess

import pytest

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OLD_T2D_ROOT = "07_variant_networks/union_t2dggi2024"

R = r"""
a <- commandArgs(TRUE); lib <- a[1]; tab_path <- a[2]; old_root <- a[3]; base <- as.integer(a[4])
source(lib)
tab <- read.delim(tab_path, colClasses = c("character", "integer"))
stopifnot(identical(names(tab), c("key", "seed_offset")), !anyDuplicated(tab$key))
perm_set_seed_table(as.list(setNames(tab$seed_offset, tab$key)))
from_table <- vapply(tab$key, function(k) { s <- perm_seed(base, k); stopifnot(grepl("(seed table)", s$key, fixed = TRUE)); s$seed }, 0L)
stopifnot(all(from_table == base + tab$seed_offset))
PERM_SEED_TABLE <<- list()
if (nzchar(old_root)) {
  old <- vapply(sub("^05_cleo", old_root, tab$key), function(k) perm_seed(base, k)$seed, 0L)
  bad <- which(old != from_table)
  if (length(bad)) stop(sprintf("%d keys differ, e.g. %s", length(bad), tab$key[bad[1]]))
}
cat(sprintf("OK %d keys\n", nrow(tab)))
"""


def run_r(table, old_root=""):
    lib = os.path.join(REPO, "workflow", "scripts", "05_cleo", "perm_lib.R")
    p = subprocess.run(["Rscript", "--vanilla", "-e", R, lib, os.path.join(REPO, table), old_root, "42"],
                       capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


@pytest.mark.skipif(subprocess.run(["which", "Rscript"], capture_output=True).returncode != 0, reason="no Rscript")
def test_t2d_seed_table_equals_the_old_key_root_seeds():
    rc, out = run_r("config/demo/paper_t2d_seeds.tsv", OLD_T2D_ROOT)
    assert rc == 0 and "OK 72 keys" in out, out


@pytest.mark.skipif(subprocess.run(["which", "Rscript"], capture_output=True).returncode != 0, reason="no Rscript")
def test_monocyte_seed_table_is_read_by_perm_seed():
    rc, out = run_r("config/demo/paper_monocytes_seeds.tsv")
    assert rc == 0 and "OK 24 keys" in out, out
