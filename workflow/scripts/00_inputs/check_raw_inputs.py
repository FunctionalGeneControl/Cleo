"""Rule input_check_raw_sample: cheap checks of one sample's raw inputs before any heavy (GPU) step.

Checks (each failure is a coded error, see error_registry.yaml):
  E101  file missing
  E102  file empty, or not the expected format (RNA matrix = HDF5 signature; fragments = gzip/bgzip signature)
  E103  fragments file has no non-empty .tbi index next to it
Writes a small TSV (one row per file) that downstream rules depend on, so a sample with bad inputs never
reaches CellBender. Only the first bytes of each file are read, so this takes seconds even on a network drive.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from cleo_errors import cleo_fail  # noqa: E402
from cleo_log import CleoLog  # noqa: E402

HDF5_SIGNATURE = b"\x89HDF\r\n\x1a\n"
GZIP_SIGNATURE = b"\x1f\x8b"

sys.stdout = sys.stderr = open(snakemake.log[0], "w")  # noqa: F821  (everything goes to the rule log)
log = CleoLog(snakemake)  # noqa: F821
sample = snakemake.wildcards.sample  # noqa: F821


def check_file(path, what, signature):
    if not os.path.exists(path):
        cleo_fail("E101", f"{sample}: {what} not found: {path}")
    size = os.path.getsize(path)
    if size == 0:
        cleo_fail("E102", f"{sample}: {what} is empty (0 bytes): {path}")
    with open(path, "rb") as fh:
        head = fh.read(len(signature))
    if head != signature:
        cleo_fail("E102", f"{sample}: {what} does not look like the expected format (first bytes {head!r}): {path}")
    log.info(f"OK  {what}: {path} ({size / 1e6:.1f} MB)")
    return size


rows = []
rna = snakemake.input.rna  # noqa: F821
frag = snakemake.input.fragments  # noqa: F821
rows.append(("rna_" + snakemake.params.rna_kind, rna, check_file(rna, f"RNA {snakemake.params.rna_kind}.h5", HDF5_SIGNATURE)))  # noqa: F821
rows.append(("atac_fragments", frag, check_file(frag, "ATAC fragments .tsv.gz", GZIP_SIGNATURE)))
tbi = frag + ".tbi"
if not os.path.exists(tbi) or os.path.getsize(tbi) == 0:
    cleo_fail("E103", f"{sample}: missing or empty index {tbi}")
rows.append(("atac_fragments_index", tbi, os.path.getsize(tbi)))
log.info(f"OK  fragments index: {tbi}")

with open(snakemake.output[0], "w") as out:  # noqa: F821
    out.write("sample\tfile\tpath\tsize_bytes\tstatus\n")
    for kind, path, size in rows:
        out.write(f"{sample}\t{kind}\t{os.path.abspath(path)}\t{size}\tOK\n")
log.done()
