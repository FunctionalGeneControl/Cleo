"""Small helpers shared by the RNA part-2 / metacell scripts (RNA part-2 port).

set_seeds(seed)                 python random + numpy, from the config `seed` (rows 7/26/31; every script).
clusters_fingerprint(bc, lab)   short checksum of "which cell is in which cluster".
read_lines(path)                one item per line, blank lines and '#' comments ignored.
"""
import hashlib
import random

FINGERPRINT_LEN = 12  # hex characters shown to the user (48 bits; enough to notice any change)


def set_seeds(seed):
    import numpy as np

    random.seed(int(seed))
    np.random.seed(int(seed))


def clusters_fingerprint(barcodes, labels):
    """sha256 over the sorted 'barcode<TAB>cluster' lines; first FINGERPRINT_LEN hex characters.
    The same cells in the same clusters always give the same value, whatever the row order. Any change in which
    cell is in which cluster number (or in the cells themselves) gives a different value."""
    lines = sorted(f"{b}\t{c}" for b, c in zip(map(str, barcodes), map(str, labels)))
    return hashlib.sha256("\n".join(lines).encode()).hexdigest()[:FINGERPRINT_LEN]


def read_lines(path):
    with open(path) as fh:
        return [x.strip() for x in fh if x.strip() and not x.lstrip().startswith("#")]
