"""Shared synthetic data for the RNA part-2 / metacell tests. Laptop only, synthetic data only.
Adapted from the module's port tests."""
import os
import sys

import numpy as np
import pandas as pd
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.join(HERE, "..", "..", "workflow", "scripts")
for sub in ("common", "01_preprocessing", "02_metacells"):
    sys.path.insert(0, os.path.join(SCRIPTS, sub))
RIBO_BUILTIN = os.path.join(HERE, "..", "..", "workflow", "resources", "ribosomal_genes_KEGG_RIBOSOME.txt")

GENES_SPECIAL = ["MT-CO1", "MT-ND1", "MT-ATP6",               # mito
                 "RPS3", "RPS27A", "RPL10", "RPL41", "RPLP0",  # ribosomal proteins (in KEGG_RIBOSOME)
                 "RPL22L1",                                    # in KEGG_RIBOSOME AND caught by the old prefix
                 "RPS6KA1", "RPS6KB1",                         # kinases: caught by the old prefix, NOT in the list
                 "RPS14",                                      # real ribosomal protein, NOT in KEGG_RIBOSOME; in Cleo's list
                 "INS", "GCG", "SST"]                          # markers


def make_counts(n_cells=400, n_genes=600, n_types=3, seed=0):
    """Poisson counts with n_types planted cell groups (each group up-regulates its own block of genes), with the
    part-1 flags var['mt'] / var['ribo'] exactly as prep_rna_qc1_cells sets them (qc_rna_cells.py:62-63)."""
    import anndata as ad
    import scipy.sparse as sp

    rng = np.random.default_rng(seed)
    genes = GENES_SPECIAL + [f"G{i}" for i in range(n_genes - len(GENES_SPECIAL))]
    base = rng.gamma(0.6, 1.0, size=len(genes))
    groups = rng.integers(0, n_types, size=n_cells)
    lam = np.tile(base, (n_cells, 1))
    block = (len(genes) - len(GENES_SPECIAL)) // n_types
    for t in range(n_types):
        cols = len(GENES_SPECIAL) + np.arange(t * block, (t + 1) * block)
        lam[np.ix_(groups == t, cols)] *= 6.0
    lam[np.ix_(groups == 0, [genes.index("INS")])] *= 30.0
    lam[np.ix_(groups == 1, [genes.index("GCG")])] *= 30.0
    lam *= rng.uniform(0.5, 1.5, size=(n_cells, 1))
    X = sp.csr_matrix(rng.poisson(lam).astype(np.float32))
    a = ad.AnnData(X=X, obs=pd.DataFrame(index=[f"BC{i:05d}-1" for i in range(n_cells)]),
                   var=pd.DataFrame(index=genes))
    a.obs["true_group"] = groups.astype(str)
    a.var["mt"] = a.var_names.str.startswith("MT-")
    a.var["ribo"] = a.var_names.str.startswith(("RPS", "RPL"))
    return a


@pytest.fixture
def counts():
    return make_counts()
