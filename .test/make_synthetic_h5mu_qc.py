"""SYNTHETIC multi-sample MuData for entry_point h5mu_qc, shaped like GRETA's preprocessed skin object
(hg38_dts_skin_all.h5mu): one .h5mu, modalities 'rna' and 'atac' with the SAME cells, global obs 'batch' (S1 / S2) and
'celltype', raw counts in layers['counts'] of both, peaks named chr-start-end (GRETA naming, 500 bp). Not real data.

Usage: python .test/make_synthetic_h5mu_qc.py <out.h5mu> [n_cells_per_sample=300] [n_genes=2500] [n_peaks=3000] [seed=7]
Cells carry 3 planted states (each up-regulates its own block of genes and opens its own block of peaks), so the PCA,
the elbow, Leiden and SEACells have structure to find. The cell order differs between the two modalities on purpose
(the entry must match cells by NAME). Peaks are on chr1 / chr2 / chr10 / chrX at 2 kb spacing (real hg38 coordinates
inside the chromosomes, not real peaks); X is left as raw counts in both modalities (like the layer).
"""
import sys

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
import scipy.sparse as sp


# Gene-QC fixture: 3 mito genes (MT- prefix), 4 genes of Cleo's ribosomal list (KEGG_RIBOSOME + RPS14),
# and 2 decoys that must STAY (RPS6KA1: kinase, caught by the old RPS prefix but not in the list; TP63).
SPECIAL_GENES = ["MT-CO1", "MT-ND1", "MT-ATP6", "RPS3", "RPL10", "RPL41", "RPS14", "RPS6KA1", "TP63"]
N_MITO, N_RIBO = 3, 4


def make(n_per=300, n_genes=2500, n_peaks=3000, seed=7, samples=("S1", "S2"), dense_int=False, plain_names=False):
    """dense_int: counts layers as dense int32 arrays (other storage); plain_names: cell names WITHOUT the batch prefix
    (16-letter barcodes, unique across samples), so nothing can infer the sample from the name."""
    rng = np.random.default_rng(seed)
    n = n_per * len(samples)
    batch = np.repeat(list(samples), n_per)
    cells = [f"{b}_{''.join(rng.choice(list('ACGT'), 16))}" for b in batch]
    if plain_names:
        cells = [c.split("_", 1)[1] + "-1" for c in cells]
    state = rng.integers(0, 3, size=n)
    special = SPECIAL_GENES
    genes = [f"GENE{i}" for i in range(n_genes - len(special))] + special
    lam = np.tile(rng.gamma(0.5, 0.6, size=n_genes), (n, 1))
    blk = (n_genes - len(special)) // 3
    for t in range(3):
        lam[np.ix_(state == t, np.arange(t * blk, (t + 1) * blk))] *= 5.0
    lam *= rng.uniform(0.5, 1.5, size=(n, 1))
    rna = sp.csr_matrix(rng.poisson(lam).astype(np.float32))
    chroms = ["chr1", "chr2", "chr10", "chrX"]
    per = n_peaks // len(chroms)
    peaks = []
    for c in chroms:
        starts = 1_000_000 + 2_000 * np.arange(per)
        peaks += [f"{c}-{s}-{s + 500}" for s in starts]
    peaks += [f"chr1-{5_000_000 + 2_000 * i}-{5_000_500 + 2_000 * i}" for i in range(n_peaks - len(peaks))]
    plam = np.tile(rng.gamma(0.3, 0.15, size=n_peaks), (n, 1))
    pblk = n_peaks // 3
    for t in range(3):
        plam[np.ix_(state == t, np.arange(t * pblk, (t + 1) * pblk))] *= 4.0
    atac = sp.csr_matrix(rng.poisson(plam).astype(np.float32))
    obs = pd.DataFrame({"batch": pd.Categorical(batch), "celltype": pd.Categorical([f"type{s}" for s in state])},
                       index=pd.Index(cells))
    a_rna = ad.AnnData(X=rna.copy(), obs=obs[[]].copy(), var=pd.DataFrame(index=genes))
    a_rna.layers["counts"] = rna.toarray().astype(np.int32) if dense_int else rna
    perm = rng.permutation(n)  # atac cells in another order (matched by name)
    a_atac = ad.AnnData(X=atac[perm].copy(), obs=pd.DataFrame(index=pd.Index(np.array(cells)[perm])),
                        var=pd.DataFrame(index=peaks))
    a_atac.layers["counts"] = atac[perm].toarray().astype(np.int32) if dense_int else atac[perm]
    mdata = md.MuData({"rna": a_rna, "atac": a_atac})
    mdata.obs = mdata.obs.join(obs)  # global obs: batch, celltype (as GRETA's object)
    return mdata


if __name__ == "__main__":
    out = sys.argv[1]
    args = [int(x) for x in sys.argv[2:6]]
    m = make(*args)
    m.write(out)
    print(f"wrote {out}: {m.mod['rna'].shape} rna, {m.mod['atac'].shape} atac, batches "
          f"{m.obs['batch'].value_counts().to_dict()}")
