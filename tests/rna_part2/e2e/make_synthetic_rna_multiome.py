"""SYNTHETIC RNA side of a multiome sample, matching the ATAC test data of tests/atac/make_synthetic_atac.R (same
barcodes), so the whole pipeline can run from the raw entry on a laptop. Not biology; seeded.

    python make_synthetic_rna_multiome.py <atac_data_dir>

For S1 and S2 it reads <S>.valid_barcodes.txt and <S>.truth.tsv (written by make_synthetic_atac.R) and writes
<S>_filtered_feature_bc_matrix.h5 and <S>_raw_feature_bc_matrix.h5 (identical; Cell Ranger v3 / CellBender layout:
'Gene Expression' + 50 'Peaks' features, as test .h5 files of RNA QC part 1).
Cells:
  * every ATAC-valid barcode = an RNA cell that passes RNA QC part 1 (300-1,800 genes, 2-8 % mito), so RNA QC part 1
    writes back exactly the valid-barcode list the ATAC test expects;
    expression by the truth type: good A / B / C (A: high INS + programme A, B: GCG + B, C: SST + C); doublets = two
    types mixed with twice the library; lowTSS / lowFrag = type A; highFrag = type B; the 20 barcodes with no
    fragments = random types
  * 30 extra barcodes taken from the ATAC 'junk_not_valid' barcodes, with only 60 genes: they FAIL min_genes, so they
    are never in the valid list (ambient-like droplets).
Genes (3,000): 13 MT-, 30 ribosomal genes from MSigDB KEGG_RIBOSOME (incl. RPL22L1, FAU, UBA52), the prefix
look-alikes RPS6KA1 / RPS6KB1, RPS14 (ribosomal, NOT in KEGG_RIBOSOME but in Cleo's list since), markers
INS / GCG / SST / KRT19, three 150-gene programmes, filler genes.
"""
import os
import sys

import h5py
import numpy as np
import pandas as pd

SEED = 7
MT = ["MT-ND1", "MT-ND2", "MT-CO1", "MT-CO2", "MT-ATP8", "MT-ATP6", "MT-CO3", "MT-ND3", "MT-ND4L", "MT-ND4",
      "MT-ND5", "MT-ND6", "MT-CYB"]
RIBO = ["RPL10", "RPL11", "RPL13", "RPL13A", "RPL18", "RPL19", "RPL22L1", "RPL3", "RPL32", "RPL4", "RPL41", "RPL7",
        "RPLP0", "RPLP1", "RPS11", "RPS12", "RPS18", "RPS19", "RPS2", "RPS23", "RPS27A", "RPS3", "RPS3A", "RPS6",
        "RPS8", "RPSA", "FAU", "UBA52", "RSL24D1", "MRPL13"]
OTHER = ["RPS6KA1", "RPS6KB1", "RPS14"]
MARKERS = {"A": "INS", "B": "GCG", "C": "SST"}
N_GENES = 3000
N_PROG = 150
N_PEAKS = 50


def genes():
    fixed = MT + RIBO + OTHER + list(MARKERS.values()) + ["KRT19"]
    prog = [f"PROG{t}_{i:03d}" for t in "ABC" for i in range(N_PROG)]
    return fixed + prog + [f"FILL{i:04d}" for i in range(N_GENES - len(fixed) - len(prog))]


def profile(g, rng):
    """Per type: expression weights over genes (sum 1, mito excluded; mito added per cell)."""
    gi = {x: i for i, x in enumerate(g)}
    base = rng.gamma(0.5, 1.0, size=len(g))
    base[[gi[m] for m in MT]] = 0
    base[[gi[r] for r in RIBO + ["RPS14"]]] *= 8  # ribosomal genes are high
    prof = {}
    for t in "ABC":
        w = base.copy()
        w[[gi[f"PROG{t}_{i:03d}"] for i in range(N_PROG)]] *= 8
        w[gi[MARKERS[t]]] = 0.02 * w.sum()  # strong marker
        prof[t] = w / w.sum()
    return prof


def cell_counts(rng, w, total, mito_frac, n_genes_target=None):
    c = rng.multinomial(int(total), w)
    if n_genes_target is not None:  # failing droplets: keep only n_genes_target genes
        nz = np.flatnonzero(c)
        keep = rng.choice(nz, size=min(n_genes_target, len(nz)), replace=False)
        c2 = np.zeros_like(c)
        c2[keep] = np.maximum(c[keep], 1)
        c = c2
    return c, int(round(mito_frac * c.sum() / (1 - mito_frac)))


def write_h5(path, g, mats, bcs, rng):
    peaks = [f"chr1:{1000 + 1000 * i}-{1500 + 1000 * i}" for i in range(N_PEAKS)]
    names = g + peaks
    types = ["Gene Expression"] * len(g) + ["Peaks"] * N_PEAKS
    data, indices, indptr = [], [], [0]
    for col in mats:
        nz = np.flatnonzero(col)
        items = [(int(i), int(col[i])) for i in nz]
        pk = sorted(rng.choice(N_PEAKS, size=int(rng.integers(5, 20)), replace=False))
        items += [(len(g) + int(p), int(rng.integers(1, 5))) for p in pk]
        indices += [i for i, _ in items]
        data += [c for _, c in items]
        indptr.append(len(indices))
    with h5py.File(path, "w") as f:
        m = f.create_group("matrix")
        m.create_dataset("barcodes", data=np.array(bcs, dtype="S"))
        m.create_dataset("data", data=np.array(data, dtype=np.int32))
        m.create_dataset("indices", data=np.array(indices, dtype=np.int64))
        m.create_dataset("indptr", data=np.array(indptr, dtype=np.int64))
        m.create_dataset("shape", data=np.array([len(names), len(bcs)], dtype=np.int32))
        ft = m.create_group("features")
        ft.create_dataset("name", data=np.array(names, dtype="S"))
        ft.create_dataset("id", data=np.array([f"ENSG{i:011d}" for i in range(len(g))] + peaks, dtype="S"))
        ft.create_dataset("feature_type", data=np.array(types, dtype="S"))
        ft.create_dataset("genome", data=np.array(["GRCh38"] * len(names), dtype="S"))
        ft.create_dataset("_all_tag_keys", data=np.array(["genome"], dtype="S"))


def main(data_dir):
    rng = np.random.default_rng(SEED)
    g = genes()
    mito_idx = np.arange(len(MT))
    prof = profile(g, rng)
    for s in ("S1", "S2"):
        valid = [x.strip() for x in open(os.path.join(data_dir, f"{s}.valid_barcodes.txt")) if x.strip()]
        truth = pd.read_csv(os.path.join(data_dir, f"{s}.truth.tsv"), sep="\t").set_index("barcode")
        junk = truth.index[truth["kind"] == "junk_not_valid"].tolist()[:30]
        bcs, mats, kinds = [], [], []
        for b in valid:
            kind = truth.loc[b, "kind"] if b in truth.index else "no_fragments"
            ty = truth.loc[b, "type"] if b in truth.index else None
            total = rng.uniform(1500, 4000)
            if kind == "doublet":
                t1, t2 = str(ty).split("+")
                w = 0.5 * (prof[t1] + prof[t2])
                total *= 2
            else:
                t = ty if kind == "good" else {"lowTSS": "A", "lowFrag": "A", "highFrag": "B"}.get(kind, rng.choice(list("ABC")))
                w = prof[t]
            c, mt = cell_counts(rng, w, total, rng.uniform(0.02, 0.08))
            c[mito_idx] = rng.multinomial(mt, np.full(len(MT), 1 / len(MT)))
            bcs.append(b); mats.append(c); kinds.append(kind)
        for b in junk:
            c, mt = cell_counts(rng, prof[rng.choice(list("ABC"))], 300, 0.03, n_genes_target=60)
            bcs.append(b); mats.append(c); kinds.append("rna_junk")
        order = rng.permutation(len(bcs))
        bcs = [bcs[i] for i in order]
        mats = [mats[i] for i in order]
        for suffix in ("filtered", "raw"):
            write_h5(os.path.join(data_dir, f"{s}_{suffix}_feature_bc_matrix.h5"), g, mats, bcs, np.random.default_rng(SEED))
        n_genes = np.array([(m > 0).sum() for m in mats])
        print(f"{s}: {len(bcs)} RNA barcodes ({len(valid)} ATAC-valid + {len(junk)} junk); genes per cell "
              f"{n_genes.min()}-{n_genes.max()}")


if __name__ == "__main__":
    main(sys.argv[1])
