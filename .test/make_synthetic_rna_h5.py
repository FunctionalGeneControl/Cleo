"""Build a tiny SYNTHETIC 10x-style .h5 that looks like a CellBender filtered output of a Cell Ranger ARC sample.
Dummy data only (fixed seed), for testing the RNA conversion + QC part 1 rules. Not biology.

    python .test/make_synthetic_rna_h5.py <out.h5> [--peaks-only]

Layout = Cell Ranger v3 / CellBender 0.3.0 (/matrix/{barcodes,data,indices,indptr,shape,features/...}), with:
  * 4,500 'Gene Expression' features: 13 MT- genes, ribosomal-protein genes (RPS*/RPL*/RPSA/RPLP0), the
    look-alikes RPS6KA1, RPS6KB1, RPL22L1 (caught by the old RPS/RPL prefix), one duplicated gene name,
    30 'rare' genes seen in only 1-2 cells (fail min_cells = 3), and filler genes;
  * 50 'Peaks' features (ATAC), as CellBender leaves them when run with --exclude-feature-types Peaks;
  * 300 cells. Groups designed to hit each filter (thresholds 100 / 3 / 4000 / 30), including exact boundaries:
      20 cells with 60 genes, 2 with 99 genes (fail min_genes), 2 with exactly 100 genes (pass, >=)
      15 cells with 4,100 genes, 2 with exactly 4,000 (fail, <), 2 with 3,999 (pass)
      20 cells with 40-60 % mito, 2 cells with 30 % mito by counts, 2 cells with exactly 25 % mito, rest 1-10 % mito.
    Float note: scanpy computes pct_counts_mt in float32 as total_mt / total * 100. A count ratio of exactly
    3/10 then gives 30.0000019 %, never 30.0, so the 30 % cells fail BOTH '< 30' and '<= 30' and cannot test the
    operator. A ratio of 1/4 gives exactly 25.0 %, so the two 25 % cells are the real boundary cells: the manual-mode
    test runs at manual_max_percent = 25 and they must be removed ('<'); a '<=' would keep them.
    With 100 / 3 / 4000 / 30 (manual) the kept cells are still 239.
--peaks-only writes a file with Peaks features only (for the CLEO-E203 test).
"""
import argparse

import h5py
import numpy as np

SEED = 0
N_CELLS = 300
MT = ["MT-ND1", "MT-ND2", "MT-CO1", "MT-CO2", "MT-ATP8", "MT-ATP6", "MT-CO3", "MT-ND3", "MT-ND4L", "MT-ND4",
      "MT-ND5", "MT-ND6", "MT-CYB"]
RIBO = ["RPS3", "RPS6", "RPS27A", "RPSA", "RPL13", "RPL10", "RPLP0", "RPS19", "RPL7", "RPL32"]
LOOKALIKE = ["RPS6KA1", "RPS6KB1", "RPL22L1"]
N_GEX = 4500
N_RARE = 30
N_PEAKS = 50


def gene_names():
    fixed = MT + RIBO + LOOKALIKE + ["DUPGENE", "DUPGENE"]
    n_fill = N_GEX - len(fixed) - N_RARE
    return fixed + [f"GENE{i:04d}" for i in range(n_fill)] + [f"RARE{i:02d}" for i in range(N_RARE)]


def barcodes(rng, n):
    seqs = set()
    while len(seqs) < n:
        seqs.add("".join(rng.choice(list("ACGT"), 16)))
    return [s + "-1" for s in sorted(seqs)]


def build(rng):
    genes = gene_names()
    is_mt = np.array([g.startswith("MT-") for g in genes])
    rare_idx = np.arange(N_GEX - N_RARE, N_GEX)
    pool = np.where(~is_mt)[0]
    pool = pool[~np.isin(pool, rare_idx)]  # non-mito, non-rare genes
    mt_idx = np.where(is_mt)[0]

    # (n_genes detected incl. mito genes, mito fraction of counts) per cell
    plan = ([(60, 0.03)] * 20 + [(99, 0.03)] * 2 + [(100, 0.03)] * 2 + [(4100, 0.03)] * 15 + [(4000, 0.03)] * 2
            + [(3999, 0.03)] * 2 + [(800, None)] * 20 + [(800, 0.30)] * 2 + [(800, 0.25)] * 2)
    n_rest = N_CELLS - len(plan)
    normal = [(int(rng.integers(300, 1500)), float(rng.uniform(0.01, 0.10))) for _ in range(n_rest)]
    is_normal = [False] * len(plan) + [True] * n_rest
    plan += normal
    plan = [(n, rng.uniform(0.40, 0.60) if f is None else f) for n, f in plan]
    order = rng.permutation(N_CELLS)  # shuffle so the groups are not in blocks
    plan = [plan[i] for i in order]
    is_normal = [is_normal[i] for i in order]

    cols = []  # per cell: dict gene_index -> count
    for n_genes, mito_frac in plan:
        n_mt = len(mt_idx)
        other = rng.choice(pool, size=n_genes - n_mt, replace=False)
        counts = {int(g): int(rng.integers(1, 4)) for g in other}
        non_mt_total = sum(counts.values())
        if mito_frac == 0.25:  # exactly 25.0 % by counts (also in float32): mito = 1/3 of the rest
            g0 = int(other[0])
            counts[g0] += (3 - non_mt_total % 3) % 3
            non_mt_total = sum(counts.values())
            mt_total = non_mt_total // 3
        elif mito_frac == 0.30:  # 30 % by counts: mito = 3/7 of the rest (float32: 30.0000019 %, see the docstring)
            # make the rest a multiple of 7, then mito = 3/7 * rest  -> mito / (mito + rest) = 0.3 exactly
            g0 = int(other[0])
            counts[g0] += (7 - non_mt_total % 7) % 7
            non_mt_total = sum(counts.values())
            mt_total = 3 * non_mt_total // 7
        else:
            mt_total = max(n_mt, int(round(mito_frac * non_mt_total / (1 - mito_frac))))
        mt_counts = np.full(n_mt, mt_total // n_mt)
        mt_counts[: mt_total - mt_counts.sum()] += 1
        mt_counts[mt_counts == 0] = 1
        for g, c in zip(mt_idx, mt_counts):
            counts[int(g)] = int(c)
        cols.append(counts)

    # rare genes: each seen in 1 or 2 'normal' cells only
    normal_cells = [i for i, ok in enumerate(is_normal) if ok]
    for g in rare_idx:
        for c in rng.choice(normal_cells, size=int(rng.integers(1, 3)), replace=False):
            cols[c][int(g)] = 1
    return genes, cols


def write_h5(path, genes, cols, bcs, rng, peaks_only=False):
    peaks = [f"chr1:{1000 + 1000 * i}-{1500 + 1000 * i}" for i in range(N_PEAKS)]
    names = ([] if peaks_only else genes) + peaks
    ids = ([] if peaks_only else [f"ENSG{i:011d}" for i in range(len(genes))]) + peaks
    types = ([] if peaks_only else ["Gene Expression"] * len(genes)) + ["Peaks"] * N_PEAKS
    off = 0 if peaks_only else len(genes)
    data, indices, indptr = [], [], [0]
    for counts in cols:  # CSC: one column per barcode, rows = features
        items = [] if peaks_only else sorted(counts.items())
        pk = sorted(rng.choice(N_PEAKS, size=int(rng.integers(5, 20)), replace=False))
        items += [(off + int(p), int(rng.integers(1, 5))) for p in pk]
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
        ft.create_dataset("id", data=np.array(ids, dtype="S"))
        ft.create_dataset("feature_type", data=np.array(types, dtype="S"))
        ft.create_dataset("genome", data=np.array(["GRCh38"] * len(names), dtype="S"))
        ft.create_dataset("_all_tag_keys", data=np.array(["genome"], dtype="S"))
        # a CellBender-like extra group (scanpy ignores it; present in real CellBender output)
        d = f.create_group("droplet_latents")
        d.create_dataset("cell_probability", data=np.ones(len(bcs), dtype=np.float32))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--peaks-only", action="store_true")
    a = ap.parse_args()
    rng = np.random.default_rng(SEED)
    genes, cols = build(rng)
    bcs = barcodes(rng, N_CELLS)
    write_h5(a.out, genes, cols, bcs, rng, peaks_only=a.peaks_only)
    print(f"wrote {a.out}: {N_CELLS} cells, {0 if a.peaks_only else len(genes)} Gene Expression + {N_PEAKS} Peaks features")


if __name__ == "__main__":
    main()
