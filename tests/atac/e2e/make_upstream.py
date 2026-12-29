"""Synthetic RNA-side inputs for the ATAC e2e test, in the exact formats the RNA rules write / will write.

Phase "pre_atac" (before atac_qc_all):
  {s}.valid_barcodes.txt      copied from the synthetic data (prep_rna_qc1_cells format: one barcode per line, "-1" kept)
  {s}.doublet_calls.tsv       SOLO format: barcode, solo_prob_doublet, solo_prob_singlet, solo_call
  {s}.input_check.tsv         dummy (00_inputs rule output; only a dependency here)
Phase "metacells" (after atac_qc_all, before metacells_atac_all; stands in for the RNA part-2 port):
  {s}.cell_to_metacell.tsv    barcode, Sample_ID, SEACell, seacells_leiden (no "sample#")
  RNA cells = SOLO singlets (metacells.rna_cells = all) or, for any other setting, the cells listed in
  {s}.rna_metacell_barcodes.txt written by prep_combine_doublet_calls (what the RNA part-2 port will do).
Both phases draw the same seeded SOLO calls (same RNG calls in the same order).

Metacells (per sample), built from the truth table so that every case is covered:
  type A / B / C good cells -> metacells of 10 cells, seacells_leiden 0 / 1 / 2
  lowTSS, lowFrag and highFrag cells (fail ATAC QC) mixed into the type A metacells -> partial ATAC coverage
  true doublets NOT called by SOLO -> spread over type B metacells (ArchR may still flag them: ATAC side only)
  the 20 RNA barcodes with NO fragments -> one metacell with 0 ATAC cells (must be dropped, W320)
  the last 10 type C cells -> their own metacell with leiden 4 (a 10-cell peak group: below min_cells, W321)
  Empty groups (e.g. no fragment-less cells with paired_only) make no metacell.
SOLO (synthetic): calls 20 of the 30 true doublets + 5 good cells as doublets. Seeded (42).
Usage: python make_upstream.py <pre_atac|metacells> <data_dir> <results_dir> <rna_cells>
"""
import os
import shutil
import sys

import numpy as np
import pandas as pd

phase, data_dir, res, rna_cells = sys.argv[1:5]
rng = np.random.default_rng(42)
for s in ("S1", "S2"):
    rna = os.path.join(res, "01_preprocessing", "sample", s, "rna")
    valid = [x.strip() for x in open(os.path.join(data_dir, f"{s}.valid_barcodes.txt")) if x.strip()]
    truth = pd.read_csv(os.path.join(data_dir, f"{s}.truth.tsv"), sep="\t").set_index("barcode")
    kind = pd.Series({b: (truth.loc[b, "kind"] if b in truth.index else "no_fragments") for b in valid})
    dbl = kind[kind == "doublet"].index.tolist()
    good = kind[kind == "good"].index.tolist()
    solo_d = set(rng.choice(dbl, 20, replace=False)) | set(rng.choice(good, 5, replace=False))
    p = np.where(pd.Index(valid).isin(list(solo_d)), rng.uniform(0.6, 0.99, len(valid)), rng.uniform(0.01, 0.4, len(valid)))

    if phase == "pre_atac":
        os.makedirs(rna, exist_ok=True)
        os.makedirs(os.path.join(res, "00_inputs", "sample", s), exist_ok=True)
        shutil.copy(os.path.join(data_dir, f"{s}.valid_barcodes.txt"), os.path.join(rna, f"{s}.valid_barcodes.txt"))
        open(os.path.join(res, "00_inputs", "sample", s, f"{s}.input_check.tsv"), "w").write("check\tok\n")
        solo = pd.DataFrame({"barcode": valid, "solo_prob_doublet": p, "solo_prob_singlet": 1 - p,
                             "solo_call": np.where(p > 0.5, "doublet", "singlet")})
        solo.to_csv(os.path.join(rna, f"{s}.doublet_calls.tsv"), sep="\t", index=False)
        print(s, "valid", len(valid), "| SOLO doublets", len(solo_d))
        continue

    if rna_cells == "all":
        rna_ok = set(b for b in valid if b not in solo_d)
    else:  # the RNA part-2 port keeps only the listed cells
        path = os.path.join(res, "01_preprocessing", "sample", s, f"{s}.rna_metacell_barcodes.txt")
        rna_ok = set(x.strip() for x in open(path) if x.strip())
    singlets = [b for b in valid if b in rna_ok]
    rows, mc = [], 0

    def add(cells, leiden):
        global mc
        if not cells:
            return
        for b in cells:
            rows.append((b, s, f"SEACell-{mc}", str(leiden)))
        mc += 1

    by_type = {t: [b for b in singlets if kind[b] == "good" and truth.loc[b, "type"] == t] for t in "ABC"}
    low = [b for b in singlets if kind[b] in ("lowTSS", "lowFrag", "highFrag")]
    dbl_left = [b for b in singlets if kind[b] == "doublet"]
    small = by_type["C"][-10:]
    by_type["C"] = by_type["C"][:-10]
    for li, t in enumerate("ABC"):
        cells = by_type[t]
        chunks = [cells[i:i + 10] for i in range(0, len(cells), 10)]
        extra = low if t == "A" else (dbl_left if t == "B" else [])
        for j, b in enumerate(extra):
            chunks[j % len(chunks)].append(b)
        for c in chunks:
            add(c, li)
    add([b for b in singlets if kind[b] == "no_fragments"], 3)
    add(small, 4)
    tab = pd.DataFrame(rows, columns=["barcode", "Sample_ID", "SEACell", "seacells_leiden"])
    os.makedirs(os.path.join(res, "02_metacells", "sample", s), exist_ok=True)
    tab.to_csv(os.path.join(res, "02_metacells", "sample", s, f"{s}.cell_to_metacell.tsv"), sep="\t", index=False)
    print(s, f"rna_cells={rna_cells}", "| RNA cells", len(singlets), "| metacell cells", len(tab), "| metacells", mc)
