#!/bin/bash
# Simulates ArchR REFUSING doublet scoring (W223) on the synthetic ATAC data.
# How: a scratch COPY of the workflow whose build_atac_arrow.R, right after addDoubletScores(), overwrites the Arrow's
# Metadata/DoubletScore and Metadata/DoubletEnrichment with -1 for every cell and deletes the Doublet-Summary.rds:
# exactly what ArchR 1.0.3 writes when its UMAP re-projection check fails (.addDoubScores, allDoubletScores <- -1).
# Mode "partial" sets -1 on half the cells only (must stop with E222).
# Then the real prep_build_atac_arrow + prep_combine_doublet_calls run through the Snakefile copy and the outputs are
# checked: W223 in the log, archr_doublets_scored FALSE, DoubletScore / DoubletEnrichment NA, no ArchR doublets,
# keep_atac = ATAC QC pass and not a SOLO doublet, combine log says "not scored".
# Usage: bash tests/atac/e2e/refusal_mock.sh <scratch_dir> <data_dir> [all|partial]     (SMK = test venv bin folder)
set -euo pipefail
W="$1"; DATA="$2"; MODE="${3:-all}"
HERE="$(cd "$(dirname "$0")" && pwd)"; CLEO="$(cd "$HERE/../../.." && pwd)"
SMK=${SMK:?set SMK}
rm -rf "$W"; mkdir -p "$W"
cp -R "$CLEO/workflow" "$CLEO/resources" "$W/"
mkdir -p "$W/.test/config" && cp "$CLEO/.test/config/config.yaml" "$W/.test/config/"
"$SMK/python" - "$W/workflow/scripts/01_preprocessing/build_atac_arrow.R" "$MODE" <<'EOF'
import sys
p, mode = sys.argv[1:3]
s = open(p).read()
anchor = "# ── Doublet calls: ArchR's own filterDoublets"
assert s.count(anchor) == 1
sel = "seq_along(bc)" if mode == "all" else "seq_len(length(bc) %/% 2)"
inject = f'''# >>> TEST MOCK: simulate ArchR refusing doublet scoring ({mode}) <<<
local({{ bc <- rhdf5::h5read(arrow, "Metadata/CellNames"); sc_ <- rhdf5::h5read(arrow, "Metadata/DoubletScore")
  en_ <- rhdf5::h5read(arrow, "Metadata/DoubletEnrichment"); i <- {sel}; sc_[i] <- -1; en_[i] <- -1
  rhdf5::h5closeAll(); rhdf5::h5write(sc_, arrow, "Metadata/DoubletScore"); rhdf5::h5write(en_, arrow, "Metadata/DoubletEnrichment")
  rhdf5::h5closeAll(); unlink(list.files(qc_dir, pattern = "-Doublet-Summary\\\\.rds$", recursive = TRUE, full.names = TRUE)) }})
'''
s = s.replace(anchor, inject + anchor)
open(p, "w").write(s)
EOF
mkdir -p "$W/run/config"
printf 'Sample_ID,Condition,Donor,Batch,Timepoint,Expected_Cells\nS1,Control,D1,1,0,NA\nS2,Control,D2,1,0,NA\n' > "$W/run/config/metadata.csv"
"$SMK/python" - "$W/.test/config/config.yaml" "$W/run/config/config.yaml" "$DATA" <<'EOF'
import sys, yaml
src, dst, data = sys.argv[1:4]
c = yaml.safe_load(open(src))
c.update({"run_name": "refusal_mock", "output_dir": "output", "metadata": "config/metadata.csv"})
c["inputs"]["raw"] = {"matrix_h5_dir": data, "fragments_dir": data}
c["archr"]["threads"] = 2
yaml.safe_dump(c, open(dst, "w"), sort_keys=False)
EOF
"$SMK/python" "$CLEO/tests/atac/e2e/make_upstream.py" pre_atac "$DATA" "$W/run/output/results" all
set +e
"$SMK/snakemake" -s "$W/workflow/Snakefile" -d "$W/run" --cores 2 atac_qc_all --allowed-rules prep_build_atac_arrow prep_combine_doublet_calls atac_qc_all > "$W/smk.log" 2>&1
rc=$?
set -e
"$SMK/python" - "$W/run" "$MODE" "$rc" <<'EOF'
import sys, os, glob, pandas as pd
run, mode, rc = sys.argv[1], sys.argv[2], int(sys.argv[3])
fails = []
def check(name, ok, d=""):
    print(("PASS " if ok else "FAIL ") + name + (f"  [{d}]" if d else "")); ok or fails.append(name)
lp = {s: os.path.join(run, f"output/logs/01_preprocessing/sample/{s}/prep_build_atac_arrow.log") for s in ("S1", "S2")}
logs = {s: open(p).read() for s, p in lp.items() if os.path.exists(p)}
if mode == "partial":
    check("partial -1 stops the rule (non-zero exit)", rc != 0)
    check("partial -1 gives CLEO-E222 (first sample run; Snakemake stops there)", any("CLEO-E222" in l for l in logs.values()))
else:
    check("Snakemake run finished", rc == 0)
    for s in ("S1", "S2"):
        t = pd.read_csv(os.path.join(run, f"output/results/01_preprocessing/sample/{s}/atac/{s}.atac_qc_cells.tsv"), sep="\t")
        q = t[t["atac_qc_pass"]]
        check(f"{s}: W223 warning with the agreed wording", "CLEO-W223" in logs[s] and "ArchR did not score doublets (UMAP re-projection correlation r below 0.9)" in logs[s]
              and "Correlation of UMAP Projection is below 0.9 (normally this is ~0.99)." in logs[s]
              and "Doublets for this sample come from SOLO only." in logs[s])
        check(f"{s}: archr_doublets_scored column, FALSE on every row", "archr_doublets_scored" in t and (t["archr_doublets_scored"] == False).all())
        check(f"{s}: DoubletScore / DoubletEnrichment NA (never -1)", q["DoubletScore"].isna().all() and q["DoubletEnrichment"].isna().all()
              and not (t["DoubletScore"] == -1).any())
        check(f"{s}: no ArchR doublets", not t["archr_doublet"].any())
        check(f"{s}: COUNT line says not scored", "not scored (ArchR refused; W223)" in logs[s])
        cc = pd.read_csv(os.path.join(run, f"output/results/01_preprocessing/sample/{s}/{s}.cell_calls.tsv"), sep="\t")
        check(f"{s}: keep_atac = ATAC QC pass and not a SOLO doublet (SOLO only)",
              (cc["keep_atac"] == (cc["atac_qc_pass"] & (cc["solo_call"] != "doublet"))).all())
        cl = open(os.path.join(run, f"output/logs/01_preprocessing/sample/{s}/prep_combine_doublet_calls.log")).read()
        check(f"{s}: prep_combine_doublet_calls logs the status", "not scored (ArchR refused, W223)" in cl)
print("ALL REFUSAL CHECKS PASSED" if not fails else f"{len(fails)} FAILED")
sys.exit(1 if fails else 0)
EOF
