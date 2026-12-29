"""Mutation sanity check of the ego comparison: copy one approved ego truth TSV to tests/out/mut/, change ONE value
(one pcor by 1e-6, i.e. 1000 x the float tolerance; then one edge class), and show that the harness comparison of the
produced TSV against each mutated copy FAILS (and against the untouched copy PASSES). Exit 0 only if all three hold.
Run after the case t2d_ego_V1:  python -I tests/summary_figures/mutation_check_B2.py"""
import os
import shutil
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import reproduce_preprint as R  # noqa: E402

truth = R.expand("{private:t2d_ego_V1/ego_V1_edges.tsv}")
prod = os.path.join(HERE, "out", "t2d_ego_V1", "ego_V1_edges.tsv")
if not truth or not os.path.isfile(truth) or not os.path.isfile(prod):
    sys.exit("SKIP: truth or produced TSV missing (run the case t2d_ego_V1 first)")
mut = os.path.join(HERE, "out", "mut")
os.makedirs(mut, exist_ok=True)
keys = ["condition", "node_1", "node_2"]
same = os.path.join(mut, "unchanged.tsv")
shutil.copy(truth, same)
t = pd.read_csv(truth, sep="\t")
a = t.copy()
a.loc[0, "pcor"] = a.loc[0, "pcor"] + 1e-6
a.to_csv(os.path.join(mut, "pcor_plus_1e-6.tsv"), sep="\t", index=False)
b = t.copy()
b.loc[0, "edge_class"] = "direct_regulatory" if b.loc[0, "edge_class"] != "direct_regulatory" else "indirect_regulatory"
b.to_csv(os.path.join(mut, "edge_class_changed.tsv"), sep="\t", index=False)
ok = True
for f, want_fail in (("unchanged.tsv", False), ("pcor_plus_1e-6.tsv", True), ("edge_class_changed.tsv", True)):
    why = R.compare(prod, os.path.join(mut, f), keys=keys)
    res = "FAIL" if why else "PASS"
    good = bool(why) == want_fail
    ok &= good
    print(f"{f:<24} comparison {res:4} ({'as expected' if good else 'NOT AS EXPECTED'}) {why}")
sys.exit(0 if ok else 1)
