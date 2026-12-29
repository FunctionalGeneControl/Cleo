"""Module table of the module figures from the pipeline's own network modules (module 12 communities), used when
figures.summary.modules.table is not set.

Reads <12_network_summary>/group/<group>/<arm>/communities/communities_membership.tsv (one row per node and called
network; module = M1, M2, ... or 'none') and keeps the rows of ONE network: figures.summary.modules.from_group
(default: the first plotted group with more than one sample, else the first group), its network
figures.summary.modules.network (default: average; ridge_<sample> for a one-sample group), the 'with prior' arm and the
figure call. Writes module_table.tsv (node, module; every feature of the run, 'unassigned' for nodes outside a module)
in the format of a user module table, plus a caption saying where the modules come from. Module labels are the module
ids (M1, M2, ...); give figures.summary.modules.names to name them. A user table (modules.table) always wins.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sf_common import fail, pd, read_tsv  # noqa: E402

sm = snakemake  # noqa: F821
p = sm.params
sys.stderr = open(sm.log[0], "w")
mem = read_tsv(sm.input.membership, ("call", "network", "node", "module"), "module 12 community membership", code="E593")
feat = read_tsv(sm.input.features, ("feature",), "selected features")
d = mem[(mem["call"].astype(str) == str(p.call)) & (mem["network"].astype(str) == str(p.network))]
if not len(d):
    fail("E593", f"{sm.input.membership}: no rows for call {p.call!r} and network {p.network!r} (module 12 communities); "
                 f"set figures.summary.modules.from_group / network, or give figures.summary.modules.table")
if d.node.duplicated().any():
    fail("E593", f"{sm.input.membership}: a node is listed twice for network {p.network!r}")
of = {n: (m if str(m) not in ("none", "nan", "") else "unassigned") for n, m in zip(d.node.astype(str), d.module.astype(str))}
out = pd.DataFrame({"node": feat.feature.astype(str)})
out["module"] = [of.get(n, "unassigned") for n in out.node]
if (out.module == "unassigned").all():
    fail("E593", f"network {p.network!r} of group {p.group!r} has no module (module 12 communities)")
os.makedirs(os.path.dirname(sm.output.table), exist_ok=True)
out.to_csv(sm.output.table, sep="\t", index=False)
n_mod = out.module[out.module != "unassigned"].nunique()
with open(sm.output.caption, "w") as fh:
    fh.write(f"Modules: the pipeline's own network modules (module 12 communities, Leiden) of the {p.network} network of "
             f"{p.group} ({p.arm} arm, call {p.call}): {n_mod} modules, "
             f"{int((out.module != 'unassigned').sum())} of {len(out)} features in a module. Labels = module ids.\n")
print(f"module table: {n_mod} modules from {sm.input.membership} ({p.network}) -> {sm.output.table}", file=sys.stderr)
