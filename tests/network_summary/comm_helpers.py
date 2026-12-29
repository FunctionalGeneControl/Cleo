"""Run workflow/scripts/12_network_summary/communities.py exactly as Snakemake's script: directive would (a `snakemake`
object with Namedlist input / output / params / wildcards / log) in a subprocess, for the module 12 community tests and
the GM-CSF check."""
import gzip
import hashlib
import os
import pickle
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
SCRIPT = os.path.join(REPO, "workflow", "scripts", "12_network_summary", "communities.py")
COMM = dict(enabled=True, resolution=1.0, min_module_size=6, stability=dict(n_seeds=50, resolutions=[0.8, 1.0, 1.2]),
            name_min_stability=0.7)

DRIVER = r'''
import pickle, sys
from snakemake.io import Namedlist
d = pickle.load(open(sys.argv[1], "rb"))
class SM: pass
snakemake = SM()
for k in ("input", "output", "params", "wildcards"):
    setattr(snakemake, k, Namedlist(fromdict=d[k]))
snakemake.log = Namedlist([d["log"]]); snakemake.rule = d["rule"]
exec(compile(open(d["script"]).read(), d["script"], "exec"), {"snakemake": snakemake, "__name__": "__snakemake__", "__file__": d["script"]})
'''


def run_comm(tmp, rule, input_, output, params, wildcards=None):
    """-> (exit code, log text)."""
    os.makedirs(tmp, exist_ok=True)
    for f in output.values():
        os.makedirs(os.path.dirname(f), exist_ok=True)
    log = os.path.join(tmp, f"{rule}_{len(os.listdir(tmp))}.log")
    pk = os.path.join(tmp, f"{rule}_{len(os.listdir(tmp))}.pkl")
    pickle.dump(dict(input=input_, output=output, params=params, wildcards=wildcards or {}, log=log, rule=rule, script=SCRIPT),
                open(pk, "wb"))
    drv = os.path.join(tmp, "driver.py")
    open(drv, "w").write(DRIVER)
    p = subprocess.run([sys.executable, drv, pk], capture_output=True, text=True)
    txt = open(log).read() if os.path.exists(log) else ""
    return p.returncode, txt + p.stdout + p.stderr


def write_tss(path, rows):
    """A TSS table in the resource's format (chr, tss, strand, entrez_id, gene); returns the md5 of the unzipped text."""
    txt = "chr\ttss\tstrand\tentrez_id\tgene\n" + "".join(f"{c}\t{t}\t+\t1\t{g}\n" for c, t, g in rows)
    with gzip.open(path, "wt") as fh:
        fh.write(txt)
    return hashlib.md5(txt.encode()).hexdigest()


def group_params(networks, calls, md5, network_set="cleo", comm=None, seed=42, damping=0.85):
    keys = [f"{n}|{c}|{f}" for c in calls for n in networks for f in ("called_edges.tsv.gz", "pagerank.tsv")]
    return dict(mode="group", network_set=network_set, networks=networks, calls=calls, called_keys=keys, seed=seed,
                communities=comm or COMM, damping=damping, tss_md5_unzipped=md5), keys


def group_outputs(d):
    return {k: os.path.join(d, f"communities_{f}.tsv") for k, f in
            (("membership", "membership"), ("modules", "modules"), ("enhancers", "module_enhancers"), ("summary", "summary"),
             ("runs", "stability_runs"))}
