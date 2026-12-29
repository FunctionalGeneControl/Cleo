"""Standard logging for Cleo Python scripts (CONVENTIONS.md §6).

Every script prints, in this order: a header (rule, sample/group), inputs,
parameters, key counts as it goes, outputs, and FINISHED. Example:
    log = CleoLog(snakemake)
    log.counts("cells after QC", before=5210, after=4445)
    log.done()
"""
import sys
import time


class CleoLog:
    def __init__(self, snakemake):
        self.t0 = time.time()
        self.sm = snakemake
        self._p(f"======== CLEO | rule {snakemake.rule} | {dict(snakemake.wildcards)} ========")
        for k, v in snakemake.input.items():
            self._p(f"INPUT  {k}: {v}")
        for k, v in snakemake.params.items():
            self._p(f"PARAM  {k}: {v}")

    def _p(self, msg):
        print(msg, flush=True)

    def info(self, msg):
        self._p(f"INFO   {msg}")

    def counts(self, what, before=None, after=None, n=None):
        if n is not None:
            self._p(f"COUNT  {what}: {n}")
        else:
            self._p(f"COUNT  {what}: {before} -> {after}")

    def done(self):
        for k, v in self.sm.output.items():
            self._p(f"OUTPUT {k}: {v}")
        self._p(f"======== FINISHED in {time.time() - self.t0:.1f} s ========")
