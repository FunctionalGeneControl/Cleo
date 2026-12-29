"""Coded, human-readable failures for Cleo Python scripts (see error_registry.yaml).

Usage inside a script run by Snakemake:
    from cleo_errors import cleo_fail
    if n_cells < 50:
        cleo_fail("E201", f"{sample}: {n_cells} cells after QC")
"""
import os
import sys

import yaml

_REG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "error_registry.yaml")
with open(_REG) as fh:
    _ERRORS = yaml.safe_load(fh)


def cleo_fail(code: str, detail: str = "") -> None:
    entry = _ERRORS.get(code, _ERRORS["E999"])
    sys.stderr.write(
        f"\n[CLEO-{code}] {entry['message']}\n  Detail : {detail}\n  Fix    : {entry['fix']}\n"
        f"  Docs   : docs/ERRORS.md#{code.lower()}\n"
    )
    sys.exit(1)


def cleo_warn(code: str, detail: str = "") -> None:
    """Coded WARNING (W-codes): printed to the log and stderr, the run continues; reports collect these."""
    entry = _ERRORS.get(code, _ERRORS["E999"])
    sys.stderr.write(
        f"\n[CLEO-{code}] {entry['message']}\n  Detail : {detail}\n  Note   : {entry['fix']}\n"
        f"  Docs   : docs/ERRORS.md#{code.lower()}\n"
    )
