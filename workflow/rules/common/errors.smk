# ═══════════════════════════════════════════════════════════════════════════
#  COMMON — coded errors (workflow side)
#  Every deliberate failure in Cleo has a code CLEO-Exxx registered in
#  workflow/scripts/common/error_registry.yaml (message + how to fix).
#  Scripts use the same registry via cleo_errors.py / cleo_errors.R.
# ═══════════════════════════════════════════════════════════════════════════

import os
import sys
import yaml
from snakemake.exceptions import WorkflowError

_REGISTRY_PATH = workflow.source_path("../../scripts/common/error_registry.yaml")
with open(_REGISTRY_PATH) as _fh:
    CLEO_ERRORS = yaml.safe_load(_fh)


def cleo_fail(code: str, detail: str = "") -> None:
    """Stop the workflow with a coded, human-readable error. Never returns."""
    entry = CLEO_ERRORS.get(code)
    if entry is None:
        raise WorkflowError(f"[CLEO-E999] Unregistered error code {code!r}. Detail: {detail}")
    msg = (
        f"\n[CLEO-{code}] {entry['message']}\n"
        f"  Detail : {detail}\n"
        f"  Fix    : {entry['fix']}\n"
        f"  Docs   : docs/ERRORS.md#{code.lower()}\n"
    )
    raise WorkflowError(msg)
