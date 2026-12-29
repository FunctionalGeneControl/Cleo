"""Rule prep_remove_rna_doublets: SOLO (scvi-tools) doublet calls per sample on the RNA-QC'd cells.

Ported from RemoveRNADoublets.py (byte-identical in the Skin, T2D and monocyte V2 pipelines). Same model, same
settings (old line numbers in brackets):
    scvi.model.SCVI.setup_anndata(adata)               [:48]  raw counts in .X, no batch key, no layer
    vae = scvi.model.SCVI(adata); vae.train()          [:51-52] scvi-tools defaults
    solo = scvi.external.SOLO.from_scvi_model(vae)     [:58]  defaults (doublet_ratio 2)
    solo.train()                                       [:59]  defaults (max_epochs 400, early stopping)
    solo.predict() + solo.predict(soft=False)          [:65-66] probabilities + label (argmax)
    keep cells predicted 'singlet'                     [:89]
Changes:
  * seed (decision sheet rows 7 + 31): python random, numpy and scvi.settings.seed (torch) = config `seed`
    (required; no default in the script). The old script set no seed (scvi-tools 1.3.3 default is None).
    HONEST NOTE: on a GPU this is still NOT bit-for-bit reproducible; some CUDA operations are non-deterministic, so a
    rerun can flip a few borderline calls. On CPU it should repeat.
  * max_epochs can be set in the config (preprocessing.rna_doublets.*_max_epochs) for quick TESTS only; left out
    or null = scvi-tools' own default, exactly as before.
  * GPU switch for this step: require_gpu true (default) keeps the old hard stop when no CUDA GPU is
    visible [:19-21], now as CLEO-E804; false = scvi-tools picks the device itself (accelerator "auto", as before:
    the GPU if one is visible, otherwise the CPU). The log says which device the models were trained on.
  * threads = the rule's threads = config rna_doublets.threads (old: 8 hard-coded).
  * save_models (default true): the scVI and SOLO models are written only when true.
  * the log shows the threads, memory (mem_mb) and attempt Snakemake gave the job; on a retry it says so.
    Snakemake deletes the rule's log file before it retries a job, so everything is ALSO written to a
    per-attempt file next to it, <log without .log>.attempt<N>.log (line-buffered, so it survives a kill). The
    retry's log names attempt 1's file, where its error stays readable.
  * outputs: a calls table for ALL input cells (barcode, SOLO probabilities, call) so the union with ArchR's
    doublet calls can be made later; logged doublet number and %.
"""
import os
import random
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from cleo_errors import cleo_fail  # noqa: E402
from cleo_log import CleoLog  # noqa: E402

REQUIRED_OBS = ["n_genes_by_counts", "total_counts", "pct_counts_mt"]  # proof the input is the RNA QC part-1 object


def check_input(adata, sample):
    missing = [c for c in REQUIRED_OBS if c not in adata.obs.columns]
    if missing:
        cleo_fail("E205", f"{sample}: input lacks the RNA QC columns {missing} (is it the prep_rna_qc1_cells output?)")
    X = adata.X.data if hasattr(adata.X, "data") else np.asarray(adata.X)
    if X.size and not np.allclose(X, np.round(X)):
        cleo_fail("E205", f"{sample}: .X is not raw integer counts; SOLO needs raw counts")
    if adata.n_obs == 0:
        cleo_fail("E201", f"{sample}: 0 cells in the input")


def run_solo(adata, seed, scvi_max_epochs=None, solo_max_epochs=None, model_dirs=None):
    """Returns (DataFrame indexed by barcode: solo_prob_doublet, solo_prob_singlet, solo_call; device trained on)."""
    import scvi

    scvi.settings.seed = seed  # seeds python/numpy/torch (lightning seed_everything) + cudnn deterministic flags
    scvi.model.SCVI.setup_anndata(adata)
    vae = scvi.model.SCVI(adata)
    vae.train(**({} if scvi_max_epochs is None else {"max_epochs": scvi_max_epochs}))
    solo = scvi.external.SOLO.from_scvi_model(vae)
    solo.train(**({} if solo_max_epochs is None else {"max_epochs": solo_max_epochs}))
    device = ", ".join(f"{name} on {next(m.module.parameters()).device}" for name, m in (("scVI", vae), ("SOLO", solo)))
    if model_dirs:
        vae.save(model_dirs[0], overwrite=True)
        solo.save(model_dirs[1], overwrite=True)

    probs = solo.predict()  # soft=True: softmax probabilities in scvi-tools >= 1.1.3 (columns 'doublet', 'singlet')
    calls = solo.predict(soft=False)
    if not adata.obs.index.equals(probs.index):  # as the old assert (RemoveRNADoublets.py:75)
        cleo_fail("E205", "SOLO prediction barcodes do not match the input barcodes")
    out = probs.rename(columns={"doublet": "solo_prob_doublet", "singlet": "solo_prob_singlet"})
    out["solo_call"] = calls.astype(str)
    out.index.name = "barcode"
    return out, device


class _Tee:
    """Writes to several open files (the rule's log + this attempt's own file); everything else (fileno,
    encoding, ...) comes from the first one."""

    def __init__(self, *files):
        self._files = files

    def write(self, text):
        for f in self._files:
            f.write(text)
        return len(text)

    def flush(self):
        for f in self._files:
            f.flush()

    def __getattr__(self, name):
        return getattr(self._files[0], name)


def attempt_log_path(log_path, attempt):
    base = log_path[:-4] if log_path.endswith(".log") else log_path
    return f"{base}.attempt{attempt}.log"


def main(snakemake):
    import scanpy as sc
    import torch

    # What Snakemake gave this job. mem_mb is only set when a profile / --set-resources sets it (Slurm profile:
    # 32000 MB, doubled on the retry); 'attempt' is exposed by the rule's resources for this log.
    res = snakemake.resources
    attempt = int(getattr(res, "attempt", 1))
    mem = getattr(res, "mem_mb", None)
    # the rule's log (deleted by Snakemake before a retry) + this attempt's own file (kept), both line-buffered
    sys.stdout = sys.stderr = _Tee(open(snakemake.log[0], "w", buffering=1),
                                   open(attempt_log_path(snakemake.log[0], attempt), "w", buffering=1))
    log = CleoLog(snakemake)
    sample = snakemake.wildcards.sample
    p = snakemake.params
    seed = int(p.seed)
    random.seed(seed)
    np.random.seed(seed)

    log.info(f"JOB    attempt {attempt} (the rule allows 1 automatic retry) | threads: {snakemake.threads} | "
             f"mem_mb: {mem if mem is not None else 'not set (no limit from Snakemake; local run)'}")
    if attempt > 1:
        log.info(f"RETRY  attempt {attempt - 1} of {sample} failed; its log is kept in "
                 f"{attempt_log_path(snakemake.log[0], attempt - 1)} (if it ends without an error, the job was killed "
                 f"from outside, often out of memory: see the Slurm log). This attempt runs with mem_mb = {mem}.")

    cuda = torch.cuda.is_available()
    log.info(f"torch {torch.__version__} | CUDA available: {cuda}" + (f" | device: {torch.cuda.get_device_name(0)}" if cuda else ""))
    if p.require_gpu and not cuda:
        cleo_fail("E804", f"{sample}: preprocessing.rna_doublets.require_gpu is true but torch sees no CUDA GPU")
    if not cuda:
        log.info("NO GPU: require_gpu is false, so SOLO runs on the CPU (much slower than on a GPU)")
    torch.set_num_threads(snakemake.threads)  # old script: torch.set_num_threads(8) with threads: 8 in the rule

    adata = sc.read_h5ad(snakemake.input.h5ad)
    check_input(adata, sample)
    log.counts("cells in (after RNA QC part 1)", n=adata.n_obs)
    log.info(f"seed: {seed} | save_models: {p.save_models}")

    model_dirs = (snakemake.output.scvi_model, snakemake.output.solo_model) if p.save_models else None
    calls, device = run_solo(adata, seed, p.scvi_max_epochs, p.solo_max_epochs, model_dirs=model_dirs)
    log.info(f"DEVICE models trained on: {device}")
    if not p.save_models:
        log.info("models not saved (rna_doublets.save_models: false)")
    calls.to_csv(snakemake.output.calls, sep="\t")

    n = len(calls)
    n_doub = int((calls["solo_call"] == "doublet").sum())
    log.counts("SOLO doublets", n=f"{n_doub} of {n} cells ({100 * n_doub / n:.2f} %)")

    adata.obs["doublet_prediction"] = calls["solo_call"]  # same column name as the old object
    singlets = adata[adata.obs["doublet_prediction"] == "singlet"].copy()
    log.counts("cells, SOLO singlets kept", before=adata.n_obs, after=singlets.n_obs)
    if singlets.n_obs == 0:
        cleo_fail("E201", f"{sample}: 0 cells left after SOLO doublet removal")
    singlets.uns["cleo_rna_doublets"] = {"method": "SOLO (scvi-tools)", "seed": seed, "device": device,
                                         "X": "raw counts (unchanged)"}
    singlets.write(snakemake.output.h5ad)
    log.done()


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
