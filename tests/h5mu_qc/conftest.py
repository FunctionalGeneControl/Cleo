"""entry_point h5mu_qc tests. SYNTHETIC data only (.test/make_synthetic_h5mu_qc.py), laptop only.
Run (repo root):  <python with scanpy 1.11.5, anndata, mudata, snakemake 8.20.5, pytest> -m pytest tests/h5mu_qc -q
The e2e test also needs SEACells 0.3.3 + palantir, kneed, python-igraph, leidenalg (= envs/seacells.yaml + scanpy_embed.yaml)."""
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
SCRIPTS = os.path.join(REPO, "workflow", "scripts")
for sub in ("common", "00_inputs", "02_metacells"):
    sys.path.insert(0, os.path.join(SCRIPTS, sub))
sys.path.insert(0, os.path.join(REPO, ".test"))


class NL(dict):
    """Snakemake-like named list: attribute + key access, .items()."""
    def __getattr__(self, k):
        try:
            return self[k]
        except KeyError as e:
            raise AttributeError(k) from e


class SM:
    def __init__(self, rule, input, output, params, log, wildcards=None):
        self.rule, self.input, self.output, self.params = rule, NL(input), NL(output), NL(params)
        self.log, self.wildcards = [log], NL(wildcards or {})


PARAMS = dict(seed=42, sample_column="batch", sample_map={"S1": "KerS1", "S2": "KerS2"}, rna_layer="counts",
              atac_layer="counts", atac_features="precounted_peaks", samples=["KerS1", "KerS2"])


@pytest.fixture(scope="session")
def synth_mdata():
    import make_synthetic_h5mu_qc as mk

    return mk.make(n_per=120, n_genes=400, n_peaks=600, seed=3)


@pytest.fixture(scope="session")
def synth_file(tmp_path_factory, synth_mdata):
    p = tmp_path_factory.mktemp("h5q") / "synthetic.h5mu"
    synth_mdata.write(str(p))
    return str(p)
