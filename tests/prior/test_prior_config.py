"""Module 04 config keys: the committed configs pass the schema with the decided values, typical mistakes
fail, and a config WITHOUT the new keys (an old run-folder config) gets the decided defaults from Snakemake's
validate() (set_default). Run: <venv>/bin/python -m pytest tests/prior/test_prior_config.py
"""
import copy
import os

import jsonschema
import pytest
import yaml

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
SCHEMA_PATH = os.path.join(ROOT, "workflow", "schemas", "config.schema.yaml")
SCHEMA = yaml.safe_load(open(SCHEMA_PATH))
CONFIGS = {n: yaml.safe_load(open(os.path.join(ROOT, p))) for n, p in {
    "main": "config/config.yaml", "test": ".test/config/config.yaml"}.items()}


def _valid(cfg):
    try:
        jsonschema.validate(cfg, SCHEMA)
        return True
    except jsonschema.ValidationError:
        return False


def test_committed_configs_have_the_decided_prior_values():
    for name, c in CONFIGS.items():
        assert _valid(c), name
        m = c["prior"]["motifs"]
        assert m["cap_ties"] == "summit_then_accessibility", name
        assert "legacy_coordinates" not in m, name                          # hidden switch
        assert m["p_cutoff"] == 1e-05 and m["centre_window_bp"] == 150 and m["max_peak_fraction"] == 0.10, name
        assert c["prior"]["extra_tfs"] == [] and c["prior"]["drop_methods"] == [] and c["prior"]["tss_layer"]["enabled"] is True, name


@pytest.mark.parametrize("path,value", [
    (("prior", "motifs", "cap_ties"), "first"), (("prior", "motifs", "p_cutoff"), 0), (("prior", "motifs", "p_cutoff"), 1.0),
    (("prior", "motifs", "p_cutoff"), "1e-05"),           # PyYAML reads 1e-05 (no dot) as TEXT
    (("prior", "motifs", "max_peak_fraction"), 1.0), (("prior", "motifs", "centre_window_bp"), -1),
    (("prior", "tss_layer", "enabled"), "yes"), (("prior", "extra_tfs"), "GRHL3")])
def test_typical_mistakes_fail(path, value):
    c = copy.deepcopy(CONFIGS["main"])
    d = c
    for k in path[:-1]:
        d = d[k]
    d[path[-1]] = value
    assert not _valid(c)


def test_old_config_gets_the_defaults():
    from snakemake.utils import validate

    c = copy.deepcopy(CONFIGS["main"])
    c["prior"] = {"source": "zenodo", "tissue_preset": "skin", "user_parquet": None}
    validate(c, SCHEMA_PATH)
    m = c["prior"]["motifs"]
    assert m["cap_ties"] == "summit_then_accessibility" and m["legacy_coordinates"] is False and m["p_cutoff"] == 1e-05
    assert m["unvalidated"] == {"use": True, "species": ["Homo sapiens", "Mus musculus"], "keep_dimers": False, "only_genes_without_core": True}
    assert c["prior"]["tss_layer"] == {"enabled": True} and c["prior"]["extra_tfs"] == [] and c["prior"]["drop_methods"] == []
