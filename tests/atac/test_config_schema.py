"""Config validation for the ATAC keys: every committed config (main, .test) must pass
workflow/schemas/config.schema.yaml, the ATAC defaults must be the decided / old values, and typical mistakes must fail.
(Release v0.1.0: the paper-run configs are not part of the release tree, so their RNA QC test was removed.)
Run (from the repo root): <python with pyyaml + jsonschema> -m pytest tests/atac/test_config_schema.py
(or plain: python tests/atac/test_config_schema.py)
"""
import copy
import os

import jsonschema
import yaml

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
SCHEMA = yaml.safe_load(open(os.path.join(ROOT, "workflow", "schemas", "config.schema.yaml")))
CONFIGS = {name: yaml.safe_load(open(os.path.join(ROOT, path))) for name, path in {
    "main": "config/config.yaml", "test": ".test/config/config.yaml"}.items()}
CFG = CONFIGS["main"]


def _valid(cfg):
    try:
        jsonschema.validate(cfg, SCHEMA)
        return True
    except jsonschema.ValidationError:
        return False


def test_every_config_is_valid():
    for name, cfg in CONFIGS.items():
        assert _valid(cfg), name


def test_atac_defaults_are_the_decided_or_old_values():
    for name, cfg in CONFIGS.items():
        assert cfg["preprocessing"]["atac_qc"] == {"min_tss_enrichment": 4, "min_fragments": 1000, "max_fragments": 100000}, name
        assert cfg["preprocessing"]["atac_doublets"] == {"k": 10, "knn_method": "UMAP", "lsi_method": 1,
                                                         "filter_ratio": 1, "cut_enrich": 1}, name   # old GenerateArrows.R:71-76, :100
        assert cfg["peaks"]["count_ceiling"] == 4, name
        assert 2 * cfg["peaks"]["calling"]["extend_summits"] + 1 == 501, name            # rows 19/20
        assert cfg["peaks"]["source"] == "call" and cfg["peaks"]["user_bed"] is None, name
        assert cfg["peaks"]["user_bed_remove_blacklisted"] is False, name                # default off
        assert cfg["metacells"]["rna_cells"] == "all", name                              # default = old code
        assert cfg["metacells"]["atac"] == {"min_atac_cells": 3, "min_atac_fraction": None}, name      # min 3
        assert cfg["archr"]["threads"] == 4, name                                        # old GenerateArrows.R:50


def test_mistakes_fail():
    bad = []
    c = copy.deepcopy(CFG); c["preprocessing"]["atac_qc"]["min_tss_enrichment"] = -1; bad.append(c)
    c = copy.deepcopy(CFG); c["preprocessing"]["atac_qc"]["min_tss"] = 4; bad.append(c)            # typo'd key
    c = copy.deepcopy(CFG); del c["peaks"]["count_ceiling"]; bad.append(c)
    c = copy.deepcopy(CFG); c["peaks"]["source"] = "greta"; bad.append(c)
    c = copy.deepcopy(CFG); c["metacells"]["atac"]["min_atac_fraction"] = 1.5; bad.append(c)
    c = copy.deepcopy(CFG); c["preprocessing"]["atac_doublets"]["knn_method"] = "umap"; bad.append(c)
    c = copy.deepcopy(CFG); c["peaks"]["calling"]["q_cutoff"] = 0; bad.append(c)
    c = copy.deepcopy(CFG); c["metacells"]["rna_cells"] = "paired"; bad.append(c)                  # only 3 values
    c = copy.deepcopy(CFG); del c["metacells"]["rna_cells"]; bad.append(c)
    c = copy.deepcopy(CFG); c["peaks"]["user_bed_remove_blacklisted"] = "no"; bad.append(c)        # boolean
    c = copy.deepcopy(CFG); del c["archr"]; bad.append(c)
    for i, x in enumerate(bad):
        assert not _valid(x), i


def test_features_min_detected_fraction_range():
    """0 < min_detected_fraction <= 1."""
    for v, ok in ((0, False), (-0.1, False), (1.01, False), (1e-9, True), (0.1, True), (1, True)):
        c = copy.deepcopy(CFG); c["features"]["min_detected_fraction"] = v
        assert _valid(c) is ok, v


def test_network_summary_block_and_skin_overlays_off():
    """Module 12 (module 11 removed): every committed config carries network_summary (enabled) and no
    network_analysis; the Skin reproduction overlays switch module 12 off (their job lists must not change) and their
    runners apply that switch; a config with the old network_analysis block fails the schema (and stops with CLEO-E558
    in common/config.smk before it)."""
    for name, cfg in CONFIGS.items():
        assert "network_analysis" not in cfg, name
        assert cfg["network_summary"] == {"enabled": True, "tf_annotation": True,
                                          "prior_effect_sample": {"enabled": True,
                                                                  "n_boot": 200 if name == "test" else 2000},   # .test keeps 200
                                          "communities": {"enabled": True, "resolution": 1.0, "min_module_size": 6,
                                                          "stability": {"n_seeds": 50, "resolutions": [0.8, 1.0, 1.2]},
                                                          "name_min_stability": 0.7}}, name
    rep = os.path.join(ROOT, "tests", "reproduction")
    for ov, runner in (("module03/skin_features_run.yaml", "module03/run_skin_features.sh"),
                       ("module04/skin_prior_run.yaml", "module04/run_skin_prior.sh"),
                       ("module05/skin_selection_run.yaml", "module05/run_skin_selection.sh")):
        o = yaml.safe_load(open(os.path.join(rep, ov)))
        assert o["network_summary"] == {"enabled": False} and "network_analysis" not in o, ov
        assert '["network_summary"]' in open(os.path.join(rep, runner)).read(), runner
    c = copy.deepcopy(CFG); c["network_analysis"] = {"enabled": False}
    assert not _valid(c)
    c = copy.deepcopy(CFG); del c["network_summary"]
    assert not _valid(c)
    c = copy.deepcopy(CFG); c["network_summary"]["p_min"] = 0.5
    assert not _valid(c)
    c = copy.deepcopy(CFG); del c["network_summary"]["prior_effect_sample"]          # required (final-boot)
    assert not _valid(c)
    c = copy.deepcopy(CFG); c["network_summary"]["prior_effect_sample"]["n_boot"] = 5   # minimum 10
    assert not _valid(c)
    c = copy.deepcopy(CFG); del c["network_summary"]["communities"]                        # required
    assert not _valid(c)
    for bad in (dict(min_module_size=1), dict(resolution=0), dict(stability={"n_seeds": 0, "resolutions": [1.0]}),
                dict(stability={"n_seeds": 5, "resolutions": []}), dict(name_min_stability=1.5)):
        c = copy.deepcopy(CFG); c["network_summary"]["communities"].update(bad)
        assert not _valid(c), bad
    src = open(os.path.join(ROOT, "workflow", "rules", "common", "config.smk")).read()
    assert src.index('cleo_fail("E558"') < src.index("validate(config")


if __name__ == "__main__":
    test_every_config_is_valid(); test_atac_defaults_are_the_decided_or_old_values()
    test_mistakes_fail(); test_features_min_detected_fraction_range()
    test_network_summary_block_and_skin_overlays_off()
    print("ALL CONFIG TESTS PASSED")
