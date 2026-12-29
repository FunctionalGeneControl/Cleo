"""Module 12 feature summaries (summarise_features.py) on synthetic .h5mu files laid out EXACTLY like module 02's
(build_multiome.py: modality rna + atac, X = log1p CP10k float32 sparse, layers['counts'] = raw sums, no 'data' layer),
and the TF annotation join (annotate_tfs.R). Ported from module 11's test_summarise_expression.py (module 11 was removed)
and extended: enhancers from the atac modality, every network set, the group table per grouping level."""
import gzip
import os
import runpy
import sys

import numpy as np
import pandas as pd
import pytest

from ns_helpers import NS_SCRIPTS, read_table, run_ns_rule

SCRIPT = os.path.join(NS_SCRIPTS, "summarise_features.py")
GENES = ["TP63", "EHF", "KRT14", "OTHER"]
PEAKS = ["chr1_1_2", "chr1_5_9", "chr2_1_9"]
META = {"S1": dict(Condition="A", Timepoint="16", Donor="D1", Batch="1"), "S2": dict(Condition="A", Timepoint="65", Donor="D2", Batch="1"),
        "S3": dict(Condition="B", Timepoint="16", Donor="D1", Batch="2")}


def lognorm(m):
    m = np.asarray(m, dtype=np.float64)
    return np.log1p(m / m.sum(axis=1, keepdims=True) * 1e4)


def write_h5mu(path, rna_counts, atac_counts, decoy_data=False, dense=False, counts_layer=True, x_override=None):
    import anndata as ad
    import mudata as md
    import scipy.sparse as sp

    out = {}
    for mod, counts, names in (("rna", rna_counts, GENES), ("atac", atac_counts, PEAKS)):
        m = sp.csr_matrix(np.asarray(counts, dtype=np.float64))
        x = sp.csr_matrix(lognorm(counts).astype(np.float32))
        if x_override is not None and mod == "rna":
            x = sp.csr_matrix(np.asarray(x_override, dtype=np.float32))
        obs = pd.DataFrame(index=[f"mc{i}" for i in range(m.shape[0])])
        a = ad.AnnData(X=x.toarray() if dense else x, obs=obs, var=pd.DataFrame(index=names))
        if counts_layer:
            a.layers["counts"] = m
        if decoy_data:
            a.layers["data"] = sp.csr_matrix(np.full(m.shape, 99.0))            # must NOT be read
        out[mod] = a
        out[mod + "_x"] = np.asarray(x.todense(), dtype=np.float64)
    md.MuData({"rna": out["rna"], "atac": out["atac"]}).write(path)
    return out["rna_x"], out["atac_x"]


class _SM:
    def __init__(self, input_, output, params, wildcards, rule):
        from snakemake.io import Namedlist

        self.input = Namedlist(fromdict=input_)
        self.output = Namedlist(fromdict=output) if isinstance(output, dict) else Namedlist(output)
        first = list(output.values())[0] if isinstance(output, dict) else output[0]
        self.log = Namedlist([first + ".log"])
        self.params = Namedlist(fromdict=params)
        self.wildcards = Namedlist(fromdict=wildcards)
        self.rule = rule


def run(sm):
    try:
        runpy.run_path(SCRIPT, init_globals={"snakemake": sm})
        rc = 0
    except SystemExit as e:
        rc = e.code
    finally:
        sys.stdout, sys.stderr = sys.__stdout__, sys.__stderr__
    return rc, open(sm.log[0]).read() if os.path.exists(sm.log[0]) else ""


@pytest.fixture()
def feats(tmp_path):
    f05 = tmp_path / "features05.tsv"
    pd.DataFrame({"feature": ["TP63", "EHF", "KRT14", "chr1_1_2", "chr1_5_9"], "type": ["TF", "TF", "HVG", "Enhancer", "Enhancer"]}).to_csv(f05, sep="\t", index=False)
    f07 = tmp_path / "features07.tsv"
    pd.DataFrame({"feature": ["TP63", "OTHER", "chr2_1_9", "chr1_5_9"], "type": ["TF", "HVG", "Enhancer", "Enhancer"]}).to_csv(f07, sep="\t", index=False)
    return [str(f05), str(f07)]


def sample_run(tmp_path, s, mc, feats, sets=("cleo", "variants/T2D")):
    out = str(tmp_path / s / "feature_summary.tsv")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    return run(_SM({"mc": mc, "features": list(feats)}, [out], {"mode": "sample", "feature_sets": list(sets), "meta": META[s]},
                   {"sample": s}, "ns_summarise_sample_features")) + (out,)


def test_sample_table_reads_x_of_both_modalities(tmp_path, feats):
    rx, ax = write_h5mu(str(tmp_path / "s1.h5mu"), [[1, 2, 3, 4], [5, 1, 0, 4], [2, 2, 2, 2]], [[1, 0, 3], [0, 0, 5], [2, 1, 1]], decoy_data=True)
    rc, log, out = sample_run(tmp_path, "S1", str(tmp_path / "s1.h5mu"), feats)
    assert rc == 0, log
    r = pd.read_csv(out, sep="\t", keep_default_na=False, na_values=["NA"]).set_index("feature")
    assert list(r.index) == ["TP63", "EHF", "KRT14", "OTHER", "chr1_1_2", "chr1_5_9", "chr2_1_9"]       # rna first, then atac
    gi = [GENES.index(g) for g in ["TP63", "EHF", "KRT14", "OTHER"]]
    assert np.allclose(r.loc[["TP63", "EHF", "KRT14", "OTHER"], "mean_x"], rx[:, gi].mean(0), atol=1e-12)
    assert np.allclose(r.loc[["TP63", "EHF", "KRT14", "OTHER"], "var_x"], rx[:, gi].var(0, ddof=1), atol=1e-10)
    assert np.allclose(r.loc[["chr1_1_2", "chr1_5_9", "chr2_1_9"], "mean_x"], ax.mean(0), atol=1e-12)
    assert np.allclose(r.loc[["chr1_1_2", "chr1_5_9", "chr2_1_9"], "median_x"], np.median(ax, axis=0), atol=1e-12)
    assert r.loc["chr1_1_2", "frac_detected"] == pytest.approx(2 / 3) and r.loc["chr1_1_2", "mean_counts"] == pytest.approx(1.0)
    assert r.loc["chr1_5_9", "modality"] == "atac" and r.loc["TP63", "modality"] == "rna"
    assert r.mean_x.max() < 99                                                                           # decoy 'data' layer ignored
    assert r.loc["TP63", "variant_sets"] == "T2D" and bool(r.loc["TP63", "in_cleo_features"])
    assert r.loc["OTHER", "variant_sets"] == "T2D" and not bool(r.loc["OTHER", "in_cleo_features"])
    assert r.loc["EHF", "variant_sets"] == "" and (r.n_metacells == 3).all()
    assert (r.Condition == "A").all() and (r.Timepoint.astype(str) == "16").all() and (r["sample"] == "S1").all()
    assert "X read explicitly" in log and "FINISHED" in log


def test_missing_feature_or_negative_x_is_e551(tmp_path, feats):
    write_h5mu(str(tmp_path / "s1.h5mu"), [[1, 2, 3, 4]], [[1, 1, 1]])
    f2 = tmp_path / "f2.tsv"
    pd.DataFrame({"feature": ["TP63", "chrX_9_9"], "type": ["TF", "Enhancer"]}).to_csv(f2, sep="\t", index=False)
    rc, log, _ = sample_run(tmp_path, "S1", str(tmp_path / "s1.h5mu"), [str(f2)], sets=("cleo",))
    assert rc == 1 and "CLEO-E551" in log and "chrX_9_9" in log and "atac" in log
    write_h5mu(str(tmp_path / "s2.h5mu"), [[1, 2, 3, 4]], [[1, 1, 1]], x_override=[[-1, -2, -3, 0]])
    rc, log, _ = sample_run(tmp_path, "S2", str(tmp_path / "s2.h5mu"), feats)
    assert rc == 1 and "CLEO-E551" in log and "negative" in log


def test_type_conflict_between_network_sets_is_e901(tmp_path, feats):
    write_h5mu(str(tmp_path / "s1.h5mu"), [[1, 2, 3, 4]], [[1, 1, 1]])
    f3 = tmp_path / "f3.tsv"
    pd.DataFrame({"feature": ["EHF"], "type": ["HVG"]}).to_csv(f3, sep="\t", index=False)          # TF in module 05
    rc, log, _ = sample_run(tmp_path, "S1", str(tmp_path / "s1.h5mu"), [feats[0], str(f3)])
    assert rc == 1 and "CLEO-E901" in log and "EHF" in log


def test_group_table_mean_of_sample_means_and_pooled(tmp_path, feats):
    xs = {}
    data = {"S1": ([[1, 2, 3, 4], [5, 1, 0, 4]], [[1, 0, 3], [0, 0, 5]]), "S2": ([[2, 2, 2, 2]], [[2, 1, 1]]),
            "S3": ([[9, 1, 1, 1], [1, 1, 1, 9], [3, 3, 3, 3]], [[0, 0, 1], [1, 1, 1], [0, 2, 0]])}
    outs = []
    for s, (r, a) in data.items():
        xs[s] = write_h5mu(str(tmp_path / f"{s}.h5mu"), r, a, counts_layer=(s != "S2"))
        rc, log, out = sample_run(tmp_path, s, str(tmp_path / f"{s}.h5mu"), feats)
        assert rc == 0, log
        outs.append(out)
    o = {"by_sample": str(tmp_path / "by_sample.tsv.gz"), "by_group": str(tmp_path / "by_group.tsv.gz")}
    sm = _SM({"samples": outs}, o, {"mode": "collect", "samples": ["S1", "S2", "S3"],
                                    "level_groups": {"condition": ["A", "B"], "replicate": ["A_16", "A_65", "B"]},
                                    "samples_in_group": {"A": ["S1", "S2"], "B": ["S3"], "A_16": ["S1"], "A_65": ["S2"]}, "meta": META},
             {}, "ns_summarise_group_features")
    rc, log = run(sm)
    assert rc == 0, log
    bs = read_table(o["by_sample"], keep_default_na=False, na_values=["NA"])
    assert len(bs) == 3 * 7 and set(bs["sample"]) == {"S1", "S2", "S3"}
    bg = read_table(o["by_group"], keep_default_na=False, na_values=["NA"])
    assert len(bg) == 5 * 7 and list(bg.level.unique()) == ["condition", "replicate"]
    a = bg[(bg.level == "condition") & (bg.group == "A")].set_index("feature")
    m1, m2 = xs["S1"][0][:, 0].mean(), xs["S2"][0][:, 0].mean()                                            # TP63
    assert a.loc["TP63", "mean_of_sample_means"] == pytest.approx((m1 + m2) / 2)
    assert a.loc["TP63", "pooled_mean_x"] == pytest.approx((2 * m1 + 1 * m2) / 3)
    assert a.loc["TP63", "sd_of_sample_means"] == pytest.approx(np.std([m1, m2], ddof=1))
    assert a.loc["TP63", "n_metacells"] == 3 and a.loc["TP63", "n_samples"] == 2 and a.loc["TP63", "samples"] == "S1,S2"
    assert a.loc["TP63", "Condition"] == "A" and a.loc["TP63", "Timepoint"] == "mixed: 16,65" and a.loc["TP63", "Donor"] == "mixed: D1,D2"
    assert pd.isna(a.loc["TP63", "pooled_mean_counts"])                                                  # S2 has no counts layer
    b = bg[(bg.level == "replicate") & (bg.group == "B")].set_index("feature")
    assert pd.isna(b.loc["chr2_1_9", "sd_of_sample_means"]) and b.loc["chr2_1_9", "pooled_mean_counts"] == pytest.approx(2 / 3)
    assert b.loc["chr2_1_9", "pooled_frac_detected"] == pytest.approx(2 / 3) and str(b.loc["chr2_1_9", "Timepoint"]) == "16"


def test_tf_annotation_join(tmp_path, feats):
    tab = tmp_path / "tf_table.tsv"
    pd.DataFrame({"gene": ["TP63", "GATA1"], "is_tf_lambert": ["Yes", "Yes"], "dbd_family_lambert": ["p53", "GATA"],
                  "tf_assessment_lambert": ["Known motif"] * 2, "binding_mode_lambert": ["Monomer or homomultimer"] * 2,
                  "ensembl_id": ["E1", "E2"], "uniprot_accession": ["Q9H3D4", "P15976"], "protein_name": ["p63", "GATA1"],
                  "uniprot_family": ["p53 family", ""], "function": ["f | g", "x"], "go_biological_process": ["", ""],
                  "go_molecular_function": ["", ""], "disease": ["", ""], "dna_binding_feature": ["", ""], "n_uniprot_entries": [1, 1]}).to_csv(tab, sep="\t", index=False)
    out = str(tmp_path / "tf_annotation.tsv")
    rc, log = run_ns_rule("annotate_tfs.R", str(tmp_path / "r"), "ns_annotate_tfs", {"features": feats, "table": str(tab)}, [out],
                          {"feature_sets": ["cleo", "variants/T2D"]})
    assert rc == 0, log[-2000:]
    r = pd.read_csv(out, sep="\t", keep_default_na=False, na_values=["NA"]).set_index("gene")
    assert list(r.index) == ["EHF", "TP63"]                                      # every TF of both sets, sorted
    assert r.loc["TP63", "dbd_family_lambert"] == "p53" and r.loc["TP63", "variant_sets"] == "T2D" and bool(r.loc["TP63", "in_cleo_features"])
    assert r.loc["EHF", "is_tf_lambert"] == "not_in_table" and pd.isna(r.loc["EHF", "dbd_family_lambert"]) and r.loc["EHF", "variant_sets"] == ""
    assert "CLEO-W551" in log and "EHF" in log
    cols = pd.read_csv(os.path.join(NS_SCRIPTS, "columns.tsv"), sep="\t")
    assert list(r.reset_index().columns) == cols[cols.table == "tf_annotation"].column.tolist()
    pd.DataFrame({"symbol": ["TP63"]}).to_csv(tab, sep="\t", index=False)
    rc, log = run_ns_rule("annotate_tfs.R", str(tmp_path / "r2"), "ns_annotate_tfs", {"features": feats, "table": str(tab)}, [out],
                          {"feature_sets": ["cleo", "variants/T2D"]})
    assert rc == 1 and "CLEO-E553" in log
