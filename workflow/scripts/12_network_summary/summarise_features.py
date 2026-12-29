"""ns_summarise_sample_features / ns_summarise_group_features — expression and accessibility of the network features,
per sample and per group, for the dot plots (gene expression + enhancer accessibility per donor, grouped
by condition and timepoint). Tables only; the figures are a separate module.

Ported from module 11 summarise_expression.py (module 11 was removed). Changes: every feature of every network set
(module 05's selected_features.tsv), ENHANCERS from the atac modality (accessibility)
next to genes / TFs from the rna modality (expression), more statistics, the metadata labels, and the group table for
every grouping level.

params.mode "sample": input mc = the sample's metacell MuData (module 02 metacells.h5mu, or the test-only metacell route
point): modality rna (genes, TFs) and atac (enhancers), X = log1p(CP10k) (module 02 contract; X is read EXPLICITLY, a
'data' layer is never used), layers['counts'] = raw summed counts (mean_counts; NA without the layer). Per feature over
the sample's metacells: mean / variance (ddof 1) / SD / median of X, fraction of metacells with X > 0, mean raw count.
A feature missing from its modality, or a negative X, stops the run (CLEO-E551). Feature types must agree between the
network sets (E901).
params.mode "collect": input samples = every sample's table -> by_sample (all rows, one table) and by_group: per
grouping level and group (cleo.group_by levels; a group reused by a later level is listed under each level), per
feature: the mean of the sample means (each donor weighs the same), their SD / min / max, the pooled (metacell-weighted)
mean X, detected fraction and raw count, and the group's metadata labels (one value, or "mixed: a,b").
Columns: workflow/scripts/12_network_summary/columns.tsv (tables feature_summary_sample / _by_sample / _by_group);
the written columns are checked against it (E901). Runs in envs/scanpy_embed.yaml (mudata 0.3.10)."""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "common"))
from cleo_errors import cleo_fail  # noqa: E402
from cleo_log import CleoLog  # noqa: E402

META_COLS = ["Condition", "Timepoint", "Donor", "Batch"]


def columns(table):
    import pandas as pd

    d = pd.read_csv(os.path.join(HERE, "columns.tsv"), sep="\t", dtype=str, keep_default_na=False, quoting=3)
    cols = d.loc[d.table == table, "column"].tolist()
    if not cols:
        cleo_fail("E901", f"columns.tsv has no table {table!r}")
    return cols


def check_columns(df, table, path):
    want = columns(table)
    if list(df.columns) != want:
        cleo_fail("E901", f"{path}: columns differ from columns.tsv table {table!r}: missing {sorted(set(want) - set(df.columns))}, "
                          f"not described {sorted(set(df.columns) - set(want))}, or another order")


def feature_union(sets, files):
    """Union of the network sets' features: feature -> (type, in module 05, [other network sets]) in first-seen order."""
    import pandas as pd

    out = {}
    for name, f in zip(sets, files):
        ft = pd.read_csv(f, sep="\t", dtype={"feature": str, "type": str})
        if not {"feature", "type"} <= set(ft.columns) or ft["feature"].duplicated().any():
            cleo_fail("E901", f"{f}: needs unique features with columns feature, type")
        for feat, ty in zip(ft["feature"], ft["type"]):
            if ty not in ("TF", "HVG", "Enhancer"):
                cleo_fail("E901", f"{f}: feature {feat} has type {ty!r} (TF / HVG / Enhancer expected)")
            if feat in out and out[feat]["type"] != ty:
                cleo_fail("E901", f"feature {feat} is {out[feat]['type']} in one network set and {ty} in {name}")
            e = out.setdefault(feat, {"type": ty, "cleo": False, "vsets": []})
            if name == "cleo":
                e["cleo"] = True
            else:
                e["vsets"].append(name.split("/", 1)[1])
    return out


def modality_stats(ad, feats, path, mod):
    """Per feature over the metacells of one modality: n, mean, var (ddof 1), sd, median of X, fraction X > 0, mean count."""
    import numpy as np

    missing = [g for g in feats if g not in ad.var_names]
    if missing:
        what = "genes / TFs" if mod == "rna" else "enhancers (peaks)"
        cleo_fail("E551", f"{len(missing)} network {what} are not in the {mod} modality of {path}: {missing[:10]}")
    sub = ad[:, feats]
    X = sub.X
    X = np.asarray(X.todense() if hasattr(X, "todense") else X, dtype=np.float64)      # metacells x features (small)
    if X.size and (X < 0).any():
        cleo_fail("E551", f"{path} ({mod}): X has negative values; it must be the normalised, non-negative log1p(CP10k)")
    n = X.shape[0]
    nan = np.full(len(feats), np.nan)
    C = sub.layers["counts"] if "counts" in sub.layers else None
    mean_counts = np.asarray(C.mean(axis=0), dtype=np.float64).ravel() if (C is not None and n) else nan
    return {"n_metacells": np.full(len(feats), n), "mean_x": X.mean(axis=0) if n else nan,
            "var_x": X.var(axis=0, ddof=1) if n > 1 else nan, "sd_x": X.std(axis=0, ddof=1) if n > 1 else nan,
            "median_x": np.median(X, axis=0) if n else nan, "frac_detected": (X > 0).mean(axis=0) if n else nan,
            "mean_counts": mean_counts}


def sample_table(sm, log):
    import mudata as md
    import pandas as pd

    sets, files = list(sm.params.feature_sets), list(sm.input.features)
    if len(sets) != len(files) or sets[0] != "cleo":
        cleo_fail("E901", "feature_sets must start with 'cleo' and match the feature files")
    U = feature_union(sets, files)
    path = str(sm.input.mc)
    mu = md.read_h5mu(path)
    for m in ("rna", "atac"):
        if m not in mu.mod:
            cleo_fail("E551", f"{path} has no {m} modality (module 02 metacell MuData: rna + atac)")
    meta = dict(sm.params.meta)
    rows = []
    for mod, types in (("rna", ("TF", "HVG")), ("atac", ("Enhancer",))):
        feats = [f for f, e in U.items() if e["type"] in types]
        if not feats:
            continue
        st = modality_stats(mu.mod[mod], feats, path, mod)
        d = pd.DataFrame({"sample": sm.wildcards.sample, **{c: meta[c] for c in META_COLS}, "feature": feats,
                          "type": [U[f]["type"] for f in feats], "modality": mod, "in_cleo_features": [U[f]["cleo"] for f in feats],
                          "variant_sets": [",".join(U[f]["vsets"]) for f in feats], **st})
        rows.append(d)
        log.counts(f"{mod} features ({'/'.join(types)})", n=f"{len(feats)} over {int(st['n_metacells'][0])} metacells")
    out = pd.concat(rows, ignore_index=True)
    check_columns(out, "feature_summary_sample", sm.output[0])
    out.to_csv(sm.output[0], sep="\t", index=False, na_rep="NA")
    log.counts("features (all network sets)", n=len(out))


def label(vals):
    u = sorted(set(map(str, vals)))
    return u[0] if len(u) == 1 else "mixed: " + ",".join(u)


def collect_tables(sm, log):
    import numpy as np
    import pandas as pd

    samples = list(sm.params.samples)
    files = list(sm.input.samples)
    if len(files) != len(samples):
        cleo_fail("E901", f"{len(files)} sample tables for {len(samples)} samples")
    txt = {c: str for c in ["sample", "feature", "variant_sets"] + META_COLS}
    tabs = [pd.read_csv(f, sep="\t", dtype=txt, keep_default_na=False, na_values=["NA"]) for f in files]
    for s, t, f in zip(samples, tabs, files):
        check_columns(t, "feature_summary_sample", f)
        if set(t["sample"]) != {s}:
            cleo_fail("E901", f"{f}: is not sample {s}'s table")
    by_sample = pd.concat(tabs, ignore_index=True)
    by_sample["variant_sets"] = by_sample["variant_sets"].fillna("")
    check_columns(by_sample, "feature_summary_by_sample", sm.output.by_sample)
    by_sample.to_csv(sm.output.by_sample, sep="\t", index=False, na_rep="NA", compression="gzip")
    meta = dict(sm.params.meta)
    sig = dict(sm.params.samples_in_group)
    keys = ["feature", "type", "modality", "in_cleo_features", "variant_sets"]
    rows = []
    for level, groups in dict(sm.params.level_groups).items():
        for g in groups:
            smps = list(sig[g])
            d = by_sample[by_sample["sample"].isin(smps)]
            if (d.groupby("feature").size() != len(smps)).any() or d["sample"].nunique() != len(smps):
                cleo_fail("E901", f"group {g}: a feature is not in every sample's table")
            w = d["n_metacells"].astype(float)
            d = d.assign(_wx=d["mean_x"] * w, _wf=d["frac_detected"] * w, _wc=d["mean_counts"] * w, _w=w)
            a = d.groupby(keys, sort=False, dropna=False).agg(
                n_metacells=("n_metacells", "sum"), mean_of_sample_means=("mean_x", "mean"),
                sd_of_sample_means=("mean_x", lambda x: x.std(ddof=1) if len(x) > 1 else np.nan),
                min_sample_mean=("mean_x", "min"), max_sample_mean=("mean_x", "max"),
                mean_of_sample_frac_detected=("frac_detected", "mean"),
                _wx=("_wx", "sum"), _wf=("_wf", "sum"), _wc=("_wc", lambda x: x.sum(min_count=len(x))), _w=("_w", "sum")).reset_index()
            a["pooled_mean_x"] = a["_wx"] / a["_w"]
            a["pooled_frac_detected"] = a["_wf"] / a["_w"]
            a["pooled_mean_counts"] = a["_wc"] / a["_w"]       # NA when a sample has no counts layer
            lab = {c: label(meta[s][c] for s in smps) for c in META_COLS}
            a = a.drop(columns=["_wx", "_wf", "_wc", "_w"])
            front = pd.DataFrame({"level": level, "group": g, "n_samples": len(smps), "samples": ",".join(smps), **lab}, index=a.index)
            rows.append(pd.concat([front, a], axis=1))
    by_group = pd.concat(rows, ignore_index=True)
    check_columns(by_group, "feature_summary_by_group", sm.output.by_group)
    by_group.to_csv(sm.output.by_group, sep="\t", index=False, na_rep="NA", compression="gzip")
    log.counts("rows by sample / by (level, group)", n=f"{len(by_sample)} / {len(by_group)}")


def main(snakemake):
    sys.stdout = sys.stderr = open(snakemake.log[0], "w")
    log = CleoLog(snakemake)
    mode = snakemake.params.get("mode", "sample")
    if mode == "sample":
        log.info("expression (rna) / accessibility (atac) = X (log1p CP10k, module 02 contract) over the metacells; X read explicitly")
        sample_table(snakemake, log)
    elif mode == "collect":
        log.info("group values: mean of the sample means (each donor weighs the same) + pooled (metacell-weighted) values")
        collect_tables(snakemake, log)
    else:
        cleo_fail("E901", f"unknown mode {mode!r}")
    log.done()


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
