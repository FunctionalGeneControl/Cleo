"""Named grouping levels for fusion. Pure Python (pandas only), used by rules/common/metadata.smk
and unit-tested in tests/cleo/test_grouping.py.

config cleo.group_by is EITHER
  * a string (the old form): one level, named after the column, e.g. "Condition"; or
  * a mapping  level name -> list of metadata columns, e.g.
        group_by:
          condition: [Condition]
          replicate: [Condition, Timepoint]

Groups of a level = the unique combinations of its columns. Group NAME = the values joined by "_", where a column is
added ONLY if it splits a group of the earlier columns of that level (the first column always names the group).
Example: condition -> GM-CSF, M-CSF, Control; replicate -> GM-CSF_16, GM-CSF_65, M-CSF_16, M-CSF_65, Control.

Dedupe: a group whose SAMPLE SET equals a group already defined (earlier level first) is not created again; it is
recorded as a member of every level it belongs to (comparisons are made within a level). Two different sample sets
with the same name stop the run (CLEO-E006).

Order (kept stable so that a string group_by gives exactly the old GROUPS): within a level, groups are sorted by name;
GROUPS = the groups of the first level, then the NEW groups of each later level. Samples keep the metadata order.
"""
import re

LEVEL_NAME = re.compile(r"^[A-Za-z0-9._+-]+$")


class GroupingError(Exception):
    """code = a CLEO error code (E005 config / column problems, E006 name clash, E007 mixed labels); detail = the Detail line."""

    def __init__(self, code, detail):
        super().__init__(f"{code}: {detail}")
        self.code, self.detail = code, detail


def parse_group_by(group_by, columns):
    """-> (levels: {level name: [columns]}, is_string). Checks the columns exist (E005)."""
    if isinstance(group_by, str):
        levels, is_string = {group_by: [group_by]}, True
    elif isinstance(group_by, dict) and group_by:
        levels, is_string = {}, False
        for name, cols in group_by.items():
            if not isinstance(name, str) or not LEVEL_NAME.match(name):
                raise GroupingError("E005", f"cleo.group_by level name {name!r}: use letters, digits, . _ + - only")
            if isinstance(cols, str):
                cols = [cols]
            if not isinstance(cols, list) or not cols or not all(isinstance(c, str) for c in cols):
                raise GroupingError("E005", f"cleo.group_by.{name} must be a non-empty list of metadata columns, got {cols!r}")
            if len(set(cols)) != len(cols):
                raise GroupingError("E005", f"cleo.group_by.{name} lists a column twice: {cols}")
            levels[name] = list(cols)
    else:
        raise GroupingError("E005", f"cleo.group_by must be a column name or a mapping level -> [columns], got {group_by!r}")
    for name, cols in levels.items():
        missing = [c for c in cols if c not in columns]
        if missing:
            raise GroupingError("E005", f"cleo.group_by {name!r}: column(s) {missing} not in the metadata ({list(columns)})")
    return levels, is_string


def level_groups(meta, cols):
    """Groups of ONE level: [(name, [samples in metadata order])], sorted by name. meta: index = Sample_ID."""
    keys = meta[cols].astype(str)
    out = {}
    for combo in keys.drop_duplicates().itertuples(index=False):
        combo = tuple(combo)
        parts = [combo[0]]
        for k in range(1, len(cols)):
            parent = (keys[cols[:k]] == list(combo[:k])).all(axis=1)
            if keys.loc[parent, cols[k]].nunique() > 1:      # this column splits the group of the earlier columns
                parts.append(combo[k])
        name = "_".join(parts)
        smps = meta.index[(keys == list(combo)).all(axis=1)].tolist()
        if name in out:      # two combinations of one level with the same name (e.g. values containing "_")
            raise GroupingError("E006", f"level {cols}: groups {out[name]} and {smps} would both be named {name!r}")
        out[name] = smps
    return sorted(out.items())


def build_groups(meta, group_by):
    """-> dict(levels, is_string, groups, samples_in_group, level_groups, notes).
    level_groups: {level: [group names]} (a deduped group appears in every level it belongs to)."""
    levels, is_string = parse_group_by(group_by, meta.columns)
    groups, sig, samples_in_group, lg, notes = [], {}, {}, {}, []
    for lvl, cols in levels.items():
        lg[lvl] = []
        for name, smps in level_groups(meta, cols):
            key = frozenset(smps)
            if key in sig:                                     # same sample set as an existing group: reuse it
                old = sig[key]
                lg[lvl].append(old)
                notes.append(f"level {lvl!r}: group {name!r} has the same samples as group {old!r}; reused (not fitted again)")
                continue
            if name in samples_in_group:
                raise GroupingError("E006", f"group name {name!r} is used for two different sample sets: "
                                            f"{samples_in_group[name]} and {smps} (level {lvl!r})")
            sig[key] = name
            samples_in_group[name] = smps
            groups.append(name)
            lg[lvl].append(name)
    return dict(levels=levels, is_string=is_string, groups=groups, samples_in_group=samples_in_group,
                level_groups=lg, notes=notes)


def comparison_levels(level_groups):
    """Levels whose comparisons are made: a level with exactly the same groups as an earlier level is skipped (its
    comparisons would be identical). -> ({level: [groups]}, notes)."""
    out, notes = {}, []
    for lvl, gs in level_groups.items():
        same = [k for k, v in out.items() if set(v) == set(gs)]
        if same:
            notes.append(f"level {lvl!r} has the same groups as level {same[0]!r}: its comparisons are those of {same[0]!r}")
            continue
        out[lvl] = list(gs)
    return out, notes


def groups_of_sample(samples_in_group, sample):
    """Every group a sample belongs to (a sample can be in one group per level)."""
    return [g for g, smps in samples_in_group.items() if sample in smps]


def check_group_labels(meta, levels, level_groups, samples_in_group):
    """Every sample of a group must share the values of ITS LEVEL's columns (e.g. replicate =
    Condition + Timepoint, condition = Condition only; Batch is never a grouping column). Checked from the metadata
    itself, independently of how build_groups made the groups, so a later change (dedupe, hand-made groups) cannot
    silently fuse samples with different labels. A mixed group -> GroupingError E007."""
    for lvl, gs in level_groups.items():
        cols = levels[lvl]
        for g in gs:
            smps = samples_in_group[g]
            labels = meta.loc[smps, cols].astype(str)
            if len(labels.drop_duplicates()) > 1:
                shown = "; ".join(f"{s}: " + ", ".join(f"{c}={labels.loc[s, c]}" for c in cols) for s in smps)
                raise GroupingError("E007", f"level {lvl!r} (columns {cols}): group {g!r} mixes labels: {shown}")


def grouping_table(meta, levels, level_groups, samples_in_group):
    """One row per (level, group): the samples, n, the fit (fused if >= 2 samples, else single_sample = ridge only),
    the level's columns and the group's shared labels, and whether the group was reused from an earlier level."""
    rows, seen = [], set()
    for lvl, gs in level_groups.items():
        cols = levels[lvl]
        for g in gs:
            smps = samples_in_group[g]
            first = meta.loc[smps[0], cols].astype(str)
            rows.append(dict(level=lvl, group=g, samples=",".join(smps), n=len(smps),
                             fit="fused" if len(smps) >= 2 else "single_sample", columns=",".join(cols),
                             labels=";".join(f"{c}={first[c]}" for c in cols), reused_from_earlier_level=g in seen))
            seen.add(g)
    return rows


# ── comparison design ──────────────────────
# Which pairs of groups of a level are compared, which group is the reference, the order of the groups in every table,
# and whether the k-vs-rest subsets are made. Everything is derived from the metadata (nothing hand-set):
#   * TIMEPOINT (the required metadata column Timepoint, numeric): a group's timepoint(s) = the values of its samples.
#     A group whose samples ALL have Timepoint 0 is a REFERENCE (e.g. an unstimulated control at time 0). A level may
#     have several (all are references) or none (a NOTE; no pair is then kept because of a reference).
#   * ORDER (progressive changes): references first, then by the smallest timepoint, then the Condition value(s),
#     then the group name. Pairs are oriented A = the earlier group (the reference when there is one), B = the later.
#   * PAIR RULE, cleo.comparisons.pairs:
#       rule (default): a pair is compared if one of the two groups is a reference ("always use timepoint = 0
#         as the reference"), or the level has ONE column (e.g. condition: every pair), or the two groups share the
#         value of at least one of the level's columns (replicate = [Condition, Timepoint]: same Condition, or same
#         Timepoint; NOT when they differ in both, e.g. GM-CSF_16 vs M-CSF_65).
#       all: every pair of the level (still oriented and with the reference marked).
#   * k-vs-rest, cleo.comparisons.k_vs_rest: true / false for every level, or a mapping
#     level -> true / false (a level not listed: true). A level name that does not exist stops the run (E009).
TIMEPOINT_COLUMN = "Timepoint"
CONDITION_COLUMN = "Condition"
PAIR_RULES = ("rule", "all")


def _fmt_tp(x):
    return str(int(x)) if float(x).is_integer() else repr(float(x))


def _timepoints(meta, smps):
    """sorted unique numeric timepoints of these samples (E008: column missing or a value not numeric)."""
    if TIMEPOINT_COLUMN not in meta.columns:
        raise GroupingError("E008", f"the metadata has no {TIMEPOINT_COLUMN} column (columns: {list(meta.columns)})")
    out = set()
    for s in smps:
        v = str(meta.loc[s, TIMEPOINT_COLUMN]).strip()
        try:
            out.add(float(v))
        except ValueError:
            raise GroupingError("E008", f"sample {s!r}: {TIMEPOINT_COLUMN} {v!r} is not a number") from None
    return sorted(out)


def k_vs_rest_levels(setting, all_levels):
    """cleo.comparisons.k_vs_rest -> {level: bool} for every level of cleo.group_by (E009: an unknown level name)."""
    if isinstance(setting, bool):
        return {lvl: setting for lvl in all_levels}
    if isinstance(setting, dict):
        bad = [k for k in setting if k not in all_levels]
        if bad:
            raise GroupingError("E009", f"cleo.comparisons.k_vs_rest names level(s) {bad}; the levels of cleo.group_by are {list(all_levels)}")
        if not all(isinstance(v, bool) for v in setting.values()):
            raise GroupingError("E009", f"cleo.comparisons.k_vs_rest values must be true or false, got {setting}")
        return {lvl: setting.get(lvl, True) for lvl in all_levels}
    raise GroupingError("E009", f"cleo.comparisons.k_vs_rest must be true, false or a mapping level -> true / false, got {setting!r}")


def comparison_design(meta, levels, compare_levels, samples_in_group, pairs="rule", k_vs_rest=True):
    """-> ({level: design}, notes). design = dict(level, columns, multi_column, pair_rule, k_vs_rest, groups (ORDERED),
    group_rows (one dict per group: group, order, timepoint, timepoint_min, condition, labels, is_reference, n_samples,
    samples), pairs (one dict per pair of the level: A, B, kept, reason; A = the earlier group), reference)."""
    if pairs not in PAIR_RULES:
        raise GroupingError("E009", f"cleo.comparisons.pairs must be one of {list(PAIR_RULES)}, got {pairs!r}")
    kvr = k_vs_rest_levels(k_vs_rest, list(levels))
    out, notes = {}, []
    for lvl, gs in compare_levels.items():
        cols = levels[lvl]
        rows = {}
        for g in gs:
            smps = samples_in_group[g]
            tps = _timepoints(meta, smps)
            cond = sorted(meta.loc[smps, CONDITION_COLUMN].astype(str).unique()) if CONDITION_COLUMN in meta.columns else []
            first = meta.loc[smps[0], cols].astype(str)
            rows[g] = dict(group=g, timepoint=",".join(_fmt_tp(t) for t in tps), timepoint_min=tps[0],
                           condition=",".join(cond), labels=";".join(f"{c}={first[c]}" for c in cols),
                           label_values={c: first[c] for c in cols},
                           is_reference=all(t == 0 for t in tps), n_samples=len(smps), samples=",".join(smps))
        order = sorted(gs, key=lambda g: (not rows[g]["is_reference"], rows[g]["timepoint_min"], rows[g]["condition"], g))
        for i, g in enumerate(order, 1):
            rows[g]["order"] = i
        ref = [g for g in order if rows[g]["is_reference"]]
        if not ref:
            notes.append(f"level {lvl!r}: no group has {TIMEPOINT_COLUMN} 0 in every sample, so the level has no reference group")
        prs = []
        for i, a in enumerate(order):
            for b in order[i + 1:]:
                ra, rb = rows[a], rows[b]
                if pairs == "all":
                    kept, why = True, "cleo.comparisons.pairs: all (every pair of the level)"
                elif ra["is_reference"] or rb["is_reference"]:
                    r = a if ra["is_reference"] else b
                    kept, why = True, f"{r} is a {TIMEPOINT_COLUMN}-0 reference: compared with every group"
                elif len(cols) == 1:
                    kept, why = True, f"one-column level ({cols[0]}): every pair"
                else:
                    shared = [c for c in cols if ra["label_values"][c] == rb["label_values"][c]]
                    if shared:
                        kept, why = True, "same " + " and ".join(f"{c} ({ra['label_values'][c]})" for c in shared)
                    else:
                        kept, why = False, ("differ in every column of the level (" +
                                            ", ".join(f"{c} {ra['label_values'][c]} vs {rb['label_values'][c]}" for c in cols) + ")")
                prs.append(dict(A=a, B=b, kept=kept, reason=why))
        for g in rows.values():
            g.pop("label_values")
        out[lvl] = dict(level=lvl, columns=list(cols), multi_column=len(cols) > 1, pair_rule=pairs, k_vs_rest=kvr[lvl],
                        groups=order, group_rows=[rows[g] for g in order], pairs=prs, reference=ref)
    return out, notes


def design_param(d):
    """A design as flat vectors for the R scripts (Snakemake passes them as an R list; compare_views.R design_of())."""
    gr, pr = d["group_rows"], d["pairs"]
    return dict(level=d["level"], columns=d["columns"], multi_column=d["multi_column"], pair_rule=d["pair_rule"],
                k_vs_rest=d["k_vs_rest"], group=[r["group"] for r in gr], group_order=[r["order"] for r in gr],
                group_timepoint=[r["timepoint"] for r in gr], group_timepoint_min=[float(r["timepoint_min"]) for r in gr],
                group_condition=[r["condition"] for r in gr], group_labels=[r["labels"] for r in gr],
                group_is_reference=[r["is_reference"] for r in gr], group_n_samples=[r["n_samples"] for r in gr],
                group_samples=[r["samples"] for r in gr],
                pair_a=[p["A"] for p in pr], pair_b=[p["B"] for p in pr], pair_kept=[p["kept"] for p in pr],
                pair_reason=[p["reason"] for p in pr])
