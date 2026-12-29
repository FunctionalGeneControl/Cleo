# ═══════════════════════════════════════════════════════════════════════════
#  COMMON — sample metadata → wildcards
#  The sample sheet (config: metadata) drives EVERYTHING: one row per sample.
#  Wildcards {sample} and {group} are built from it; nothing is hard-coded
#  (older code hard-coded the eGRN layer to two samples).
#  Checks (each a coded error): file exists, header exactly as specified
#  (no stray spaces, e.g. "Donor "), required columns, unique/valid IDs,
#  schema per row, group column exists.
# ═══════════════════════════════════════════════════════════════════════════

import re
import sys
import pandas as pd

REQUIRED_COLUMNS = ["Sample_ID", "Condition", "Donor", "Batch", "Timepoint", "Expected_Cells"]
SAMPLE_ID_PATTERN = re.compile(r"^[A-Za-z0-9._+-]+$")


def _read_metadata(path: str) -> pd.DataFrame:
    if not os.path.exists(path):
        cleo_fail("E001", f"metadata file not found: {path}")
    with open(path, "rb") as fh:
        has_bom = fh.read(3) == b"\xef\xbb\xbf"
    if has_bom:
        # Design note: strip-with-notice (current), not a hard fail. Excel adds this invisibly;
        # stripping is lossless, and the notice keeps it visible.
        print(f"[CLEO] NOTE: removed an invisible Excel BOM character from the start of {path}.", file=sys.stderr)
    df = pd.read_csv(path, dtype=str, keep_default_na=False, encoding="utf-8-sig")
    bad_headers = [c for c in df.columns if c != c.strip()]
    if bad_headers:
        cleo_fail("E003", f"column names with leading/trailing spaces: {[repr(c) for c in bad_headers]}")
    missing = [c for c in REQUIRED_COLUMNS if c not in df.columns]
    if missing:
        cleo_fail("E002", f"missing columns {missing}; found {list(df.columns)}")
    return df


META = _read_metadata(config["metadata"])

_blank = META["Sample_ID"] == ""
if _blank.any():
    cleo_fail("E004", f"blank Sample_ID in rows {list(META.index[_blank] + 2)}")
_dups = META["Sample_ID"][META["Sample_ID"].duplicated()].unique().tolist()
if _dups:
    cleo_fail("E004", f"duplicate Sample_ID: {_dups}")
_bad = [s for s in META["Sample_ID"] if not SAMPLE_ID_PATTERN.match(s)]
if _bad:
    cleo_fail("E004", f"Sample_ID may only contain letters, digits, . _ + - ; offending: {_bad}")

validate(META, schema="../../schemas/metadata.schema.yaml")


# Grouping levels (workflow/scripts/common/grouping.py): cleo.group_by is ONE column (old form = one
# level named after the column) or a mapping level -> [columns]. A sample can be in one group per level; a group with the
# same samples as an earlier one is reused (not fitted again). Output paths stay results/05_cleo/group/{group}/...
sys.path.insert(0, os.path.dirname(workflow.source_path("../../scripts/common/grouping.py")))
import grouping as _grouping

META = META.set_index("Sample_ID", drop=False)
SAMPLES = META.index.tolist()
try:
    _GRP = _grouping.build_groups(META, config["cleo"]["group_by"])
    # every sample of a group shares its level's labels (E007), checked from the metadata itself
    _grouping.check_group_labels(META, _GRP["levels"], _GRP["level_groups"], _GRP["samples_in_group"])
except _grouping.GroupingError as _e:
    cleo_fail(_e.code, _e.detail)
GROUPING_IS_STRING = _GRP["is_string"]          # True: the old single-column form (old paths, old behaviour)
GROUP_LEVELS = _GRP["levels"]                   # {level: [columns]}
GROUPS = _GRP["groups"]                         # every group to fit (first level, then the NEW groups of later levels)
SAMPLES_IN_GROUP = _GRP["samples_in_group"]
LEVEL_GROUPS = _GRP["level_groups"]             # {level: [groups]}: comparisons are made WITHIN a level only
COMPARE_LEVELS, _cmp_notes = _grouping.comparison_levels(LEVEL_GROUPS)
# Comparison design per level (grouping.py comparison_design):
# reference = the group(s) whose samples all have Timepoint 0; groups ORDERED (reference first, then Timepoint, then
# Condition) in every comparison table; pairs kept by cleo.comparisons.pairs (rule | all); k-vs-rest on / off per level.
# COMPARE_LEVELS keeps the ordered groups, so every rule and script sees the same order.
_CMPCFG = config["cleo"]["comparisons"]
try:
    COMPARISON_DESIGN, _design_notes = _grouping.comparison_design(META, GROUP_LEVELS, COMPARE_LEVELS, SAMPLES_IN_GROUP,
                                                                   _CMPCFG["pairs"], _CMPCFG["k_vs_rest"])
except _grouping.GroupingError as _e:
    cleo_fail(_e.code, _e.detail)
COMPARE_LEVELS = {l: list(d["groups"]) for l, d in COMPARISON_DESIGN.items()}
COMPARISON_DESIGN_R = {l: _grouping.design_param(d) for l, d in COMPARISON_DESIGN.items()}
FUSED_GROUPS = [g for g in GROUPS if len(SAMPLES_IN_GROUP[g]) >= 2]
SINGLE_GROUPS = [g for g in GROUPS if len(SAMPLES_IN_GROUP[g]) == 1]
GROUPING_TABLE = _grouping.grouping_table(META, GROUP_LEVELS, LEVEL_GROUPS, SAMPLES_IN_GROUP)   # cleo_grouping_table

_by = (repr(next(iter(GROUP_LEVELS))) if GROUPING_IS_STRING else
       ", ".join(f"{k} = {v}" for k, v in GROUP_LEVELS.items()))
print(f"[CLEO] metadata: {len(SAMPLES)} samples, grouped by {_by} into {len(GROUPS)} groups", file=sys.stderr)
for _g in GROUPS:
    print(f"[CLEO]   group {_g}: {SAMPLES_IN_GROUP[_g]}", file=sys.stderr)
if not GROUPING_IS_STRING:
    for _l, _gs in LEVEL_GROUPS.items():
        print(f"[CLEO]   level {_l}: {_gs}", file=sys.stderr)
    for _n in _GRP["notes"] + _cmp_notes:
        print(f"[CLEO] NOTE: {_n}", file=sys.stderr)
for _l, _d in COMPARISON_DESIGN.items():
    print(f"[CLEO]   comparisons, level {_l}: order {_d['groups']} | reference {_d['reference'] or 'none'} | "
          f"pairs: {_d['pair_rule']} | k-vs-rest: {'on' if _d['k_vs_rest'] else 'off'}", file=sys.stderr)
    for _p in _d["pairs"]:
        print(f"[CLEO]     {'kept   ' if _p['kept'] else 'DROPPED'} {_p['A']} vs {_p['B']}: {_p['reason']}", file=sys.stderr)
for _n in _design_notes:
    print(f"[CLEO] NOTE: {_n}", file=sys.stderr)
if SINGLE_GROUPS:
    # Design note: single-sample groups get a ridge-only network (no fusion, no replication).
    print(f"[CLEO] NOTE: groups with one sample (ridge-only networks, no replication): {SINGLE_GROUPS}", file=sys.stderr)


def groups_of(sample: str) -> list:
    """Every group of a sample (one per level after dedupe)."""
    return _grouping.groups_of_sample(SAMPLES_IN_GROUP, sample)


def group_of(sample: str) -> str:
    """The sample's group in the FIRST level of cleo.group_by (every sample has exactly one there; a string group_by =
    the old meaning). Code that needs every group of a sample uses groups_of()."""
    first = next(iter(LEVEL_GROUPS))
    return next(g for g in LEVEL_GROUPS[first] if sample in SAMPLES_IN_GROUP[g])
