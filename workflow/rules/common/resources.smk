# ═══════════════════════════════════════════════════════════════════════════
#  COMMON — external resources pulled automatically from Zenodo
#  resources/manifest.yaml lists every file (id, Zenodo URL, md5, size, version).
#  One rule downloads + verifies each; a checksum mismatch is a hard error
#  (E801). Replaces personal paths in the old configs.
# ═══════════════════════════════════════════════════════════════════════════

import re

with open(workflow.source_path("../../../resources/manifest.yaml")) as _fh:
    _MANIFEST = yaml.safe_load(_fh)
RESOURCE_MANIFEST = _MANIFEST["resources"]
RESOURCE_ZENODO = _MANIFEST.get("zenodo") or {}

RESOURCE_DIR = config["resources"]["cache_dir"]


def resource(rid: str) -> str:
    """Path of a downloaded resource by its manifest id (fails clearly if unknown)."""
    if rid not in RESOURCE_MANIFEST:
        cleo_fail("E802", f"unknown resource id {rid!r}; known: {sorted(RESOURCE_MANIFEST)}")
    return os.path.join(RESOURCE_DIR, RESOURCE_MANIFEST[rid]["file"])


# ── Files shipped IN the code folder (workflow/resources) that rules read ("mtime trap #2") ──────
# A fresh checkout / worktree of the code gives these files new timestamps; with rerun-triggers mtime Snakemake would
# then redo every step after them (81 jobs on T2D). So such inputs are wrapped in ancient() (timestamp
# ignored), and their CONTENT is checked here instead: md5 vs workflow/resources/MD5SUMS, mismatch = CLEO-E806.
CODE_RESOURCE_DIR = os.path.join(workflow.basedir, "resources")


def check_code_resource(path: str) -> None:
    """Stop with E806 unless the code-shipped file `path` has the md5 recorded in workflow/resources/MD5SUMS."""
    import hashlib
    import re

    sums_file = os.path.join(CODE_RESOURCE_DIR, "MD5SUMS")
    name = os.path.relpath(path, CODE_RESOURCE_DIR)
    recorded = {}
    # a missing MD5SUMS or a malformed line is a clean E806, not a traceback; the
    # `md5sum -b` form (`<md5> *<file>`) is accepted.
    if not os.path.isfile(sums_file):
        cleo_fail("E806", f"{path}: the md5 record {sums_file} is missing")
    with open(sums_file) as fh:
        for n, line in enumerate(fh, 1):
            if line.strip() and not line.startswith("#"):
                parts = line.split(None, 1)
                if len(parts) != 2 or not re.fullmatch(r"[0-9a-fA-F]{32}", parts[0]):
                    cleo_fail("E806", f"{sums_file}:{n}: not a '<md5>  <file>' line: {line.strip()!r}")
                recorded[parts[1].strip().lstrip("*")] = parts[0].lower()
    with open(path, "rb") as fh:
        actual = hashlib.md5(fh.read()).hexdigest()
    if name not in recorded:
        cleo_fail("E806", f"{path}: no md5 recorded for {name!r} in {sums_file} (actual md5 {actual})")
    if actual != recorded[name]:
        cleo_fail("E806", f"{path}: md5 {actual}, but {sums_file} records {recorded[name]}")
    print(f"[CLEO] INFO: built-in file {name}: md5 {actual} (= workflow/resources/MD5SUMS)", file=sys.stderr)


def resource_source_check(w):
    """Demo / paper runs (demo_data set): a resource file that is not in resources.cache_dir and has no source (the
    manifest's Zenodo record is a placeholder and resources.base_url is not set: CLEO-E807; a file that is not
    redistributed: CLEO-E808) stops when the DAG is built, also in a dry run, instead of half-way through the run.
    The same checks run again in download_resource.py. Not for other runs: their dry run (e.g. the installation check
    on .test/) must still plan the downloads before a mirror is set."""
    if not DEMO or os.path.exists(os.path.join(RESOURCE_DIR, w.rfile)):
        return []
    entries = [v for v in RESOURCE_MANIFEST.values() if v["file"] == w.rfile]
    if len(entries) != 1:
        return []                                       # E802 in the rule, with the count
    e = entries[0]
    if e.get("redistributable") is False:
        cleo_fail("E808", f"{e['file']}: not redistributed (licence), so it is never downloaded; put your own licensed "
                          f"copy at {os.path.join(RESOURCE_DIR, w.rfile)}, or choose another prior")
    if re.match(r"^(https?|file)://", str(e.get("url") or "")) or config["resources"].get("base_url"):
        return []
    record = str(RESOURCE_ZENODO.get("record") or "")
    if not re.search(r"\d", record):
        cleo_fail("E807", f"{e['file']}: the manifest's Zenodo record is a placeholder ({record!r}) and "
                          f"resources.base_url is not set (checked before the run starts; the demo data have their own "
                          f"key, demo_data.base_url)")
    return []


rule resources_download:
    """Download one resource file named in resources/manifest.yaml into resources.cache_dir and check its md5.
    URL: <resources.base_url>/<file>, or (base_url null) the manifest's Zenodo record. The file is moved into place only
    after its md5 equals the manifest's (mismatch: CLEO-E801, the download is deleted); no URL / a failed download /
    no md5 to check against: CLEO-E807."""
    input:
        resource_source_check,
    output:
        os.path.join(RESOURCE_DIR, "{rfile}"),
    params:
        entries=lambda w: [v for v in RESOURCE_MANIFEST.values() if v["file"] == w.rfile],
        base_url=config["resources"].get("base_url"),
        zenodo=RESOURCE_ZENODO,
    log:
        LOG("00_inputs/global/resources/{rfile}.log"),
    localrule: True
    script:
        "../../scripts/00_inputs/download_resource.py"
