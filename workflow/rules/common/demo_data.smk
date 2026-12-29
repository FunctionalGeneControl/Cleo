# ═══════════════════════════════════════════════════════════════════════════
#  Demo data: the demo / paper configs (config/demo/) set `demo_data: {dataset: <monocytes | t2d>}`. Before the
#  sample sheet is read, Cleo makes sure demo_data/<dataset>/ is there:
#    * present: every file of demo_data/<dataset>/MD5SUMS.txt must have its md5 (CLEO-E811 otherwise; nothing is
#      fetched again);
#    * missing: cleo_demo_<dataset>.zip is downloaded from <demo_data.base_url> (null = the demo record of
#      resources/manifest.yaml, `demo_record`), its md5 checked against the manifest, unpacked, and the unpacked files
#      checked as above. A placeholder record and no base_url = CLEO-E809; a failed download = CLEO-E810; any md5
#      mismatch = CLEO-E811. Nothing partial is left: the zip is unpacked into a temporary folder and moved into place
#      only after every check passed.
#  This happens when Snakemake reads the workflow, so also in a dry run (-n).
# ═══════════════════════════════════════════════════════════════════════════
import hashlib as _hashlib
import re
import shutil as _shutil
import tempfile as _tempfile
import urllib.error as _urlerror
import urllib.parse as _urlparse
import urllib.request as _urlrequest
import zipfile as _zipfile

DEMO = config.get("demo_data") or None


def _demo_md5(path):
    h = _hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _demo_check(folder, ds):
    sums = os.path.join(folder, "MD5SUMS.txt")
    if not os.path.isfile(sums):
        cleo_fail("E811", f"{folder}: MD5SUMS.txt is missing (not an unpacked Cleo demo dataset)")
    bad = []
    for line in open(sums):
        if not line.strip():
            continue
        want, rel = line.rstrip("\n").split("  ", 1)
        p = os.path.join(folder, rel)
        if not os.path.isfile(p) or _demo_md5(p) != want:
            bad.append(rel)
    if bad:
        cleo_fail("E811", f"{folder}: {len(bad)} files missing or changed, e.g. {', '.join(bad[:4])}")


def _demo_fetch(folder, ds):
    with open(os.path.join(workflow.basedir, "..", "resources", "manifest.yaml")) as fh:
        rec = (yaml.safe_load(fh) or {}).get("demo_record") or {}
    entry = (rec.get("files") or {}).get(ds)
    if not entry:
        cleo_fail("E809", f"demo_data.dataset {ds!r} is not in resources/manifest.yaml (demo_record.files)")
    base = DEMO.get("base_url")
    if not base:
        record = str(rec.get("record") or "")
        if not re.search(r"\d", record):
            cleo_fail("E809", f"{folder} is missing, the demo data record in resources/manifest.yaml is a placeholder "
                              f"({record!r}) and demo_data.base_url is not set")
        base = str(rec.get("base_url", "https://zenodo.org/records/{record}/files")).replace("{record}", record)
    url = str(base).rstrip("/") + "/" + _urlparse.quote(entry["file"])
    print(f"[CLEO] demo data: {folder} is missing; downloading {url}", file=sys.stderr)
    parent = os.path.dirname(os.path.abspath(folder))
    os.makedirs(parent, exist_ok=True)
    tmp = _tempfile.mkdtemp(prefix=".cleo_demo_", dir=parent)
    try:
        z = os.path.join(tmp, entry["file"])
        try:
            with _urlrequest.urlopen(url, timeout=120) as r, open(z, "wb") as out:
                _shutil.copyfileobj(r, out, 1 << 20)
        except (_urlerror.URLError, OSError, ValueError) as e:
            cleo_fail("E810", f"download of {url} failed ({e})")
        got = _demo_md5(z)
        if got != str(entry["md5"]).lower():
            cleo_fail("E811", f"{url}: md5 {got}, expected {entry['md5']} (resources/manifest.yaml demo_record)")
        with _zipfile.ZipFile(z) as zf:
            names = zf.namelist()
            if any(n.startswith("/") or ".." in n.split("/") or not n.startswith(ds + "/") for n in names):
                cleo_fail("E811", f"{url}: unexpected paths in the zip (expected {ds}/...)")
            zf.extractall(tmp)
        _demo_check(os.path.join(tmp, ds), ds)
        os.replace(os.path.join(tmp, ds), folder)
        print(f"[CLEO] demo data: {folder} unpacked and checked ({len(names)} files)", file=sys.stderr)
    finally:
        _shutil.rmtree(tmp, ignore_errors=True)   # only the temporary download folder


if DEMO:
    _ds = str(DEMO.get("dataset") or "")
    _folder = os.path.join("demo_data", _ds)          # fixed: the demo configs read demo_data/<dataset>/ (CLEO-E812)
    if not _ds:
        cleo_fail("E809", "demo_data is set but demo_data.dataset is empty (monocytes or t2d)")
    if not os.path.isdir(_folder):
        _demo_fetch(_folder, _ds)
    _demo_check(_folder, _ds)
