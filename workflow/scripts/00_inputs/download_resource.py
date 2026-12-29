"""resources_download: fetch ONE resource file of resources/manifest.yaml into resources.cache_dir and check its md5.

URL: the manifest entry's own `url` when it is a URL, else <base>/<file>, where <base> = config resources.base_url, or
(when that is null) the manifest's Zenodo record: zenodo.base_url with {record} = zenodo.record. A record that is still
a placeholder (no digits) and no resources.base_url -> CLEO-E807 (copy the file in by hand instead). http(s):// and
file:// URLs are read with the Python standard library (no extra package).
The file is written to <file>.part first and moved into place only after its md5 equals the manifest md5 (mismatch:
CLEO-E801, the partial file is deleted). A manifest md5 'TODO' -> CLEO-E807 (nothing to check against). An entry
with redistributable: false (a licence forbids sharing it) is never fetched: CLEO-E808 before any network access.
"""
import hashlib
import os
import re
import shutil
import sys
import urllib.error
import urllib.parse
import urllib.request

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from cleo_errors import cleo_fail as _cleo_fail  # noqa: E402

sm = snakemake  # noqa: F821
out = sm.output[0]
entries = sm.params.entries
base_cfg = sm.params.base_url
zen = sm.params.zenodo or {}
log = open(sm.log[0], "w")


def say(msg):
    print(msg, file=log, flush=True)


def cleo_fail(code, detail):
    """The coded error in the rule log too (cleo_fail writes it to stderr), then stop."""
    say(f"[CLEO-{code}] {detail}")
    log.close()
    _cleo_fail(code, detail)


def resource_url(entry):
    url = str(entry.get("url") or "")
    if re.match(r"^(https?|file)://", url):
        return url
    if base_cfg:
        base = str(base_cfg)
    else:
        record = str(zen.get("record") or "")
        if not re.search(r"\d", record):
            cleo_fail("E807", f"{entry['file']}: the manifest's Zenodo record is a placeholder ({record!r}) and "
                              f"resources.base_url is not set")
        base = str(zen.get("base_url", "https://zenodo.org/records/{record}/files")).replace("{record}", record)
    return base.rstrip("/") + "/" + urllib.parse.quote(entry["file"])


if len(entries) != 1:
    cleo_fail("E802", f"{os.path.basename(out)}: {len(entries)} manifest entries name this file (expected 1)")
entry = entries[0]
if entry.get("redistributable") is False:
    cleo_fail("E808", f"{entry['file']}: not redistributed (licence), so it is never downloaded; put your own licensed copy "
                      f"at {out}, or choose another prior")
want = str(entry.get("md5", "TODO")).lower()
if not re.fullmatch(r"[0-9a-f]{32}", want):
    cleo_fail("E807", f"{entry['file']}: the manifest records no md5 ({want!r}), so a download cannot be checked")
url = resource_url(entry)
say(f"======== CLEO | rule resources_download | rfile={entry['file']} ========")
say(f"INPUT  url: {url}")
say(f"PARAM  md5 (manifest): {want}")
part = out + ".part"
os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
md5 = hashlib.md5()
try:
    with urllib.request.urlopen(url, timeout=120) as r, open(part, "wb") as fh:
        while True:
            chunk = r.read(1 << 20)
            if not chunk:
                break
            md5.update(chunk)
            fh.write(chunk)
except (urllib.error.URLError, OSError, ValueError) as e:
    if os.path.exists(part):
        os.remove(part)
    cleo_fail("E807", f"{entry['file']}: download from {url} failed ({e})")
got = md5.hexdigest()
if got != want:
    os.remove(part)
    cleo_fail("E801", f"{entry['file']} from {url}: md5 {got}, but resources/manifest.yaml records {want}")
shutil.move(part, out)
say(f"OUTPUT {out} (md5 {got} = manifest)")
say("======== FINISHED ========")
log.close()
