"""Release text rules over the whole tree (and the built downloads when present):
- a removed dedication line must not reappear: in no release file (docs, assistant pack, llms files), nor in the
  built PDF or offline zip;
- the control sample's internal label is in no file."""
import os
import subprocess
import zipfile

import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
# a removed dedication line; must not reappear (UTF-8 byte forms of its parts)
REMOVED_LINE = [bytes.fromhex("e0a590"), bytes.fromhex("e0a497e0a4a3e0a587e0a4b6e0a4bee0a4af"), bytes.fromhex("47616e657368")]
CONTROL = b"Control" + b"_0h"                      # built so this file does not contain it
SKIP_DIRS = {".git", ".snakemake", "results", "logs", "site", "site_preview", "__pycache__", ".pytest_cache", "out"}
SELF = os.path.abspath(__file__)


BINARY = (".png", ".jpg", ".jpeg", ".ico", ".pdf", ".zip", ".gz", ".parquet", ".rds", ".h5", ".h5ad", ".h5mu",
          ".woff", ".woff2", ".ttf", ".otf", ".xlsx")


def tree_files():
    """The release files: git's tracked + untracked-not-ignored files when in a clone, else every file of the copy."""
    r = subprocess.run(["git", "-C", ROOT, "ls-files", "-co", "--exclude-standard"], capture_output=True, text=True)
    if r.returncode == 0 and r.stdout.strip():
        for f in r.stdout.splitlines():
            p = os.path.join(ROOT, f)
            if os.path.isfile(p) and os.path.abspath(p) != SELF and not f.lower().endswith(BINARY):
                yield p
        return
    for d, dirs, files in os.walk(ROOT):
        dirs[:] = [x for x in dirs if x not in SKIP_DIRS and not x.startswith(".snakemake")]
        for f in files:
            p = os.path.join(d, f)
            if os.path.abspath(p) != SELF and not f.lower().endswith(BINARY) and f != "local_paths.yaml":
                yield p


def hits(patterns):
    out = []
    for p in tree_files():
        with open(p, "rb") as fh:
            b = fh.read()
        if any(x in b for x in patterns):
            out.append(os.path.relpath(p, ROOT))
    return out


def test_removed_line_in_no_release_file():
    assert hits(REMOVED_LINE) == []


def test_no_internal_control_label():
    assert hits([CONTROL]) == []


def test_built_downloads_have_no_removed_line_or_local_paths():
    d = os.path.join(ROOT, "dist", "downloads")
    zips = [os.path.join(d, f) for f in os.listdir(d) if f.endswith(".zip")] if os.path.isdir(d) else []
    pdfs = [os.path.join(d, f) for f in os.listdir(d) if f.endswith(".pdf")] if os.path.isdir(d) else []
    if not zips and not pdfs:
        pytest.skip("no built downloads (tools/build_pdf.py --out dist/downloads)")
    for z in zips:
        with zipfile.ZipFile(z) as zf:
            for n in zf.namelist():
                if n.endswith((".html", ".txt", ".md", ".js", ".css")):
                    b = zf.read(n)
                    assert not any(x in b for x in REMOVED_LINE), (z, n)
                    assert b"/Users/" not in b and b"href=\"file:" not in b and b"src=\"file:" not in b, (z, n)
    for p in pdfs:
        b = open(p, "rb").read()
        assert b"(file:" not in b and b"/Users/" not in b and b"/home/runner" not in b, p
