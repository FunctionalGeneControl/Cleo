#!/usr/bin/env python3
"""Build the downloadable documentation: the whole manual as one PDF, and the offline site as a zip.

Run from anywhere:
    python tools/build_pdf.py --out site/downloads            # Cleo_v<version>_manual.pdf + Cleo_v<version>_docs_offline.zip
    python tools/build_pdf.py --out dist/downloads --no-zip

Needs Python 3 with `markdown` (3.x), PyYAML and matplotlib (the equations are drawn with matplotlib's mathtext, so no
MathJax and no internet are needed), and Google Chrome or Chromium (headless print). The PDF has a cover page (logo,
title, the description, version, credits), a table of contents, the pages in nav order as numbered chapters, the
diagrams (SVG), the equations as images, internal links that work inside the PDF, and a footer with the version and the
page number (CSS @page margin boxes). The zip is the offline preview of the site (tools/build_docs_preview.py): open
index.html, no internet needed. The version is read from CITATION.cff. Any failure exits with an error.
"""
import argparse
import base64
import html
import io
import os
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "tools"))
import build_docs_preview as P  # noqa: E402
import markdown  # noqa: E402

DOCS = os.path.join(ROOT, "docs")
CHROME_CANDIDATES = [os.environ.get("CHROME", ""), "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
                     shutil.which("google-chrome") or "", shutil.which("google-chrome-stable") or "",
                     shutil.which("chromium") or "", shutil.which("chromium-browser") or ""]


SITE_URL = (P.read_config().get("site_url") or "").rstrip("/") + "/"

def version():
    m = re.search(r'^version:\s*"?([^"\n]+)"?', open(os.path.join(ROOT, "CITATION.cff")).read(), re.M)
    if not m:
        sys.exit("build_pdf: no version in CITATION.cff")
    return m.group(1)


# ── equations: LaTeX -> SVG with matplotlib mathtext (a subset of LaTeX; the few unsupported commands are mapped) ───
def mathtext(tex):
    t = tex.strip()
    for a, b in ((r"\lvert", "|"), (r"\rvert", "|"), (r"\lVert", r"\Vert"), (r"\rVert", r"\Vert"), (r"\Big", ""),
                 (r"\big", ""), (r"\Bigg", ""), (r"\left", ""), (r"\right", ""), (r"\!", ""), (r"\;", r"\ "),
                 (r"\,", r"\,"), (r"\qquad", r"\quad\quad")):
        t = t.replace(a, b)
    t = re.sub(r"\\le(?![a-zA-Z])", r"\\leq", t)
    t = re.sub(r"\\ge(?![a-zA-Z])", r"\\geq", t)
    t = re.sub(r"\\operatorname\{([^}]*)\}", r"\\mathrm{\1}", t)
    return t


def svg_of(tex, size=11):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    lines = [l for l in re.split(r"\\\\|\n", tex) if l.strip()]
    fig = plt.figure(figsize=(0.01, 0.01))
    for i, l in enumerate(lines):
        fig.text(0, -i * 0.28, f"${mathtext(l)}$", fontsize=size, color="#141416")
    buf = io.StringIO()
    fig.savefig(buf, format="svg", bbox_inches="tight", pad_inches=0.02, transparent=True)
    plt.close(fig)
    svg = buf.getvalue()
    return svg[svg.index("<svg"):]


def math_box(kind, source, block=True):
    """Replacement for the preview's offline box: the equation drawn as an inline SVG."""
    src = source.strip("\n").strip()
    tex = src[2:-2] if src.startswith("$$") else src.strip("$")
    try:
        svg = svg_of(tex, 12 if block else 10.5)
    except Exception as e:  # noqa: BLE001
        sys.exit(f"build_pdf: equation not drawable ({e}): {tex[:80]}")
    data = base64.b64encode(svg.encode()).decode()
    cls = "eq-block" if block else "eq-inline"
    return f'<img class="{cls}" alt="{html.escape(tex)}" src="data:image/svg+xml;base64,{data}">'


# ── pages ──────────────────────────────────────────────────────────────────────────────────────────────────────────
def page_id(path):
    return "p-" + re.sub(r"[^A-Za-z0-9]+", "-", path[:-3]).strip("-").lower()


def render(path):
    text = open(os.path.join(DOCS, path), encoding="utf-8").read()
    text = re.sub(r"<!--.*?-->", "", text, flags=re.S)
    text = P.fill_snippets(text, ["."], [], path)
    tok = P.Tokens()
    P.offline_box = math_box
    text = P.protect(text, tok)
    md = markdown.Markdown(extensions=["tables", "fenced_code", "toc", "attr_list", "admonition", "md_in_html",
                                       "def_list", "footnotes"], extension_configs={"toc": {"permalink": False}})
    body = tok.restore(md.convert(text))
    pid = page_id(path)
    body = re.sub(r'id="([^"]+)"', lambda m: f'id="{pid}--{m.group(1)}"', body)
    here = os.path.dirname(path)

    def fix(m):
        attr, url = m.group(1), m.group(2)
        if re.match(r"^[a-z][a-z0-9+.-]*:", url):
            return m.group(0)
        if url.startswith("#"):
            return f'{attr}="#{pid}--{url[1:]}"'
        p, _, frag = url.partition("#")
        target = os.path.normpath(os.path.join(here, p)).replace(os.sep, "/")
        if attr == "href" and target.endswith(".md"):
            return f'href="#{page_id(target)}{"--" + frag if frag else ""}"'
        if attr == "src":
            return f'src="file://{os.path.join(DOCS, target)}"'
        return f'{attr}="{SITE_URL}{target}"'      # other files (llms.txt, ...): the copy on the hosted site
    body = re.sub(r'(href|src)="([^"]*)"', fix, body)
    return body


def check_no_local_paths(doc):
    """Local paths in the print HTML other than the embedded image sources (src="file://..."): [problems]."""
    text = re.sub(r'src="file://[^"]*"|url\("file://[^"]*"\)', '', doc)    # embedded images and fonts are fine
    out = [f"link {m.group(0)[:80]}" for m in re.finditer(r'href="file:[^"]*"', text)]
    out += [f"text {m.group(0)}" for m in re.finditer(r"(?:/Users/|/home/|/private/|cleo_work)[^\s\"<]{0,40}", text)]
    return out


CSS = """
@font-face { font-family: Inter; src: url("file://DOCS/assets/fonts/Inter.ttf"); }
@font-face { font-family: "Tenor Sans"; src: url("file://DOCS/assets/fonts/TenorSans.ttf"); }
@page { size: A4; margin: 18mm 16mm 18mm 16mm;
  @bottom-left { content: "Cleo vVERSION · documentation"; font: 8pt Inter, Arial, sans-serif; color: #86827a; }
  @bottom-right { content: counter(page); font: 8pt Inter, Arial, sans-serif; color: #86827a; } }
@page :first { @bottom-left { content: none; } @bottom-right { content: none; } }
html { font: 9.6pt/1.45 Inter, Arial, Helvetica, sans-serif; color: #141416; }
body { margin: 0; }
h1, h2 { font-family: "Tenor Sans", Inter, Arial, sans-serif; font-weight: 400; }
h1 { font-size: 20pt; margin: 0 0 8pt; padding-bottom: 4pt; border-bottom: 2pt solid #FFAD29; }
h2 { font-size: 13.5pt; margin: 14pt 0 5pt; break-after: avoid; }
h3, h4 { font-size: 10.5pt; margin: 10pt 0 4pt; break-after: avoid; }
p, li { orphans: 3; widows: 3; }
a { color: #8A5A00; text-decoration: none; }
code { font: 8.3pt ui-monospace, Menlo, Consolas, monospace; background: #F4ECD9; color: #6B4500; padding: 0 2pt; border-radius: 2pt; }
pre { background: #F7F3EA; border: .6pt solid #E6DFCF; border-radius: 3pt; padding: 5pt 7pt; white-space: pre-wrap;
  word-break: break-word; font-size: 8pt; break-inside: avoid; }
pre code { background: none; color: #141416; padding: 0; }
table { border-collapse: collapse; width: 100%; font-size: 7.8pt; margin: 6pt 0; table-layout: auto; }
th, td { border: .5pt solid #E6DFCF; padding: 2.5pt 4pt; vertical-align: top; text-align: left; overflow-wrap: anywhere; }
th { background: #F7F3EA; white-space: nowrap; } tr { break-inside: avoid; } td code { font-size: 7pt; }
td:first-child { min-width: 22mm; }
img { max-width: 100%; } img.eq-block { display: block; margin: 6pt auto; max-width: 92%; }
img.eq-inline { height: 1.2em; vertical-align: -0.25em; }
.admonition { border-left: 2.5pt solid #FFAD29; background: #FBF7EE; padding: 3pt 8pt; margin: 6pt 0; break-inside: avoid; }
.admonition-title { font-weight: 700; margin: 2pt 0; }
.chapter { break-before: page; } .chapter-no { font: 9pt Inter, sans-serif; color: #8A5A00; letter-spacing: .12em;
  text-transform: uppercase; margin-bottom: 2pt; }
.cleo-hero, .cleo-cards, .cleo-preprint, .md-button, .cleo-sr-only { display: none !important; }
.cover { height: 250mm; display: flex; flex-direction: column; align-items: center; justify-content: center; text-align: center; }
.cover img { width: 70mm; } .cover .t { font: 40pt "Tenor Sans", sans-serif; margin: 10pt 0 6pt; letter-spacing: .1em; }
.cover .s { font-size: 12pt; max-width: 140mm; color: #4a4a4f; } .cover .v { margin-top: 16pt; color: #8A5A00; font-weight: 700; }
.cover .c { margin-top: 30pt; font-size: 9pt; color: #4a4a4f; max-width: 140mm; }
.toc { break-before: page; } .toc h1 { border: 0; } .toc ol { padding-left: 14pt; } .toc li { margin: 2pt 0; }
.toc .sec { font-weight: 700; margin-top: 6pt; list-style: none; margin-left: -14pt; }
"""


def build_html(ver):
    cfg = P.read_config()
    flat = P.flatten_nav(cfg["nav"])
    sub = cfg.get("site_description", "")
    credit = re.sub(r"<[^>]+>", "", cfg.get("copyright", "")).split("&middot;")[-1].strip()
    credit = re.sub(r"^.*?(Developed by)", r"\1", credit, flags=re.S)
    logo = f"file://{DOCS}/assets/brand/cleo_stacked_transparent_dark.svg"
    parts = [f'<section class="cover"><img src="{logo}" alt="Cleo"><div class="s">{html.escape(sub)}</div>'
             f'<div class="v">Documentation · version {html.escape(ver)}</div><div class="c">{html.escape(credit)}</div></section>']
    toc, chapters, last_sec = ['<section class="toc"><h1>Contents</h1><ol>'], [], None
    for n, (title, path, trail) in enumerate(flat, 1):
        sec = " / ".join(trail)
        if sec != last_sec:
            toc.append(f'<li class="sec">{html.escape(sec or "Cleo")}</li>')
            last_sec = sec
        toc.append(f'<li><a href="#{page_id(path)}">{n}. {html.escape(title)}</a></li>')
        body = render(path)
        chapters.append(f'<section class="chapter" id="{page_id(path)}"><div class="chapter-no">Chapter {n}'
                        f'{" · " + html.escape(sec) if sec else ""}</div>{body}</section>')
    toc.append("</ol></section>")
    css = CSS.replace("DOCS", DOCS).replace("VERSION", ver)
    return ("<!doctype html><html lang=en><head><meta charset=utf-8><title>Cleo manual</title>"
            f"<style>{css}</style></head><body>" + "".join(parts + toc + chapters) + "</body></html>")


def chrome():
    for c in CHROME_CANDIDATES:
        if c and os.path.exists(c):
            return c
    sys.exit("build_pdf: Google Chrome / Chromium not found (set CHROME=<path>)")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default=os.path.join(ROOT, "site", "downloads"))
    ap.add_argument("--no-zip", action="store_true")
    a = ap.parse_args()
    ver = version()
    js = open(os.path.join(DOCS, "assets", "javascripts", "downloads.js")).read()
    if f"Cleo_v{ver}_manual.pdf" not in js:
        sys.exit(f"build_pdf: docs/assets/javascripts/downloads.js does not link Cleo_v{ver}_manual.pdf (update PDF there)")
    os.makedirs(a.out, exist_ok=True)
    tmp = tempfile.mkdtemp(prefix="cleo_pdf_")
    page = os.path.join(tmp, "manual.html")
    doc = build_html(ver)
    leaks = check_no_local_paths(doc)
    if leaks:
        sys.exit("build_pdf: local paths in the manual (links or text): " + "; ".join(leaks[:5]))
    with open(page, "w", encoding="utf-8") as fh:
        fh.write(doc)
    pdf = os.path.join(os.path.abspath(a.out), f"Cleo_v{ver}_manual.pdf")
    r = subprocess.run([chrome(), "--headless=new", "--disable-gpu", "--no-sandbox", "--allow-file-access-from-files",
                        "--no-pdf-header-footer", f"--print-to-pdf={pdf}", f"file://{page}"], capture_output=True, text=True)
    if r.returncode or not os.path.isfile(pdf) or os.path.getsize(pdf) < 50_000:
        sys.exit(f"build_pdf: Chrome print failed ({r.returncode}): {r.stderr[-800:]}")
    raw = open(pdf, "rb").read()
    if re.search(rb"/URI\s*\(file:", raw) or re.search(rb"\((?:file://)?/(?:Users|home|private|tmp)/", raw):
        sys.exit(f"build_pdf: {pdf} has a file:// or local-path link")
    print(f"wrote {pdf} ({os.path.getsize(pdf) / 1e6:.1f} MB)")
    if not a.no_zip:
        site = os.path.join(tmp, f"Cleo_v{ver}_docs_offline")
        r = subprocess.run([sys.executable, os.path.join(ROOT, "tools", "build_docs_preview.py"), "--out", site,
                            "--downloads", os.path.abspath(a.out)],
                           capture_output=True, text=True)
        if r.returncode:
            sys.exit(f"build_pdf: the offline site failed:\n{r.stdout[-1500:]}{r.stderr[-800:]}")
        z = os.path.join(os.path.abspath(a.out), f"Cleo_v{ver}_docs_offline.zip")
        with zipfile.ZipFile(z, "w", zipfile.ZIP_DEFLATED) as zf:
            for d, _, files in os.walk(site):
                for f in sorted(files):
                    p = os.path.join(d, f)
                    zf.write(p, os.path.relpath(p, tmp))
        print(f"wrote {z} ({os.path.getsize(z) / 1e6:.1f} MB)")
    shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
