#!/usr/bin/env python3
"""Build an offline preview of the documentation site, without MkDocs and without internet.

Run from anywhere:  python tools/build_docs_preview.py [--out site_preview]
Needs Python 3 with the `markdown` package (3.x) and PyYAML; Pygments is optional (code colours).

What it does:
  * reads mkdocs.yml (docs_dir, exclude_docs, nav) and converts every page of docs/ to HTML with Python-Markdown,
    using the extensions that have a Python-Markdown equivalent (tables, fenced code, toc, attr_list, admonition,
    md_in_html, def_list, footnotes);
  * pymdownx.snippets lines (--8<-- "FILE") are filled in from the repository root, as MkDocs does;
  * Mermaid diagrams and MathJax equations cannot render offline: their source is shown in a box marked
    "renders on the hosted site";
  * every page gets a left sidebar that follows the nav, an in-page table of contents, previous / next links and a
    client-side search (a generated JavaScript index, no CDN);
  * then it checks the result: every nav entry has a file, every page is in the nav, and every internal link and
    anchor resolves. Problems are listed and the exit code is 1.

The output folder (default site_preview/) is gitignored. Open site_preview/index.html in a browser.
"""
import argparse
import html
import json
import os
import re
import shutil
import subprocess
import sys
from fnmatch import fnmatch

import markdown
import yaml

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

try:
    from pygments.formatters import HtmlFormatter
    HAVE_PYGMENTS = True
except ImportError:  # code blocks are still styled, only without colours
    HAVE_PYGMENTS = False


# ── mkdocs.yml ────────────────────────────────────────────────────────────────────────────────────────────────────
class _Loader(yaml.SafeLoader):
    """SafeLoader that reads MkDocs' !!python/name: tags as plain strings (they are not needed here)."""


_Loader.add_multi_constructor("tag:yaml.org,2002:python/", lambda loader, suffix, node: f"python/{suffix}")
_Loader.add_multi_constructor("!", lambda loader, suffix, node: f"!{suffix}")


def read_config():
    with open(os.path.join(ROOT, "mkdocs.yml")) as fh:
        cfg = yaml.load(fh, Loader=_Loader)
    return cfg


def flatten_nav(nav, trail=()):
    """[(title, path, section trail)] in nav order."""
    out = []
    for item in nav:
        if isinstance(item, str):
            out.append((item, item, trail))
            continue
        for title, val in item.items():
            if isinstance(val, str):
                out.append((title, val, trail))
            else:
                out.extend(flatten_nav(val, trail + (title,)))
    return out


# ── Markdown pre- and post-processing ─────────────────────────────────────────────────────────────────────────────
SNIPPET = re.compile(r'^[ \t]*-{1,}8<-{1,}[ \t]+"([^"]+)"[ \t]*$')
FENCE = re.compile(r"^(?P<ind>[ \t]*)(?P<fence>`{3,}|~{3,})[ \t]*(?P<lang>[^\s`]*)[^\n]*$")


def fill_snippets(text, base_paths, problems, page):
    out = []
    for line in text.split("\n"):
        m = SNIPPET.match(line)
        if not m:
            out.append(line)
            continue
        found = None
        for b in base_paths:
            p = os.path.normpath(os.path.join(ROOT, b, m.group(1)))
            if os.path.isfile(p):
                found = p
                break
        if not found:
            problems.append(f"{page}: snippet file not found: {m.group(1)}")
            continue
        with open(found, encoding="utf-8") as fh:
            out.append(fh.read().rstrip("\n"))
    return "\n".join(out)


class Tokens:
    """Raw HTML pieces kept out of Markdown's way; put back after conversion."""

    def __init__(self):
        self.items = {}

    def add(self, piece):
        key = f"zzpreviewtoken{len(self.items)}zz"
        self.items[key] = piece
        return key

    def restore(self, text):
        # a block token may come back wrapped in <p>...</p>
        for k, v in self.items.items():
            text = text.replace(f"<p>{k}</p>", v).replace(k, v)
        return text


def offline_box(kind, source, block=True):
    note = {"mermaid": "Mermaid diagram", "math": "Equation"}[kind] + " &mdash; renders on the hosted site"
    src = html.escape(source.strip("\n"))
    if block:
        return (f'<div class="offline-box offline-{kind}"><div class="offline-note">{note}</div>'
                f"<pre>{src}</pre></div>")
    return f'<code class="offline-inline-math" title="Equation: renders on the hosted site">{src}</code>'


INLINE_MATH = re.compile(r"(?<![\\$\w])\$(?=\S)(?P<m>[^$\n]+?)(?<=\S)\$(?![\w$])")
CODE_SPAN = re.compile(r"(`+)(.+?)\1", re.S)


def protect(text, tok):
    """Replace Mermaid fences and $$ / $ math (outside code) with tokens."""
    lines, out, i = text.split("\n"), [], 0
    while i < len(lines):
        line = lines[i]
        m = FENCE.match(line)
        if m:                                           # a fenced code block: copy as is (or box it if mermaid)
            fence, j = m.group("fence"), i + 1
            while j < len(lines) and not re.match(r"^[ \t]*" + re.escape(fence[0]) + "{%d,}[ \t]*$" % len(fence), lines[j]):
                j += 1
            body = lines[i + 1:j]
            if m.group("lang") == "mermaid":
                out.extend(["", tok.add(offline_box("mermaid", "\n".join(body))), ""])
            else:
                out.extend(lines[i:j + 1])
            i = j + 1
            continue
        if line.strip().startswith("$$"):               # display math: until the closing $$
            j, buf = i, [line.strip()[2:]]
            if buf[0].rstrip().endswith("$$") and len(buf[0].strip()) > 2:
                buf = [buf[0].rstrip()[:-2]]
            else:
                j = i + 1
                while j < len(lines) and "$$" not in lines[j]:
                    buf.append(lines[j])
                    j += 1
                if j < len(lines):
                    buf.append(lines[j].split("$$")[0])
            out.extend(["", tok.add(offline_box("math", "$$\n" + "\n".join(b for b in buf if b.strip()) + "\n$$")), ""])
            i = j + 1
            continue
        out.append(inline_math(line, tok))
        i += 1
    return "\n".join(out)


def inline_math(line, tok):
    if "$" not in line:
        return line
    parts, pos = [], 0
    for m in CODE_SPAN.finditer(line):               # leave inline code alone
        parts.append(INLINE_MATH.sub(lambda x: tok.add(offline_box("math", "$" + x.group("m") + "$", False)),
                                     line[pos:m.start()]))
        parts.append(m.group(0))
        pos = m.end()
    parts.append(INLINE_MATH.sub(lambda x: tok.add(offline_box("math", "$" + x.group("m") + "$", False)), line[pos:]))
    return "".join(parts)


HREF = re.compile(r'(?P<attr>href|src)="(?P<url>[^"]*)"')


def rewrite_links(body):
    def fix(m):
        url = m.group("url")
        if re.match(r"^[a-z][a-z0-9+.-]*:", url) or url.startswith(("#", "/")):
            return m.group(0)
        path, _, frag = url.partition("#")
        if path.endswith(".md"):
            path = path[:-3] + ".html"
        elif path.endswith("/") or path == "":
            pass
        return f'{m.group("attr")}="{path}{"#" + frag if frag else ""}"'
    return HREF.sub(fix, body)


def plain_text(fragment):
    t = re.sub(r"<(script|style)[^>]*>.*?</\1>", " ", fragment, flags=re.S)
    t = re.sub(r'<div class="offline-note">.*?</div>', " ", t, flags=re.S)
    t = re.sub(r"<[^>]+>", " ", t)
    return re.sub(r"\s+", " ", html.unescape(t)).strip()


def sections_for_search(body, page_title, url):
    """Split a page at its h2 / h3 headings: one search entry per section."""
    entries = []
    pieces = re.split(r'(<h[123][^>]*id="[^"]*"[^>]*>.*?</h[123]>)', body, flags=re.S)
    cur_title, cur_id, buf = page_title, "", []
    for p in pieces:
        h = re.match(r'<h([123])[^>]*id="([^"]*)"[^>]*>(.*?)</h\1>', p, flags=re.S)
        if h:
            if buf:
                entries.append({"title": cur_title, "page": page_title, "url": url + (f"#{cur_id}" if cur_id else ""),
                                "text": plain_text(" ".join(buf))[:4000]})
            cur_title = plain_text(re.sub(r'<a class="headerlink".*?</a>', "", h.group(3)))
            cur_id = h.group(2) if h.group(1) != "1" else ""
            buf = []
        else:
            buf.append(p)
    if buf:
        entries.append({"title": cur_title, "page": page_title, "url": url + (f"#{cur_id}" if cur_id else ""),
                        "text": plain_text(" ".join(buf))[:4000]})
    return entries


# ── page template ─────────────────────────────────────────────────────────────────────────────────────────────────
def nav_html(nav, current, rel):
    """Nested sidebar list from the mkdocs nav."""
    def walk(items):
        out = ["<ul>"]
        for item in items:
            if isinstance(item, str):
                item = {item: item}
            for title, val in item.items():
                if isinstance(val, str):
                    href = rel + val[:-3] + ".html"
                    cls = ' class="active"' if val == current else ""
                    out.append(f'<li><a{cls} href="{href}">{html.escape(title)}</a></li>')
                else:
                    out.append(f'<li class="section"><span>{html.escape(title)}</span>{walk(val)}</li>')
        out.append("</ul>")
        return "".join(out)
    return walk(nav)


def toc_html(tokens):
    def walk(ts, depth):
        if not ts:
            return ""
        out = ["<ul>"]
        for t in ts:
            if t["level"] == 1:                      # the page title: list its children
                out.append(walk(t.get("children", []), depth))
                continue
            name = html.escape(html.unescape(re.sub(r"<[^>]+>", "", t["name"])))
            kids = walk(t.get("children", []), depth + 1) if t["level"] < 3 else ""
            out.append(f'<li><a href="#{t["id"]}">{name}</a>{kids}</li>')
        out.append("</ul>")
        return "".join(out)
    return walk(tokens, 0)


PAGE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title} - {site}</title>
<link rel="stylesheet" href="{rel}assets/stylesheets/extra.css">
<link rel="stylesheet" href="{rel}assets/preview/preview.css">
<link rel="icon" href="{rel}assets/brand/favicon.ico">
<script>/* colour scheme, as the hosted site: the header button cycles system -> light -> dark (kept in localStorage);
   ?scheme=default|slate forces one (screenshots) */
function cleoMode() {{ try {{ return localStorage.getItem("cleo-theme") || "auto"; }} catch (e) {{ return "auto"; }} }}
function cleoScheme(mode) {{
  var q = new URLSearchParams(location.search).get("scheme");
  if (q) return q;
  if (mode === "light") return "default";
  if (mode === "dark") return "slate";
  return (window.matchMedia && matchMedia("(prefers-color-scheme: dark)").matches) ? "slate" : "default";
}}
document.documentElement.setAttribute("data-scheme", cleoScheme(cleoMode()));
</script>
</head>
<body data-base="{rel}">
<script>document.body.setAttribute("data-md-color-scheme", document.documentElement.getAttribute("data-scheme"));</script>
<header class="topbar">
  <a class="brand md-header__button md-logo" href="{rel}index.html"><img src="{rel}assets/brand/cleo_docs_header_light.svg" alt="Cleo"></a>
  <span class="preview-tag">offline preview</span>
  <button id="theme-toggle" class="theme-toggle" type="button" title="Colour scheme" aria-label="Colour scheme"></button>
  <div class="search"><input id="search-input" type="search" placeholder="Search the docs" autocomplete="off"
       aria-label="Search"><div id="search-results" class="search-results" hidden></div></div>
</header>
<div class="layout">
  <nav class="sidebar" aria-label="Site">{nav}</nav>
  <main class="content">
    <article class="md-typeset">{body}</article>
    <footer class="pager">{prev}{next}</footer>
  </main>
  <aside class="toc" aria-label="On this page"><div class="toc-title">On this page</div>{toc}</aside>
</div>
<script>
(function () {{
  var order = ["auto", "light", "dark"], label = {{auto: "\u25D0 System", light: "\u2600 Light", dark: "\u263E Dark"}};
  var b = document.getElementById("theme-toggle");
  function apply(mode) {{
    document.body.setAttribute("data-md-color-scheme", cleoScheme(mode));
    b.textContent = label[mode];
    b.title = "Colour scheme: " + mode + " (click to change)";
  }}
  apply(cleoMode());
  b.addEventListener("click", function () {{
    var next = order[(order.indexOf(cleoMode()) + 1) % order.length];
    try {{ localStorage.setItem("cleo-theme", next); }} catch (e) {{}}
    apply(next);
  }});
  if (window.matchMedia) matchMedia("(prefers-color-scheme: dark)").addEventListener("change", function () {{ apply(cleoMode()); }});
}})();
</script>
<script src="{rel}assets/javascripts/downloads.js"></script>
<script src="{rel}assets/preview/search_index.js"></script>
<script src="{rel}assets/preview/search.js"></script>
</body>
</html>
"""

CSS = r"""
:root { --fg:#141416; --muted:#4A4A4F; --line:#E6DFCF; --accent:#8A5A00; --accent2:#FFAD29; --bg:#FDFBF7; --code:#F4EFE3;
  --top:#F7F3EA; --topfg:#141416; --hover:#F7F3EA; }
body[data-md-color-scheme="slate"] { --fg:#F7F3EA; --muted:#CFC9BC; --line:#2C2C30; --accent:#FFAD29; --bg:#141416; --code:#1E1E22;
  --top:#1C1C1F; --topfg:#F7F3EA; --hover:#26262A; }
body[data-md-color-scheme="slate"] .brand img { content: url("../brand/cleo_docs_header_dark.svg"); }
* { box-sizing: border-box; }
html { scroll-padding-top: 4.5rem; }
body { margin:0; font: 16px/1.6 "Inter", Arial, Helvetica, sans-serif; color:var(--fg); background:var(--bg); }
article h1, article h2 { font-family: "Tenor Sans", "Inter", Arial, sans-serif; font-weight: 400; letter-spacing: .02em; }
a { color: var(--accent); text-decoration: none; } a:hover { text-decoration: underline; }
.topbar { position: sticky; top:0; z-index:10; display:flex; align-items:center; gap:1rem; height:3.5rem; padding:0 1.25rem;
  background: var(--top); color:var(--topfg); box-shadow: 0 1px 0 rgba(20,20,22,.08); }
.brand { display:flex; align-items:center; }
.brand img { height:1.8rem; width:auto; }
.theme-toggle { font: inherit; font-size:.8rem; color:var(--topfg); background:transparent; border:1px solid var(--line);
  border-radius:1rem; padding:.15rem .7rem; cursor:pointer; } .theme-toggle:hover { border-color: var(--accent2); }
.preview-tag { font-size:.75rem; background:rgba(255,173,41,.25); padding:.1rem .5rem; border-radius:1rem; }
.search { margin-left:auto; position:relative; width: min(28rem, 45vw); }
.topbar .cleo-pdf { margin-left:auto; } .topbar .cleo-pdf + .search { margin-left:.4rem; }
.search input { width:100%; padding:.45rem .75rem; border-radius:4px; border:0; font-size:.95rem; }
.search-results { position:absolute; right:0; top:2.6rem; width: min(40rem, 90vw); max-height:70vh; overflow:auto; background:var(--bg);
  color:var(--fg); border:1px solid var(--line); border-radius:6px; box-shadow:0 6px 24px rgba(0,0,0,.2); }
.search-results a { display:block; padding:.55rem .8rem; border-bottom:1px solid var(--line); color:var(--fg); }
.search-results a:hover, .search-results a.sel { background:var(--hover); text-decoration:none; }
.search-results .r-title { font-weight:600; color:var(--accent); } .search-results .r-page { color:var(--muted); font-size:.8rem; }
.search-results .r-snip { font-size:.85rem; color:var(--muted); } .search-results mark { background:#fff3a8; }
.search-results .none { padding:.8rem; color:var(--muted); }
.layout { display:grid; grid-template-columns: 16rem minmax(0, 1fr) 15rem; gap: 0; max-width: 92rem; margin: 0 auto; }
.sidebar, .toc { position: sticky; top:3.5rem; align-self:start; max-height: calc(100vh - 3.5rem); overflow:auto; padding:1.25rem 1rem; font-size:.9rem; }
.sidebar ul, .toc ul { list-style:none; margin:0; padding:0; } .sidebar ul ul, .toc ul ul { padding-left:.9rem; }
.sidebar li { margin:.15rem 0; } .sidebar a { color:var(--fg); display:block; padding:.1rem .4rem; border-radius:4px; }
.sidebar a.active { color:var(--accent); font-weight:600; background:var(--hover); }
.sidebar li.section > span { display:block; margin-top:.8rem; font-weight:700; font-size:.78rem; text-transform:uppercase; letter-spacing:.04em; color:var(--muted); }
.sidebar li.section li.section > span { text-transform:none; letter-spacing:0; font-size:.86rem; color:var(--fg); margin-top:.55rem; }
.sidebar li.section li.section > ul { margin-left:.15rem; padding-left:.6rem; border-left:1px solid var(--line); }
.toc { border-left:1px solid var(--line); } .toc-title { font-weight:700; font-size:.78rem; text-transform:uppercase; color:var(--muted); margin-bottom:.4rem; }
.toc a { color:var(--muted); display:block; padding:.08rem 0; } .toc a:hover { color:var(--accent); }
.content { padding: 1.5rem 2.25rem 3rem; min-width:0; }
article h1 { font-size:2rem; margin-top:.2rem; } article h2 { margin-top:2.2rem; padding-bottom:.25rem; border-bottom:1px solid var(--line); }
article h3 { margin-top:1.6rem; }
.headerlink { visibility:hidden; margin-left:.3rem; color:var(--muted); } h1:hover .headerlink, h2:hover .headerlink, h3:hover .headerlink, h4:hover .headerlink { visibility:visible; }
code { font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; font-size:.86em; background:var(--code); padding:.1em .35em; border-radius:4px; }
pre { background:var(--code); border:1px solid var(--line); border-radius:6px; padding:.8rem 1rem; overflow:auto; line-height:1.45; }
pre code { background:none; padding:0; font-size:.85rem; }
.highlight { margin: 1rem 0; } .highlight pre { margin:0; }
table { border-collapse: collapse; display:block; overflow:auto; margin:1rem 0; font-size:.9rem; }
th, td { border:1px solid var(--line); padding:.35rem .6rem; vertical-align:top; text-align:left; }
th { background:var(--code); } tr:nth-child(even) td { background:transparent; }
.admonition { border-left: 4px solid var(--accent2); background:var(--code); border-radius:4px; padding:.2rem 1rem; margin:1rem 0; }
.admonition.tip { border-color: var(--accent2); background:#eef8f6; } .admonition.warning { border-color:#e69500; background:#fff7e6; }
.admonition-title { font-weight:700; margin:.5rem 0 .2rem; }
.offline-box { border:1px dashed #9aa5ce; background:#f7f8fd; border-radius:6px; margin:1rem 0; }
.offline-box pre { border:0; background:none; margin:0; }
.offline-note { font-size:.78rem; font-weight:600; color:#3f51b5; padding:.35rem .8rem; border-bottom:1px dashed #9aa5ce; background:var(--hover); border-radius:6px 6px 0 0; }
.offline-math pre { font-size:.85rem; }
.offline-inline-math { background:var(--hover); color:#283593; }
.pager { display:flex; justify-content:space-between; gap:1rem; margin-top:3rem; padding-top:1rem; border-top:1px solid var(--line); }
.pager a { display:block; padding:.6rem .9rem; border:1px solid var(--line); border-radius:6px; max-width:48%; }
.pager .lbl { display:block; font-size:.75rem; color:var(--muted); } .pager .next { margin-left:auto; text-align:right; }
img { max-width:100%; }
@media (max-width: 1100px) { .layout { grid-template-columns: 14rem minmax(0,1fr); } .toc { display:none; } }
@media (max-width: 760px) { .layout { display:block; } .sidebar { position:static; max-height:none; border-bottom:1px solid var(--line); }
  .content { padding: 1rem; } .preview-tag { display:none; } .search { width: 38vw; } .topbar { gap:.5rem; padding:0 .6rem; } }
article { overflow-wrap: anywhere; } article img { max-width: 100%; height: auto; }
"""

SEARCH_JS = r"""
(function () {
  var base = document.body.getAttribute("data-base") || "";
  var idx = window.SEARCH_INDEX || [];
  var input = document.getElementById("search-input"), box = document.getElementById("search-results");
  if (!input || !box) return;
  function esc(s) { return s.replace(/[&<>"]/g, function (c) { return {"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;"}[c]; }); }
  function terms(q) { return q.toLowerCase().split(/\s+/).filter(function (t) { return t.length > 0; }); }
  function score(e, ts) {
    var t = e.title.toLowerCase(), x = e.text.toLowerCase(), s = 0;
    for (var i = 0; i < ts.length; i++) {
      var inT = t.indexOf(ts[i]) >= 0, inX = x.indexOf(ts[i]) >= 0;
      if (!inT && !inX) return 0;
      s += (inT ? 10 : 0) + (inX ? 1 + Math.min(5, x.split(ts[i]).length - 1) * 0.2 : 0);
    }
    return s;
  }
  function snippet(text, ts) {
    var lo = text.toLowerCase(), p = lo.indexOf(ts[0]); if (p < 0) p = 0;
    var a = Math.max(0, p - 60), s = (a > 0 ? "... " : "") + text.substr(a, 180) + (a + 180 < text.length ? " ..." : "");
    s = esc(s);
    ts.forEach(function (t) { if (t.length > 1) s = s.replace(new RegExp("(" + t.replace(/[.*+?^${}()|[\]\\]/g, "\\$&") + ")", "ig"), "<mark>$1</mark>"); });
    return s;
  }
  var sel = -1;
  function render() {
    var ts = terms(input.value); sel = -1;
    if (!ts.length) { box.hidden = true; box.innerHTML = ""; return; }
    var res = [];
    idx.forEach(function (e) { var s = score(e, ts); if (s > 0) res.push([s, e]); });
    res.sort(function (a, b) { return b[0] - a[0]; });
    if (!res.length) { box.innerHTML = '<div class="none">No results for "' + esc(input.value) + '"</div>'; box.hidden = false; return; }
    box.innerHTML = res.slice(0, 30).map(function (r) {
      var e = r[1];
      return '<a href="' + base + e.url + '"><div class="r-title">' + esc(e.title) + '</div><div class="r-page">' + esc(e.page) +
             '</div><div class="r-snip">' + snippet(e.text, ts) + '</div></a>';
    }).join("");
    box.hidden = false;
  }
  input.addEventListener("input", render);
  var q = new URLSearchParams(window.location.search).get("q");   // index.html?q=fusion opens with results
  if (q) { input.value = q; render(); }
  input.addEventListener("keydown", function (ev) {
    var items = box.querySelectorAll("a"); if (!items.length) return;
    if (ev.key === "ArrowDown" || ev.key === "ArrowUp") {
      ev.preventDefault(); sel = (sel + (ev.key === "ArrowDown" ? 1 : -1) + items.length) % items.length;
      items.forEach(function (a, i) { a.classList.toggle("sel", i === sel); }); items[sel].scrollIntoView({block: "nearest"});
    } else if (ev.key === "Enter") { window.location.href = items[Math.max(sel, 0)].getAttribute("href"); }
    else if (ev.key === "Escape") { box.hidden = true; }
  });
  document.addEventListener("click", function (ev) { if (!box.contains(ev.target) && ev.target !== input) box.hidden = true; });
  document.addEventListener("keydown", function (ev) { if (ev.key === "/" && document.activeElement !== input) { ev.preventDefault(); input.focus(); } });
})();
"""


# ── link checking ─────────────────────────────────────────────────────────────────────────────────────────────────
ID_ATTR = re.compile(r'\bid="([^"]+)"')


def check_links(out_dir):
    ids, problems, external = {}, [], set()
    pages = []
    for d, _, files in os.walk(out_dir):
        for f in files:
            if f.endswith(".html"):
                p = os.path.join(d, f)
                pages.append(p)
                with open(p, encoding="utf-8") as fh:
                    ids[os.path.normpath(p)] = set(ID_ATTR.findall(fh.read()))
    n_links = 0
    for p in pages:
        with open(p, encoding="utf-8") as fh:
            text = fh.read()
        text = re.sub(r"<script.*?</script>", "", text, flags=re.S)
        for m in HREF.finditer(text):
            url = html.unescape(m.group("url"))
            if re.match(r"^[a-z][a-z0-9+.-]*:", url):
                external.add(url)
                continue
            n_links += 1
            path, _, frag = url.partition("#")
            target = os.path.normpath(os.path.join(os.path.dirname(p), path)) if path else os.path.normpath(p)
            rel = os.path.relpath(p, out_dir)
            if not os.path.abspath(target).startswith(os.path.abspath(out_dir) + os.sep):
                problems.append(f"{rel}: link leaves the site: {url}")
            elif not os.path.exists(target):
                problems.append(f"{rel}: missing target: {url}")
            elif frag and target.endswith(".html") and frag not in ids.get(target, set()):
                problems.append(f"{rel}: missing anchor: {url}")
    return n_links, problems, sorted(external)


HOSTED_DOWNLOADS = "https://functionalgenecontrol.github.io/Cleo/downloads/"


def stage_pdf(args, out_dir):
    """Copy the PDF manual named in assets/javascripts/downloads.js into <out>/downloads/ (building it with
    tools/build_pdf.py --no-zip if it is missing). Returns its file name, or None when there is no PDF."""
    js = open(os.path.join(ROOT, "docs", "assets", "javascripts", "downloads.js")).read()
    m = re.search(r'"downloads/(Cleo_v[^"]+_manual\.pdf)"', js)
    if not m:
        return None
    name = m.group(1)
    src = os.path.join(os.path.abspath(args.downloads), name)
    if not os.path.isfile(src) and not args.no_pdf:
        print(f"preview: building {src} (tools/build_pdf.py --no-zip) ...")
        r = subprocess.run([sys.executable, os.path.join(ROOT, "tools", "build_pdf.py"), "--no-zip",
                            "--out", os.path.dirname(src)], capture_output=True, text=True)
        if r.returncode:
            print(f"preview: WARNING the PDF could not be built:\n{(r.stdout + r.stderr)[-800:]}")
    if not os.path.isfile(src):
        return None if args.no_pdf else name      # name returned: the missing file is reported as a problem
    os.makedirs(os.path.join(out_dir, "downloads"), exist_ok=True)
    shutil.copy2(src, os.path.join(out_dir, "downloads", name))
    return name


# ── main ──────────────────────────────────────────────────────────────────────────────────────────────────────────
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default=os.path.join(ROOT, "site_preview"), help="output folder (default site_preview/)")
    ap.add_argument("--downloads", default=os.path.join(ROOT, "dist", "downloads"),
                    help="folder with the PDF manual (tools/build_pdf.py); copied into <out>/downloads/ so the PDF "
                         "button and the Downloads page work offline. Built there first if missing.")
    ap.add_argument("--no-pdf", action="store_true", help="do not build a missing PDF (the PDF links then stay hosted)")
    args = ap.parse_args()
    out_dir = os.path.abspath(args.out)

    cfg = read_config()
    docs_dir = os.path.join(ROOT, cfg.get("docs_dir", "docs"))
    site = cfg.get("site_name", "Docs")
    excl = [l.strip() for l in (cfg.get("exclude_docs") or "").splitlines() if l.strip()]
    snip_cfg = {}
    for ext in cfg.get("markdown_extensions", []):
        if isinstance(ext, dict) and "pymdownx.snippets" in ext:
            snip_cfg = ext["pymdownx.snippets"] or {}
    base_paths = snip_cfg.get("base_path", ["."])
    base_paths = [base_paths] if isinstance(base_paths, str) else base_paths

    problems = []
    nav = cfg["nav"]
    flat = flatten_nav(nav)
    nav_paths = [p for _, p, _ in flat]
    for t, p, _ in flat:
        if not os.path.isfile(os.path.join(docs_dir, p)):
            problems.append(f"nav entry '{t}' -> {p}: file not found in {cfg.get('docs_dir', 'docs')}/")
    dup = {p for p in nav_paths if nav_paths.count(p) > 1}
    for p in sorted(dup):
        problems.append(f"nav lists {p} more than once")

    pages = []
    for d, _, files in os.walk(docs_dir):
        for f in files:
            rel = os.path.relpath(os.path.join(d, f), docs_dir).replace(os.sep, "/")
            if f.endswith(".md") and not any(fnmatch(rel, e) for e in excl):
                pages.append(rel)
    for p in sorted(set(pages) - set(nav_paths)):
        problems.append(f"page not in the nav of mkdocs.yml: {p}")

    if os.path.isdir(out_dir):
        shutil.rmtree(out_dir)
    os.makedirs(os.path.join(out_dir, "assets", "preview"))
    pdf_name = stage_pdf(args, out_dir)
    for d, _, files in os.walk(docs_dir):        # static files (images etc.) as MkDocs copies them
        for f in files:
            src = os.path.join(d, f)
            rel = os.path.relpath(src, docs_dir).replace(os.sep, "/")
            if f.endswith(".md") or any(fnmatch(rel, e) for e in excl):
                continue
            dst = os.path.join(out_dir, rel)
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            shutil.copy2(src, dst)

    titles = {p: t for t, p, _ in flat}
    order = [p for p in nav_paths if p in pages]
    search = []
    for page in sorted(pages, key=lambda p: order.index(p) if p in order else len(order)):
        with open(os.path.join(docs_dir, page), encoding="utf-8") as fh:
            text = fh.read()
        text = fill_snippets(text, base_paths, problems, page)
        text = re.sub(r"<!--.*?-->\n?", "", text, flags=re.S)     # source comments stay in the .md (mkdocs: tools/mkdocs_hooks.py)
        tok = Tokens()
        text = protect(text, tok)
        ext_cfg = {"toc": {"permalink": True, "toc_depth": 3}}
        exts = ["tables", "fenced_code", "toc", "attr_list", "admonition", "md_in_html", "def_list", "footnotes"]
        if HAVE_PYGMENTS:
            exts.append("codehilite")
            ext_cfg["codehilite"] = {"guess_lang": False, "css_class": "highlight"}
        md = markdown.Markdown(extensions=exts, extension_configs=ext_cfg)
        body = md.convert(text)
        body = tok.restore(body)
        body = rewrite_links(body)
        depth = page.count("/")
        rel = "../" * depth
        url = page[:-3] + ".html"
        title = titles.get(page) or (md.toc_tokens[0]["name"] if md.toc_tokens else page)
        i = order.index(page) if page in order else -1
        prev = nxt = ""
        if i > 0:
            pp = order[i - 1]
            prev = f'<a class="prev" href="{rel}{pp[:-3]}.html"><span class="lbl">Previous</span>{html.escape(titles[pp])}</a>'
        if 0 <= i < len(order) - 1:
            np_ = order[i + 1]
            nxt = f'<a class="next" href="{rel}{np_[:-3]}.html"><span class="lbl">Next</span>{html.escape(titles[np_])}</a>'
        page_html = PAGE.format(title=html.escape(title), site=html.escape(site), rel=rel, nav=nav_html(nav, page, rel),
                                body=body, toc=toc_html(md.toc_tokens), prev=prev, next=nxt)
        if pdf_name:   # the Downloads page links the hosted PDF; offline it is the copy in downloads/
            page_html = page_html.replace(HOSTED_DOWNLOADS + pdf_name, f"{rel}downloads/{pdf_name}")
        dst = os.path.join(out_dir, url)
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        with open(dst, "w", encoding="utf-8") as fh:
            fh.write(page_html)
        search.extend(sections_for_search(body, title, url))

    css = CSS
    if HAVE_PYGMENTS:
        css += "\n" + HtmlFormatter(style="friendly").get_style_defs(".highlight")
        # dark scheme: a warm high-contrast theme (the hosted site sets the same idea through --md-code-hl-* in extra.css)
        css += "\n" + HtmlFormatter(style="github-dark").get_style_defs('body[data-md-color-scheme="slate"] .highlight')
        css += "\n.highlight { background: var(--code); }\n"
    with open(os.path.join(out_dir, "assets", "preview", "preview.css"), "w") as fh:
        fh.write(css)
    with open(os.path.join(out_dir, "assets", "preview", "search.js"), "w") as fh:
        fh.write(SEARCH_JS)
    with open(os.path.join(out_dir, "assets", "preview", "search_index.js"), "w") as fh:
        fh.write("window.SEARCH_INDEX = " + json.dumps(search, ensure_ascii=False) + ";\n")

    n_links, link_problems, external = check_links(out_dir)
    problems += link_problems
    if pdf_name and not os.path.isfile(os.path.join(out_dir, "downloads", pdf_name)):
        problems.append(f"downloads/{pdf_name} (PDF button) is missing in the preview")
    print(f"preview: {len(pages)} pages, {len(search)} search entries -> {os.path.join(out_dir, 'index.html')}")
    print(f"nav: {len(flat)} entries; internal links checked: {n_links}; external links (not checked): {len(external)}")
    if problems:
        print(f"PROBLEMS ({len(problems)}):")
        for p in problems:
            print("  " + p)
        return 1
    print("OK: every nav entry exists, every page is in the nav, every internal link and anchor resolves")
    return 0


if __name__ == "__main__":
    sys.exit(main())
