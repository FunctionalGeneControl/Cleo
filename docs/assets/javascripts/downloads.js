// "Download PDF" button in the header, next to the search box (the PDF is built by tools/build_pdf.py and published
// with the site under downloads/). The site root is found from this script's own URL, so the link works on the
// hosted site, in a local build and in the offline docs.
(function () {
  var PDF = "downloads/Cleo_v0.1.0_manual.pdf";
  var me = document.currentScript && document.currentScript.src;
  var root = me ? me.replace(/assets\/javascripts\/downloads\.js.*$/, "") : "";
  function add() {
    if (document.querySelector(".cleo-pdf")) return;
    var where = document.querySelector(".md-header__inner .md-search") || document.querySelector(".topbar .search");
    if (!where) return;
    var a = document.createElement("a");
    a.className = "cleo-pdf";
    a.href = root + PDF;
    a.title = "Download the whole manual as one PDF";
    a.setAttribute("aria-label", "Download the manual as PDF");
    a.innerHTML = '<svg viewBox="0 0 24 24" width="18" height="18" aria-hidden="true"><path fill="currentColor" ' +
      'd="M5 20h14v-2H5v2zm7-18v10.17l3.59-3.58L17 10l-5 5-5-5 1.41-1.41L11 12.17V2h1z"/></svg><span>PDF</span>';
    where.parentNode.insertBefore(a, where);
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", add); else add();
})();
