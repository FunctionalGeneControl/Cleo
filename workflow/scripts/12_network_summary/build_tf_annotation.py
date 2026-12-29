#!/usr/bin/env python3
"""Build Cleo's TF annotation table (run ONCE by maintainers, online; the result is versioned and hosted on Zenodo).

The pipeline never calls this: rule ns_annotate_tfs (module 12) only JOINS the finished table to the network TFs (offline),
so a run is reproducible and doesn't depend on UniProt being reachable or unchanged.

Sources
  * Lambert SA et al. (2018) The Human Transcription Factors. Cell 172:650-665.
    humantfs.ccbr.utoronto.ca, DatabaseExtract_v_1.01.csv: which genes are TFs ("Is TF?") and their
    DNA-binding-domain (DBD) family = the TF family used by Cleo.
  * UniProtKB REST API (rest.uniprot.org), reviewed human entries: accession, protein name, function,
    sequence-similarity family text, GO biological process / molecular function, disease involvement, DNA-binding
    features. Licence CC BY 4.0. Queried in batches with a pause between requests (UniProt usage guidance).

Usage
  python build_tf_annotation.py --out cleo_tf_annotation.tsv [--genes extra_genes.txt] [--lambert path_or_url]
Output: TSV (one row per gene) + <out>.provenance.yaml (UniProt release + date, Lambert version, build date, counts).
Only the Python standard library is used.
"""
import argparse, csv, datetime, io, sys, time, urllib.parse, urllib.request

LAMBERT_URL = "https://humantfs.ccbr.utoronto.ca/download/v_1.01/DatabaseExtract_v_1.01.csv"
UNIPROT = "https://rest.uniprot.org/uniprotkb/search"
FIELDS = "accession,gene_primary,gene_synonym,protein_name,cc_function,cc_similarity,go_p,go_f,cc_disease,ft_dna_bind"
UA = {"User-Agent": "Cleo-TF-annotation-builder (FunctionalGeneControl/Cleo)"}


def fetch(url, retries=4):
    for i in range(retries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read().decode("utf-8"), dict(r.headers)
        except Exception as e:  # network hiccup: retry with back-off, then FAIL (no silent partial table)
            if i == retries - 1:
                sys.exit(f"[CLEO] ERROR: could not fetch {url[:120]}... after {retries} tries: {e}")
            time.sleep(5 * (i + 1))


def read_lambert(src):
    text = open(src).read() if not src.startswith("http") else fetch(src)[0]
    rows = list(csv.DictReader(io.StringIO(text)))
    out = {}
    for r in rows:
        g = r["HGNC symbol"].strip()
        if g:
            out[g] = {"is_tf_lambert": r["Is TF?"].strip(), "dbd_family_lambert": r["DBD"].strip(),
                      "tf_assessment_lambert": r["TF assessment"].strip(), "binding_mode_lambert": r["Binding mode"].strip(),
                      "ensembl_id": r["Ensembl ID"].strip()}
    return out


def query_uniprot(genes, batch=40, pause=1.0):
    res, release, rel_date = {}, None, None
    for i in range(0, len(genes), batch):
        chunk = genes[i:i + batch]
        q = "(" + " OR ".join(f"(gene_exact:{g})" for g in chunk) + ") AND (organism_id:9606) AND (reviewed:true)"
        url = f"{UNIPROT}?{urllib.parse.urlencode({'query': q, 'fields': FIELDS, 'format': 'tsv', 'size': 500})}"
        text, hdr = fetch(url)
        release = hdr.get("X-UniProt-Release", hdr.get("x-uniprot-release", release))
        rel_date = hdr.get("X-UniProt-Release-Date", hdr.get("x-uniprot-release-date", rel_date))
        for r in csv.DictReader(io.StringIO(text), delimiter="\t"):
            g = r["Gene Names (primary)"].strip()
            if g in chunk:                      # exact primary-symbol match only (synonyms can hit other genes)
                res.setdefault(g, []).append(r)
        print(f"  UniProt batch {i // batch + 1}/{(len(genes) + batch - 1) // batch}: {len(chunk)} genes", file=sys.stderr)
        time.sleep(pause)
    return res, release, rel_date


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--lambert", default=LAMBERT_URL)
    ap.add_argument("--genes", help="optional extra gene symbols (one per line) to annotate, e.g. a dataset's selected TFs")
    ap.add_argument("--all-lambert-tfs", action="store_true", help="annotate every Lambert 'Is TF? = Yes' gene (default if --genes not given)")
    a = ap.parse_args()
    lam = read_lambert(a.lambert)
    genes = sorted(g for g, v in lam.items() if v["is_tf_lambert"] == "Yes") if (a.all_lambert_tfs or not a.genes) else []
    if a.genes:
        genes = sorted(set(genes) | {l.strip() for l in open(a.genes) if l.strip()})
    print(f"[CLEO] annotating {len(genes)} genes", file=sys.stderr)
    up, release, rel_date = query_uniprot(genes)
    cols = ["gene", "is_tf_lambert", "dbd_family_lambert", "tf_assessment_lambert", "binding_mode_lambert", "ensembl_id",
            "uniprot_accession", "protein_name", "uniprot_family", "function", "go_biological_process",
            "go_molecular_function", "disease", "dna_binding_feature", "n_uniprot_entries"]
    n_missing_up = 0
    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for g in genes:
            L = lam.get(g, {}); U = up.get(g, [])
            if not U:
                n_missing_up += 1
            first = U[0] if U else {}
            j = lambda k: " | ".join(dict.fromkeys(u.get(k, "").strip() for u in U if u.get(k, "").strip()))
            w.writerow([g, L.get("is_tf_lambert", "not_in_Lambert2018"), L.get("dbd_family_lambert", ""), L.get("tf_assessment_lambert", ""),
                        L.get("binding_mode_lambert", ""), L.get("ensembl_id", ""), j("Entry"), first.get("Protein names", ""),
                        j("Sequence similarities"), j("Function [CC]"), j("Gene Ontology (biological process)"),
                        j("Gene Ontology (molecular function)"), j("Involvement in disease"), j("DNA binding"), len(U)])
    prov = (f"tool: build_tf_annotation.py\nbuild_date: {datetime.date.today().isoformat()}\nuniprot_release: {release}\n"
            f"uniprot_release_date: {rel_date}\nuniprot_query: reviewed human entries, exact primary gene symbol\n"
            f"lambert2018_source: {a.lambert}\nlambert2018_version: v_1.01\nn_genes: {len(genes)}\n"
            f"n_without_uniprot_match: {n_missing_up}\nlicences: UniProt CC BY 4.0; Lambert 2018 (Cell) supplementary data - cite the paper\n")
    open(a.out + ".provenance.yaml", "w").write(prov)
    print(f"[CLEO] wrote {a.out} ({len(genes)} genes; {n_missing_up} without a reviewed UniProt match) | UniProt {release}", file=sys.stderr)


if __name__ == "__main__":
    main()
