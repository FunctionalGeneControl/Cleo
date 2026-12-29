"""Network modules (communities) of a called network: the pure functions of module 12's community step.

Used by communities.py (the rule scripts ns_communities / ns_var_communities / ns_match_modules / ns_collect_communities)
and by tests/network_summary/test_communities.py. No Snakemake object here.

METHOD = the network-drawing prototype's community method (communities() + _graph(); ported EXACTLY, checked node for
node on the GM-CSF networks):
  * graph: every called edge, weight |pcor|; nodes inserted in the order of the edges sorted by (node_1, node_2);
  * connected pieces (components) sorted by (-size, first node name); each piece's nodes sorted by name;
  * a piece smaller than min_size (6) nodes gets NO module (-1); a piece of min_size .. 2 x min_size - 1 nodes is ONE
    module; a bigger piece is split by Leiden (leidenalg RBConfigurationVertexPartition = modularity with a resolution,
    weights |pcor|, n_iterations -1 = until no change, the given seed), then every community smaller than min_size
    joins the community it shares the most edges with (the smallest first; ties: lowest community id);
  * modules are numbered by size (largest = M1; ties: first node name) over the whole network;
  * a module's NAME is its top-PageRank TF or gene (module 05 pagerank.tsv; ties: name); only an enhancer-only module is
    named by its top-PageRank enhancer.
"""
import numpy as np

CLASSES = ("direct_regulatory", "indirect_regulatory", "conditional_coaccessibility")
TYPES = ("TF", "HVG", "Enhancer")
# 6 pair types -> 3 edge classes (module 05 perm_lib.R edge_type6 / edge_class_of; module 12 ns_lib.R NS_CLASS_OF)
_SHORT = {"TF": "TF", "HVG": "gene", "Enhancer": "enh"}
_RANK = {"enh": 1, "TF": 2, "gene": 3}
CLASS_OF = {"enh-gene": "direct_regulatory", "enh-TF": "direct_regulatory", "enh-enh": "conditional_coaccessibility",
            "TF-gene": "indirect_regulatory", "gene-gene": "indirect_regulatory", "TF-TF": "indirect_regulatory"}


def edge_type6(t1, t2):
    a, b = _SHORT[t1], _SHORT[t2]
    if _RANK[a] > _RANK[b]:
        a, b = b, a
    return f"{a}-{b}"


# ── graph and partition (the prototype, exactly) ─────────────────────────────────────────────────────────────────────
def build_graph(ed):
    """networkx graph of a called-edge table (columns node_1, node_2, type_1, type_2, pcor): = fig_networks._graph()."""
    import networkx as nx
    G = nx.Graph()
    for r in ed.sort_values(["node_1", "node_2"]).itertuples():
        G.add_node(r.node_1, t=r.type_1)
        G.add_node(r.node_2, t=r.type_2)
        G.add_edge(r.node_1, r.node_2, w=float(r.pcor))
    return G


def components(G):
    """Connected pieces, each sorted by name, sorted by (-size, first name) (= fig_netdraw.layout())."""
    import networkx as nx
    return sorted((sorted(c) for c in nx.connected_components(G)), key=lambda c: (-len(c), c[0]))


def _piece_graph(G, c):
    """igraph of one piece (= the prototype: edge list sorted on local indices, weights |pcor|)."""
    import igraph as ig
    idx = {v: k for k, v in enumerate(c)}
    el = sorted((idx[a], idx[b]) for a, b in G.subgraph(c).edges())
    g = ig.Graph(n=len(c), edges=el)
    g.es["w"] = [abs(G.edges[c[a], c[b]]["w"]) for a, b in el]
    return g, el


def _merge_small(memb, el, min_size):
    """Communities smaller than min_size join the one they share the most edges with (= the prototype's loop)."""
    while True:
        sizes = np.bincount(memb)
        small = [m for m in range(len(sizes)) if 0 < sizes[m] < min_size]
        if not small or int((sizes > 0).sum()) == 1:
            break
        m = min(small, key=lambda m: (sizes[m], m))
        links = {}
        for a, b in el:
            for x, y in ((a, b), (b, a)):
                if memb[x] == m and memb[y] != m:
                    links[memb[y]] = links.get(memb[y], 0) + 1
        if not links:
            break
        tgt = max(sorted(links), key=lambda k: links[k])
        memb = [tgt if x == m else x for x in memb]
    return memb


def partition(G, comps, min_size, resolution, seed, pieces=None):
    """{node: module index 0, 1, ... (by size) or -1}: = fig_netdraw.communities(G, comps, st, seed) with
    st = {module_min_nodes: min_size, leiden_resolution: resolution}. pieces: cached _piece_graph() per piece (speed)."""
    import leidenalg as la
    groups = []
    for k, c in enumerate(comps):
        if len(c) < min_size:
            continue
        if len(c) < 2 * min_size:
            groups.append(list(c))
            continue
        g, el = pieces[k] if pieces is not None else _piece_graph(G, c)
        part = la.find_partition(g, la.RBConfigurationVertexPartition, weights="w", seed=int(seed),
                                 resolution_parameter=float(resolution), n_iterations=-1)
        memb = _merge_small(list(part.membership), el, min_size)
        gg = {}
        for v, m in zip(c, memb):
            gg.setdefault(m, []).append(v)
        groups += list(gg.values())
    groups = sorted((sorted(g) for g in groups), key=lambda g: (-len(g), g[0]))
    out = {v: -1 for v in G}
    for k, g in enumerate(groups):
        for v in g:
            out[v] = k
    return out


def piece_cache(G, comps, min_size):
    return {k: _piece_graph(G, c) for k, c in enumerate(comps) if len(c) >= 2 * min_size}


def module_names(G, mod, pr):
    """[(module id "M1", name, [nodes sorted])] in module order; name = top-PageRank TF / gene (enhancer-only module:
    top enhancer); = fig_netdraw.draw() 'modules'."""
    nodes = sorted(G)
    out = []
    for m in sorted(set(mod.values()) - {-1}):
        vs = [v for v in nodes if mod[v] == m]
        cand = sorted([v for v in vs if G.nodes[v]["t"] != "Enhancer"] or vs, key=lambda v: (-pr.get(v, 0.0), v))
        out.append((f"M{len(out) + 1}", cand[0], vs))
    return out


def stable_name(G, vs, pr, node_st, min_stability):
    """Display name of a module: the top-PageRank TF / gene (enhancer-only module: any member) whose
    node_stability >= min_stability; none reaches it -> the top-PageRank node itself (flagged). Naming never changes
    membership. Returns (name, top-PageRank node, name reaches min_stability)."""
    cand = sorted([v for v in vs if G.nodes[v]["t"] != "Enhancer"] or vs, key=lambda v: (-pr.get(v, 0.0), v))
    for v in cand:
        x = node_st.get(v, float("nan"))
        if x == x and x >= min_stability:
            return v, cand[0], True
    return cand[0], cand[0], False


# ── stability ────────────────────────────────────────────────────────────────────────────────────────────────────────
def ari(a, b):
    """Adjusted Rand index of two labelings (Hubert & Arabie 1985; = sklearn adjusted_rand_score). 1.0 when both put every
    node in one cluster or both in singletons (no pair information)."""
    a = np.asarray(a)
    b = np.asarray(b)
    n = len(a)
    if n < 2:
        return 1.0
    _, ai = np.unique(a, return_inverse=True)
    _, bi = np.unique(b, return_inverse=True)
    ct = np.zeros((ai.max() + 1, bi.max() + 1))
    np.add.at(ct, (ai, bi), 1)
    c2 = lambda x: x * (x - 1) / 2.0  # noqa: E731
    s_ij = c2(ct).sum()
    s_a = c2(ct.sum(1)).sum()
    s_b = c2(ct.sum(0)).sum()
    exp = s_a * s_b / c2(n)
    mx = (s_a + s_b) / 2.0
    if mx == exp:
        return 1.0
    return float((s_ij - exp) / (mx - exp))


def stability(G, comps, ref, min_size, seeds, resolutions, pieces=None):
    """Re-run the whole partition (same rules) for every seed x resolution; the reference partition ref ({node: id}).
    On the ASSIGNED nodes (module != -1; the same nodes in every run: the piece-size rules do not depend on the seed):
      C[i, j]          = share of runs in which nodes i and j are in the same module (co-assignment)
      node_stability i = mean of C[i, j] over the OTHER members j of i's reference module
      module_stability = mean of C[i, j] over all pairs i < j of the module (= the mean node_stability of its members)
      ari per run      = adjusted Rand index of the run vs the reference partition (assigned nodes)
    Returns (node_stab {node: float}, module_stab {ref id: float}, runs [(seed, resolution, ari, n_modules)])."""
    nodes = sorted(v for v in G if ref[v] != -1)
    if not nodes:
        return {}, {}, []
    ix = {v: k for k, v in enumerate(nodes)}
    n = len(nodes)
    C = np.zeros((n, n))
    rlab = np.array([ref[v] for v in nodes])
    runs = []
    for r in resolutions:
        for s in seeds:
            m = partition(G, comps, min_size, r, s, pieces)
            lab = np.array([m[v] for v in nodes])
            oh = np.zeros((n, lab.max() + 1))
            oh[np.arange(n), lab] = 1.0
            C += oh @ oh.T
            runs.append((int(s), float(r), ari(rlab, lab), int(lab.max() + 1)))
    C /= len(runs)
    node_stab, mod_stab = {}, {}
    for m in sorted(set(rlab.tolist())):
        idx = np.flatnonzero(rlab == m)
        sub = C[np.ix_(idx, idx)]
        k = len(idx)
        for a, i in enumerate(idx):
            node_stab[nodes[i]] = float((sub[a].sum() - sub[a, a]) / (k - 1)) if k > 1 else float("nan")
        mod_stab[m] = float((sub.sum() - np.trace(sub)) / (k * (k - 1))) if k > 1 else float("nan")
    return node_stab, mod_stab, runs


# ── module importance ────────────────────────────────────────────────────────────────────────────────────────────────
def module_graph_pagerank(G, mod, n_modules, damping):
    """PageRank of the modules in the COLLAPSED module graph: one vertex per module, an undirected edge between two modules
    weighted by the sum of |pcor| of the called edges between them (edges inside a module and nodes without a module are
    left out). igraph PRPACK, damping = cleo.calling.pagerank_damping (module 05's PageRank). A module with no edge to
    another module gets the teleport-only score. Returns a list (module index order)."""
    import igraph as ig
    if n_modules == 0:
        return []
    w = {}
    for a, b, d in G.edges(data=True):
        x, y = mod[a], mod[b]
        if x == -1 or y == -1 or x == y:
            continue
        k = (min(x, y), max(x, y))
        w[k] = w.get(k, 0.0) + abs(d["w"])
    keys = sorted(w)
    g = ig.Graph(n=n_modules, edges=keys)
    if not keys:
        return [1.0 / n_modules] * n_modules
    return list(g.pagerank(directed=False, damping=float(damping), weights=[w[k] for k in keys], implementation="prpack"))


def spearman(x, y):
    """Spearman rank correlation (average ranks for ties); NaN with < 3 values or a constant vector."""
    from scipy.stats import spearmanr
    if len(x) < 3 or len(set(x)) < 2 or len(set(y)) < 2:
        return float("nan")
    return float(spearmanr(x, y).statistic)


# ── enhancers ────────────────────────────────────────────────────────────────────────────────────────────────────────
def parse_peak(pid):
    """(chr, start0, end) from a peak id chr<..>{_,-,:}<start0>{_,-}<end> (module 03 BED name: start0 = 0-based start of
    the half-open interval [start0, end)); None if the id has another form."""
    import re
    m = re.fullmatch(r"(chr[^_:\-]+)[_:\-](\d+)[_\-](\d+)", str(pid))
    if not m or int(m.group(3)) <= int(m.group(2)):
        return None
    return m.group(1), int(m.group(2)), int(m.group(3))


def peak_mid(start0, end):
    """1-based midpoint as module 05 select_lib.R computes it: GRanges(start0 + 1, end) resized to width 1, fix = center."""
    s = start0 + 1
    return s + (end - s) // 2


def nearest_tss(tss, chrom, pos):
    """Nearest transcript TSS with a gene symbol to the 1-based position pos on chrom: (gene, |distance| bp, TSS).
    tss = {chr: (sorted TSS positions np.array, genes in the same order)}. Ties (same distance; several transcripts /
    genes at one TSS, or one TSS each side): the alphabetically first gene. None if chrom has no TSS."""
    if chrom not in tss:
        return None
    p, gl = tss[chrom]
    i = int(np.searchsorted(p, pos))
    d = min(abs(int(p[j]) - pos) for j in (i - 1, i) if 0 <= j < len(p))
    hits = []
    for target in {pos - d, pos + d}:
        lo, hi = int(np.searchsorted(p, target, "left")), int(np.searchsorted(p, target, "right"))
        hits += [(gl[j], int(p[j])) for j in range(lo, hi)]
    g, t = min(hits)
    return g, d, t
