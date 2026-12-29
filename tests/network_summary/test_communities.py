"""Module 12 network modules (communities). SYNTHETIC data, except test_gmcsf_matches_prototype (the local
GM-CSF perm run of the noprior-null writer; skipped when its files are absent).

The prototype (branch netfig 616e2cb, workflow/scripts/13_figures/fig_netdraw.py communities() + fig_networks.py
_graph()) is copied VERBATIM below as the reference the port must equal."""
import gzip
import os

import numpy as np
import pandas as pd
import pytest

from comm_helpers import COMM, REPO, group_outputs, group_params, run_comm, write_tss
import sys
sys.path.insert(0, os.path.join(REPO, "workflow", "scripts", "12_network_summary"))
sys.path.insert(0, os.path.join(REPO, "workflow", "scripts", "common"))
import communities_lib as L  # noqa: E402
from communities import match_modules  # noqa: E402

CLEO_EMPTY = "# CLEO: this step ran; 0 rows passed (test: empty network, CLEO-W512)"


# ── the prototype, verbatim (netfig 616e2cb fig_netdraw.py:79-115, fig_networks.py:42-49) ───────────────────────────
def proto_graph(ed):
    import networkx as nx
    G = nx.Graph()
    for r in ed.sort_values(["node_1", "node_2"]).itertuples():
        G.add_node(r.node_1, t=r.type_1)
        G.add_node(r.node_2, t=r.type_2)
        G.add_edge(r.node_1, r.node_2, w=float(r.pcor), sign=int(r.sign), prior=bool(r.prior_pair))
    return G


def proto_communities(G, comps, st, seed):
    import igraph as ig
    import leidenalg as la
    groups = []
    for c in comps:
        if len(c) < st["module_min_nodes"]:
            continue
        if len(c) < 2 * st["module_min_nodes"]:
            groups.append(list(c))
            continue
        idx = {v: k for k, v in enumerate(c)}
        el = sorted((idx[a], idx[b]) for a, b in G.subgraph(c).edges())
        g = ig.Graph(n=len(c), edges=el)
        g.es["w"] = [abs(G.edges[c[a], c[b]]["w"]) for a, b in el]
        part = la.find_partition(g, la.RBConfigurationVertexPartition, weights="w", seed=int(seed),
                                 resolution_parameter=float(st["leiden_resolution"]), n_iterations=-1)
        memb = list(part.membership)
        while True:
            sizes = np.bincount(memb)
            small = [m for m in range(len(sizes)) if 0 < sizes[m] < st["module_min_nodes"]]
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


def proto_names(G, mod, pr):
    nodes = sorted(G)
    modules = []
    for m in sorted(set(mod.values()) - {-1}):
        vs = [v for v in nodes if mod[v] == m]
        cand = sorted([v for v in vs if G.nodes[v]["t"] != "Enhancer"] or vs, key=lambda v: (-pr.get(v, 0.0), v))
        modules.append((f"M{len(modules) + 1}", cand[0], vs))
    return {v: f"{m} {hub}" for m, hub, vs in modules for v in vs}


# ── synthetic networks ──────────────────────────────────────────────────────────────────────────────────────────────
def typ(v):
    return "Enhancer" if v.startswith("chr") else ("TF" if v.startswith("TF") else "HVG")


def edges_df(pairs, network="average"):
    rows = []
    for a, b, w in pairs:
        t1, t2 = typ(a), typ(b)
        et = L.edge_type6(t1, t2)
        rows.append(dict(network=network, node_1=a, node_2=b, type_1=t1, type_2=t2, edge_type=et, edge_class=L.CLASS_OF[et],
                         prior=False, pcor=w, q_perm=0.01, null_exp=0.0))
    return pd.DataFrame(rows)


def random_network(seed, n_nodes=60, n_edges=180, n_small=2):
    """Planted modules + noise + small separate pieces (sizes 3 and 8) so every piece-size rule is used."""
    rng = np.random.default_rng(seed)
    names = [f"TF{i}" if i % 7 == 0 else (f"chr1_{1000 * i}_{1000 * i + 500}" if i % 3 == 0 else f"G{i}") for i in range(n_nodes)]
    blk = rng.integers(0, 4, n_nodes)
    seen = set()
    pairs = []
    while len(pairs) < n_edges:
        a, b = rng.integers(0, n_nodes, 2)
        if a == b or (min(a, b), max(a, b)) in seen:
            continue
        if blk[a] != blk[b] and rng.random() < 0.8:
            continue
        seen.add((min(a, b), max(a, b)))
        pairs.append((names[a], names[b], float(rng.choice([-1, 1]) * rng.uniform(0.01, 0.08))))
    # keep the planted graph connected-ish via a path
    for i in range(n_nodes - 1):
        if (i, i + 1) not in seen:
            pairs.append((names[i], names[i + 1], 0.011))
    for k, size in enumerate((3, 8)[:n_small]):
        sm = [f"S{k}_{j}" for j in range(size)]
        pairs += [(sm[j], sm[j + 1], 0.05) for j in range(size - 1)]
    return edges_df(pairs)


def ring_of_cliques(k=3, size=8, bridge=0.001, w=0.05):
    """k cliques of `size` genes joined in a ring by one weak edge each: the modules are the cliques."""
    pairs = []
    for c in range(k):
        vs = [f"G{c}_{i}" for i in range(size)]
        pairs += [(vs[i], vs[j], w) for i in range(size) for j in range(i + 1, size)]
        pairs.append((f"G{c}_0", f"G{(c + 1) % k}_1", bridge))
    return edges_df(pairs)


def pagerank_table(ed, network="average"):
    nodes = sorted(set(ed.node_1) | set(ed.node_2))
    deg = pd.concat([ed.node_1, ed.node_2]).value_counts()
    pr = np.array([deg[v] for v in nodes], float)
    return pd.DataFrame(dict(network=network, node=nodes, node_type=[typ(v) for v in nodes], pagerank=pr / pr.sum(),
                             degree=[deg[v] for v in nodes], strength=1.0))


# ── 1. exact match with the prototype ───────────────────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("seed", [1, 2, 3, 4, 5])
def test_port_equals_prototype_synthetic(seed):
    ed = random_network(seed)
    pr = pagerank_table(ed)
    prd = dict(zip(pr.node, pr.pagerank))
    G = L.build_graph(ed)
    comps = L.components(G)
    mine = L.partition(G, comps, 6, 1.0, 42)
    Gp = proto_graph(ed.assign(sign=np.sign(ed.pcor).astype(int), prior_pair=False))
    ref = proto_communities(Gp, comps, {"module_min_nodes": 6, "leiden_resolution": 1.0}, 42)
    assert mine == ref
    assert -1 in mine.values() and len(set(mine.values())) > 3      # a piece < 6 nodes (no module) + several modules
    names = {v: f"{m} {h}" for m, h, vs in L.module_names(G, mine, prd) for v in vs}
    assert names == proto_names(Gp, ref, prd)


GM = os.environ.get("CLEO_GMCSF_PROTOTYPE_DIR", "")   # optional: folder of a local GM-CSF prototype run (test skipped when unset)


@pytest.mark.skipif(not os.path.exists(f"{GM}/netfig/out/cand_modules.tsv"), reason="local GM-CSF run not present")
@pytest.mark.parametrize("net,tsv", [("average", "cand_modules.tsv"), ("consensus", "range_consensus_modules.tsv")])
def test_gmcsf_matches_prototype(net, tsv):
    """The prototype drawing's TSV (module column per edge: 'M3 IL1B' inside a module, 'between' across) = the port's
    module + module_name for EVERY edge of the GM-CSF average (1,172 edges) and consensus (184)."""
    ed = pd.read_csv(f"{GM}/np/gm/t100b/called/{net}/called_edges.tsv.gz", sep="\t")
    pr = pd.read_csv(f"{GM}/np/gm/t100b/called/{net}/pagerank.tsv", sep="\t")
    G = L.build_graph(ed)
    mod = L.partition(G, L.components(G), 6, 1.0, 42)
    lab = {v: "" for v in G}
    lab.update({v: f"{m} {h}" for m, h, vs in L.module_names(G, mod, dict(zip(pr.node, pr.pagerank))) for v in vs})
    t = pd.read_csv(f"{GM}/netfig/out/{tsv}", sep="\t")
    col = [lab[a] if lab[a] == lab[b] else ("between" if lab[a] or lab[b] else "") for a, b in zip(t.node_1, t.node_2)]
    assert col == t.module.fillna("").tolist() and len(t) == G.number_of_edges()


# ── 2. stability maths ──────────────────────────────────────────────────────────────────────────────────────────────
def test_ari_known_values():
    assert L.ari([0, 0, 1, 1], [0, 0, 1, 1]) == 1.0
    assert L.ari([0, 0, 1, 1], [5, 5, 2, 2]) == 1.0                       # labels do not matter
    assert L.ari([0, 0, 1, 1], [0, 1, 0, 1]) == pytest.approx(-0.5)        # by hand: (0 - 4/6) / (2 - 4/6)
    sk = pytest.importorskip("sklearn.metrics")
    rng = np.random.default_rng(42)
    for _ in range(20):
        a, b = rng.integers(0, 4, 30), rng.integers(0, 5, 30)
        assert L.ari(a, b) == pytest.approx(sk.adjusted_rand_score(a, b))


def test_stability_by_hand(monkeypatch):
    """4 nodes, reference {a,b} {c,d}; two re-runs: identical, and {a,c} {b,d}. Co-assignment a-b = c-d = 1/2, so every
    node_stability and module_stability = 0.5; ARI 1 and -0.5; the median 0.25."""
    import networkx as nx
    G = nx.Graph()
    G.add_edges_from([("a", "b"), ("c", "d"), ("b", "c")])
    ref = {"a": 0, "b": 0, "c": 1, "d": 1}
    runs = iter([dict(ref), {"a": 0, "c": 0, "b": 1, "d": 1}])
    monkeypatch.setattr(L, "partition", lambda *a, **k: next(runs))
    ns, ms, rr = L.stability(G, [["a", "b", "c", "d"]], ref, 2, [43, 44], [1.0])
    assert ns == {"a": 0.5, "b": 0.5, "c": 0.5, "d": 0.5} and ms == {0: 0.5, 1: 0.5}
    assert [r[2] for r in rr] == pytest.approx([1.0, -0.5]) and [r[:2] for r in rr] == [(43, 1.0), (44, 1.0)]


def test_stability_known_communities():
    """3 cliques of 8 in a ring of weak edges: every re-run (5 seeds x 3 resolutions) finds the cliques -> all 1."""
    ed = ring_of_cliques()
    G = L.build_graph(ed)
    comps = L.components(G)
    ref = L.partition(G, comps, 6, 1.0, 42)
    mods = L.module_names(G, ref, {})
    assert sorted(len(vs) for _, _, vs in mods) == [8, 8, 8]
    assert all(len({v.split("_")[0] for v in vs}) == 1 for _, _, vs in mods)      # each module = one clique
    ns, ms, runs = L.stability(G, comps, ref, 6, range(43, 48), [0.8, 1.0, 1.2])
    assert len(runs) == 15 and all(r[2] == 1.0 for r in runs)
    assert set(ns.values()) == {1.0} and set(ms.values()) == {1.0}


# ── 3. min-size merge and the piece-size rules ──────────────────────────────────────────────────────────────────────
def test_min_size_merge_by_hand():
    """Communities 0 (6 nodes), 1 (2 nodes: 6, 7), 2 (6 nodes). 1 has 1 edge to 0 and 2 edges to 2 -> joins 2."""
    memb = [0] * 6 + [1, 1] + [2] * 6
    el = [(0, 1), (6, 7), (6, 0), (7, 8), (6, 9), (8, 9)]
    out = L._merge_small(memb, el, 6)
    assert out == [0] * 6 + [2, 2] + [2] * 6
    # tie (1 edge each): the lower community id wins (sorted, then max keeps the first)
    out = L._merge_small(memb, [(6, 0), (7, 8)], 6)
    assert out[6:8] == [0, 0]


def test_piece_size_rules():
    """Piece of 5 nodes: no module; 6-11 nodes: one module (never split); >= 12: Leiden."""
    pairs = [(f"A{i}", f"A{i + 1}", 0.05) for i in range(4)]                 # 5 nodes
    pairs += [(f"B{i}", f"B{i + 1}", 0.05) for i in range(10)]                # 11 nodes (a chain Leiden would split)
    ed = edges_df(pairs)
    G = L.build_graph(ed)
    m = L.partition(G, L.components(G), 6, 1.0, 42)
    assert {m[f"A{i}"] for i in range(5)} == {-1} and len({m[f"B{i}"] for i in range(11)}) == 1
    ed2 = ring_of_cliques(k=2, size=6)                                       # 12 nodes: Leiden -> 2 modules of 6
    G2 = L.build_graph(ed2)
    assert sorted(np.bincount(list(L.partition(G2, L.components(G2), 6, 1.0, 42).values()))) == [6, 6]


# ── 4. the rule script: tables, determinism, empty / tiny networks, errors ──────────────────────────────────────────
def write_net(d, net, ed, pr=None, call="perm0.15"):
    p = os.path.join(d, call, net)
    os.makedirs(p, exist_ok=True)
    if ed is None:
        with gzip.open(f"{p}/called_edges.tsv.gz", "wt") as fh:
            fh.write(CLEO_EMPTY + "\n" + "\t".join(["network", "node_1", "node_2", "type_1", "type_2", "edge_type", "edge_class",
                                                    "prior", "pcor", "q_perm", "null_exp"]) + "\n")
        pd.DataFrame(dict(network=[net], node=["G1"], node_type=["HVG"], pagerank=[1.0], degree=[0], strength=[0.0])).to_csv(
            f"{p}/pagerank.tsv", sep="\t", index=False)
        return
    ed.assign(network=net).to_csv(f"{p}/called_edges.tsv.gz", sep="\t", index=False)
    (pr if pr is not None else pagerank_table(ed, net)).to_csv(f"{p}/pagerank.tsv", sep="\t", index=False)


@pytest.fixture
def world(tmp_path):
    d = str(tmp_path / "called")
    big = random_network(7)
    if not ((big.node_1 == "chr1_3000_3500") & (big.node_2 == "TF0") | (big.node_1 == "TF0") & (big.node_2 == "chr1_3000_3500")).any():
        big = pd.concat([big, edges_df([("chr1_3000_3500", "TF0", 0.06)])], ignore_index=True)
    write_net(d, "average", big)
    write_net(d, "consensus", ring_of_cliques().assign(consensus_sign=1))
    write_net(d, "fused_S1", None)                                                  # empty network
    write_net(d, "fused_S2", edges_df([("G1", "G2", 0.05), ("G2", "chr2_100_600", 0.04), ("G3", "TF1", 0.03)]))  # tiny
    pd.DataFrame(dict(node_1=["chr1_3000_3500", "G0_1"], node_2=["TF0", "G0_2"], sources="x")).to_csv(tmp_path / "prior.tsv", sep="\t", index=False)
    md5 = write_tss(str(tmp_path / "tss.tsv.gz"), [("chr1", 2000, "GENEA"), ("chr1", 2000, "AGENE"), ("chr1", 9000, "GENEB")])
    nets = ["fused_S1", "fused_S2", "average", "consensus"]
    params, keys = group_params(nets, ["perm0.15"], md5, comm=dict(COMM, stability=dict(n_seeds=4, resolutions=[0.8, 1.0, 1.2])))
    inp = dict(called=[os.path.join(d, k.split("|")[1], k.split("|")[0], k.split("|")[2]) for k in keys],
               real_prior=str(tmp_path / "prior.tsv"), tss=str(tmp_path / "tss.tsv.gz"))
    return tmp_path, inp, params


def run_group(tmp_path, inp, params, name="o"):
    out = group_outputs(str(tmp_path / name))
    rc, log = run_comm(str(tmp_path / f"{name}_tmp"), "ns_communities", inp, out, params, dict(group="G", prior="real"))
    return rc, log, out


def test_group_tables(world):
    tmp_path, inp, params = world
    rc, log, out = run_group(tmp_path, inp, params)
    assert rc == 0, log[-3000:]
    s = pd.read_csv(out["summary"], sep="\t").set_index("network")
    assert s.loc["fused_S1", "status"] == "empty" and s.loc["fused_S1", "n_modules"] == 0
    assert s.loc["fused_S2", "status"] == "no_module" and s.loc["fused_S2", "n_unassigned_nodes"] == 5
    assert s.loc["consensus", "n_modules"] == 3 and s.loc["consensus", "median_ari"] == 1.0
    assert s.loc["average", "n_stability_runs"] == 12 and s.loc["average", "stability_seeds"] == "43-46"
    mem = pd.read_csv(out["membership"], sep="\t", keep_default_na=False, na_values=["NA"])
    tiny = mem[mem.network == "fused_S2"]
    assert len(tiny) == 5 and set(tiny.module) == {"none"} and tiny.node_stability.isna().all()
    mo = pd.read_csv(out["modules"], sep="\t")
    av = mo[mo.network == "average"]
    assert av["size"].sum() == (mem[(mem.network == "average") & (mem.module != "none")]).shape[0]
    assert (av.n_TF + av.n_gene + av.n_enhancer == av["size"]).all()
    sh = av[[f"share_inside_{c}" for c in L.CLASSES]].sum(1)
    assert np.allclose(sh, 1.0)
    assert sorted(av.importance_rank) == list(range(1, len(av) + 1)) and av.pagerank_share.sum() <= 1 + 1e-12
    assert av.module_graph_pagerank.sum() == pytest.approx(1.0)
    # module_stability = mean node_stability of the members
    for r in av.itertuples():
        assert r.module_stability == pytest.approx(mem[(mem.network == "average") & (mem.module == r.module)].node_stability.mean())
    # inside + out edges: every edge of a module counted once inside or once per module end
    ed = pd.read_csv(inp["called"][4], sep="\t")
    assert av.n_edges_inside.sum() + av.n_edges_out.sum() / 2 == len(ed) - 2      # minus the 2 edges of the 3-node piece
    # the run-level spearman / top agreement columns exist and are valid
    assert -1 <= s.loc["average", "importance_spearman"] <= 1


def test_enhancer_table(world):
    tmp_path, inp, params = world
    rc, log, out = run_group(tmp_path, inp, params)
    assert rc == 0, log[-3000:]
    e = pd.read_csv(out["enhancers"], sep="\t", keep_default_na=False, na_values=["NA"])
    av = e[e.network == "average"]
    mem = pd.read_csv(out["membership"], sep="\t")
    assert set(av.enhancer) == set(mem[(mem.network == "average") & (mem.node_type == "Enhancer") & (mem.module != "none")].node)
    r = av[av.enhancer == "chr1_3000_3500"].iloc[0]
    # midpoint GRanges(3001, 3500) width 1 at the centre = 3250; TSSs at 2000 (GENEA, AGENE tie -> AGENE) and 9000
    assert (r.chr, r.start0, r.end, r.nearest_tss_gene, r.nearest_tss_distance_bp) == ("chr1", 3000, 3500, "AGENE", 1250)
    assert "TF0(" in r.partners_TF and ",prior" in r.partners_TF.split("TF0(")[1].split(")")[0]     # the real prior pair
    assert r.n_partners_TF == len([x for x in r.partners_TF.split("; ") if x])
    assert (av.has_direct_edge == ((av.n_partners_TF + av.n_partners_gene) > 0)).all()
    assert (av.degree == av.n_partners_TF + av.n_partners_gene + av.n_partners_enhancer).all()
    assert (av.degree_in_module <= av.degree).all()
    off = av[av.partners_gene.str.contains(",out", regex=False)]
    for x in off.itertuples():   # an 'out' partner is in another module
        nm = x.partners_gene.split("; ")[[",out" in p for p in x.partners_gene.split("; ")].index(True)].split("(")[0]
        assert mem[(mem.network == "average") & (mem.node == nm)].module.iloc[0] != x.module


def test_peak_helpers():
    assert L.parse_peak("chr19_45455688_45456188") == ("chr19", 45455688, 45456188)
    assert L.parse_peak("chrX-10-20") == ("chrX", 10, 20) and L.parse_peak("chr1:10-20") == ("chr1", 10, 20)
    assert L.parse_peak("GENE1") is None and L.parse_peak("chr1_20_10") is None
    assert L.peak_mid(3000, 3500) == 3250 and L.peak_mid(0, 1) == 1 and L.peak_mid(10, 13) == 12   # GRanges resize centre
    tss = {"chr1": (np.array([100, 300, 300]), ["Z", "B", "A"])}
    assert L.nearest_tss(tss, "chr1", 200) == ("A", 100, 300)      # 100 and 300 tie at 100 bp: A < B < Z
    assert L.nearest_tss(tss, "chr1", 99) == ("Z", 1, 100) and L.nearest_tss(tss, "chr2", 5) is None


def test_deterministic(world):
    tmp_path, inp, params = world
    rc1, l1, o1 = run_group(tmp_path, inp, params, "a")
    rc2, l2, o2 = run_group(tmp_path, inp, params, "b")
    assert rc1 == 0 and rc2 == 0
    for k in o1:
        assert open(o1[k], "rb").read() == open(o2[k], "rb").read(), k


def test_all_empty_writes_cleo_lines(world):
    tmp_path, inp, params = world
    p = dict(params, networks=["fused_S1"], called_keys=[k for k in params["called_keys"] if k.startswith("fused_S1|")])
    i = dict(inp, called=[f for f in inp["called"] if "/fused_S1/" in f])
    rc, log, out = run_group(tmp_path, i, p)
    assert rc == 0, log[-3000:]
    for k in ("membership", "modules", "enhancers", "runs"):
        assert open(out[k]).readline().startswith("# CLEO: this step ran; 0 rows passed ("), k
    assert pd.read_csv(out["summary"], sep="\t").status.tolist() == ["empty"]


def test_errors(world):
    tmp_path, inp, params = world
    # a called node missing from pagerank.tsv: E564
    d = os.path.dirname(inp["called"][5])
    pr = pd.read_csv(f"{d}/pagerank.tsv", sep="\t")
    pr.iloc[1:].to_csv(f"{d}/pagerank.tsv", sep="\t", index=False)
    rc, log, _ = run_group(tmp_path, inp, params, "e1")
    assert rc == 1 and "CLEO-E564" in log and "pagerank" in log
    pr.to_csv(f"{d}/pagerank.tsv", sep="\t", index=False)
    # bad settings: E565
    rc, log, _ = run_group(tmp_path, inp, dict(params, communities=dict(COMM, min_module_size=1)), "e2")
    assert rc == 1 and "CLEO-E565" in log
    # TSS table content md5 differs from the manifest: E413
    rc, log, _ = run_group(tmp_path, inp, dict(params, tss_md5_unzipped="0" * 32), "e3")
    assert rc == 1 and "CLEO-E413" in log
    # edge_class disagreeing with the node types: E564
    f = inp["called"][4]
    ed = pd.read_csv(f, sep="\t")
    ed.loc[0, "edge_class"] = "direct_regulatory" if ed.loc[0, "edge_class"] != "direct_regulatory" else "indirect_regulatory"
    ed.to_csv(f, sep="\t", index=False)
    rc, log, _ = run_group(tmp_path, inp, params, "e4")
    assert rc == 1 and "CLEO-E564" in log and "edge_class" in log


def test_consensus_needs_consensus_sign(world):
    """A consensus edge file without consensus_sign stops with E564 (no fallback to sign(pcor))."""
    tmp_path, inp, params = world
    f = inp["called"][6]
    assert "/consensus/" in f
    pd.read_csv(f, sep="\t").drop(columns="consensus_sign").to_csv(f, sep="\t", index=False)
    rc, log, _ = run_group(tmp_path, inp, params, "e5")
    assert rc == 1 and "CLEO-E564" in log and "consensus_sign" in log


def test_pagerank_share_over_called_nodes(world):
    """pagerank_share = the module's PageRank / the PageRank of the CALLED nodes (>= 1 edge); uncalled features listed in
    pagerank.tsv do not change it. Shares add up to 1 minus the share of the nodes without a module."""
    tmp_path, inp, params = world
    rc, log, out = run_group(tmp_path, inp, params, "s1")
    assert rc == 0, log[-3000:]
    f = inp["called"][5]
    assert f.endswith("/average/pagerank.tsv")
    pr = pd.read_csv(f, sep="\t")
    extra = pd.DataFrame(dict(network="average", node=["UNCALLED_G1", "UNCALLED_G2"], node_type="HVG",
                              pagerank=[5.0, 3.0], degree=0, strength=0.0))
    pd.concat([pr, extra], ignore_index=True).to_csv(f, sep="\t", index=False)
    rc, log, out2 = run_group(tmp_path, inp, params, "s2")
    assert rc == 0, log[-3000:]
    a = pd.read_csv(out["modules"], sep="\t")
    b = pd.read_csv(out2["modules"], sep="\t")
    assert a.equals(b)
    mem = pd.read_csv(out["membership"], sep="\t")
    ma = mem[mem.network == "average"]
    av = a[a.network == "average"].set_index("module")
    tot = ma.pagerank.sum()                                # membership lists exactly the called nodes
    for m, g in ma[ma.module != "none"].groupby("module"):
        assert av.loc[m, "pagerank_share"] == pytest.approx(g.pagerank.sum() / tot)
    assert av.pagerank_share.sum() == pytest.approx(1 - ma[ma.module == "none"].pagerank.sum() / tot)
    assert av.pagerank_share.sum() < 1                     # the 3-node piece has no module


# ── 5. module matching ──────────────────────────────────────────────────────────────────────────────────────────────
def mem_df(mods):
    return pd.DataFrame([dict(node=v, module=m, module_name=f"{m}hub") for m, vs in mods.items() for v in vs] +
                        [dict(node="lonely", module="none", module_name="none")])


def test_matching_jaccard_by_hand():
    A = mem_df({"M1": list("abcdef"), "M2": list("ghij"), "M3": list("xyz")})
    B = mem_df({"M1": list("abcdgh"), "M2": list("efij"), "M3": list("klm")})
    d = match_modules(A, B)
    r = {(x.module_A, x.module_B): x for x in d.itertuples()}
    assert r[("M1", "M1")].jaccard == pytest.approx(4 / 8) and r[("M1", "M1")].shared_nodes == "a,b,c,d"
    assert r[("M1", "M2")].jaccard == pytest.approx(2 / 8)
    assert r[("M2", "M1")].jaccard == pytest.approx(2 / 8) and r[("M2", "M2")].jaccard == pytest.approx(2 / 6)
    assert r[("M1", "M1")].mutual_best and r[("M2", "M2")].mutual_best and not r[("M1", "M2")].best_for_A
    # modules without any shared node are listed with the other side empty (A's M3, B's M3)
    assert ("M3", None) in r and (None, "M3") in r and r[("M3", None)].jaccard == 0
    assert "lonely" not in ",".join(d.shared_nodes.fillna(""))


def test_match_rule(world):
    """mode match on two groups' membership tables (the same network twice -> every module matches itself, Jaccard 1)."""
    tmp_path, inp, params = world
    rc, log, out = run_group(tmp_path, inp, params)
    assert rc == 0
    o = dict(matching=str(tmp_path / "m" / "matching.tsv"))
    p = dict(mode="match", membership_keys=["cleo|G|real", "cleo|H|real"], network_sets=["cleo"],
             pairs=[dict(level="Condition", A="G", B="H")], view_net={"G": {"average": "average", "consensus": "consensus"},
                                                                       "H": {"average": "average", "consensus": "consensus"}},
             priors=["real"], calls=["perm0.15"])
    rc, log = run_comm(str(tmp_path / "m_tmp"), "ns_match_modules", dict(membership=[out["membership"], out["membership"]]), o, p)
    assert rc == 0, log[-3000:]
    m = pd.read_csv(o["matching"], sep="\t")
    best = m[m.mutual_best]
    assert set(best.view) == {"average", "consensus"} and (best.module_A == best.module_B).all() and (best.jaccard == 1).all()
    assert (m.group_A == "G").all() and (m.group_B == "H").all() and (m.level == "Condition").all()


def test_collect_rule(world):
    tmp_path, inp, params = world
    rc, log, out = run_group(tmp_path, inp, params)
    assert rc == 0
    o = {k: str(tmp_path / "c" / f"{k}.tsv") for k in ("modules", "summary", "runs")}
    rc, log = run_comm(str(tmp_path / "c_tmp"), "ns_collect_communities",
                       dict(modules=[out["modules"]] * 2, summary=[out["summary"]] * 2, runs=[out["runs"]] * 2), o, dict(mode="collect"))
    assert rc == 0, log[-3000:]
    assert len(pd.read_csv(o["summary"], sep="\t")) == 2 * len(pd.read_csv(out["summary"], sep="\t"))


# ── 6. display names: top-PageRank TF / gene with node_stability >= name_min_stability ──────────────
def test_stable_name_by_hand():
    import networkx as nx
    G = nx.Graph()
    for v, t in (("CSF1", "HVG"), ("FOSB", "TF"), ("NR4A3", "TF"), ("chr1_1_2", "Enhancer")):
        G.add_node(v, t=t)
    pr = {"chr1_1_2": 0.9, "CSF1": 0.5, "FOSB": 0.4, "NR4A3": 0.3}
    vs = sorted(G)
    st = {"CSF1": 0.49, "FOSB": 0.65, "NR4A3": 0.8, "chr1_1_2": 1.0}
    assert L.stable_name(G, vs, pr, st, 0.7) == ("NR4A3", "CSF1", True)     # an enhancer never names a mixed module
    assert L.stable_name(G, vs, pr, st, 0.6) == ("FOSB", "CSF1", True)
    assert L.stable_name(G, vs, pr, st, 0.9) == ("CSF1", "CSF1", False)     # none reaches it: top-PageRank, flagged
    assert L.stable_name(G, vs, pr, dict(st, CSF1=0.7), 0.7) == ("CSF1", "CSF1", True)   # >= (inclusive)


def test_naming_never_changes_membership(world):
    """name_min_stability 0 (= the prototype's top-PageRank names) vs 1: the same nodes in the same modules, the same
    top_pagerank_node; only module_name may differ."""
    tmp_path, inp, params = world
    rc0, l0, o0 = run_group(tmp_path, inp, dict(params, communities=dict(params["communities"], name_min_stability=0.0)), "n0")
    rc1, l1, o1 = run_group(tmp_path, inp, dict(params, communities=dict(params["communities"], name_min_stability=1.0)), "n1")
    assert rc0 == 0 and rc1 == 0, (l0 + l1)[-3000:]
    m0, m1 = (pd.read_csv(o["membership"], sep="\t") for o in (o0, o1))
    cols = [c for c in m0.columns if c != "module_name"]
    pd.testing.assert_frame_equal(m0[cols], m1[cols])
    a, b = (pd.read_csv(o["modules"], sep="\t") for o in (o0, o1))
    assert a.top_pagerank_node.tolist() == b.top_pagerank_node.tolist() and a["size"].tolist() == b["size"].tolist()
    assert (a.module_name == a.top_pagerank_node).all() and a.name_is_top_pagerank.all()    # threshold 0: prototype names
    # threshold 1: a name differs from the top node only when the chosen node is fully stable
    d = b[~b.name_is_top_pagerank]
    assert (d.module_name_stability >= 1.0).all() and (b[~b.name_reaches_min_stability].name_is_top_pagerank).all()


@pytest.mark.skipif(not os.path.exists(f"{GM}/np/gm/t100b/called/consensus/called_edges.tsv.gz"), reason="local GM-CSF run not present")
def test_gmcsf_consensus_csf1_kept(tmp_path):
    """GM-CSF consensus M1: CSF1 (top PageRank, node_stability < 0.7) stays a member of M1 and stays listed as its
    top_pagerank_node; the display name is the most-PageRank TF / gene with node_stability >= 0.7. Membership = the
    prototype's partition exactly."""
    d = f"{GM}/np/gm/t100b/called"
    params, keys = group_params(["consensus"], ["perm0.15"], "x")
    md5 = write_tss(str(tmp_path / "tss.tsv.gz"), [("chr1", 100, "G1")])
    params["tss_md5_unzipped"] = md5
    pd.DataFrame(dict(node_1=["A"], node_2=["B"])).to_csv(tmp_path / "prior.tsv", sep="\t", index=False)
    inp = dict(called=[f"{d}/consensus/{k.split('|')[2]}" for k in keys], real_prior=str(tmp_path / "prior.tsv"),
               tss=str(tmp_path / "tss.tsv.gz"))
    rc, log, out = run_group(tmp_path, inp, params)
    assert rc == 0, log[-3000:]
    mo = pd.read_csv(out["modules"], sep="\t").set_index("module")
    mem = pd.read_csv(out["membership"], sep="\t").set_index("node")
    m1 = mo.loc["M1"]
    assert m1.top_pagerank_node == "CSF1" and m1.top_pagerank_node_stability < 0.7 and not m1.name_is_top_pagerank
    assert m1.module_name != "CSF1" and m1.module_name_stability >= 0.7 and m1.name_reaches_min_stability
    assert mem.loc["CSF1", "module"] == "M1" and mem.loc["CSF1", "module_name"] == m1.module_name
    ed = pd.read_csv(f"{d}/consensus/called_edges.tsv.gz", sep="\t")
    G = L.build_graph(ed)
    proto = proto_communities(proto_graph(ed.assign(sign=1, prior_pair=False)), L.components(G),
                              {"module_min_nodes": 6, "leiden_resolution": 1.0}, 42)
    ids = {k: f"M{k + 1}" for k in range(max(proto.values()) + 1)}
    assert all(mem.loc[v, "module"] == (ids[k] if k != -1 else "none") for v, k in proto.items())
