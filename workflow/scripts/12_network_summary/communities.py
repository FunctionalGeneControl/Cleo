"""ns_communities / ns_match_modules / ns_collect_communities: NETWORK MODULES of module 05's CALLED networks
(the Leiden modules of the network-drawing prototype, made a pipeline analysis).

params.mode
  "group"   one group x prior arm, every called network x call: modules (communities_lib.partition, the drawing prototype's
            method exactly), their names (top-PageRank TF / gene, module 05 pagerank.tsv), sizes, edge classes, REAL prior share,
            importance (PageRank share + collapsed module-graph PageRank), the stability check (n_seeds x resolutions
            re-runs: node_stability, module_stability, ARI vs the reference), and the per-module enhancer table (nearest
            knownGene TSS, resource tss_annotation_hg38; never GeneHancer).
  "match"   module matching between groups: every kept between-group pair of every comparison level (module 05's
            COMPARISON_DESIGN, = cleo_compare_groups), both arms, every call, views average and consensus (a 1-sample
            group: its ridge_<s> network): node-set Jaccard of every module pair sharing a node, best-match flags.
  "collect" every group's modules / summary / stability-run tables in one table each.
Every written table's columns = columns.tsv (CLEO-E901); 0 rows: the CLEO empty-table line (cleo_tables.write_table).
Unusable inputs: CLEO-E564; bad settings: CLEO-E565; TSS table: CLEO-E413. Runs in envs/scanpy_embed.yaml
(leidenalg 0.12.0, python-igraph 1.0.0, networkx, scipy; nothing new)."""
import gzip
import hashlib
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "common"))
import communities_lib as L  # noqa: E402
from cleo_errors import cleo_fail  # noqa: E402
from cleo_log import CleoLog  # noqa: E402
import cleo_tables as T  # noqa: E402

KEYS = ["network_set", "group", "prior", "call", "network"]
NEED = ["node_1", "node_2", "type_1", "type_2", "pcor"]


# ── column dictionary (columns.tsv; the one source of truth, E901) ───────────────────────────────────────────────────
def columns(table):
    import pandas as pd
    d = pd.read_csv(os.path.join(HERE, "columns.tsv"), sep="\t", dtype=str, keep_default_na=False, quoting=3)
    cols = d.loc[d.table == table, "column"].tolist()
    if not cols:
        cleo_fail("E901", f"columns.tsv has no table {table!r}")
    return cols


def write(df, path, table, why):
    import pandas as pd
    want = columns(table)
    if df is None or not len(df):
        df = pd.DataFrame(columns=want)
    if list(df.columns) != want:
        cleo_fail("E901", f"{path}: columns differ from columns.tsv table {table!r}: missing {sorted(set(want) - set(df.columns))}, "
                          f"not described {sorted(set(df.columns) - set(want))}, or another order")
    T.write_table(df, path, why)


def read_cleo(path, table):
    """A module 12 table written by write() (possibly the empty form); columns checked (E901)."""
    d = T.read_table(path, dtype={"node": str, "module": str})
    if list(d.columns) != columns(table):
        cleo_fail("E901", f"{path}: columns differ from columns.tsv table {table!r}")
    return d


def check_settings(c):
    try:
        res, mn = float(c["resolution"]), c["min_module_size"]
        st = c["stability"]
        n, rs = st["n_seeds"], [float(x) for x in st["resolutions"]]
        thr = float(c["name_min_stability"])
    except (KeyError, TypeError, ValueError) as e:
        cleo_fail("E565", f"network_summary.communities: {e!r}")
    if not (res > 0 and isinstance(mn, int) and mn >= 2 and isinstance(n, int) and n >= 1 and rs and all(r > 0 for r in rs)
            and len(set(rs)) == len(rs) and 0 <= thr <= 1):
        cleo_fail("E565", f"network_summary.communities: resolution {c.get('resolution')!r} (> 0), min_module_size {mn!r} "
                          f"(whole number >= 2), stability.n_seeds {n!r} (whole number >= 1), stability.resolutions {rs!r} "
                          f"(distinct numbers > 0, at least one), name_min_stability {thr!r} (0 to 1)")
    return res, mn, n, rs, thr


# ── inputs ───────────────────────────────────────────────────────────────────────────────────────────────────────────
def read_tss(path, md5_unzipped):
    """The frozen knownGene TSS table (resource tss_annotation_hg38; module 05 select_features.R reads the same file and
    checks the same md5 of the unzipped content, E413). {chr: (sorted TSS positions, genes)}; transcripts without a
    gene symbol are left out."""
    import numpy as np
    import pandas as pd
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        cleo_fail("E413", f"{path} is missing or empty (the automatic download is not ported yet)")
    try:
        with gzip.open(path, "rb") as fh:
            raw = fh.read()
    except OSError as e:
        cleo_fail("E413", f"{path} could not be read completely ({e})")
    md5 = hashlib.md5(raw).hexdigest()
    if md5 != str(md5_unzipped):
        cleo_fail("E413", f"{path}: content md5 {md5}, but resources/manifest.yaml records {md5_unzipped}")
    import io
    t = pd.read_csv(io.BytesIO(raw), sep="\t", dtype={"chr": str, "tss": "Int64", "strand": str, "gene": str})
    if not {"chr", "tss", "gene"} <= set(t.columns) or not len(t):
        cleo_fail("E413", f"{path}: columns chr, tss, strand, gene expected")
    t = t[t.gene.notna() & t.tss.notna()].sort_values(["chr", "tss", "gene"], kind="mergesort")
    return {c: (d.tss.to_numpy(dtype=np.int64), d.gene.tolist()) for c, d in t.groupby("chr", sort=True)}


def read_prior_keys(path):
    import pandas as pd
    p = pd.read_csv(path, sep="\t", dtype={"node_1": str, "node_2": str}, usecols=lambda c: c in ("node_1", "node_2"))
    if list(p.columns) != ["node_1", "node_2"]:
        cleo_fail("E564", f"{path}: the real prior needs columns node_1, node_2")
    return {(a, b) if a < b else (b, a) for a, b in zip(p.node_1, p.node_2)}


def read_network(edges_f, pr_f, what, is_consensus=False):
    """(status, edges DataFrame, PageRank {node: (pagerank, type)}). status ok | empty | not_built_prior_floor.
    is_consensus: the network is a consensus (column consensus_sign required, E564 without it)."""
    import numpy as np
    import pandas as pd
    if T.is_network_stub(edges_f):
        return "not_built_prior_floor", None, None
    ed = T.read_table(edges_f, dtype={"node_1": str, "node_2": str})
    miss = [c for c in NEED + (["consensus_sign"] if is_consensus else []) if c not in ed.columns]
    if miss:
        cleo_fail("E564", f"{what}: {edges_f} has no column(s) {miss}")
    if not len(ed):
        return "empty", ed, {}
    if not set(ed.type_1).union(ed.type_2) <= set(L.TYPES):
        cleo_fail("E564", f"{what}: node types must be TF / HVG / Enhancer")
    if not np.isfinite(ed.pcor.astype(float)).all() or (ed.pcor.astype(float) == 0).any():
        cleo_fail("E564", f"{what}: every called edge needs a finite non-zero pcor")
    k = [(a, b) if a < b else (b, a) for a, b in zip(ed.node_1, ed.node_2)]
    if len(set(k)) != len(k) or (ed.node_1 == ed.node_2).any():
        cleo_fail("E564", f"{what}: duplicated pairs or self-pairs in {edges_f}")
    ed = ed.copy()
    ed["etype6"] = [L.edge_type6(a, b) for a, b in zip(ed.type_1, ed.type_2)]
    ed["eclass"] = ed.etype6.map(L.CLASS_OF)
    if "edge_class" in ed.columns and not (ed.edge_class.astype(str) == ed.eclass).all():
        cleo_fail("E564", f"{what}: {edges_f}: edge_class disagrees with the node types (module 05 rule enh-gene / enh-TF = "
                          f"direct, enh-enh = co-accessibility, the rest indirect)")
    if is_consensus:
        # a consensus edge's sign is consensus_sign (the members' agreed sign), never sign(pcor_average); files without
        # the column come from an older Cleo and are not read
        sg = pd.to_numeric(ed.consensus_sign, errors="coerce")
        if not sg.isin([1, -1]).all():
            cleo_fail("E564", f"{what}: consensus_sign must be +1 / -1 on every called edge")
        ed["sgn"] = sg.astype(int)
    else:
        ed["sgn"] = np.sign(ed.pcor.astype(float)).astype(int)
    pr = T.read_table(pr_f, dtype={"node": str})
    if not {"node", "node_type", "pagerank"} <= set(pr.columns):
        cleo_fail("E564", f"{what}: {pr_f} needs columns node, node_type, pagerank")
    prd = {n: (float(p), t) for n, p, t in zip(pr.node, pr.pagerank, pr.node_type)}
    nodes = set(ed.node_1) | set(ed.node_2)
    if nodes - set(prd):
        cleo_fail("E564", f"{what}: {len(nodes - set(prd))} called node(s) not in its pagerank.tsv (e.g. {sorted(nodes - set(prd))[:3]}): "
                          f"the two files come from different calls")
    for n, t in list(zip(ed.node_1, ed.type_1)) + list(zip(ed.node_2, ed.type_2)):
        if prd[n][1] != t:
            cleo_fail("E564", f"{what}: node {n} is {t} in the edges but {prd[n][1]} in pagerank.tsv")
    return "ok", ed, prd


# ── one network ──────────────────────────────────────────────────────────────────────────────────────────────────────
def fmt_partner(name, sign, prior, out):
    return f"{name}({'+' if sign > 0 else '-'}{',prior' if prior else ''}{',out' if out else ''})"


def one_network(key, ed, prd, prior_keys, tss, cfg, seed, damping, log):
    """All tables of one called network (status ok). key = dict(network_set, group, prior, call, network)."""
    import numpy as np
    import pandas as pd
    res, mn, n_seeds, rs, thr = cfg
    G = L.build_graph(ed)
    comps = L.components(G)
    pc = L.piece_cache(G, comps, mn)
    mod = L.partition(G, comps, mn, res, seed, pc)
    pr = {n: v[0] for n, v in prd.items()}
    mods = L.module_names(G, mod, pr)
    comp_of = {v: k + 1 for k, c in enumerate(comps) for v in c}
    t0 = time.time()
    seeds = list(range(seed + 1, seed + 1 + n_seeds))
    node_st, mod_st, runs = L.stability(G, comps, mod, mn, seeds, rs, pc)
    dt = time.time() - t0
    # display names: the top-PageRank TF / gene with node_stability >= name_min_stability; the
    # top-PageRank node stays listed (top_pagerank_node). Membership (mod, module ids) is never changed by naming.
    named = []
    for k, (m, _top0, vs) in enumerate(mods):
        h, top, ok = L.stable_name(G, vs, pr, node_st, thr)
        if top != _top0:             # the top-PageRank node = the prototype's name
            cleo_fail("E901", f"{key['network']}: module {m}: top-PageRank node {top!r} of the naming differs from "
                              f"{_top0!r} of module_names")
        named.append((m, h, vs, top, ok))
    mods = named
    name_of = {k: (m, h) for k, (m, h, *_rest) in enumerate(mods)}

    # membership
    mem = pd.DataFrame([dict(**key, node=v, node_type=G.nodes[v]["t"], component=comp_of[v],
                             module=name_of[mod[v]][0] if mod[v] != -1 else "none",
                             module_name=name_of[mod[v]][1] if mod[v] != -1 else "none",
                             pagerank=pr[v], degree=G.degree(v), node_stability=node_st.get(v, np.nan))
                        for v in sorted(G)])

    # modules
    # pagerank_share = the module's PageRank / the PageRank of the CALLED nodes (>= 1 edge in this network; pagerank.tsv
    # also lists uncalled features). Shares do not sum to 1: nodes in pieces below min_module_size have no module.
    tot_pr = float(sum(pr[v] for v in G))
    k_edges = list(zip(ed.node_1, ed.node_2))
    ed = ed.assign(m1=[mod[a] for a, _ in k_edges], m2=[mod[b] for _, b in k_edges],
                   is_prior=[((a, b) if a < b else (b, a)) in prior_keys for a, b in k_edges])
    mg = L.module_graph_pagerank(G, mod, len(mods), damping)
    rows = []
    for k, (m, h, vs, top_node, name_ok) in enumerate(mods):
        ins = ed[(ed.m1 == k) & (ed.m2 == k)]
        outn = int(((ed.m1 == k) ^ (ed.m2 == k)).sum())
        ty = [G.nodes[v]["t"] for v in vs]
        top = sorted(vs, key=lambda v: (-pr[v], v))[:5]
        ni = len(ins)
        rows.append(dict(**key, module=m, module_name=h, module_name_type=G.nodes[h]["t"],
                         module_name_stability=node_st.get(h, np.nan), top_pagerank_node=top_node,
                         top_pagerank_node_stability=node_st.get(top_node, np.nan), name_is_top_pagerank=h == top_node,
                         name_reaches_min_stability=name_ok, size=len(vs), n_TF=ty.count("TF"),
                         n_gene=ty.count("HVG"), n_enhancer=ty.count("Enhancer"), n_edges_inside=ni, n_edges_out=outn,
                         **{f"share_inside_{c}": (float((ins.eclass == c).mean()) if ni else np.nan) for c in L.CLASSES},
                         n_prior_inside=int(ins.is_prior.sum()), prior_share_inside=float(ins.is_prior.mean()) if ni else np.nan,
                         top5_pagerank=",".join(top), pagerank_share=float(sum(pr[v] for v in vs)) / tot_pr,
                         module_graph_pagerank=mg[k], module_stability=mod_st.get(k, np.nan)))
    mt = pd.DataFrame(rows)
    rho, agree = np.nan, np.nan
    if len(mt):
        mt["importance_rank"] = mt.pagerank_share.rank(ascending=False, method="first").astype(int)
        # ties of the module-graph PageRank (e.g. every module isolated): rank by order (method first)
        mt["module_graph_rank"] = mt.module_graph_pagerank.rank(ascending=False, method="first").astype(int)
        rho = L.spearman(mt.pagerank_share.tolist(), mt.module_graph_pagerank.tolist())
        agree = bool(mt.loc[mt.importance_rank == 1, "module"].iloc[0] == mt.loc[mt.module_graph_rank == 1, "module"].iloc[0])
        mt = mt[columns("communities_modules")]

    # enhancers of every module
    nb = {}
    for r in ed.itertuples():
        for a, b in ((r.node_1, r.node_2), (r.node_2, r.node_1)):
            nb.setdefault(a, []).append((b, r.sgn, r.is_prior, abs(float(r.pcor))))
    erows, bad_ids = [], []
    for k, (m, h, vs, *_rest) in enumerate(mods):
        for v in vs:
            if G.nodes[v]["t"] != "Enhancer":
                continue
            ps = sorted(nb[v], key=lambda x: (-x[3], x[0]))
            part = {t: [fmt_partner(b, s, p, mod[b] != k) for b, s, p, _ in ps if G.nodes[b]["t"] == t] for t in L.TYPES}
            loc = L.parse_peak(v)
            if loc is None:
                bad_ids.append(v)
                ch = s0 = e1 = None
                near = None
            else:
                ch, s0, e1 = loc
                near = L.nearest_tss(tss, ch, L.peak_mid(s0, e1))
            erows.append(dict(**key, module=m, module_name=h, enhancer=v, chr=ch, start0=s0, end=e1,
                              degree_in_module=sum(1 for b in G.neighbors(v) if mod[b] == k), degree=G.degree(v),
                              pagerank=pr[v], has_direct_edge=any(G.nodes[b]["t"] != "Enhancer" for b in G.neighbors(v)),
                              n_partners_TF=len(part["TF"]), n_partners_gene=len(part["HVG"]),
                              n_partners_enhancer=len(part["Enhancer"]), partners_TF="; ".join(part["TF"]),
                              partners_gene="; ".join(part["HVG"]), partners_enhancer="; ".join(part["Enhancer"]),
                              nearest_tss_gene=near[0] if near else None, nearest_tss_distance_bp=near[1] if near else None))
    if bad_ids:
        cleo_fail("E564", f"{key['network']}: {len(bad_ids)} enhancer id(s) are not chr<..>_<start0>_<end> (module 03 peak "
                          f"names), e.g. {bad_ids[:3]}: cannot place them on the genome")
    et = pd.DataFrame(erows)
    if len(et):
        for c in ("start0", "end", "nearest_tss_distance_bp"):
            et[c] = et[c].astype("Int64")

    a = [r[2] for r in runs]
    by_r = ";".join(f"{r:g}:{np.median([x[2] for x in runs if x[1] == r]):.4f}" for r in rs) if runs else None
    summ = dict(**key, status="ok" if mods else "no_module", n_nodes=G.number_of_nodes(), n_edges=G.number_of_edges(),
                n_components=len(comps), n_modules=len(mods), n_assigned_nodes=int(sum(1 for v in G if mod[v] != -1)),
                n_unassigned_nodes=int(sum(1 for v in G if mod[v] == -1)), resolution=res, min_module_size=mn, seed=seed,
                n_stability_runs=len(runs), stability_seeds=f"{seeds[0]}-{seeds[-1]}",
                stability_resolutions=",".join(f"{r:g}" for r in rs), median_ari=float(np.median(a)) if a else np.nan,
                min_ari=float(np.min(a)) if a else np.nan, median_ari_by_resolution=by_r,
                median_n_modules_in_runs=float(np.median([r[3] for r in runs])) if runs else np.nan,
                importance_spearman=rho, importance_top_agree=agree)
    rt = pd.DataFrame([dict(**key, seed=s, resolution=r, ari_vs_reference=x, n_modules=nm) for s, r, x, nm in runs])
    log.info(f"{key['call']} {key['network']}: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges, {len(comps)} pieces -> "
             f"{len(mods)} modules {[(m, h, len(vs)) + (() if h == t else ('top PageRank ' + t,)) for m, h, vs, t, _ in mods]}; stability {len(runs)} runs in {dt:.1f} s, "
             f"median ARI {summ['median_ari']:.3f}; importance Spearman {rho}")
    return mem, mt, et, summ, rt


def empty_summary(key, status, cfg, seed):
    res, mn, n_seeds, rs, thr = cfg
    return dict(**key, status=status, n_nodes=0, n_edges=0, n_components=0, n_modules=0, n_assigned_nodes=0,
                n_unassigned_nodes=0, resolution=res, min_module_size=mn, seed=seed, n_stability_runs=0,
                stability_seeds=f"{seed + 1}-{seed + n_seeds}", stability_resolutions=",".join(f"{r:g}" for r in rs),
                median_ari=None, min_ari=None, median_ari_by_resolution=None, median_n_modules_in_runs=None,
                importance_spearman=None, importance_top_agree=None)


def group_tables(sm, log):
    import pandas as pd
    p = sm.params
    cfg = check_settings(p.communities)
    seed = int(p.seed)
    files = dict(zip(p.called_keys, list(sm.input.called)))
    if len(files) != len(list(sm.input.called)):
        cleo_fail("E901", "called inputs and called_keys do not match")
    prior_keys = read_prior_keys(sm.input.real_prior)
    tss = read_tss(sm.input.tss, p.tss_md5_unzipped)
    log.info(f"Leiden RBConfiguration, weights |pcor|, resolution {cfg[0]}, min module size {cfg[1]}, seed {seed}; stability "
             f"{cfg[2]} seeds ({seed + 1}..{seed + cfg[2]}) x resolutions {cfg[3]}; module name = top-PageRank TF / gene with "
             f"node_stability >= {cfg[4]}")
    M, MO, E, S, R = [], [], [], [], []
    for call in p.calls:
        for net in p.networks:
            key = dict(network_set=p.network_set, group=sm.wildcards.group, prior=sm.wildcards.prior, call=call, network=net)
            what = f"{key['network_set']} {key['group']} {key['prior']} {call} {net}"
            ef = files.get(f"{net}|{call}|called_edges.tsv.gz")
            pf = files.get(f"{net}|{call}|pagerank.tsv")
            if ef is None or pf is None:
                cleo_fail("E901", f"no called input for {what}")
            st, ed, prd = read_network(ef, pf, what, is_consensus=net == "consensus")
            if st != "ok":
                S.append(empty_summary(key, st, cfg, seed))
                log.info(f"{call} {net}: {st} (labelled row, no module)")
                continue
            mem, mt, et, summ, rt = one_network(key, ed, prd, prior_keys, tss, cfg, seed, float(p.damping), log)
            M.append(mem)
            MO.append(mt)
            E.append(et)
            S.append(summ)
            R.append(rt)
    cat = lambda xs: pd.concat([x for x in xs if len(x)], ignore_index=True) if any(len(x) for x in xs) else None  # noqa: E731
    mem = cat(M)
    if mem is not None:
        mem = mem[columns("communities_membership")]
    write(mem, sm.output.membership, "communities_membership", "every called network of this group and arm is empty or not built")
    write(cat(MO), sm.output.modules, "communities_modules", "no called network of this group and arm has a module (every connected piece < min_module_size nodes, or empty)")
    et = cat(E)
    if et is not None:
        et = et[columns("communities_module_enhancers")]
    write(et, sm.output.enhancers, "communities_module_enhancers", "no module of this group and arm holds an enhancer")
    write(pd.DataFrame(S)[columns("communities_summary")], sm.output.summary, "communities_summary", "no network")
    rt = cat(R)
    if rt is not None:
        rt = rt[columns("communities_stability_runs")]
    write(rt, sm.output.runs, "communities_stability_runs", "no network of this group and arm has a module")
    log.counts("networks / with modules / modules", n=f"{len(S)} / {sum(1 for s in S if s['n_modules'])} / {sum(s['n_modules'] for s in S)}")


# ── matching between groups ──────────────────────────────────────────────────────────────────────────────────────────
def match_modules(memA, memB):
    """Rows (module_A, name_A, size_A, module_B, name_B, size_B, n_shared, jaccard, shared nodes) for every module pair
    sharing >= 1 node, + every module of either side without any partner (other side empty); best-match flags."""
    import pandas as pd
    sa = {m: set(d.node) for m, d in memA[memA.module != "none"].groupby("module", sort=False)}
    sb = {m: set(d.node) for m, d in memB[memB.module != "none"].groupby("module", sort=False)}
    na = dict(zip(memA.module, memA.module_name))
    nb_ = dict(zip(memB.module, memB.module_name))
    order = lambda m: int(m[1:])  # noqa: E731
    rows = []
    for a in sorted(sa, key=order):
        for b in sorted(sb, key=order):
            sh = sa[a] & sb[b]
            if sh:
                rows.append(dict(module_A=a, module_name_A=na[a], size_A=len(sa[a]), module_B=b, module_name_B=nb_[b], size_B=len(sb[b]),
                                 n_shared_nodes=len(sh), jaccard=len(sh) / len(sa[a] | sb[b]), shared_nodes=",".join(sorted(sh))))
    d = pd.DataFrame(rows, columns=["module_A", "module_name_A", "size_A", "module_B", "module_name_B", "size_B", "n_shared_nodes",
                                    "jaccard", "shared_nodes"])

    def best(col):
        if not len(d):
            return pd.Series([], dtype=bool)
        other = "module_B" if col == "module_A" else "module_A"
        r = d.assign(_o=[order(x) for x in d[other]]).sort_values([col, "jaccard", "n_shared_nodes", "_o"],
                                                                   ascending=[True, False, False, True], kind="mergesort")
        win = set(r.groupby(col, sort=False).head(1).index)
        return pd.Series([i in win for i in d.index], index=d.index)
    d["best_for_A"] = best("module_A")
    d["best_for_B"] = best("module_B")
    d["mutual_best"] = d.best_for_A & d.best_for_B
    extra = [dict(module_A=a, module_name_A=na[a], size_A=len(sa[a]), module_B=None, module_name_B=None, size_B=None, n_shared_nodes=0,
                  jaccard=0.0, shared_nodes="", best_for_A=False, best_for_B=False, mutual_best=False)
             for a in sorted(sa, key=order) if a not in set(d.module_A)]
    extra += [dict(module_A=None, module_name_A=None, size_A=None, module_B=b, module_name_B=nb_[b], size_B=len(sb[b]), n_shared_nodes=0,
                   jaccard=0.0, shared_nodes="", best_for_A=False, best_for_B=False, mutual_best=False)
              for b in sorted(sb, key=order) if b not in set(d.module_B)]
    return pd.concat([d, pd.DataFrame(extra)], ignore_index=True) if extra else d


def match_tables(sm, log):
    import pandas as pd
    p = sm.params
    files = dict(zip(p.membership_keys, list(sm.input.membership)))
    cache = {}

    def mem(vset, g, prior):
        k = f"{vset}|{g}|{prior}"
        if k not in files:
            cleo_fail("E901", f"no membership input for {k}")
        if k not in cache:
            cache[k] = read_cleo(files[k], "communities_membership")
        return cache[k]
    rows = []
    for vset in p.network_sets:
        for pr in p.pairs:
            lvl, A, B = pr["level"], pr["A"], pr["B"]
            for prior in p.priors:
                ma, mb = mem(vset, A, prior), mem(vset, B, prior)
                for call in p.calls:
                    for view in ("average", "consensus"):
                        na, nb = p.view_net[A][view], p.view_net[B][view]
                        x = ma[(ma.call == call) & (ma.network == na)]
                        y = mb[(mb.call == call) & (mb.network == nb)]
                        d = match_modules(x, y)
                        if not len(d):
                            continue
                        d.insert(0, "network_set", vset)
                        d.insert(1, "level", lvl)
                        d.insert(2, "group_A", A)
                        d.insert(3, "group_B", B)
                        d.insert(4, "prior", prior)
                        d.insert(5, "call", call)
                        d.insert(6, "view", view)
                        d.insert(7, "network_A", na)
                        d.insert(8, "network_B", nb)
                        rows.append(d)
    out = pd.concat(rows, ignore_index=True)[columns("communities_matching")] if rows else None
    write(out, sm.output.matching, "communities_matching",
          "no kept between-group comparison pair, or no module in any compared average / consensus network")
    log.counts("kept comparison pairs x network sets / matching rows", n=f"{len(p.pairs)} x {len(p.network_sets)} / {0 if out is None else len(out)}")


def collect_tables(sm, log):
    import pandas as pd
    for k, tab in (("modules", "communities_modules"), ("summary", "communities_summary"), ("runs", "communities_stability_runs")):
        fs = list(sm.input[k])
        parts = [read_cleo(f, tab) for f in fs]
        parts = [x for x in parts if len(x)]
        out = pd.concat(parts, ignore_index=True) if parts else None
        write(out, sm.output[k], tab, "every input table of this kind was empty")
        log.counts(f"{tab}: tables -> rows", before=len(fs), after=0 if out is None else len(out))


def main(snakemake):
    sys.stdout = sys.stderr = open(snakemake.log[0], "w")
    log = CleoLog(snakemake)
    mode = snakemake.params.get("mode", "group")
    if mode == "group":
        group_tables(snakemake, log)
    elif mode == "match":
        match_tables(snakemake, log)
    elif mode == "collect":
        collect_tables(snakemake, log)
    else:
        cleo_fail("E901", f"unknown mode {mode!r}")
    log.done()


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
