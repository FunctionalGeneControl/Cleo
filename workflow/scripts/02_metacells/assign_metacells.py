"""Rule mc_assign_metacells: SEACells on the RNA cells of one sample (CPU).

Ported from GenerateRNAMetacells.py (T2D = MONO V2; Skin differs only in summarize_layer, :104). Old lines (Skin
<Skin pipeline>/scripts/metacelling/mcRNA/GenerateRNAMetacells.py):
    n_SEACells = math.ceil(requested_mcs)                                                [:52]
    model = SEACells.core.SEACells(adata, build_kernel_on='X_pca', n_SEACells=n_SEACells,
                                   n_waypoint_eigs=n_waypoint_eigs, convergence_epsilon=1e-5)   [:58-62]
    model.construct_kernel_matrix(); sns.clustermap(M.toarray()[:500, :500])            [:64-70]
    model.initialize_archetypes(); SEACells.plot.plot_initialization(...)               [:74-77]
    model.fit(min_iter=10, max_iter=100)                                                 [:81]
    model.plot_convergence(...)                                                          [:85]
    for _ in range(5): model.step()                                                      [:90-91]
    adata.write(<single cells with obs['SEACell']>)                                      [:100]
    SEACells.core.summarize_by_SEACell(adata, 'SEACell', summarize_layer=...)            [:104]  -> mc_aggregate_rna
    plot_2D(colour_metacells False/True), plot_SEACell_sizes(bins=5)                     [:110-116]
Changes (each traced to a decision):
  * input = the RNA cells (embedded, or selected + re-embedded), not the QC'd h5mu.
  * kernel built on the first k PCs chosen by the elbow, obsm['X_pca_elbow'] (rows 11/12; old: all 50 PCs of X_pca).
  * seed: np.random.seed(seed) (+ python random) right before the model (rows 7/31: 42). SEACells 0.3.3 draws
    with np.random in initialize_archetypes (core.py:121) and initialize (core.py:170); palantir 1.4.5 seeds its own
    waypoint sampling (seed 20) and diffusion maps (seed 0).
  * CPU only: use_gpu=False written out (old: not passed = False).
  * fail if not converged, CLEO-E302. SEACells 0.3.3 raises RuntimeWarning as an exception when it
    does not converge (core.py:561-562); that is caught, and the RSS trajectory is re-checked with the same rule.
  * convergence_epsilon / min_iter / max_iter / extra steps / kernel neighbours / waypoint eigenvectors from the config,
    old values as defaults. NOTE: kernel_n_neighbors also sets how many diffusion
    components SEACells uses to place its starting points (core.py:219 n_components=self.n_neighbors).
  * n metacells >= n cells -> CLEO-E301; >= 5 % of metacells with only 1 cell -> warning CLEO-W301.
  * the single-cell object with obs['SEACell'] is KEPT ("important for users"), as old :100. As in the old
    object, its neighbour graph is the one SEACells built for its kernel (build_graph.py:130), not the 10-neighbour one.
  * summing counts moves to mc_aggregate_rna; an assignment table is written for the later rules.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from cleo_errors import cleo_fail, cleo_warn  # noqa: E402
from cleo_log import CleoLog  # noqa: E402
from cleo_rna import set_seeds  # noqa: E402

KERNEL_KEY = "X_pca_elbow"  # written by prep_embed_rna
SINGLE_CELL_WARN_FRACTION = 0.05  # warn if 5 % or more of the metacells hold exactly one cell


def converged_by_rss(rss, threshold):
    """Re-check of SEACells' own rule (core.py:549): converged if, at some fit iteration, |RSS[i-1]-RSS[i]| <
    threshold (threshold = epsilon x RSS at initialisation, core.py:184-185). rss[0] = initial RSS.
    Only the fit iterations are passed in (not the extra steps). Returns (converged, first iteration)."""
    for i in range(1, len(rss)):
        if abs(rss[i - 1] - rss[i]) < threshold:
            return True, i
    return False, None


def fit_seacells(adata, n_metacells, n_waypoint_eigs, kernel_n_neighbors, epsilon, min_iter, max_iter,
                 extra_steps, seed, plots=None, log=None, sample=""):
    """Returns (model, n_fit_iterations, converged_at). adata.obs['SEACell'] is set (after the extra steps)."""
    import matplotlib.pyplot as plt
    import SEACells
    import seaborn as sns

    set_seeds(seed)
    model = SEACells.core.SEACells(adata, build_kernel_on=KERNEL_KEY, n_SEACells=int(n_metacells),
                                   use_gpu=False, n_waypoint_eigs=int(n_waypoint_eigs),
                                   n_neighbors=int(kernel_n_neighbors), convergence_epsilon=float(epsilon))
    model.construct_kernel_matrix()
    if plots:
        g = sns.clustermap(model.kernel_matrix.toarray()[:500, :500])  # [:68-70]
        g.fig.savefig(plots["clustermap"], dpi=300, bbox_inches="tight")
        plt.close(g.fig)
    model.initialize_archetypes()
    if plots:
        SEACells.plot.plot_initialization(adata, model, save_as=plots["waypoints"], show=False)
        plt.close("all")
    not_converged = False
    try:
        model.fit(min_iter=int(min_iter), max_iter=int(max_iter))
    except RuntimeWarning:  # SEACells 0.3.3 raises it when not converged (core.py:561-562)
        not_converged = True
    n_fit = len(model.RSS_iters) - 1
    ok, at = converged_by_rss(model.RSS_iters, model.convergence_threshold)
    if plots:
        model.plot_convergence(save_as=plots["convergence"], show=False)
        plt.close("all")
    if not_converged or not ok:
        cleo_fail("E302", f"{sample}: no convergence after {n_fit} iterations (max_iter {max_iter}; "
                          f"threshold {model.convergence_threshold:.4g}; last RSS change "
                          f"{abs(model.RSS_iters[-2] - model.RSS_iters[-1]):.4g})")
    for _ in range(int(extra_steps)):  # [:90-91]; step() rewrites adata.obs['SEACell'] (core.py:513-515)
        model.step()
    if log is not None:
        log.counts("SEACells iterations: fit (converged at) + extra steps", n=f"{n_fit} ({at}) + {extra_steps}")
    return model, n_fit, at


def size_checks(labels, n_requested, sample, log=None):
    """Logs the size distribution; W301 when >= 5 % of metacells hold exactly one cell. Returns sizes."""
    import pandas as pd

    sizes = pd.Series(labels).value_counts()
    singles = int((sizes == 1).sum())
    frac = singles / len(sizes)
    if log is not None:
        log.counts("metacells requested -> with >= 1 cell", before=n_requested, after=len(sizes))
        log.info(f"cells per metacell: min {sizes.min()}, median {sizes.median():.0f}, mean {sizes.mean():.1f}, "
                 f"max {sizes.max()}; metacells with 1 cell: {singles} ({100 * frac:.1f} %)")
    if frac >= SINGLE_CELL_WARN_FRACTION:
        cleo_warn("W301", f"{sample}: {singles} of {len(sizes)} metacells ({100 * frac:.1f} %) contain one cell "
                          f"({len(labels)} cells, {n_requested} metacells requested)")
    return sizes


def main(snakemake):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd
    import scanpy as sc
    import SEACells

    sys.stdout = sys.stderr = open(snakemake.log[0], "w")
    log = CleoLog(snakemake)
    p = snakemake.params
    sample = snakemake.wildcards.sample
    seed = int(p.seed)
    from importlib.metadata import version

    log.info(f"SEACells {version('SEACells')} | palantir {version('palantir')} | scanpy {version('scanpy')} | "
             f"CPU only | threads {snakemake.threads}")

    adata = sc.read_h5ad(snakemake.input.h5ad)
    if KERNEL_KEY not in adata.obsm:
        cleo_fail("E205", f"{sample}: obsm[{KERNEL_KEY!r}] missing (is the input the prep_embed_rna output?)")
    n_mc = int(p.requested_metacells)  # old math.ceil of an integer = the same integer [:52]
    log.counts("cells in", n=adata.n_obs)
    log.counts("kernel PCs (elbow, obsm['X_pca_elbow'])", n=adata.obsm[KERNEL_KEY].shape[1])
    if n_mc >= adata.n_obs:
        cleo_fail("E301", f"{sample}: {n_mc} metacells requested for {adata.n_obs} cells")
    log.info(f"mean cells per metacell will be {adata.n_obs / n_mc:.1f}")

    plots = {k: snakemake.output[k] for k in ("clustermap", "waypoints", "convergence")}
    model, n_fit, at = fit_seacells(adata, n_mc, p.n_waypoint_eigs, p.kernel_n_neighbors, p.convergence_epsilon,
                                    p.min_iter, p.max_iter, p.extra_steps, seed, plots=plots, log=log, sample=sample)
    adata.obs["SEACell"] = adata.obs["SEACell"].astype(str)
    size_checks(adata.obs["SEACell"].values, n_mc, sample, log=log)
    adata.uns["cleo_seacells"] = {"requested_metacells": n_mc, "kernel_key": KERNEL_KEY,
                                  "kernel_n_pcs": int(adata.obsm[KERNEL_KEY].shape[1]),
                                  "kernel_n_neighbors": int(p.kernel_n_neighbors),
                                  "n_waypoint_eigs": int(p.n_waypoint_eigs),
                                  "convergence_epsilon": float(p.convergence_epsilon), "min_iter": int(p.min_iter),
                                  "max_iter": int(p.max_iter), "fit_iterations": int(n_fit),
                                  "converged_at": int(at), "extra_steps": int(p.extra_steps), "seed": seed}
    adata.write(snakemake.output.cells_h5ad)  # (old :100)
    for key, colour in (("assignments_png", False), ("assignments_coloured_png", True)):  # [:110-113]
        SEACells.plot.plot_2D(adata, key="X_umap", colour_metacells=colour, save_as=snakemake.output[key], show=False)
        plt.close("all")
    SEACells.plot.plot_SEACell_sizes(adata, bins=5, save_as=snakemake.output.sizes_png, show=False)  # [:116]
    plt.close("all")

    pd.DataFrame({"barcode": adata.obs_names, "Sample_ID": sample, "SEACell": adata.obs["SEACell"].values}).to_csv(
        snakemake.output.assignments, sep="\t", index=False)
    rss = list(model.RSS_iters)
    pd.DataFrame({"iteration": range(len(rss)), "RSS": rss,
                  "phase": ["init"] + ["fit"] * n_fit + ["extra"] * (len(rss) - 1 - n_fit)}).to_csv(
        snakemake.output.fit_tsv, sep="\t", index=False)
    log.done()


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
