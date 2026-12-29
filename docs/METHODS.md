# Methods

What Cleo v0.1.0 computes, written from the code. Rule and script names are given so each step can be checked;
settings are the keys of `config/config.yaml` (defaults in brackets). Equations are rendered on the hosted
documentation site (and on GitHub).

In short: per sample, the network is a **ridge estimate of the precision (inverse covariance) matrix** of the
metacells x features matrix, shrunk towards a **target that carries the prior**. The prior strength is **calibrated**
per group so that the prior alone cannot put an edge into a network. The samples of a group are fitted jointly with a
**fused ridge**. Edges are **called** against a **no-prior permutation null** at one FDR per network, and nodes are
ranked by **PageRank**.

## Preprocessing and metacells (modules 01, 02)

Per sample (entry point `raw`): optional ambient RNA removal with CellBender (`prep_remove_ambient_rna`), RNA cell
QC (minimum / maximum detected genes, a per-sample mitochondrial cut at median + 3 MAD by default; `prep_rna_qc1_cells`),
RNA doublets with SOLO (`prep_remove_rna_doublets`), removal of mitochondrial and ribosomal genes (`prep_rna_qc2_genes`),
and an RNA embedding (2,000 HVGs, PCA with a per-sample elbow, kNN graph, UMAP, Leiden; `prep_embed_rna`). The ATAC side
is read into ArchR Arrow files with TSS-enrichment and fragment filters and ArchR doublet scores; SOLO and ArchR
doublet calls are combined (`prep_build_atac_arrow`, `prep_combine_doublet_calls`).

Metacells are made per sample with SEACells on the RNA embedding (`mc_assign_metacells`, `metacells.requested_metacells`
[150]). RNA counts are summed over the cells of each metacell (`mc_aggregate_rna`). Peaks are called once for the run
with ArchR / MACS2 on groups of sample x metacell cluster (fixed-width 501 bp peaks, reproducible in >= 2
pseudo-replicates, peaks touching the ArchR hg38 blacklist removed; `mc_call_peaks`); per-cell peak counts are summed over
each metacell's cells with usable ATAC (`mc_count_peaks`, `mc_aggregate_atac`), and metacells with fewer than
`metacells.atac.min_atac_cells` [3] ATAC cells are dropped. Each sample gets one metacell MuData (`mc_build_multiome`)
with raw counts in `layers['counts']` and X = log1p(CP10k).

With entry point `h5mu_qc`, the cells and per-cell peak counts of one multi-sample object are used as they are; the
gene QC, the embedding, SEACells and the summing are the same as above.

## Features (module 03)

Per sample, a gene or peak must be detected (count > 0) in at least `features.min_detected_fraction` [10 %] of the
sample's metacells; detected features are ranked by Seurat VST on the counts (`feat_rank_genes`, `feat_rank_peaks`).
The per-sample percentiles are combined across samples by their minimum (`features.rank_method: min`, i.e. a feature
must be variable in every sample). The run keeps the top `features.n_hvg` [1,000] genes (+ `features.force_include`;
`feat_combine_genes`) and the top `features.hvp_top_percent` [10 %] of peaks, then only the peaks that overlap an ENCODE
GRCh38 enhancer-like cCRE (pELS / dELS; `feat_combine_peaks`).

## Prior (module 04)

The prior is a list of region-gene / TF-region links, built per run (`prior_build_network`) from:

- a JASPAR 2024 motif scan of the variable enhancer-like peaks (CORE, and UNVALIDATED for genes without a CORE motif;
  motifmatchr p < 1e-5, hit centre within 150 bp of the peak centre, motifs on more than 10 % of the peaks keep their
  best hits; `prior_scan_motifs`),
- a TSS±25kb layer: every peak sharing at least one base with a RefSeq transcript TSS +/- 25 kb (`prior_tss_links`),
- a prebuilt general prior of the tissue (`prior.tissue_preset`; layers such as PCHi-C and ChIP-Atlas; the skin
  preset also has a GeneHancer layer, which `prior.drop_methods` can leave out)
  mapped onto all peaks of the peak set, or the user's own (`prior.user_parquet`).

TFs are the variable genes that are Lambert 2018 TFs with a JASPAR CORE motif (+ `prior.extra_tfs`; `prior_identify_tfs`).
The prior is then restricted to the variable genes and peaks (`prior_restrict_to_data`).

## Feature selection and matrices (module 05)

`cleo_select_features` picks the network features: the TFs; target genes (non-TF variable genes, at most
`features.n_targets` [100]; TFs can also be targets, `features.tf_target_mode`); and enhancers, i.e. variable
enhancer-like peaks whose midpoint is within `features.window_bp` [250 kb] of a target's TSS and more than
`features.min_tss_dist_bp` [2 kb] from any TSS (knownGene). Candidate enhancers of a target are ordered by their module
03 score (rounded to 2 decimals), then by a prior-support weight (3 x PCHi-C high + 2 x PCHi-C intermediate +
1 x GeneHancer; the TSS layer is not counted), then by distance (`select_lib.R`); features are added until
`features.max_features` [250]. Every selected feature must be detected in every sample. Per sample, the feature matrix
is metacells x features of log1p(CP10k), centred and scaled within the sample (`cleo_build_feature_matrix`).

## The model: prior-informed ridge with a target (module 05)

### Partial correlations from a ridge precision matrix

For one sample, let $Y$ be the $n \times p$ feature matrix ($n$ metacells, $p$ features, centred and scaled) and $S$
its maximum-likelihood covariance. Cleo estimates the precision matrix $\Omega$ with the targeted ridge estimator of
rags2ridges (`ridgeP`, type "Alt"; van Wieringen & Peeters 2016), which maximises

$$
\ln\lvert\Omega\rvert - \operatorname{tr}(S\,\Omega) - \frac{\lambda}{2}\,\lVert \Omega - T \rVert_F^2 ,
$$

for a ridge penalty $\lambda > 0$ and a symmetric positive-definite **target** $T$ towards which $\Omega$ is shrunk. An
edge's weight is the **partial correlation** of the two features given all others (`to_pcor`, `cleo_common.R`):

$$
\rho_{ij} = -\frac{\Omega_{ij}}{\sqrt{\Omega_{ii}\,\Omega_{jj}}} .
$$

### The prior enters as the target

The target is (`make_target`, `cleo_common.R`)

$$
Q = a\,L + (1 - a)\,I, \qquad L = D - A ,
$$

where $A$ is the 0/1 prior adjacency among the selected features (a pair counts once however many sources support it;
`cleo_prepare_real_prior`), $D$ the diagonal matrix of its degrees, $L$ the graph Laplacian, $I$ the identity and
$0 \le a < 1$ the **prior strength**. A prior pair $(i, j)$ has $Q_{ij} = -a$, so the partial correlation implied by
the target alone, the **built-in prior pcor**, is

$$
\rho^{Q}_{ij} = \frac{a}{\sqrt{(a\,d_i + 1 - a)(a\,d_j + 1 - a)}} \;\le\; a ,
$$

with $d_i \ge 1$ the prior degree of feature $i$. Cleo reports its largest value over the prior pairs,
$\rho^{Q}_{\max}$ (`builtin_prior_pcor`, `cleo_common.R`). With a strong penalty $\lambda$ the estimate approaches
the target, so a prior pair could reach an edge's size from the prior alone; the safety rule below prevents that.

Two **prior arms** are fitted for every group (`cleo.arms.priors`): `real` (the prior, with a calibrated $a$) and
`identity` (data-only: target $I$, $a = 0$). `daie` (rags2ridges' data-driven target) is optional.

### Cross-validation loss

Every penalty is chosen by `cleo.k_fold` [10]-fold cross-validation over the metacells with the held-out negative
log-likelihood (`neg_loglik`, `cv_curve`, `cleo_common.R`): for fold $f$ with training covariance $S_{-f}$ and
held-out covariance $S_f$,

$$
\mathrm{CV}(\lambda) = \frac{1}{k}\sum_{f=1}^{k}\Big[-\ln\lvert\hat\Omega_{-f}(\lambda)\rvert + \operatorname{tr}\big(S_f\,\hat\Omega_{-f}(\lambda)\big)\Big].
$$

The folds are made with a fixed seed of 42 (`make_folds`, `cleo_common.R`; not the config seed) and saved; the
calibration, the ridge tuning and the fusion use the same folds. A penalty with a failed fit in any fold is excluded
from the choice, and the failure is counted in the log.

### Prior strength a: calibration with the safety rule

`cleo_calibrate_prior` (one sample): for each $a$ on `cleo.calibration.a_grid`, the ridge penalty is chosen by CV over
the lambda grid, the sample is refitted on all its metacells at that penalty, and the network's **edge cut** $c(a)$ is
found. With `cleo.calibration.safety_mode: perm` [default] the edge cut is the calling rule itself: the no-prior
permutation null at that penalty (below), one FDR over all pairs at `cleo.calling.network_fdr` [0.15], edge cut = the
weakest $\lvert\rho\rvert$ called. The value $a$ is **safe** in the sample if

$$
\rho^{Q}_{\max}(a) \;<\; m \cdot c(a),
$$

with the safety margin $m$ = `cleo.calibration.safety_margin` [0.9] (`calib_safe`, `cleo_common.R`). If nothing is called, $c(a) = \infty$ and $a$ is safe: nothing, the prior included,
can pass the cut. For a sample whose own network is empty even at $a = 0$, a note in the log says so.

`cleo_choose_prior_strength` (one group): with `choice_rule: best` [default], the chosen $a$ is the value that is safe
in **every** sample of the group and has the lowest mean CV loss. The run stops (CLEO-E510) if no value is safe, which
cannot happen when $0$ is on the grid. The data-only arms get $a = 0$ directly. The choice is written to
`prior_strength.yaml` (`a`, `b` = 1 - a, `target_type`).

### Ridge penalty (λR)

`cleo_tune_ridge`: per sample, with the group's target, CV over `cleo.ridge.lambda_grid` (log-spaced, 100 values from
$10^{-3}$ to $10^{10}$); `lambda_min` (lowest mean held-out loss) is used downstream, `lambda_1se` is reported. A
lambda at the edge of the grid is flagged in the log.

### Fused ridge (λF)

`cleo_fit_fusion`: all $G \ge 2$ samples of a group are fitted jointly with rags2ridges `ridgeP.fused`
(Bilgrau et al. 2020), which maximises

$$
\sum_{g=1}^{G} n_g\Big[\ln\lvert\Omega_g\rvert - \operatorname{tr}(S_g\,\Omega_g)\Big]
- \sum_{g=1}^{G}\frac{\lambda_{gg}}{2}\,\lVert\Omega_g - T_g\rVert_F^2
- \sum_{g < h}\frac{\lambda_F}{2}\,\big\lVert(\Omega_g - T_g) - (\Omega_h - T_h)\big\rVert_F^2 .
$$

The diagonal penalties are each sample's own ridge penalty scaled by its number of metacells,
$\lambda_{gg} = n_g \cdot \lambda_{\min,g}$ (because `ridgeP.fused` weights the likelihood by sample size and `ridgeP`
does not), and one shared **fusion penalty** $\lambda_F$ sits off the diagonal. $\lambda_F$ is chosen by k-fold CV on
the same folds (a one-dimensional search over $\log\lambda_F$ in `cleo.fusion.lambda_range` [0.01 to $10^4$], the held-out loss
summed over folds and samples, each weighted by its number of held-out metacells). A larger $\lambda_F$ pulls the samples' networks together; $\lambda_F = 0$
gives each sample its own ridge fit. The chosen $\lambda_F$ is therefore also a readout of how similar the samples of
a group are. A penalty at the edge of the range is flagged in the log; the folds can run in parallel
(`cleo.fusion.threads`) with identical results.

## Sample-level and fused networks

For every group and prior arm (`cleo_build_network`, `cleo_build_sample_network`), the networks are:

| network | what |
|---|---|
| `fused_<sample>` | each sample's partial correlations from the fused fit |
| `average` | the mean of the fused per-sample partial correlations (precision matrices are never averaged) |
| `consensus` | the pairs called in >= k of the fused per-sample networks with the same sign (`cleo.consensus_min_samples`: `all` [default], `majority` = more than half, or k); its pcor is the average's |
| `single_<sample>` | a ridge-only fit of the sample on all its metacells, at its own lambda_min with the group's target (no fusion) |
| `ridge_<sample>` | a group with one sample: its ridge-only network (no fusion) |

How they relate:

- **Single-sample** networks (`single_<sample>`) use only that sample's metacells. They are independent of each
  other, which makes them the input of the **replication** of edges between samples (`cleo_replicate_edges`) and of the
  **fusion effect** (fused vs single network of the same donor, `cleo_fusion_effect`).
- **Fused per-sample** networks (`fused_<sample>`) borrow strength from the other samples of the group through
  $\lambda_F$; with few metacells per sample they are more stable than the single-sample fits, at the cost of being
  pulled towards the group.
- The **average** is the group-level network: one partial correlation per pair, called against the matching null
  average (below). The **consensus** keeps only pairs every (or k) sample calls with the same sign: a stricter
  group-level view that depends on the number of samples.

All five kinds are called in the same way and written side by side (`called/<call>/<network>/`), so every downstream
table can be made for each.

## Calling: permutation FDR against the no-prior null

`cleo.calling.mode: perm_noprior` [default] (`cleo_perm_null_group`, `cleo_perm_null_sample`, `perm_null.R`,
`perm_lib.R`; call in `cleo_call_network`, `call_perm.R`).

**The null.** Within each sample every feature column is shuffled independently across the metacells (this breaks
every dependence between features but keeps each feature's values), and the shuffled data are refitted with the
**identity target** (no prior) and the **same penalties** as the real fit (a sample's lambda_min; a fused group: the
fusion fit's whole penalty matrix). The null average is the mean of the null per-sample pcors, as for the real
average. For a network with real values $t_i = \lvert\rho_i\rvert$ over its pairs $i$, the expected null count of
pair $i$ over $B$ = `cleo.calling.n_perm` [500] shuffles is

$$
E(t_i) = \frac{1}{B}\sum_{b=1}^{B} \#\big\{\, j : \lvert\rho^{(b)}_j\rvert \ge t_i \,\big\},
$$

counted over all pairs $j$ of the null fit $b$ (`perm_exceed`, `perm_null_ridge_expected`).

**The FDR.** With $R(t) = \#\{ j : t_j \ge t \}$ the number of real pairs at least as strong as $t$
(`perm_qvalues`),

$$
\widehat{\mathrm{FDR}}(t_i) = \min\!\Big(1,\ \frac{E(t_i)}{R(t_i)}\Big), \qquad
q_i = \min_{j \,:\, t_j \le t_i} \widehat{\mathrm{FDR}}(t_j),
$$

and the called network is every pair with $q_i \le$ `cleo.calling.network_fdr` [0.15]: one FDR over all pairs of the
network (Storey & Tibshirani 2003; the permutation estimate of SAM, Tusher et al. 2001). Because $q$ is non-increasing
in $\lvert\rho\rvert$, the call is a threshold: every pair with $\lvert\rho\rvert$ at or above the weakest called
value (`cutoff_abs_pcor`) is called. A consensus is made from its members' calls (same sign in >= k), with $q$ = the
k-th smallest member $q$. The seed of each null is the config seed plus a fixed hash of the network's key (written to
`null_summary.tsv`).

**Prior floor.** A called **prior** pair whose $\lvert\rho\rvert$ is not larger than the built-in prior pcor
$\rho^{Q}_{\max}$ is removed (counted, CLEO-W511); non-prior pairs are never floored.

**Edge types and classes.** Every called pair gets an edge type (`enh-gene`, `enh-TF`, `enh-enh`, `TF-gene`,
`gene-gene`, `TF-TF`) and an edge class: direct regulatory (enhancer-gene, enhancer-TF), indirect regulatory
(TF-gene, gene-gene, TF-TF) or conditional co-accessibility (enhancer-enhancer). A paths table lists
TF → enhancer → TF / gene chains through the called network (capped at `cleo.calling.max_paths`, CLEO-W513).

**Block null.** A supplementary block null (`cleo.calling.block_null`, on by default) moves every enhancer column of
a sample with one shared row order and calls the direct-regulatory pairs against it; it is reported next to the main
call (`block_edges.tsv.gz`, `block_null.tsv`) and does not change it unless `block_null.downstream: true`.

**Other modes.** The older modes `global_fdr` (fdrtool local FDR, estimated network FDR <= network_fdr) and
`local_p` (P(non-null) > `cleo.network.p_cuts`) are still available.

## PageRank

On every called network (`call_pagerank`, `call_lib.R`): igraph PageRank (prpack), undirected, edge weights
$w_{uv} = \lvert\rho_{uv}\rvert$, damping $d$ = `cleo.calling.pagerank_damping` [0.85], over every node of the network
(TFs, genes and enhancers, $N$ nodes):

$$
\mathrm{PR}(v) = \frac{1 - d}{N} + d \sum_{u \sim v} \frac{w_{uv}}{s_u}\,\mathrm{PR}(u), \qquad s_u = \sum_{x \sim u} w_{ux},
$$

where $s_u$ is the node's strength. Isolated feature nodes (no called edge) are kept in the graph; PRPACK spreads
the rank of such dangling nodes uniformly over all nodes. Ranks are therefore among all nodes, enhancers included. `pagerank.tsv` also
gives each node's degree and strength.

## Comparisons (module 05)

All comparisons read the called networks; nothing is refitted. Per group: replication of edges between separately
fitted samples (`cleo_replicate_edges`), the effect of fusion per donor (fused vs single-sample network;
`cleo_fusion_effect`), and the 2 x 2 table prior arm x fit (`cleo_compare_arms`). Between groups, within a grouping
level (`cleo_compare_groups`): per-donor Jaccard, the fused average / consensus views, k groups vs the rest, and sign
flips. The reference is the group(s) whose samples all have Timepoint 0.

## Network summary (module 12)

Tables on the called networks (`ns_*` rules): TF annotation (Lambert 2018 + UniProt), expression and accessibility of
every network feature per sample and group, the value of the prior (real vs data-only arm, per network, call and edge
type), the value of fusion (fused vs single-sample, per donor), and network modules (Leiden, RBConfiguration, weights
|pcor|, per connected piece, named by the top-PageRank TF / gene, with a stability check over seeds and resolutions).
The only refit in module 12 is the paired bootstrap of the prior effect per sample (`ns_prior_effect_sample`):
real vs identity single-sample fits on the same `n_boot` [2000] metacell resamples.

## Randomness

One seed (`seed` [42]) for every script; the CV folds use a fixed seed of 42 in the code. Derived seeds: the
permutation nulls (seed + a hash of the network key), the bootstrap (seed + the sample's index in the sorted sample
list), the module stability re-runs (seed + 1 ...). GPU steps (CellBender, SOLO) are not bit-for-bit reproducible.

## References

- Bilgrau AE, Peeters CFW, Eriksen PS, Bøgsted M, van Wieringen WN (2020). Targeted fused ridge estimation of inverse
  covariance matrices from multiple high-dimensional data classes. *Journal of Machine Learning Research* 21:1-52.
- Storey JD, Tibshirani R (2003). Statistical significance for genomewide studies. *PNAS* 100:9440-9445.
- Tusher VG, Tibshirani R, Chu G (2001). Significance analysis of microarrays applied to the ionizing radiation
  response. *PNAS* 98:5116-5121.
- van Wieringen WN, Peeters CFW (2016). Ridge estimation of inverse covariance matrices from high-dimensional data.
  *Computational Statistics & Data Analysis* 103:284-303.
