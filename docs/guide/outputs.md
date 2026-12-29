# Outputs

Everything a run writes is under `output_dir` (default `output/`), in three trees with the same layout:

```
<output_dir>/results/<NN_module>/<level>/<id>/<file>      the results
<output_dir>/logs/<NN_module>/<level>/<id>/<rule>.log     one log per job
<output_dir>/benchmarks/<NN_module>/<level>/<id>/<rule>.tsv   run time and memory per job
level = global | sample/<sample> | group/<group>[/<prior>]
```

This page says where to look first. Every file and column is listed in
[Output files and columns](../OUTPUTS.md).

## Where to look first

| question | file |
|---|---|
| what did the run produce, in one page? | `results/10_reports/index.html` (the run report; links to every group and sample report; [Reports](../REPORTS.md)) |
| did every sample get through every stage? | `results/10_reports/run_summary/run_summary.html` (`snakemake --profile profiles/local run_summary_all --forcerun report_run_summary`) |
| which features are in the networks? | `results/05_cleo/global/features/selected_features.tsv` |
| which prior strength was chosen, and was it safe? | `results/05_cleo/group/<group>/real/calibration/prior_strength.yaml` and `calibration_summary.tsv` |
| the network of a group | `results/05_cleo/group/<group>/<prior>/called/<call>/average/called_edges.tsv.gz` (fused average) and `.../consensus/` |
| the network of one sample | `.../called/<call>/fused_<sample>/` (from the fused fit) and `.../single_<sample>/` (fitted alone) |
| how many edges of each type, at what cut-off | `.../called/<call>/calling_summary.tsv` (one row per network) |
| the most central nodes | `.../called/<call>/<network>/pagerank.tsv`, all networks in `pagerank_all.tsv.gz` |
| what changes between groups | `results/05_cleo/global/comparison/<level>/comparisons_summary.tsv`, `between_group_edges.tsv.gz`, `k_vs_rest_edges.tsv.gz` |
| what the prior adds | `results/12_network_summary/group/<group>/value_of_prior/summary.tsv` |
| network modules | `results/12_network_summary/group/<group>/<prior>/communities/` |

`<prior>` is `real` (prior-informed) or `identity` (data-only); `<call>` is `perm0.15` with the default calling.
Which network to use for what is discussed in [Methods](../METHODS.md#sample-level-and-fused-networks) and the
[FAQ](../faq.md#single-sample-fused-average-or-consensus-which-network-should-i-use).

## Reading the tables

- Tables are tab-separated (`.tsv`, `.tsv.gz`); large internal matrices are `.parquet`; single-cell objects are
  `.h5mu` / `.h5ad`. `.rds` files are internal (never an entry point or a user-facing output).
- A table that can have no rows (for example `called_edges.tsv.gz` of an empty network) is still written; its first
  line is `# CLEO: this step ran; 0 rows passed (<reason>)`, then the header. Read such files with
  `cleo_read_table()` (R) or `read_table()` (Python) from `workflow/scripts/common/cleo_tables.*`, or skip that
  first line yourself.
- Edges are undirected pairs `node_1`, `node_2`. Node types are `TF`, `HVG` (a target gene) and `Enhancer`;
  enhancers are named by their region.
- Module 12 writes `README_columns.tsv` next to its tables, describing every column.

## Logs

Every script logs, in this order: a header (rule, wildcards), `INPUT` lines, `PARAM` lines, `COUNT` lines
(`before -> after`), `OUTPUT` lines and `FINISHED in N s` ([code conventions](https://github.com/FunctionalGeneControl/Cleo/blob/main/CONVENTIONS.md#6-logging)).
Coded stops (`[CLEO-Exxx]`) and warnings (`[CLEO-Wxxx]`) appear in the log of the job that raised them; the run
summary lists every code found in the logs.
