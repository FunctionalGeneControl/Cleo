# Build your own prior

The prior is what is already known about how the features of a network may be linked. Cleo uses it as the shrinkage
target of the network fit: a known link is shrunk towards a non-zero value, an unknown one towards zero. This page
explains what Cleo does with a prior, the ways to supply one, the exact file format, how to build one with the
builder script, where to find data, and how to check it before a run.

## 1. What Cleo does with it

- **Mapping.** The general prior holds links between genomic regions and genes or TFs. Module 04 maps every region
  onto the peaks of your run (at least one shared base), so the same prior works for any peak set.
- **Built-in layers.** Cleo always adds two layers itself: TF motifs in the enhancer peaks (JASPAR 2024 CORE motif
  scan) and enhancer-gene links within 25 kb of a gene's TSS (from a RefSeq annotation). A general prior adds what
  cannot be computed from the data: TF binding, enhancer-promoter contacts, your own curated links.
- **Safety rule.** The prior strength `a` is chosen per group so that the prior alone cannot put an edge into a
  network: the built-in partial correlation of the prior must stay below the edge cut ([Methods](../METHODS.md)). An
  incomplete or partly wrong prior can therefore not create edges; it can only help the data decide.

## 2. Three ways to supply one

| way | config | when |
|---|---|---|
| a shipped tissue prior | `prior.tissue_preset: monocyte` or `islet` (downloaded from the Cleo resources record) | your cells are close to monocytes / macrophages or pancreatic islets |
| your own file | `prior.source: user` and `prior.user_parquet: my_prior.parquet` | any other tissue, or your own knowledge |
| build a file | `workflow/scripts/04_prior/builders/build_general_prior.R settings.yaml`, then `prior.source: user` | you have ChIP-seq peaks and / or PCHi-C (or other contact) tables |

v0.1.0 ships priors for monocytes / macrophages and pancreatic islets; for any other tissue, build your own with the
builder (section 4) and use `prior.source: user` (a tissue-agnostic prior is planned: ROADMAP.md).
With `entry_point: matrices` the prior is given as the prior edge list of the features instead
([Start from your own data](own_data.md#2-your-feature-matrices-entry_point-matrices)).

## 3. The file format

A parquet file with three columns (other columns are ignored):

| column | content |
|---|---|
| `node_1` | for a TF-binding layer: the TF (HGNC symbol); for a region-to-gene layer: the region |
| `node_2` | the region (TF-binding layer) or the gene (region-to-gene layer) |
| `method` | the layer's label, e.g. `ChIP-Atlas`, `PCHi-C_high_confidence`, `my_ABC_links` |

Rules (checked when the file is read, CLEO-E407): every row links exactly **one region** written `chr-start-end` with
plain whole numbers (BED-style, 0-based start) to **one gene or TF**; no empty values; end >= start. Duplicated rows
are removed. The method label is shown in the reports and tables (prior pairs by source) and can be left out of a run
with `prior.drop_methods`.

| node_1 | node_2 | method |
|---|---|---|
| CTCF | chr1-11095-11698 | ChIP-Atlas |
| chr1-915239-938701 | SAMD11 | PCHi-C_high_confidence |
| chr7-27150000-27152000 | HOXA1 | my_ABC_links |

## 4. The builder script

`build_general_prior.R` (env `workflow/envs/prior.yaml`) writes such a file from tables you prepared, with the same
checks, and a `<output>.summary.tsv` with the rows per layer and the md5 of every input and of the output:

```bash
Rscript workflow/scripts/04_prior/builders/build_general_prior.R settings.yaml
```

```yaml
tissue: my_tissue
output: general_prior_my_tissue.parquet
layers:                                  # every layer is optional
  pchic_high:         {file: pchic_high.tsv, region_column: region, gene_column: bait_gene}
  pchic_intermediate: {file: pchic_intermediate.tsv, region_column: region, gene_column: bait_gene}
  chip_atlas:         {file: chip.tsv, tf_column: tf, region_column: region}
```

| layer | label | input table |
|---|---|---|
| `pchic_high` | `PCHi-C_high_confidence` | one row per contact: the other-end region (`chr-start-end`) and the bait gene; `.` / empty genes are dropped |
| `pchic_intermediate` | `PCHi-C_intermediate_confidence` | the same; pairs already in the high tier are removed |
| `chip_atlas` | `ChIP-Atlas` | one row per peak: the TF and the region |
| `genehancer` | `Genehancer` | only from a file you obtained under your own licence (see Licences); off unless configured |
| `tss` | `TSS±25kb` | only to rebuild an old prior: the pipeline builds this layer itself |

Input tables can be `.tsv` / `.csv` (with a header), `.parquet` or `.rds`; columns by name or number.

### Worked example: ChIP-seq peaks + a PCHi-C table

1. **TF binding.** Download the peaks of the TFs you care about for your cell type (e.g. from ChIP-Atlas, see below)
   as BED files, and write one table `chip.tsv` with the columns `tf` and `region` (`chr-start-end`, e.g. from the
   BED columns 1-3: `chr1-11095-11698`).
2. **Contacts.** From a PCHi-C interaction table (e.g. CHiCAGO output) keep the interactions above your score cut
   (e.g. >= 5 for high, 3-5 for intermediate), and write `pchic_high.tsv` / `pchic_intermediate.tsv` with the columns
   `region` (the other end, `chr-start-end` in hg38) and `bait_gene` (the gene of the bait). Lift coordinates over to
   hg38 first if needed (not part of the script).
3. Run the builder with the settings above, and read `general_prior_my_tissue.parquet.summary.tsv`: one row per layer
   with its row count, and the md5 of every input.
4. Check the file: `python tools/check_prior.py general_prior_my_tissue.parquet` (same checks as CLEO-E407; rows per
   method, gene -> region and region -> gene rows, regions and genes per method).
5. Use it: `prior.source: user`, `prior.user_parquet: general_prior_my_tissue.parquet`; `snakemake --profile profiles/local prior_all` and
   look at the log of `prior_build_network` (rows per layer on your peak set; CLEO-W401 when a layer maps to no peak).

## 5. Where to get data

- **ChIP-Atlas** (Oki et al. 2018 EMBO Rep; Zou et al. 2024 Nucleic Acids Res): uniformly processed public ChIP-seq.
  Choose the cell-type class closest to your cells and a significance threshold (the peak call `-log10 q`); fewer,
  better-matched experiments are better than many unrelated ones. Cite ChIP-Atlas and the original experiments.
- **PCHi-C:** blood cell types (Javierre et al. 2016 Cell; including monocytes and macrophages), pancreatic islets
  (Miguel-Escalada et al. 2019 Nat Genet). Other region-to-gene evidence works the same way as a layer of its own:
  Hi-C or Micro-C loops anchored at a promoter, promoter-capture data of other tissues, ABC scores, eQTL-enhancer
  links. Give each its own method label.
- **Licences.** Use data whose terms allow your use and cite the sources. GeneHancer may not be redistributed or used
  in a pipeline without LifeMap's consent: Cleo never ships or downloads it (the skin preset, which has a GeneHancer
  layer, needs your own licensed copy of its file: CLEO-E808 otherwise); add it only from your own licensed copy, and
  never share a prior that contains it.

## 6. Check before a run, and what to expect

- `python tools/check_prior.py my_prior.parquet` before the run; `snakemake -n` then shows the planned jobs.
- In the run: the `prior_build_network` log lists the rows of every layer on your peaks; the run report shows the prior
  by source; the group reports show how many called edges are prior pairs, and module 12 compares the prior-informed
  networks with the data-only ones ([Reports](../REPORTS.md)).

## 7. How the shipped priors were built

What the files themselves show (`python tools/check_prior.py`, `resources/manifest.yaml`):

| preset | layers (rows) | sources |
|---|---|---|
| `monocyte` | ChIP-Atlas 10,485,989 (119 TFs); PCHi-C high 430,187; PCHi-C intermediate 208,938 | ChIP-Atlas; monocyte and macrophage PCHi-C (Javierre et al. 2016: monocytes and macrophages Mac0, Mac1, Mac2) |
| `islet` | ChIP-Atlas 477,348 (7 TFs); PCHi-C high 208,980 | ChIP-Atlas; islet PCHi-C (Miguel-Escalada et al. 2019) |

Neither has a GeneHancer or a TSS layer (Cleo builds the TSS layer itself). Both files are also in the `prior_networks/`
folder of the demo data record, as worked examples of a prior file: open one with pandas or arrow, or run
`python tools/check_prior.py general_prior_islet.parquet` to see the layer table of section 6. Which ChIP-Atlas cell-type classes and
thresholds were used is not recorded in the files.
