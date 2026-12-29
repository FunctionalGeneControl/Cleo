# scripts/04_prior/builders

Resource builders for module 04. They are NOT pipeline rules: run them once, check the
output, then put the file on Zenodo or into `resources.cache_dir` under the name in `resources/manifest.yaml`.
Both use the `prior.yaml` env (`conda env create -f workflow/envs/prior.yaml`; conda, never mamba).

## build_jaspar_pwms.R: the two JASPAR 2024 PWM files

```
Rscript workflow/scripts/04_prior/builders/build_jaspar_pwms.R JASPAR2024.sqlite <out_dir>
```
- Input: `https://jaspar.elixir.no/download/database/JASPAR2024.sqlite` (md5 `9b1bf9fd405e8b7b3d5c2d010fe21109`; the script
  stops on any other md5).
- Output: `JASPAR2024_CORE_pwm.rds` (CORE, human + mouse, latest versions, 872 PWMs) and
  `JASPAR2024_UNVALIDATED_pwm.rds` (UNVALIDATED, human, 303 PWMs); `toPWM()` defaults; names = matrix IDs.
- It prints each file's md5 (depends on the R that wrote it) and its content fingerprint. `prior_scan_motifs` and
  `prior_identify_tfs` check the fingerprint against `resources/manifest.yaml` (CLEO-E406).

## build_general_prior.R: a per-tissue general prior

```
Rscript workflow/scripts/04_prior/builders/build_general_prior.R settings.yaml
```
The settings file names the tissue, the output parquet and each layer's input file (the header of the script lists
every key). Every layer is optional. The method labels are exactly Skin's.

| layer | method label | input | note |
|---|---|---|---|
| `pchic_high` | `PCHi-C_high_confidence` | table with a region column (`chr-start-end`) and a bait-gene column | distinct; `.` / empty genes dropped |
| `pchic_intermediate` | `PCHi-C_intermediate_confidence` | the same | pairs already in the high tier removed (kept for skin and monocyte) |
| `chip_atlas` | `ChIP-Atlas` | table TF, region | region IDs rewritten as plain integers |
| `genehancer` | `Genehancer` | the user's OWN GeneHancer GFF + tissues file, or a filtered links table | OFF unless configured; see the licence below |
| `tss` | `TSS±25kb` | RefSeq GTF | OFF by default: the pipeline builds this layer itself (rule `prior_tss_links`) and drops a general prior's own TSS rows |

Checks before writing (as Skin's builder): every region ID is `chr-start-end` with plain whole numbers, every row links
exactly one region to one gene/TF, no duplicated rows within a layer, no `AS1` gene (the old hyphen-splitting bug).
It writes `<output>` (parquet, zstd) and `<output>.summary.tsv` (rows per layer, md5 of every input and of the output).

**GeneHancer licence.** LifeMap's academic terms (28 Apr 2026) do not allow redistribution or
incorporation of GeneHancer into a pipeline or tool, nor its use to operate a statistical-learning system, without
LifeMap's written consent. So Cleo never downloads, bundles or ships GeneHancer data; the builder adds the layer only
from a file the user obtained under their own licence, prints only counts for it, and a shipped prior must be built
without it. A prior that contains the layer can be run without it with `prior.drop_methods: [Genehancer]`.
The GFF is parsed by hand, keeping ALL connected genes of an element: `rtracklayer::import()` keeps one value of a
repeated attribute (the last connected gene), which was the bug of the old monocyte prior.

**Rebuilding the Skin Sept 2026 prior** (`General_Skin_PN_Sept2026.parquet`, made by
`build_skin_prior_Sept2026.R` + `genehancer_skin_prior_Sept2026.R`): layers `pchic_high`
(`High_confidence_pchic_ready.rds`), `pchic_intermediate` (`medium_confidence_pchic_ready.rds`), `chip_atlas`
(`chip_ready.rds`), `genehancer` (tissue names `keratinocyte`, `Keratinocyte (epidermal epithelial cell)`, `NHEK`; score
>= 1) and `tss` (`hg38.ncbiRefSeq.gtf.gz`). On the laptop inputs this gives the logged 246,688 / 66,046 / 86,308 rows
(the module 04 Skin reproduction does exactly that, `tests/reproduction/module04/run_skin_prior.sh`).

**Monocyte and islet priors.** The old monocyte prior (`GeneralPN_Feb2026`) has the TSS gene-body bug and one
GeneHancer gene per element; the T2D prior is unchecked. Rebuild both with this script, without the `tss` layer (the
pipeline builds it). The PCHi-C inputs must first be prepared as region / bait-gene tables in hg38 (Javierre 2016 for
monocytes: CHiCAGO >= 5 = high, 3-5 = intermediate; the liftover step is not part of this script).
