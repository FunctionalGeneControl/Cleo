# Citation and licence

## Citing Cleo

If you use Cleo, please cite it with the metadata in `CITATION.cff` (GitHub shows a "Cite this repository" button for
this file). The paper reference and the software DOI are still to be added (marked `TODO` in the file).

The data are on Zenodo: Cleo demo data (feature matrices, feature tables and priors of the monocyte and pancreatic
islet (T2D) analyses), DOI [10.5281/zenodo.25754011](https://doi.org/10.5281/zenodo.25754011), CC BY 4.0; Cleo
resources v0.1.0 (reference files of the Cleo pipeline), DOI
[10.5281/zenodo.25751620](https://doi.org/10.5281/zenodo.25751620), licences of the sources (see its README).

```yaml
--8<-- "CITATION.cff"
```

Please also cite the methods and resources Cleo builds on that your run used, for example: SEACells (metacells),
CellBender and SOLO (preprocessing), ArchR and MACS2 (ATAC, peaks), Seurat (variable features), JASPAR 2024 and
motifmatchr (motifs), the ENCODE cCREs (enhancer-like regions), the Lambert 2018 human TF list, rags2ridges (ridge and
fused ridge precision estimation), and the sources of your general prior (e.g. PCHi-C, ChIP-Atlas, GeneHancer). The
methods behind each step are described in [Methods](METHODS.md).

## Licence

Cleo is released under the MIT licence (`LICENSE`):

```text
--8<-- "LICENSE"
```

The reference files a run uses (`resources/manifest.yaml`) have their own licences and terms of use; check them for
your use. For example, `prior.drop_methods` can leave the GeneHancer layer out of the general prior.
