# 6. The prior

Module 04 builds what is already known about the features: JASPAR 2024 motifs in the enhancers, enhancers within
25 kb of a gene's TSS, and a prebuilt general prior of the tissue (PCHi-C contacts, ChIP-Atlas binding; shipped for monocytes and islets) or your own, restricted to the run's features. The prior
enters the network fit as the shrinkage target; its strength is calibrated per group with a safety rule, so that the
prior alone cannot put an edge into a network.

| read | for |
|---|---|
| [Pipeline overview: 04 prior](../guide/overview.md#04-prior) | rules, targets (`prior_all`), outputs |
| [Methods](../METHODS.md) | the layers, the target Q = aL + (1 - a)I and the safety rule |
| [Config keys](../CONFIG.md) | `prior.*`, `cleo.calibration.*` |
| [Install: resource files](../INSTALL.md#5-resource-files) | the general priors and the other reference files |
| [Build your own prior](own_prior.md) | the file format, the builder, a worked example, `tools/check_prior.py` |
| [Citation and licence](../citation.md) | the sources to cite and their terms |
