# scID source and license

The scoring sources under `inst/upstream/R/` come from scID 2.2 by Katerina
Boufea and Nizar N. Batada. Katerina Boufea implemented the original method.
The source comes from the [pinned BatadaLab/scID commit](https://github.com/BatadaLab/scID/tree/dba2e4e8cfb20acc0bffaf244b61fb1906de5a6c).

On 2026-11-25, `scID.R` was reduced to the precomputed-weight path,
and `normalization_functions.R` was reduced to the gene transform that
path uses. The mixture-model source in `fit_GMM.R` is unchanged.

scID and this distribution are licensed under GPL-3.0. See [COPYING](COPYING).
The complete source for this distribution is available in the
[scid_v2 repository](https://github.com/nbatada/scid_v2).

Cite Boufea K, Seth S, Batada NN. *iScience* 23(3), 100914 (2020).
[DOI](https://doi.org/10.1016/j.isci.2020.100914)
