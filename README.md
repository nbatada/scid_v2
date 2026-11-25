# scID for Seurat and AnnData

Fit signed scID signatures from a labeled reference and score cells in a
separate query. Seurat and AnnData use the same R implementation of the scID
2.2 precomputed-weight scoring path. Release 0.1.0 is the version of these
interfaces. [Original scID](https://github.com/BatadaLab/scID)

## Install

Install the R package for either interface. The Python client runs `Rscript`,
which must find the same R package version in its R library. Use a
project-specific R library and Python environment if you need to keep
dependencies fixed.

```r
install.packages(c("remotes", "Matrix", "mclust"))
remotes::install_github("nbatada/scid_v2", ref = "v0.1.0", upgrade = "never")
```

For Seurat objects, install `SeuratObject` 5 or later. For Python 3.10 or
later, install `jsonlite` in the R library that `Rscript` can find, then
install the wheel.

```r
install.packages("jsonlite")
```

```sh
python -m pip install "https://github.com/nbatada/scid_v2/releases/download/v0.1.0/scid_v2-0.1.0-py3-none-any.whl"
```

To **fit weights** from a labeled reference, also install the original
scID 2.2 and its dependencies. Use the Bioconductor release matched to
your R version. Scoring with supplied weights needs only the packages above.

```r
install.packages("BiocManager")
BiocManager::install(c("MAST", "scater"), ask = FALSE, update = FALSE)
remotes::install_github("BatadaLab/scID",
  ref = "dba2e4e8cfb20acc0bffaf244b61fb1906de5a6c",
  upgrade = "never")
```

## Try it with supplied weights

This synthetic example only needs `scidv2`.

```r
library(scidv2)

set.seed(23)
counts <- rbind(A = rpois(70, rep(c(22, 4), each = 35)),
                B = rpois(70, rep(c(4, 22), each = 35)),
                C = rpois(70, 10))
colnames(counts) <- paste0("cell", seq_len(ncol(counts)))
query_expression <- sweep(counts, 2, colSums(counts), "/") * 10000
weights <- list(group_A = c(A = 1, B = -0.5), group_B = c(A = -0.5, B = 1))
result <- scid_score_matrix(query_expression, weights, seed = 1)
table(result$labels)
```

## Fit and score

Supply a raw RNA count layer and curated labels for the reference. The query
layer should contain linear library-depth-normalized RNA expression, such as
counts per 10,000 computed over all RNA genes before subsetting. Select
layers explicitly. A log-transformed or scaled query layer changes the
scoring input. Signature genes must be present and variable by default.

### Seurat

If your query has a full RNA count layer, add the linear layer before scoring.

```r
counts <- SeuratObject::LayerData(query[["RNA"]], layer = "counts")
depth <- Matrix::colSums(counts)
stopifnot(all(depth > 0))
linear <- counts %*% Matrix::Diagonal(x = 10000 / depth)
dimnames(linear) <- dimnames(counts)
SeuratObject::LayerData(query[["RNA"]], layer = "linear_10k") <- linear
```

```r
library(scidv2)

fit <- scid_fit_seurat(reference, label_key = "cell_type",
                      assay = "RNA", layer = "counts")
result <- scid_score_seurat(query, fit$weights, assay = "RNA",
                            layer = "linear_10k", seed = 1)
result$labels
result$scores
```

### AnnData / Scanpy

If your query has a full RNA count layer, add the linear layer before scoring.

```python
import numpy as np
from scipy import sparse

counts = sparse.csr_matrix(query.layers["counts"])
depth = np.asarray(counts.sum(axis=1)).ravel()
if np.any(depth <= 0):
    raise ValueError("Query contains empty RNA libraries")
query.layers["linear_10k"] = counts.multiply((10000 / depth)[:, None]).tocsr()
```

```python
from scid_v2 import fit_anndata, score_anndata

weights, markers = fit_anndata(reference, label_key="cell_type", layer="counts")
labels, scores = score_anndata(query, weights, layer="linear_10k", seed=1)
```

The Python functions accept in-memory AnnData objects or `.h5ad` paths.
Choose `layer="X"` to use `.X`. With precomputed weights, call either
scoring function directly. Supply a population-to-weight mapping, with each
population's weights named by gene. R also accepts genes-by-cells matrices
through `scid_fit_reference()` and `scid_score_matrix()`.

Labels and scores retain the query cell IDs. R returns scores as
populations by cells. Python returns cells by populations. scID may return
`unassigned` because it fits the score distributions across the submitted
query cells. Treat the reported labels as transcriptional matches to the
supplied reference.

## Reproducing the release

Tested with R 4.5.3, Matrix 1.7-4, mclust 6.1.3, Seurat 5.5.1,
SeuratObject 5.4.0, MAST 1.36.0, scater 1.38.1 and jsonlite 2.0.0.
The Python interface was tested with Python 3.11.15, anndata 0.12.10,
NumPy 2.4.3, pandas 2.3.3 and SciPy 1.17.1.

Cite Boufea K, Seth S, Batada NN. *iScience* 23(3), 100914 (2020).
[Paper](https://doi.org/10.1016/j.isci.2020.100914) ·
[Source credit](inst/NOTICE.md) · [GPL-3.0](inst/COPYING)
