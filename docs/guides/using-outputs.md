---
title: Using the outputs
parent: Guides
nav_order: 7
---

# Using the outputs
{: .no_toc }

How to load the metacells in Python and use them: which cell is in which metacell, the metacells' summed counts,
and the points to keep in mind when analysing metacells instead of cells.

1. TOC
{:toc}

## Finding the files

`index/` lists everything, one row per item, with absolute paths:

| File | One row per | Path column |
|---|---|---|
| `datasets.csv` | dataset | `adata`: its metacells object (counts, embeddings, a column per membership) |
| `memberships.csv` | method run | `membership`: the `barcode,metacell` table |
| `metacells.csv` | membership and modality | `metacells`: the aggregate, metacells × features |
| `metrics.csv` | method run | `metrics`: the scores per metacell |
| `plots.csv` | embedding | `plots`: its figures |

```python
import pandas as pd

aggregates = pd.read_csv("results/index/metacells.csv")
aggregates[["id", "run", "method", "basis", "modality", "metacells"]]
```

## Which metacell is each cell in

The dataset's metacells object has a column per membership of its folder, `<run>_<method>`:

```python
import anndata as ad

cells = ad.read_h5ad("results/pbmc10k/pbmc10k.shared.gex.metacells.h5ad")
cells.obs["pca_seacells"].value_counts()          # cells per metacell; empty for unassigned cells
cells.obsm["X_umap_pca"]                          # the UMAP the figures use
```

The membership table alone, `metacells/<run>.<method>/<space>.membership.csv`, has the same assignment for any
object of the same cells.

## The metacells' counts

```python
import scanpy as sc

meta = ad.read_h5ad("results/pbmc10k/metacells/pca.seacells/pbmc10k.shared.gex.pca.seacells.gex.aggregate.h5ad")
meta.obs[["n_cells", "celltype"]]                 # cells per metacell, majority label
meta.layers["counts"] = meta.X.copy()             # the summed raw counts
sc.pp.normalize_total(meta)                       # then as for cells
sc.pp.log1p(meta)
```

`X` holds the sums of the raw counts (float32, sparse). Normalise and log-transform them as you would cells: summing
first and normalising after keeps the counts' depth information. Further `--aggregate_funcs` (mean, count_nonzero,
var) are layers.

In a multiome folder, the same metacells as genes and as peaks are two aggregates with the same `obs_names`, in the
same order, so they pair directly:

```python
atac = ad.read_h5ad(".../pbmc10k.shared.gex.pca.seacells.atac.aggregate.h5ad")
assert (atac.obs_names == meta.obs_names).all()
```

## Analysing metacells

- **Weigh by size.** Metacells hold different numbers of cells. Where a method takes weights (weighted means,
  weighted correlations, weighted tests), give it `n_cells`; count cells, not metacells, when comparing abundances.
- **Mind the dependence.** Metacells of one sample are not independent replicates: for differential expression
  between conditions, aggregate further to samples (pseudobulk) or use a model with the sample as a random effect.
- **Check purity first.** `metacells/<run>.<method>/*.evaluate.csv` has each metacell's purity: drop or flag mixed
  metacells before using their labels.
- **The features are all there.** Aggregates keep every gene or peak of the counts, not only the variable ones the
  embedding used.

## Cells and metacells together

Mapping metacell values back to cells, e.g. to draw a metacell score on the cells' UMAP:

```python
score = meta.obs["n_cells"]                       # any per-metacell value
cells.obs["metacell_n_cells"] = cells.obs["pca_seacells"].map(score)
sc.pl.embedding(cells, basis="X_umap_pca", color="metacell_n_cells")
```
