---
title: Visualisation
parent: Methods
nav_order: 4
has_children: true
---

# Visualisation
{: .no_toc }

Each embedding gets a figure of its metacells: the cells on nf-sc-embedding's UMAP of that embedding, coloured by
label, and on top one dot per metacell, sized by its number of cells and coloured by its cells' majority label. With
several methods, a comparison figure puts them side by side on the same layout. Where to put a metacell's dot is a
choice with consequences: a metacell is not a cell, and the UMAP has no position for it.

1. TOC
{:toc}

## At a glance

| Step | figures of each embedding's memberships, `--plot` (default on) |
|---|---|
| Input | the memberships of one embedding, its UMAP (nf-sc-embedding's) and the embedding itself; `--label_key` for colours |
| CPU | matplotlib; scikit-learn (`knn`), umap-learn (`transform`) |
| Output | `<dir>/plots/<run>.<method>.metacells.png` per method, `<run>.compare.metacells.png` with several; `index/plots.csv` lists them |
| Deterministic | yes |

## Placing a metacell

UMAP places cells, and keeps no model that would place anything else: nf-sc-embedding's UMAPs (scanpy's and
rapids-singlecell's) lay out the kNN graph of the cells. A metacell's dot needs a rule, `--plot_placement`:

| Placement | Dot at | Lands on its cells | Cost | Page |
|---|---|---|---|---|
| `mean` | the mean UMAP position of its cells | not when its cells lie in separate parts of the UMAP | none | [Mean position](mean.md) |
| `knn` (default) | the median UMAP position of the 10 cells nearest its centroid in the embedding | yes, among the cells most like its average | seconds | [Nearest cells](knn.md) |
| `transform` | its centroid embedded into the UMAP by umap-learn's `transform`, the cells held in place | yes, where UMAP would put a cell like it | 1–2 minutes | [UMAP transform](transform.md) |

The centroid of a metacell is the mean of its cells' rows of the embedding. In a PCA that is the projection of the
cells' mean profile, so `knn` and `transform` place the metacell's average cell; `mean` places the average of
positions, which UMAP's non-linear layout does not keep.

**Why it matters.** The UMAP is not linear: two groups of similar cells can be drawn far apart, and the space
between them holds no cells. A metacell whose cells are split over two such groups has its mean position between
them, where it looks like a cell state that does not exist. `knn` and `transform` put it on one of the groups, the
one closer to its average in the embedding. Such a metacell is worth a look either way; its
[compactness](../evaluation/index.md#compactness) and [purity](../evaluation/index.md#purity) say how mixed it is.

## What is drawn

- **Cells** as small points, coloured by `--label_key` when the object has it (grey otherwise), including the cells a
  method left unassigned.
- **Metacells** as larger points with a black outline, their area growing with their number of cells, coloured by
  their majority label (ties go to the first label in sort order, as the evaluation reports it).
- **One layout per embedding:** every method of an embedding is drawn on its UMAP, so dots of two methods can be
  compared directly. Without a UMAP (an `--embeddings` sheet without one), the module computes one from the
  embedding, seeded.

## On PBMC10K

The same SEACells and hierarchical metacells of the gex PCA, placed three ways:

{% include pbmc10k.md run="pca" methods="seacells,hmetacells" compare=true placement="mean" %}

{% include pbmc10k.md run="pca" methods="seacells,hmetacells" compare=true placement="knn" %}

{% include pbmc10k.md run="pca" methods="seacells,hmetacells" compare=true placement="transform" %}

The three placements differ at the edges. The 28 HSC/MPP cells form a small island between the T cells and the
monocytes, and two of them lie far from it: `mean` puts their metacell off the island, `knn` and `transform` on
it. Across all metacells, the share whose dot lies closer to one of its own cells than to any other
cell rises from 50% (`mean`) to 59% (`knn`) for SEACells, and from 24% to 39% for hierarchical metacells; `transform`
matches `knn` within a few points. The rest sit among cells of neighbouring metacells of the same type, which is
expected where many metacells share one dense region.

## References

- Kobak & Berens 2019, The art of using t-SNE for single-cell transcriptomics, *Nature Communications* 10:5416,
  [doi:10.1038/s41467-019-13056-x](https://doi.org/10.1038/s41467-019-13056-x).
- McInnes, Healy & Melville 2018, UMAP: Uniform Manifold Approximation and Projection for dimension reduction,
  *arXiv*:1802.03426, [doi:10.48550/arXiv.1802.03426](https://doi.org/10.48550/arXiv.1802.03426).
- Bilous, Hérault, Gabriel et al. 2024, Building and analyzing metacells in single-cell genomics data, *Molecular
  Systems Biology* 20:744, [doi:10.1038/s44320-024-00045-6](https://doi.org/10.1038/s44320-024-00045-6).
- Source: [`metacells_plot.py`](https://github.com/cellgeni/nf-metacells/blob/main/modules/cellgeni/metacells/plot/resources/usr/bin/metacells_plot.py).
