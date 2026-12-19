---
title: UMAP transform
parent: Visualisation
grand_parent: Methods
nav_order: 3
---

# UMAP transform
{: .no_toc }

`--plot_placement transform` embeds each metacell's centroid into the UMAP the way UMAP embeds a new cell: it is
attracted to the cells it is near in the embedding, repelled by the others, and optimised with the cells held in
place. It is the placement closest to what UMAP itself would do with the metacell, at the cost of fitting a UMAP
model, which takes a minute or two.

1. TOC
{:toc}

## At a glance

| Placement | `--plot_placement transform` |
|---|---|
| Input | the embedding the metacells were built on, the cells' UMAP positions and the membership |
| Tools | umap-learn `UMAP.transform` |
| Output | one position per metacell |
| Deterministic | yes, given the seed |

## How it works

nf-sc-embedding's UMAPs come from scanpy and rapids-singlecell, which lay out the kNN graph and keep no model, so
there is nothing to call `transform` on. The module makes one:

1. **A model without a layout.** Fit umap-learn's `UMAP` on the embedding with `n_epochs=0`: this builds the
   nearest-neighbour search index and the fuzzy graph of the cells, but runs no layout epochs. The UMAP's own
   settings (15 neighbours, `min_dist` 0.5, nf-sc-embedding's defaults, which the pipeline does not change) fix the
   curve the optimisation uses.
2. **The published layout.** Replace the model's layout with the UMAP positions nf-sc-embedding computed, so the
   transform places points onto that figure, not onto a new one.
3. **Transform the centroids.** For each centroid $$\bar x_m$$ (the mean of its cells' rows of the embedding),
   umap-learn finds its 15 nearest cells, weighs them by UMAP's fuzzy membership strengths, starts the point at the
   weighted mean of their positions, and runs 100 epochs of UMAP's optimisation, attracting the point to its
   neighbours and repelling it from random cells, with every cell fixed.

- **It lands where UMAP would put a cell like it,** among its neighbours; the repulsion can hold a dot slightly
  beside a tight group of cells rather than on top of it.
- **The settings must match the UMAP's.** A different number of neighbours or `min_dist` would place the dots by
  another layout's rules; the pipeline passes nf-sc-embedding's defaults, so they match unless the UMAP was made
  elsewhere.
- **Cost:** 1–2 minutes per figure task, most of it numba compiling umap-learn, against seconds for `mean` and
  `knn`.

## On PBMC10K

{% include pbmc10k.md run="pca" methods="seacells" placement="transform" %}

## References

- McInnes, Healy & Melville 2018, UMAP: Uniform Manifold Approximation and Projection for dimension reduction,
  *arXiv*:1802.03426, [doi:10.48550/arXiv.1802.03426](https://doi.org/10.48550/arXiv.1802.03426).
- McInnes, Healy, Saul & Großberger 2018, UMAP: Uniform Manifold Approximation and Projection, *Journal of Open
  Source Software* 3:861, [doi:10.21105/joss.00861](https://doi.org/10.21105/joss.00861).
- Source: [`metacells_plot.py`](https://github.com/cellgeni/nf-metacells/blob/main/modules/cellgeni/metacells/plot/resources/usr/bin/metacells_plot.py);
  [umap-learn](https://github.com/lmcinnes/umap).
