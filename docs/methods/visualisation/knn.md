---
title: Nearest cells
parent: Visualisation
grand_parent: Methods
nav_order: 2
---

# Nearest cells
{: .no_toc }

`--plot_placement knn`, the default, puts each metacell where its most typical cells are: at the median UMAP position
of the 10 cells nearest its centroid in the embedding. Kobak and Berens place new cells on an existing t-SNE the same
way, at the median position of their nearest reference cells. A metacell is placed like a new cell whose profile is
its cells' average.

1. TOC
{:toc}

## At a glance

| Placement | `--plot_placement knn` (default) |
|---|---|
| Input | the embedding the metacells were built on, the cells' UMAP positions and the membership |
| Tools | scikit-learn `NearestNeighbors` (exact, Euclidean) |
| Output | one position per metacell |
| Deterministic | yes |

## How it works

For metacell $$m$$ with cells $$C_m$$, embedding rows $$x_i$$ and UMAP positions $$u_i$$:

1. **Centroid** in the embedding: $$\bar x_m = \frac{1}{|C_m|} \sum_{i \in C_m} x_i$$. In a PCA this is the
   projection of the cells' mean profile.
2. **Nearest cells:** the $$k$$ cells of the whole dataset nearest $$\bar x_m$$ (Euclidean, exact), $$N_k(m)$$;
   $$k$$ = 10 (`--knn-k` of the module).
3. **Position:** the coordinate-wise median of their UMAP positions,
   $$p_m = \operatorname{median}_{i \in N_k(m)} u_i$$.

- **It lands on cells.** The median of 10 nearby cells' positions lies among them, unless the 10 are themselves
  split across the UMAP, which needs the centroid to sit between two groups the embedding holds close.
- **The neighbours are any cells,** not only the metacell's own: the dot shows where cells like the metacell's
  average are. For a metacell mixing two states, that is the side its average leans to.
- **The median resists outliers:** one neighbour drawn far away on the UMAP does not move the dot, as it would a mean.

## On PBMC10K

{% include pbmc10k.md run="pca" methods="seacells" placement="knn" %}

## References

- Kobak & Berens 2019, The art of using t-SNE for single-cell transcriptomics, *Nature Communications* 10:5416,
  [doi:10.1038/s41467-019-13056-x](https://doi.org/10.1038/s41467-019-13056-x).
- Source: [`metacells_plot.py`](https://github.com/cellgeni/nf-metacells/blob/main/modules/cellgeni/metacells/plot/resources/usr/bin/metacells_plot.py).
