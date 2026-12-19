---
title: k-means
parent: Metacell construction
grand_parent: Methods
nav_order: 3
---

# k-means
{: .no_toc }

{: .planned }
Not in the pipeline yet. This page describes the method; it gains its parameters and its PBMC10K figure when it is
implemented.

k-means on the embedding, with one cluster per `--metacell_size` cells, is the simplest way to make metacells: an
over-clustering of the cells (Bilous et al. call metacells "an excessive clustering of the data"). It has no notion of
density or of the graph, so it is a baseline: a method that does no better than k-means on the
[evaluation](../evaluation/index.md) metrics gains nothing from its extra machinery. No metacell paper proposes it as
a method; MetaCell's graph partition, an adaptation of k-means to the kNN graph, is the closest published relative.

1. TOC
{:toc}

## At a glance

| Step | none yet |
|---|---|
| Input | an embedding (gex PCA, atac LSI, …) |
| Tools | scikit-learn `KMeans` or `MiniBatchKMeans` (CPU); cuML `KMeans` (GPU) |
| Output | a membership: every cell in the cluster of its nearest centroid |

## How it works

For cells $$x_1, \dots, x_n$$ in the embedding and $$k = \mathrm{round}(n / \text{metacell size})$$:

1. **Initialise** $$k$$ centroids $$c_1, \dots, c_k$$, by k-means++: each new centroid is drawn with a probability
   proportional to its squared distance from the nearest centroid already chosen.
2. **Assign** each cell to its nearest centroid, then **move** each centroid to the mean of its cells. Repeat until
   the assignments stop changing (Lloyd's algorithm). Each round lowers the within-cluster sum of squares

   $$\sum_{j=1}^{k} \sum_{i \in C_j} \lVert x_i - c_j \rVert^2 ,$$

   so the fit ends in a local minimum; several initialisations keep the best.

- **Sizes follow the density.** Minimising squared distances spreads the centroids more evenly than the cells, so
  clusters in dense regions hold more cells than those in sparse ones, with no bound on either.
- **Cost:** $$n k d$$ per round for $$d$$ dimensions, linear in the cells at a fixed $$k$$, but quadratic at a fixed
  metacell size; mini-batches make it cheap at atlas scale.

## References

- Lloyd 1982, Least squares quantization in PCM, *IEEE Transactions on Information Theory* 28:129,
  [doi:10.1109/TIT.1982.1056489](https://doi.org/10.1109/TIT.1982.1056489).
- Bilous, Hérault, Gabriel et al. 2024, Building and analyzing metacells in single-cell genomics data, *Molecular
  Systems Biology* 20:744, [doi:10.1038/s44320-024-00045-6](https://doi.org/10.1038/s44320-024-00045-6).
- Baran, Bercovich, Sebe-Pedros et al. 2019, MetaCell: analysis of single-cell RNA-seq data using K-nn graph
  partitions, *Genome Biology* 20:206, [doi:10.1186/s13059-019-1812-2](https://doi.org/10.1186/s13059-019-1812-2).
