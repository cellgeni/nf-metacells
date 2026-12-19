---
title: Metacell construction
parent: Methods
nav_order: 1
has_children: true
---

# Metacell construction
{: .no_toc }

A construction method partitions the cells of a dataset into metacells, working in an embedding of the cells: two
cells belong together when they are close there. Every method writes the same thing, a membership table
(`barcode,metacell`, an empty metacell for a cell it leaves out), so evaluation, figures and aggregation work the same
whichever method made it.

1. TOC
{:toc}

| Method | Kind | Embedding | Within groups | CPU | GPU | Status |
|---|---|---|---|---|---|---|
| [SEACells](seacells.md) | kernel archetypal analysis | any (gex PCA, atac LSI, …) | no | yes | yes | in the pipeline |
| [Hierarchical metacells](hmetacells.md) | balanced cut of a graph hierarchy | any | yes, required (`--constrain_by`) | yes | kNN graphs | in the pipeline |
| [k-means](kmeans.md) | over-clustering, a baseline | any | no | | | planned |
| [SuperCell](supercell.md) | walktrap hierarchy of a kNN graph | any | no | | | planned |
| [MC2](mc2.md) | divide-and-conquer graph partition | its own, from gex counts | no | yes | no | module built, planned in the pipeline |
| [MetaQ](metaq.md) | quantised autoencoder | its own, from counts (gex, atac, protein, paired) | no | | | planned |
| [EpiCarousel](epicarousel.md) | walktrap in chunks of cells | its own, from atac counts | no | | | planned |
| [LSMetacell](lsmetacell.md) | metacells of equal library size, for co-expression | a similarity of the cells | yes | | | planned |

## Size and granularity

A metacell should be small enough to hold one cell state and large enough to sum away the zeros of single cells.
Methods count size in different ways: SEACells asks for a number of metacells, hierarchical metacells for a largest
size. `--metacell_size` (default 75 cells) sets the granularity of the methods that take one, so their partitions can
be compared; `--seacells_n_metacells` overrides it for SEACells, and `--hmetacells_n_max` bounds hierarchical
metacells. Small metacells keep rare states apart but are noisier; large ones are smoother but can merge states.
[Choosing methods and sizes](../../guides/choosing-methods.md) has the trade-offs and how to read the evaluation.

## Hard memberships

Each cell belongs to one metacell or to none. SEACells computes soft weights (a cell's share in each metacell) and
the pipeline keeps the largest; the table holds only the assignment. Cells a method leaves out stay in the outputs but
in no metacell, are left out of the aggregation, and are counted in the evaluation's coverage.

## Which embedding

A method runs on every embedding of the modality `--membership_modality` names (default gex; `all` uses every
embedding of every modality), and the membership is then summed over every modality of the same cells
([Multiome data](../../guides/multiome.md)). Its result depends on the embedding as much as on the method: the same
cells grouped on their expression and on their accessibility make two different partitions. On PBMC10K, the
cells of a SEACells metacell on the gex PCA land in several metacells on the atac LSI: on average only 23% of them
share their largest one there, and the adjusted Rand index of the two partitions is 0.10 (0.15 for hierarchical
metacells, whose labels hold both partitions within the same groups).

## On PBMC10K

{% include pbmc10k.md run="pca" methods="seacells,hmetacells" compare=true %}

{% include pbmc10k.md run="lsi" methods="seacells,hmetacells" compare=true %}

## References

- Baran Y, Bercovich A, Sebe-Pedros A, et al. 2019, MetaCell: analysis of single-cell RNA-seq data using
  K-nn graph partitions, *Genome Biology* 20:206, [doi:10.1186/s13059-019-1812-2](https://doi.org/10.1186/s13059-019-1812-2)
- Bilous M, Hérault L, Gabriel AA, et al. 2024, Building and analyzing metacells in single-cell genomics data,
  *Molecular Systems Biology* 20:744–766, [doi:10.1038/s44320-024-00045-6](https://doi.org/10.1038/s44320-024-00045-6)
