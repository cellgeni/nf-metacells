---
title: Metacell construction
parent: Methods
nav_order: 1
has_children: true
---

# Metacell construction
{: .no_toc }

A construction method partitions the cells of a dataset into metacells. Most work in an embedding of the cells, in
which two cells belong together when they are close: SEACells, hierarchical metacells and SuperCell run on each
embedding nf-sc-embedding computes. MC2, EpiCarousel, LSMetacell and MetaQ start from the counts and build their own
representation: they run once per dataset, under the run `gex_counts` or `atac_counts`, and their metacells are
measured and drawn in the dataset's first embedding. Every method writes the same thing, a membership table
(`barcode,metacell`, an empty metacell for a cell it leaves out), so evaluation, figures and aggregation work the same
whichever method made it.

1. TOC
{:toc}

| Method | Kind | Runs on | Within groups | CPU | GPU | Status |
|---|---|---|---|---|---|---|
| [SEACells](seacells.md) | kernel archetypal analysis | any embedding (gex PCA, atac LSI, …) | no | yes | yes | in the pipeline |
| [Hierarchical metacells](hmetacells.md) | balanced cut of a graph hierarchy | any embedding | yes, required (`--constrain_by`) | yes | kNN graphs | in the pipeline |
| [SuperCell](supercell.md) | walktrap hierarchy of a kNN graph | any embedding | no | yes | no | in the pipeline |
| [MC2](mc2.md) | divide-and-conquer graph partition | gex counts | no | yes | no | in the pipeline |
| [EpiCarousel](epicarousel.md) | walktrap in chunks of cells | atac counts | no | yes | no | in the pipeline |
| [LSMetacell](lsmetacell.md) | metacells of equal library size, for co-expression | gex counts | yes, required (`--constrain_by`) | yes | no | in the pipeline |
| [MetaQ](metaq.md) | quantised autoencoder | gex or atac counts | no | yes | yes | in the pipeline |
| [k-means](kmeans.md) | over-clustering, a baseline | any embedding | no | | | planned |

## Size and granularity

A metacell should be small enough to hold one cell state and large enough to sum away the zeros of single cells.
Methods count size in different ways: SEACells, SuperCell, EpiCarousel and MetaQ ask for a number of metacells,
MC2 for a target size, hierarchical metacells for a largest size and LSMetacell for a library size. `--metacell_size`
(default 75 cells) sets the granularity of every method that takes one, in its own unit (the number of metacells is
the cells over 75; LSMetacell aims at 75 median libraries of the group), so their partitions can be compared;
`--seacells_n_metacells` overrides it for SEACells, and `--hmetacells_n_max` bounds hierarchical metacells. Small
metacells keep rare states apart but are noisier; large ones are smoother but can merge states.
[Choosing methods and sizes](../../guides/choosing-methods.md) has the trade-offs and how to read the evaluation.

## Hard memberships

Each cell belongs to one metacell or to none. SEACells computes soft weights (a cell's share in each metacell) and
the pipeline keeps the largest; the table holds only the assignment. Cells a method leaves out stay in the outputs but
in no metacell, are left out of the aggregation, and are counted in the evaluation's coverage.

## Which embedding

An embedding method runs on every embedding of the modality `--membership_modality` names (default gex; `all` uses
every embedding of every modality), a counts method once on each dataset of that modality, if it takes it, and the
membership is then summed over every modality of the same cells
([Multiome data](../../guides/multiome.md)). Its result depends on the embedding as much as on the method: the same
cells grouped on their expression and on their accessibility make two different partitions. On PBMC10K, the
cells of a SEACells metacell on the gex PCA land in several metacells on the atac LSI: on average only 28% of them
share their largest one there, and the adjusted Rand index of the two partitions is 0.10 (0.15 for hierarchical
metacells, whose labels hold both partitions within the same groups; 0.09 for MetaQ on the two modalities' counts).

## On PBMC10K

Every method at the defaults, one metacell per 75 cells, all on the CPU. The embedding methods ran on the gex PCA
and on the atac LSI; the counts methods ran on the gex counts (MC2, LSMetacell, MetaQ), measured and drawn on the gex
PCA, and on the atac counts (EpiCarousel, MetaQ), on the atac LSI.

{% include pbmc10k.md run="pca" methods="hmetacells,lsmetacell,mc2,metaq,seacells,supercell" compare=true %}

{% include pbmc10k.md run="lsi" methods="epicarousel,hmetacells,metaq,seacells,supercell" compare=true %}

The methods differ most in how evenly they size their metacells. The most even are LSMetacell, whose metacells grow to a
target count (half of them hold 68 to 75 cells), hierarchical metacells under their bound (47 to 75, gex PCA) and MC2
(39 to 63, of the cells it keeps). SEACells (gex PCA) and MetaQ (gex counts) spread wider, and the two that cut a
walktrap dendrogram at a number of metacells, SuperCell and EpiCarousel, have the longest tails: a few metacells of
several hundred cells in the T-cell continuum, many small ones elsewhere. MetaQ on the atac counts put most monocytes
into one metacell of 2,477 cells. On purity, the methods that build within the labels score 1 by construction,
SuperCell's median of 1 on the gex PCA comes from its many small metacells, and MetaQ's metacells are the least pure on
both embeddings. MC2 alone leaves cells out, 10% of them, mostly cells below its floor of 800 UMIs. The gex counts
methods never see the PCA, so their metacells sit more loosely in it (compactness 0.35 to 0.48, against 0.28 to 0.33 for
the embedding methods) and their dots fall less often on one of their own cells. Runtimes run from 12 seconds (SuperCell
on the atac LSI) to over 2 hours (MetaQ on the atac counts, on the CPU).

## References

- Baran Y, Bercovich A, Sebe-Pedros A, et al. 2019, MetaCell: analysis of single-cell RNA-seq data using
  K-nn graph partitions, *Genome Biology* 20:206, [doi:10.1186/s13059-019-1812-2](https://doi.org/10.1186/s13059-019-1812-2)
- Bilous M, Hérault L, Gabriel AA, et al. 2024, Building and analyzing metacells in single-cell genomics data,
  *Molecular Systems Biology* 20:744–766, [doi:10.1038/s44320-024-00045-6](https://doi.org/10.1038/s44320-024-00045-6)
