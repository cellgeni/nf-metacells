---
title: Methods
nav_order: 6
has_children: true
---

# Methods

A metacell is a group of cells similar enough to be treated as one: their summed counts describe the state they share
far better than any one cell's sparse counts do, and a few hundred metacells stand in for tens of thousands of cells
in analyses that would drown in noise or memory otherwise (gene-gene or peak-gene correlations, regulatory networks,
trajectories). nf-metacells builds metacells on an embedding of the cells or on their counts, checks how good they
are, sums the counts of every modality over them and draws them on an embedding's UMAP and t-SNE, in four steps:

| Step | What it does | In the pipeline | Planned |
|---|---|---|---|
| [Metacell construction](construction/index.md) | groups the cells into metacells, from an embedding or from the counts | SEACells, hierarchical metacells within groups, SuperCell; MC2, EpiCarousel, LSMetacell within groups, MetaQ | k-means |
| [Evaluation](evaluation/index.md) | scores each metacell in the embedding it was built on | size, coverage, compactness, separation, purity | mcRigor |
| [Aggregation](aggregation/index.md) | sums the counts of each metacell's cells into a metacell × feature object | sum, mean, detected count, variance, over every modality of the cells | |
| [Visualisation](visualisation/index.md) | draws the metacells on a UMAP and a t-SNE of the cells | UMAP, t-SNE; at the median of the nearest cells (default), at the mean of the metacell's cells, by UMAP transform | |

The embeddings come from [nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding), which the pipeline includes:
its [Methods](https://cellgeni.github.io/nf-sc-embedding/methods/) pages cover the feature selection, normalisation
and embedding steps (PCA, LSI, spectral, scVI, …) a metacell method runs on.

Each method page has the same sections: the method at a glance, how it works, what the pipeline does and how it
differs from the original tool, the method on PBMC10K, and references. Planned methods have the principle and the
references, and gain the rest when they join the pipeline.

## PBMC10K

The figures and numbers on these pages come from one run of the pipeline on
10x Genomics' "10k Human PBMCs, Multiome v1.0, Chromium X"
([filtered matrix](https://cf.10xgenomics.com/samples/cell-arc/2.0.0/10k_PBMC_Multiome_nextgem_Chromium_X/10k_PBMC_Multiome_nextgem_Chromium_X_filtered_feature_bc_matrix.h5), Cell Ranger ARC 2.0.0), the dataset nf-sc-embedding's pages use, labelled with
[CellTypist](https://www.celltypist.org)'s `Immune_All_Low` model. Both modalities are measured in the same
{% include num.html n=site.data.pbmc10k.n_obs %} cells, which form one folder. The embedding methods (SEACells, hierarchical
metacells within the CellTypist labels, SuperCell) run on the gex PCA and on the atac LSI; the counts methods run on
each modality's counts they take (MC2 and LSMetacell on gex, EpiCarousel on atac, MetaQ on both), measured and drawn
in that modality's space. Each membership is summed over both modalities, all on the CPU.
`docs/_scripts/pbmc10k/` holds the run ([Testing](../developers/testing.md#the-docs-site)).
