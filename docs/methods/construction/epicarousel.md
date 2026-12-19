---
title: EpiCarousel
parent: Metacell construction
grand_parent: Methods
nav_order: 7
---

# EpiCarousel
{: .no_toc }

{: .planned }
Not in the pipeline yet. This page describes the method; it gains its parameters and its PBMC10K figure when it is
implemented.

EpiCarousel makes metacells of scATAC-seq data at atlas scale. It reads the cell-by-peak matrix lazily, splits the
cells into chunks and processes the chunks in parallel, each with the standard ATAC embedding and a walktrap
clustering, so its memory is bounded by a chunk rather than by the atlas.

1. TOC
{:toc}

## At a glance

| Step | none yet |
|---|---|
| Input | an ATAC cell-by-peak count matrix (`.h5ad`); EpiCarousel computes its own embedding per chunk |
| Tools | [EpiCarousel](https://github.com/BioX-NKU/EpiCarousel) (Python) |
| Output | a membership; EpiCarousel's own profiles average the counts, the pipeline would sum them |

## How it works

For each chunk of cells:

1. **Embed.** Binarise the counts, keep the peaks open in more than 1% of the chunk's cells, apply TF-IDF and take 50
   principal components: close to the [LSI](https://cellgeni.github.io/nf-sc-embedding/methods/embedding/lsi/)
   nf-sc-embedding computes for a whole dataset.
2. **Cluster.** Build a kNN graph of the components and run walktrap, as [SuperCell](supercell.md) does, down to
   the chunk's cells divided by the graining level.

- **Chunks are independent,** so cells of one state that fall into different chunks end in different metacells.

## References

- Li, Li, Sun et al. 2024, EpiCarousel: memory- and time-efficient identification of metacells for atlas-level
  single-cell chromatin accessibility data, *Bioinformatics* 40:btae191,
  [doi:10.1093/bioinformatics/btae191](https://doi.org/10.1093/bioinformatics/btae191).
- Pons & Latapy 2006, Computing communities in large networks using random walks, *Journal of Graph Algorithms and
  Applications* 10:191, [doi:10.7155/jgaa.00124](https://doi.org/10.7155/jgaa.00124).
