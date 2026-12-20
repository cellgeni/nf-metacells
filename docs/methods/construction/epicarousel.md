---
title: EpiCarousel
parent: Metacell construction
grand_parent: Methods
nav_order: 7
---

# EpiCarousel
{: .no_toc }

{: .planned }
Not in the pipeline yet. Its module, `cellgeni/epicarousel`, is built and gives EpiCarousel's partition of each
chunk; the pipeline step, its parameters and its PBMC10K figure follow.

EpiCarousel makes metacells of scATAC-seq data at atlas scale. It reads the cell-by-peak matrix lazily, splits the
cells into chunks and processes the chunks in parallel, each with the standard ATAC embedding and a walktrap
clustering, so its memory is bounded by a chunk rather than by the atlas.

1. TOC
{:toc}

## At a glance

| Step | none yet (module `cellgeni/epicarousel`) |
|---|---|
| Input | an ATAC cell-by-peak count matrix; EpiCarousel computes its own embedding per chunk |
| CPU | a port of [EpiCarousel](https://github.com/BioX-NKU/EpiCarousel)'s metacell step, making its calls: scikit-learn's TF-IDF, scanpy's PCA and UMAP connectivities, igraph's walktrap; chunks run in parallel |
| GPU | no: walktrap has no GPU implementation |
| Output | a membership, every cell in a metacell; EpiCarousel's own profiles average the counts, the pipeline would sum them |
| Deterministic | yes, whatever the CPUs: each chunk runs on one thread, as thread counts change walktrap's partition; the same partition of each chunk as EpiCarousel on the same libraries |

## How it works

For each chunk of cells:

1. **Embed.** Binarise the counts, keep the peaks open in at least 1% of the chunk's cells, apply TF-IDF and take 50
   principal components: close to the [LSI](https://cellgeni.github.io/nf-sc-embedding/methods/embedding/lsi/)
   nf-sc-embedding computes for a whole dataset.
2. **Graph.** Connect each cell to its 15 nearest cells in the components, weighted by UMAP's connectivities.
3. **Cluster.** Run walktrap on the weighted graph, as [SuperCell](supercell.md) does on its unweighted one, and cut
   its dendrogram at $$\lfloor n_\text{chunk} / \gamma \rfloor$$ metacells for a graining level $$\gamma$$.

- **Chunks are independent,** so cells of one state that fall into different chunks end up in different metacells.
  The module splits the cells into chunks of near-equal size, of at most 10,000 cells by default, in the object's
  order. EpiCarousel leaves the rest in a last, smaller chunk. Optionally, the module chunks each label apart, or
  draws the chunks at random.
- **Memory.** Each chunk's embedding and graph are its own, so chunks can run in parallel. EpiCarousel also reads
  the matrix lazily, so its memory is bounded by a chunk. The module reads the whole sparse matrix, as the
  pipeline's other steps do, then works on a chunk at a time.

## References

- Li, Li, Sun et al. 2024, EpiCarousel: memory- and time-efficient identification of metacells for atlas-level
  single-cell chromatin accessibility data, *Bioinformatics* 40:btae191,
  [doi:10.1093/bioinformatics/btae191](https://doi.org/10.1093/bioinformatics/btae191).
- Pons & Latapy 2006, Computing communities in large networks using random walks, *Journal of Graph Algorithms and
  Applications* 10:191, [doi:10.7155/jgaa.00124](https://doi.org/10.7155/jgaa.00124).
