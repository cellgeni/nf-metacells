---
title: EpiCarousel
parent: Metacell construction
grand_parent: Methods
nav_order: 7
---

# EpiCarousel
{: .no_toc }

EpiCarousel makes metacells of scATAC-seq data at atlas scale. It reads the cell-by-peak matrix lazily, splits the
cells into chunks and processes the chunks in parallel, each with the standard ATAC embedding and a walktrap
clustering, so its memory is bounded by a chunk rather than by the atlas.

1. TOC
{:toc}

## At a glance

| Step | Metacell construction, `--methods epicarousel` |
|---|---|
| Input | an ATAC cell-by-peak count matrix; EpiCarousel computes its own embedding per chunk |
| CPU | a port of [EpiCarousel](https://github.com/BioX-NKU/EpiCarousel)'s metacell step, making its calls: scikit-learn's TF-IDF, scanpy's PCA and UMAP connectivities, igraph's walktrap; chunks run in parallel |
| GPU | no: walktrap has no GPU implementation |
| Output | `metacells/atac_counts.epicarousel/<dataset>.atac_counts.membership.csv` (every cell in a metacell, named `EpiCarousel-<n>`), `<dataset>.atac_counts.epicarousel.json` (sizes, chunks); EpiCarousel's own profiles average the counts, the pipeline sums them |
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

## In the pipeline

| Parameter | Default | |
|---|---|---|
| `metacell_size` | 75 | the graining level $$\gamma$$: $$\lfloor n_\text{chunk} / 75 \rfloor$$ metacells per chunk |
| `epicarousel_chunk_size` | 10000 | at most this many cells per chunk, in balanced chunks |
| `seed` | 0 | the PCA and the kNN graph |

EpiCarousel runs once per atac dataset of `--membership_modality`, on its counts object (`--atac_counts_key`), under
the run `atac_counts` (`metacells/atac_counts.epicarousel/`). With the default `--membership_modality gex`, it runs
only on datasets with no gex; `atac` or `all` give it every atac dataset. Its metacells are measured and drawn in the
dataset's first embedding, its first run in `runs.csv` (the atac LSI by default). The task runs as many chunks at
once as it has CPUs (4), one thread each. Where the module differs from EpiCarousel's own code:

- **The same partition of a chunk.** On the test data and on a 10,000-cell chunk of PBMC10K, the module and
  EpiCarousel's preprocessing and walktrap give the same partition (adjusted Rand index 1), with scanpy 1.12.5 and with
  the 1.9.8 EpiCarousel pins.
- **Balanced chunks.** EpiCarousel cuts chunks of 10,000 cells and leaves the rest in a last one, which can be too
  small for its PCA; the module cuts $$\lceil n / 10{,}000 \rceil$$ chunks of near-equal size.
- **One thread per chunk.** Walktrap amplifies the rounding of the PCA and the graph: on 10,000 cells, the same chunk
  on 1 and on 4 BLAS threads gave partitions with an adjusted Rand index of 0.79. Each chunk runs on one thread, so
  the partition does not depend on the task's CPUs.
- **No package.** EpiCarousel changes into its own folder, runs its chunks as shell commands and pins libraries that
  clash on Python 3.12; the module ports its metacell step instead (MIT licence) and calls the same functions.
- **Within labels, in the module only.** The module can chunk each group of an obs column apart (`--constrain-by`)
  or draw the chunks at random; the pipeline keeps EpiCarousel's consecutive chunks.

## On PBMC10K

EpiCarousel at the defaults on the atac counts, measured and drawn on the atac LSI.

{% include pbmc10k.md run="lsi" methods="epicarousel" %}

EpiCarousel split the cells into two chunks of 5,424 and 5,425 consecutive cells, kept about 95,000 of the 111,743
peaks in each (those open in more than 1% of the chunk's cells), and made 72 metacells in each: 144 in all, in 2.6
minutes, with 13.9 GB of peak memory. A metacell never spans two chunks, so each type present in both is split
between two sets of metacells. Within a chunk it cuts a walktrap dendrogram at a number of metacells, as SuperCell
does, and sizes are as uneven: half hold 23 to 89 cells around a median of 44, the 12 above 200 cells hold 3,779,
and the largest five are mostly naive helper T cells (the largest, 467 cells, 96%). The median purity is 0.86, above
SEACells' 0.78 on the atac LSI; 16 metacells are below 0.5. Seven of the 28 HSC/MPP cells make a metacell of their
own; the other 21 spread over 13 metacells.

## References

- Li, Li, Sun et al. 2024, EpiCarousel: memory- and time-efficient identification of metacells for atlas-level
  single-cell chromatin accessibility data, *Bioinformatics* 40:btae191,
  [doi:10.1093/bioinformatics/btae191](https://doi.org/10.1093/bioinformatics/btae191).
- Pons & Latapy 2006, Computing communities in large networks using random walks, *Journal of Graph Algorithms and
  Applications* 10:191, [doi:10.7155/jgaa.00124](https://doi.org/10.7155/jgaa.00124).
