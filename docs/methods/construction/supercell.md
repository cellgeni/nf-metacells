---
title: SuperCell
parent: Metacell construction
grand_parent: Methods
nav_order: 4
---

# SuperCell
{: .no_toc }

SuperCell builds a sparse kNN graph of the cells and merges them bottom-up with walktrap, a community detection by
random walks, then cuts the dendrogram at the number of metacells the graining level asks for. Because the
dendrogram holds every level, one run gives metacells at any graining level.

1. TOC
{:toc}

## At a glance

| Step | Metacell construction, `--methods supercell` |
|---|---|
| Input | an embedding (gex PCA, atac LSI, …), every column of it unless `--supercell_n_dims` says fewer; SuperCell's own pipeline takes the first 10 principal components of the variable genes |
| CPU | a Python port of the R package [SuperCell](https://github.com/GfellerLab/SuperCell)'s `SCimplify_from_embedding`: scikit-learn's exact kNN search, igraph's walktrap |
| GPU | no: walktrap has no GPU implementation |
| Output | `metacells/<run>.supercell/<space>.membership.csv` (every cell in a metacell, named `SuperCell-<n>`), `<space>.supercell.json` (sizes, graph, approximation); SuperCell's own profiles average the normalised expression, the pipeline sums counts |
| Deterministic | yes; the same partition as the R package |

## How it works

1. **Graph.** Connect each cell to its nearest cells in the embedding by exact Euclidean search: $$k = 5$$ by
   default, the cell itself included, so four others. The graph is undirected and unweighted.
2. **Walktrap.** Random walks of a few steps from each cell give it a distribution over the cells it reaches; two
   cells, or two groups, are close when their distributions are. Walktrap starts with every cell on its own and
   repeatedly merges the two adjacent groups whose merge least increases the within-group distance, which builds a
   dendrogram.
3. **Cut.** Cut the dendrogram at $$n / \gamma$$ groups for a graining level $$\gamma$$ (cells per metacell).

- **Sizes are not bounded.** The cut fixes the number of metacells, not their sizes, which follow the dendrogram.
- **Approximation for large data.** Walktrap's cost grows faster than the cells. SuperCell can run it on a random
  sample of the cells (20,000 by default) and give every other cell the metacell whose centroid is nearest; the
  pipeline does so above 100,000 cells.
- **Close to [hierarchical metacells](hmetacells.md).** Both cut a hierarchy of a kNN graph; hierarchical
  metacells cut it by size within each label, SuperCell by count over all cells.

## In the pipeline

| Parameter | Default | |
|---|---|---|
| `metacell_size` | 75 | the graining level $$\gamma$$: $$\mathrm{round}(n / 75)$$ metacells |
| `supercell_k` | 5 | neighbours per cell, the cell itself included |
| `supercell_steps` | 4 | length of walktrap's random walks |
| `supercell_n_dims` | | use the first n columns of the embedding (default: all) |
| `supercell_approx_cells` | 100000 | above this many cells, walktrap on a seeded sample of that many (0: never) |
| `seed` | 0 | the sample of the approximation |

It runs on every basis embedding, as SEACells does, on the CPU. Where the module differs from the R package:

- **The same partition.** On the module's test data, the module and SuperCell 1.2's `SCimplify_from_embedding` give
  the same partition (adjusted Rand index 1): the same exact kNN, the same graph, igraph's walktrap and cut.
- **The approximation's threshold.** SuperCell samples 20,000 cells when asked to. The pipeline's walktrap on the full
  graph took 6.5 s and 0.3 GB at 10,849 cells, 68 s and 1.1 GB at 50,000 and 4.1 minutes and 2.9 GB at 100,000, so
  it approximates only above 100,000 cells. There, every cell outside the sample goes to the metacell of its nearest
  sampled cell, as in SuperCell's `approx`.
- **Components.** When the graph has more connected components than the metacells asked for, walktrap cannot merge
  them: the module cuts at the components and says so in its log.

## On PBMC10K

SuperCell at the defaults, on the gex PCA and on the atac LSI of the same cells.

{% include pbmc10k.md run="pca" methods="supercell" %}

{% include pbmc10k.md run="lsi" methods="supercell" %}

Both runs took under half a minute on the CPU. SuperCell cuts its walktrap dendrogram at a number of metacells (145,
one per 75 cells), not at a size, and the cut follows the graph's communities, so sizes are very uneven. On the gex
PCA, half the metacells hold 12 to 57 cells around a median of 27, while the ten above 200 cells hold 5,894 cells,
more than half of all: the largest, 1,377 cells, is 92% naive helper T cells, which form one continuum in expression.
Small distinct types get several metacells instead: the 39 plasma cells make five, the 114 DC2 cells eleven. The
median purity is 1 because most metacells are small ones inside one type; the three below 0.5 include the third
largest (949 cells, 44% naive and 41% effector helper T cells). On the atac LSI the tail is similar (the 12 metacells
above 200 cells hold 4,617), the largest is 87% classical monocytes, and the median purity drops to 0.76, as
SEACells' does, since the labels come from expression. The medians of compactness and purity count each metacell
once, so they favour the many small metacells: read them with the sizes.

## References

- Bilous, Tran, Cianciaruso et al. 2022, Metacells untangle large and complex single-cell transcriptome networks,
  *BMC Bioinformatics* 23:336, [doi:10.1186/s12859-022-04861-1](https://doi.org/10.1186/s12859-022-04861-1).
- Pons & Latapy 2006, Computing communities in large networks using random walks, *Journal of Graph Algorithms and
  Applications* 10:191, [doi:10.7155/jgaa.00124](https://doi.org/10.7155/jgaa.00124).
- Bilous, Hérault, Gabriel et al. 2024, Building and analyzing metacells in single-cell genomics data, *Molecular
  Systems Biology* 20:744, [doi:10.1038/s44320-024-00045-6](https://doi.org/10.1038/s44320-024-00045-6).
