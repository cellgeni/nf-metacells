---
title: Hierarchical metacells
parent: Metacell construction
grand_parent: Methods
nav_order: 2
---

# Hierarchical metacells
{: .no_toc }

Hierarchical metacells split each annotated group of cells, such as a cell type, into metacells of at most a given
size. Within a group, a kNN graph of the cells is merged bottom-up into a hierarchy, and the hierarchy is cut where
its branches hold no more than `--hmetacells_n_max` cells. Metacells never cross a group, so each one belongs to a
single label, and their size is bounded above by construction.

1. TOC
{:toc}

## At a glance

| Step | Metacell construction, `--methods hmetacells` |
|---|---|
| Input | an embedding (gex PCA, atac LSI, …) and an obs column to build within, `--constrain_by` (required) |
| CPU | scanpy `pp.neighbors` per group; scikit-network's Paris hierarchy and `cut_balanced` |
| GPU | rapids-singlecell `pp.neighbors` (exact) per group; the hierarchy and the cut stay on the CPU |
| Output | `metacells/<run>.hmetacells/<space>.membership.csv` (metacells named `<group>_<n>`), `<space>.hmetacells.json` (sizes, groups, `below_n_min`) |
| Deterministic | yes, given the seed |

## How it works

For each value of `--constrain_by`, take its cells:

1. **Small groups.** A group with fewer than `--hmetacells_n_max` cells becomes one metacell.
2. **Graph.** Build the kNN graph of the group's cells in the embedding (15 neighbours, `--hmetacells_n_neighbors`,
   capped at one less than the group's size), weighted as scanpy weighs it (UMAP's fuzzy connectivities $$w_{ij}$$).
3. **Hierarchy.** Paris merges the cells into a binary tree, bottom-up. With node weights $$w_i = \sum_j w_{ij}$$ and
   $$w = \sum_i w_i$$, it repeatedly merges the two adjacent clusters $$a, b$$ with the smallest distance

   $$d(a, b) = \frac{p(a)\,p(b)}{p(a, b)}, \qquad p(a) = \frac{w_a}{w}, \quad p(a, b) = \frac{w_{ab}}{w},$$

   where $$w_{ab}$$ is the weight of the edges between them: clusters joined by many edges relative to their sizes
   merge first. The distance is reducible, which lets Paris merge with the nearest-neighbour chain algorithm, fast
   on a sparse graph.
4. **Balanced cut.** Walk the merges in order and keep each one only if both sides are still whole and together
   hold at most `--hmetacells_n_max` cells. The kept subtrees are the metacells: the largest branches of the tree
   that fit the bound.
5. **Report.** Metacells smaller than `--hmetacells_n_min` are counted (`below_n_min`), not merged.

- **`--hmetacells_n_max` is a bound, `--hmetacells_n_min` a report.** The cut bounds sizes from above only. A branch
  that splits into 110 and 20 cells under a bound of 100 leaves a small metacell: that part of the graph is set
  apart from the rest, and merging it into a neighbour would undo what the cut found.
- **Sizes follow the tree.** A bound of 100 gave half of PBMC10K's metacells about 45 to 80 cells, around a median
  of about 60, and smaller ones at the tree's uneven branches.
- **Cells without a group** (a missing `--constrain_by` value) are left unassigned.
- **Labels are inputs, not checks.** Metacells cannot mix the groups they were built within, so their purity
  against `--constrain_by` is 1 by construction: measure it against another column
  ([Evaluation](../evaluation/index.md#purity)).

{: .warning }
**`--hmetacells_method louvain` fragments metacells.** scikit-network's `LouvainHierarchy` returns each Louvain
community as a chain that joins one cell at a time, in no particular order, rather than as a tree of similar cells.
The balanced cut then keeps one run of up to `--hmetacells_n_max` cells of every community larger than that and
breaks the rest into fragments: on PBMC10K's gex PCA with a bound of 100, a median of 4 cells per metacell. `paris`
is the default from this release; `louvain` (the legacy pipeline's default) stays only to reproduce earlier results.

## In the pipeline

| Parameter | Default | |
|---|---|---|
| `constrain_by` | | obs column whose groups metacells are built within; required |
| `hmetacells_n_max` | | largest metacell; required |
| `hmetacells_n_min` | | metacells below it are counted in the summary; required |
| `hmetacells_method` | `paris` | the hierarchy: `paris` or `louvain` (see the warning above) |
| `hmetacells_n_neighbors` | 15 | neighbours of each group's kNN graph |
| `hmetacells_engine` | `auto` (GPU) | `cpu`, `gpu` or `auto`; only the kNN graphs move to the GPU |
| `seed` | 0 | the kNN search (approximate above 4,096 cells on the CPU) |

Unlike SEACells, hierarchical metacells take no `--metacell_size`: the bound sets the granularity. A bound of about
1.5 to 2 times the median size wanted gives metacells near it (100 gave a median of 60 on PBMC10K).

**Engines.** Under `--engine auto`, hierarchical metacells run on a GPU: the per-group kNN graphs are the costly
part, and rapids-singlecell searches them exactly. On the CPU, scanpy searches exactly below 4,096 cells and with
pynndescent above, so a large group's graph, and its metacells, can differ slightly between the two engines.

## On PBMC10K

Within CellTypist's `Immune_All_Low` labels, at most 100 and at least 25 cells per metacell, on the gex PCA and on
the atac LSI.

{% include pbmc10k.md run="pca" methods="hmetacells" %}

{% include pbmc10k.md run="lsi" methods="hmetacells" %}

Each run took under a minute and a half on the CPU. Half the metacells hold 47 to 75 cells (gex PCA) and 46 to 79
(atac LSI), around a median of 60 on both, and none more than the bound of 100. Labels with at most 100 cells
(HSC/MPP, plasma cells, pDCs, naive B cells) make one metacell each, whatever their spread. The 6 (gex PCA) and 8
(atac LSI) metacells below 25 cells are what the cut leaves of larger labels, such as classical monocytes and naive
helper T cells, not rare types. Purity is 1 by construction ([Labels are inputs, not checks](#how-it-works)).
Compactness is close to SEACells' on the gex PCA (0.33 against 0.32) and lower, so tighter, on the atac LSI (0.17
against 0.26).

## References

- Bonald, Charpentier, Galland et al. 2018, Hierarchical graph clustering using node pair sampling, MLG 2018
  (14th International Workshop on Mining and Learning with Graphs), *arXiv*:1806.01664,
  [doi:10.48550/arXiv.1806.01664](https://doi.org/10.48550/arXiv.1806.01664).
- Bonald, de Lara, Lutz et al. 2020, Scikit-network: graph analysis in Python, *Journal of Machine Learning
  Research* 21(185):1, [jmlr.org/papers/v21/20-412](https://jmlr.org/papers/v21/20-412.html).
- Blondel, Guillaume, Lambiotte et al. 2008, Fast unfolding of communities in large networks, *Journal of
  Statistical Mechanics* 2008:P10008, [doi:10.1088/1742-5468/2008/10/P10008](https://doi.org/10.1088/1742-5468/2008/10/P10008).
- Source: [`hmetacells_membership.py`](https://github.com/cellgeni/nf-metacells/blob/main/modules/cellgeni/hmetacells/resources/usr/bin/hmetacells_membership.py);
  [scikit-network](https://github.com/sknetwork-team/scikit-network).
