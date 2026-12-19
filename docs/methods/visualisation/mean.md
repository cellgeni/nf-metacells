---
title: Mean position
parent: Visualisation
grand_parent: Methods
nav_order: 1
---

# Mean position
{: .no_toc }

`--plot_placement mean` puts each metacell at the mean UMAP position of its cells, as SEACells' `plot_2D` does and as
the Bilous et al. review suggests. It is the simplest rule and the right one for a compact metacell, whose cells sit
together on the UMAP. For a metacell whose cells the UMAP draws in separate places, the mean falls between them.

1. TOC
{:toc}

## At a glance

| Placement | `--plot_placement mean` |
|---|---|
| Input | the cells' UMAP positions and the membership |
| Tools | pandas |
| Output | one position per metacell |
| Deterministic | yes |

## How it works

For metacell $$m$$ with cells $$C_m$$ and UMAP positions $$u_i \in \mathbb{R}^2$$:

$$p_m = \frac{1}{|C_m|} \sum_{i \in C_m} u_i .$$

The mean minimises the summed squared distance to the cells, so it is the best single position when the cells form
one cloud. UMAP's layout is not linear in the embedding, though: the mean of the positions is not the position of
the mean cell, and when the cells form two clouds the mean lies in neither.

**When to use it.** To match figures made with SEACells' own plotting, or to see how spread a metacell's cells are
on the UMAP: a dot away from every cell flags a metacell whose cells the UMAP separates. [Nearest cells](knn.md)
and [UMAP transform](transform.md) always land on cells.

## On PBMC10K

{% include pbmc10k.md run="pca" methods="seacells" placement="mean" %}

## References

- Persad, Choo, Dien et al. 2023, SEACells infers transcriptional and epigenomic cellular states from single-cell
  genomics data, *Nature Biotechnology* 41:1746, [doi:10.1038/s41587-023-01716-9](https://doi.org/10.1038/s41587-023-01716-9).
- Bilous, Hérault, Gabriel et al. 2024, Building and analyzing metacells in single-cell genomics data, *Molecular
  Systems Biology* 20:744, [doi:10.1038/s44320-024-00045-6](https://doi.org/10.1038/s44320-024-00045-6).
- Source: [`metacells_plot.py`](https://github.com/cellgeni/nf-metacells/blob/main/modules/cellgeni/metacells/plot/resources/usr/bin/metacells_plot.py).
