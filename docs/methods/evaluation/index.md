---
title: Evaluation
parent: Methods
nav_order: 2
has_children: true
---

# Evaluation
{: .no_toc }

Every membership is measured the same way, whichever method made it: how many cells it covers, how large its
metacells are, how tight they are and how far apart, and, with labels, how pure. The measurements are made in the
embedding the method ran on, so two methods on the same embedding can be compared directly.

1. TOC
{:toc}

## At a glance

| Step | evaluation of each membership, always on |
|---|---|
| Input | the membership, the embedding the method ran on, and the `--label_key` column (default `celltype`) when the object has it |
| CPU | NumPy and scikit-learn (the centroids' nearest neighbours) |
| Output | `<dir>/metacells/<run>.<method>/<space>.<method>.evaluate.csv` (one row per metacell) and `.evaluate.json` (medians, coverage, sizes); `index/metrics.csv` lists them |
| Deterministic | yes |

| Metric | Of | Range | Better | Needs labels |
|---|---|---|---|---|
| [Coverage](#coverage) | the membership | 0–1 | higher | no |
| [Size](#size) | each metacell | cells | even, near the target | no |
| [Compactness](#compactness) | each metacell | 0–1 (can exceed 1) | lower | no |
| [Separation](#separation) | each metacell | embedding units | higher | no |
| [Purity](#purity) | each metacell | 0–1 | higher | yes |

## The metrics

Let $$x_i \in \mathbb{R}^d$$ be cell $$i$$ in the embedding, $$S$$ the assigned cells, $$C_m$$ the cells of
metacell $$m$$ and $$\bar x_m$$ their mean, its centroid.

### Coverage

The share of the cells in some metacell, $$|S| / n$$. SEACells assigns every cell; hierarchical metacells leave out
the cells with no `--constrain_by` value. Unassigned cells take no part in the other metrics.

### Size

$$|C_m|$$, the number of cells. Sums over large metacells are smoother and over small ones noisier, so an even
size distribution near the target (`--metacell_size`) keeps the metacells comparable. A few very large metacells
usually mean the method could not split a region, and many very small ones that it split a sparse one.

### Compactness

The metacell's mean variance over the embedding's dimensions, as a fraction of the same for all assigned cells:

$$\mathrm{compactness}(m) = \frac{\frac{1}{d} \sum_{j=1}^{d} \mathrm{Var}_{i \in C_m}(x_{ij})}{\frac{1}{d} \sum_{j=1}^{d} \mathrm{Var}_{i \in S}(x_{ij})}$$

0 is a point and 1 a metacell no tighter than the whole dataset. Dividing by the dataset's spread makes the value
independent of the embedding's scale; it still depends on the embedding's shape, so compare compactness between
methods on one embedding, not between embeddings. A metacell of one cell has none.

### Separation

The distance from the metacell's centroid to the nearest other centroid:

$$\mathrm{separation}(m) = \min_{m' \neq m} \lVert \bar x_m - \bar x_{m'} \rVert_2$$

Large values mean the metacell stands apart, small ones that a neighbour holds nearly the same cells. Separation
falls as metacells get smaller and more numerous, and it trades off against compactness: splitting a group makes
tighter metacells that lie closer together. It is in the embedding's units, so it compares methods on one
embedding at one granularity.

### Purity

With labels $$y_i$$, the share of a metacell's labelled cells that carry its most common label:

$$\mathrm{purity}(m) = \max_{\ell} \frac{|\{ i \in C_m : y_i = \ell \}|}{|\{ i \in C_m : y_i \text{ known} \}|}$$

A metacell that mixes cell types sums them into a profile of no cell that exists. Purity is only as good as the
labels, and their resolution sets what it can see: purity against broad types says nothing about subtypes.

{: .note }
Hierarchical metacells are built within the `--constrain_by` groups, so their purity against the same column is 1 by
construction. Their purity is informative against another column, such as a finer annotation.

## Summaries

`evaluate.json` holds the medians of compactness, separation and purity over the metacells, the coverage, the
sizes (min, median, mean, max) and the embedding's variance the compactness divides by. The medians are what the
[PBMC10K](../index.md#pbmc10k) tables show; the per-metacell rows in `evaluate.csv` show the tails, which matter
more: a method with a good median and a few impure metacells still mixes those cells.

## Compared with other definitions

The metacell literature has several metrics with these names (Bilous et al. collect them):

- **SEACells' compactness and separation** are measured in diffusion components rather than in the embedding,
  and compactness is not divided by the data's spread, so their values differ from the pipeline's.
- **Inner normalised variance** (MC2's gene variance over mean within each metacell) needs the counts and is not
  computed; it does not depend on the embedding, which makes it the one metric comparable across embeddings.
- **[mcRigor](mcrigor.md)** tests each metacell for heterogeneity against a permutation null; it is planned.

## References

- Bilous, Hérault, Gabriel et al. 2024, Building and analyzing metacells in single-cell genomics data, *Molecular
  Systems Biology* 20:744, [doi:10.1038/s44320-024-00045-6](https://doi.org/10.1038/s44320-024-00045-6).
- Persad, Choo, Dien et al. 2023, SEACells infers transcriptional and epigenomic cellular states from single-cell
  genomics data, *Nature Biotechnology* 41:1746, [doi:10.1038/s41587-023-01716-9](https://doi.org/10.1038/s41587-023-01716-9).
- Ben-Kiki, Bercovich, Lifshitz et al. 2022, Metacell-2: a divide-and-conquer metacell algorithm for scalable
  scRNA-seq analysis, *Genome Biology* 23:100, [doi:10.1186/s13059-022-02667-1](https://doi.org/10.1186/s13059-022-02667-1).
- Source: [`metacells_evaluate.py`](https://github.com/cellgeni/nf-metacells/blob/main/modules/cellgeni/metacells/evaluate/resources/usr/bin/metacells_evaluate.py).
