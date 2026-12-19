---
title: Visualisation
parent: Methods
nav_order: 4
has_children: true
---

# Visualisation
{: .no_toc }

Each embedding gets figures of its metacells: the cells on a 2-D layout of that embedding, nf-sc-embedding's UMAP and
a t-SNE, coloured by label, and on top one dot per metacell, sized by its number of cells and coloured by its cells'
majority label. With several methods, a comparison figure puts them side by side on the same layout. Where to put a
metacell's dot is a choice with consequences: a metacell is not a cell, and neither layout has a position for it.

1. TOC
{:toc}

## At a glance

| Step | figures of each embedding's memberships, `--plot` (default on) |
|---|---|
| Input | the memberships of one embedding, its layouts (`--lowdim`: nf-sc-embedding's UMAP, a t-SNE) and the embedding itself; `--label_key` for colours |
| CPU | matplotlib; scikit-learn (`knn`, the t-SNE), umap-learn (`transform`) |
| Output | `<dir>/plots/umap/<run>.<method>.metacells.png` per method, `<run>.compare.metacells.png` with several, and the same in `plots/tsne/`; `index/plots.csv` lists them |
| Deterministic | yes |

## Layouts

`--lowdim` picks the layouts: `umap,tsne` (the default), `umap`, `tsne` or `none`. Both lay out the cells' kNN
structure in two dimensions; neither keeps distances between groups.

- **UMAP** is nf-sc-embedding's, of the same kNN graph its other figures use. It packs dense groups tightly and keeps
  more of how groups connect ([McInnes et al. 2018](#references)).
- **t-SNE** matches each cell's neighbourhood in the embedding, a Gaussian whose width gives every cell the same
  effective number of neighbours (the perplexity, 30), to a heavy-tailed Student-t neighbourhood in the plane, by
  minimising their Kullback-Leibler divergence ([van der Maaten & Hinton 2008](#references)). The heavy tail spreads
  groups apart and gives each a similar size, whatever its density. Until nf-sc-embedding draws one, the figure task
  computes it: scikit-learn's Barnes-Hut t-SNE ([van der Maaten 2014](#references)) of the embedding, initialised
  from its first two principal components (as [Kobak & Berens 2019](#references) recommend, so the global layout is
  reproducible), learning rate `auto` and seed `--seed`. It takes about a minute at 10,000 cells and grows faster
  than the cells, so very large datasets may want `--lowdim umap`.

Every method of an embedding is drawn on the same layout, so dots of two methods can be compared directly.

## Placing a metacell

Neither layout keeps a model that would place anything other than its cells: nf-sc-embedding's UMAPs (scanpy's and
rapids-singlecell's) lay out the kNN graph of the cells, and the t-SNE its neighbourhoods. A metacell's dot needs a
rule, `--plot_placement`:

| Placement | Dot at | Lands on its cells | Cost | Page |
|---|---|---|---|---|
| `mean` | the mean position of its cells | not when its cells lie in separate parts of the layout | none | [Mean position](mean.md) |
| `knn` (default) | the median position of the 10 cells nearest its centroid in the embedding | yes, among the cells most like its average | seconds | [Nearest cells](knn.md) |
| `transform` | UMAP only: its centroid embedded into the UMAP by umap-learn's `transform`, the cells held in place; a t-SNE uses `knn` | yes, where UMAP would put a cell like it | 1–2 minutes | [UMAP transform](transform.md) |

The centroid of a metacell is the mean of its cells' rows of the embedding. In a PCA that is the projection of the
cells' mean profile, so `knn` and `transform` place the metacell's average cell; `mean` places the average of
positions, which a non-linear layout does not keep.

**Why it matters.** Neither layout is linear: two groups of similar cells can be drawn far apart, and the space
between them holds no cells. A metacell whose cells are split over two such groups has its mean position between
them, where it looks like a cell state that does not exist. `knn` and `transform` put it on one of the groups, the
one closer to its average in the embedding. Such a metacell is worth a look either way; its
[compactness](../evaluation/index.md#compactness) and [purity](../evaluation/index.md#purity) say how mixed it is.

## What is drawn

- **Cells** as small points, coloured by `--label_key` when the object has it (grey otherwise), including the cells a
  method left unassigned.
- **Metacells** as larger points with a black outline, their area growing with their number of cells, coloured by
  their majority label (ties go to the first label in sort order, as the evaluation reports it).
- **One layout per figure:** every method of an embedding is drawn on the same UMAP, and on the same t-SNE. Without
  a UMAP (an `--embeddings` sheet without one), the module computes one from the embedding, seeded.

## On PBMC10K

The same SEACells and hierarchical metacells of the gex PCA, placed three ways:

{% include pbmc10k.md run="pca" methods="seacells,hmetacells" compare=true placement="mean" %}

{% include pbmc10k.md run="pca" methods="seacells,hmetacells" compare=true placement="knn" %}

{% include pbmc10k.md run="pca" methods="seacells,hmetacells" compare=true placement="transform" %}

{% assign umap = site.data.pbmc10k.runs.pca.placement %}
The three placements differ at the edges. The 28 HSC/MPP cells form a small island between the T cells and the
monocytes, and two of them lie far from it: `mean` puts their metacell off the island, `knn` and `transform` on
it. Across all metacells, the share whose dot lies closer to one of its own cells than to any other
cell rises from {{ umap.seacells.mean.on_own | times: 100 | round }}% (`mean`) to
{{ umap.seacells.knn.on_own | times: 100 | round }}% (`knn`) for SEACells, and from
{{ umap.hmetacells.mean.on_own | times: 100 | round }}% to {{ umap.hmetacells.knn.on_own | times: 100 | round }}% for
hierarchical metacells; `transform` matches `knn` within a few points. The rest sit among cells of neighbouring
metacells of the same type, which is expected where many metacells share one dense region.

### On a t-SNE

The same metacells on the t-SNE that the figure task computes from the gex PCA, placed by `mean` and by `knn`:

{% include pbmc10k.md run="pca" methods="seacells,hmetacells" compare=true layout="tsne" placement="mean" %}

{% include pbmc10k.md run="pca" methods="seacells,hmetacells" compare=true layout="tsne" placement="knn" %}

{% assign tsne = site.data.pbmc10k.runs.pca.tsne.placement %}
{% assign took = site.data.pbmc10k.runs.pca.plot_runtime_s %}
The t-SNE draws the types as separate islands with empty space between them, so `mean` does worse where a
metacell's cells lie on two islands: SEACells' metacells of the HSC/MPP, plasma, naive B and pDC cells, and a
hierarchical NK metacell, sit in the gaps, while `knn` keeps every dot on its cells. Dense regions are spread out, so
more dots lie closest to one of their own cells than on the UMAP: {{ tsne.seacells.mean.on_own | times: 100 | round }}%
(`mean`) and {{ tsne.seacells.knn.on_own | times: 100 | round }}% (`knn`) for SEACells,
{{ tsne.hmetacells.mean.on_own | times: 100 | round }}% and {{ tsne.hmetacells.knn.on_own | times: 100 | round }}% for
hierarchical metacells. The t-SNE figure task took {{ took.tsne | round }} s, the UMAP one {{ took.umap | round }} s.

## References

- van der Maaten & Hinton 2008, Visualizing data using t-SNE, *Journal of Machine Learning Research* 9:2579–2605,
  [jmlr.org/papers/v9/vandermaaten08a](https://jmlr.org/papers/v9/vandermaaten08a.html).
- van der Maaten 2014, Accelerating t-SNE using tree-based algorithms, *Journal of Machine Learning Research*
  15:3221–3245, [jmlr.org/papers/v15/vandermaaten14a](https://jmlr.org/papers/v15/vandermaaten14a.html).
- Kobak & Berens 2019, The art of using t-SNE for single-cell transcriptomics, *Nature Communications* 10:5416,
  [doi:10.1038/s41467-019-13056-x](https://doi.org/10.1038/s41467-019-13056-x).
- McInnes, Healy & Melville 2018, UMAP: Uniform Manifold Approximation and Projection for dimension reduction,
  *arXiv*:1802.03426, [doi:10.48550/arXiv.1802.03426](https://doi.org/10.48550/arXiv.1802.03426).
- Bilous, Hérault, Gabriel et al. 2024, Building and analyzing metacells in single-cell genomics data, *Molecular
  Systems Biology* 20:744, [doi:10.1038/s44320-024-00045-6](https://doi.org/10.1038/s44320-024-00045-6).
- Source: [`metacells_plot.py`](https://github.com/cellgeni/nf-metacells/blob/main/modules/cellgeni/metacells/plot/resources/usr/bin/metacells_plot.py).
