---
title: Figures
parent: Guides
nav_order: 6
---

# Figures
{: .no_toc }

The pipeline draws every membership on the UMAP and the t-SNE of the embedding it was built on. This page says what
the figures show, how to read them, and the settings that change them.

1. TOC
{:toc}

## The files

In each dataset's folder:

| File | Shows |
|---|---|
| `plots/umap/<run>.<method>.metacells.png` | one method's metacells on the run's UMAP |
| `plots/umap/<run>.compare.metacells.png` | every method of the run side by side, on the same layout |
| `plots/tsne/…` | the same on the run's t-SNE |
| `plots/<column>.png`, `plots/<column>/<run>.png` | nf-sc-embedding's figures of the embeddings, coloured by `--label_key` and, with several batches, `--batch_key` |

`index/plots.csv` lists the figures of each run and layout (its `layout` column).

## UMAP or t-SNE

Both lay out a kNN graph of the cells in two dimensions, and both keep neighbours together and say little about
distances between groups. They differ in what they stretch: a t-SNE spreads every group out to a similar size and
separates groups clearly, while a UMAP packs dense groups tighter and keeps more of how groups connect. A metacell
dot that sits among its own cells on one and between groups on the other is worth a look on both. `--lowdim` picks
them: `umap,tsne` (default), `umap`, `tsne` or `none`.

The t-SNE is computed by the figure task from the embedding (scikit-learn's Barnes-Hut t-SNE, perplexity 30, PCA
initialisation, seeded by `--seed`) until nf-sc-embedding draws one: about a minute at 10,000 cells, growing faster
than the cells, so for hundreds of thousands of cells `--lowdim umap` saves time.
[Visualisation](../methods/visualisation/index.md#layouts) has the details.

## Reading a figure

- **Small points** are the cells, coloured by `--label_key` (default `celltype`; grey when the object has no such
  column). Cells a method left unassigned are drawn too.
- **Large points with an outline** are the metacells, larger for more cells, coloured by their cells' majority label.
  A metacell whose colour differs from the cells around it is worth a look: it may mix types.
- **The dot's position** is a choice, `--plot_placement`: by default the median position of the 10 cells nearest the
  metacell's average in the embedding ([Visualisation](../methods/visualisation/index.md)).
- **Coverage:** every group of cells should have metacells on it. A rare population without one was merged into a
  neighbour.

## Settings

| Parameter | Default | |
|---|---|---|
| `--plot` | `true` | `false` skips the figures |
| `--lowdim` | `umap,tsne` | the layouts drawn on; `none` for neither |
| `--label_key` | `celltype` | the obs column to colour by |
| `--plot_placement` | `knn` | `knn`, `mean` (as SEACells draws metacells) or `transform` (UMAP's transform, 1–2 minutes more per figure; a t-SNE uses `knn`) |
| `--seed` | 0 | the layout, when the module computes its own UMAP or t-SNE |

The UMAP is nf-sc-embedding's (its `--umap_*` parameters), so the metacell figures and nf-sc-embedding's figures of an
embedding share a layout; without `umap` in `--lowdim`, nf-sc-embedding computes none. For other colours or other views, load the assembled object and plot it with scanpy
([Using the outputs](using-outputs.md)).
