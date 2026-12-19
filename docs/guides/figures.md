---
title: Figures
parent: Guides
nav_order: 6
---

# Figures
{: .no_toc }

The pipeline draws every membership on the UMAP of the embedding it was built on. This page says what the figures show,
how to read them, and the settings that change them.

1. TOC
{:toc}

## The files

In each dataset's folder, `plots/`:

| File | Shows |
|---|---|
| `<run>.<method>.metacells.png` | one method's metacells on the run's UMAP |
| `<run>.compare.metacells.png` | every method of the run side by side, on the same layout |
| `<column>.png`, `<column>/<run>.png` | nf-sc-embedding's figures of the embeddings, coloured by `--label_key` and, with several batches, `--batch_key` |

`index/plots.csv` lists the figures of each run.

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
| `--label_key` | `celltype` | the obs column to colour by |
| `--plot_placement` | `knn` | `knn`, `mean` (as SEACells draws metacells) or `transform` (UMAP's transform, 1–2 minutes more per figure) |
| `--seed` | 0 | the layout, when the module computes its own UMAP |

The UMAP is nf-sc-embedding's (its `--umap_*` parameters), so the metacell figures and nf-sc-embedding's figures of an
embedding share a layout. For other colours or other views, load the assembled object and plot it with scanpy
([Using the outputs](using-outputs.md)).
