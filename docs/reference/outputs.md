---
title: Outputs
parent: Reference
nav_order: 3
---

# Outputs
{: .no_toc }

The layout is nf-sc-embedding's, a folder per dataset, with the metacells added to each folder, so a result is also an
nf-sc-embedding result.

1. TOC
{:toc}

## The tree

```
results/
├── <dir>/                              a dataset's folder: its name, or samples/<id>/ when any row names a dataset
│   ├── <dataset>.metacells.h5ad        each dataset's object: counts, embeddings and UMAPs (obsm), and one obs
│   │                                   column per membership of the folder, <run>_<method> (--assemble)
│   ├── <dataset>.h5ad                  the counts copy instead, with --assemble false
│   ├── <dataset>.inspect.json          nf-sc-embedding's summary of the dataset
│   ├── <dataset>.embeddings.h5ad       the slim object of the folder's embeddings (none in a shared folder)
│   ├── embeddings/ neighbors/ umap/    each run's embedding, kNN graph and UMAP as numpy files, with listings
│   ├── obs_names.txt                   the cells, in the row order of every numpy file
│   ├── metacells/<run>.<method>/       one folder per membership (below)
│   └── plots/                          umap/ and tsne/: <run>.<method>.metacells.png, <run>.compare.metacells.png;
│                                       and nf-sc-embedding's figures of the embeddings
├── index/                              datasets.csv, embeddings.csv, memberships.csv, metrics.csv, metacells.csv,
│                                       plots.csv
├── runs.csv                            what each run name stands for: its route, steps and parameters
└── pipeline_info/                      software_versions.yml, and Nextflow's report, timeline, trace and DAG
```

A multiome dataset's shared cells are two datasets in one folder, `<name>.shared.gex` and `<name>.shared.atac`; with
`--multiome_mode independent` or `all`, each modality's own cells are in `<dir>/gex/` and `<dir>/atac/`.

## A membership's folder

`<dir>/metacells/<run>.<method>/`, for the membership `<space>.<method>` of the space `<dataset>.<run>`:

| File | Content |
|---|---|
| `<space>.membership.csv` | `barcode,metacell`, one row per cell; an empty metacell is an unassigned cell |
| `<space>.<method>.json` | the method's summary: sizes, parameters, versions; SEACells' convergence, iterations and timings; hierarchical metacells' groups and `below_n_min` |
| `<space>.<method>.evaluate.csv` | one row per metacell: `metacell`, `n_cells`, `compactness`, `separation`, and with labels `label`, `purity` |
| `<space>.<method>.evaluate.json` | coverage, sizes and the medians of the metrics |
| `<space>.<method>.<modality>.aggregate.h5ad` | metacells × features of each dataset of the folder: the summed counts in `X` (float32, sparse CSR for sparse counts), more `--aggregate_funcs` as layers, `n_cells` and the carried labels in `obs`, the features' annotation in `var` |

With `--adata_format zarr`, the objects are `.zarr` stores instead.

## Index files

| File | Columns |
|---|---|
| `datasets.csv` | `id`, `name`, `modality`, `samples`, `dir`, `n_obs`, `n_batches`, `adata` (the metacells object, or the counts copy), `summary` |
| `embeddings.csv` | `id`, `run`, `dataset`, `modality`, `route`, `dir`, `key`, `umap_key`, `embeddings`, `embedding_npy`, `connectivities_npz`, `distances_npz`, `umap_npy`, `adata`, `params`: an embeddings sheet, for `--embeddings` |
| `memberships.csv` | `id`, `dataset`, `modality`, `dir`, `run`, `method`, `membership` |
| `metrics.csv` | `id`, `dataset`, `dir`, `run`, `method`, `metrics` (the per-metacell CSV) |
| `metacells.csv` | `id`, `dataset`, `dir`, `run`, `method`, `basis` (the modality the metacells were found on), `modality` (the counts summed), `metacells` |
| `plots.csv` | `id` (the space), `dataset`, `dir`, `run`, `plots` (a bracketed list of the figures) |

Paths in the index files are absolute.
