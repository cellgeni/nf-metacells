---
title: Multiome data
parent: Guides
nav_order: 2
---

# Multiome data
{: .no_toc }

Metacells of multiome samples, with paired RNA and ATAC profiles: which cells the modalities use, which modality the
metacells are built on, and what is summed.

1. TOC
{:toc}

## The default: paired metacells

Give a sample's RNA and ATAC in the same samplesheet row (a Cell Ranger ARC `.h5` file in both columns, or two
objects with the same barcodes):

```
id,gex,atac,metadata
S1,/path/S1/filtered_feature_bc_matrix.h5,/path/S1/filtered_feature_bc_matrix.h5,/path/S1_celltypes.csv
```

```bash
nextflow run cellgeni/nf-metacells -profile sanger --input samplesheet.csv --methods seacells --outdir results
```

With the defaults:

1. nf-sc-embedding takes the cells both modalities share (`--multiome_mode shared`) and computes the gex PCA and the
   atac LSI of them, in one folder, `S1/`.
2. SEACells runs on the gex PCA (`--membership_modality gex`).
3. Its membership is summed over both modalities (`--aggregate_modalities all`):
   `metacells/pca.seacells/S1.shared.gex.pca.seacells.gex.aggregate.h5ad` and `…seacells.atac.aggregate.h5ad`, the
   same metacells, in the same order, as genes and as peaks.
4. Both modalities' objects, `S1.shared.gex.metacells.h5ad` and `S1.shared.atac.metacells.h5ad`, get the column
   `pca_seacells`.

The `metadata` CSV of a row serves both modalities, so both objects carry the labels.

## Building on the ATAC, or on both

| `--membership_modality` | Metacells from | Use it when |
|---|---|---|
| `gex` (default) | the gex PCA | cell types are the main structure; RNA separates them more clearly |
| `atac` | the atac LSI | chromatin states matter more than expression, e.g. for regulatory analysis |
| `all` | both, separately | you want to compare them; each gives its own metacells, scored in its own embedding |

Each membership is summed over both modalities either way. With `all`, a folder has four aggregates per method: the
gex-built metacells as genes and as peaks, and the atac-built ones as both.

The counts methods follow the same choice, each on the modalities it takes. EpiCarousel needs `atac` or `all` to run on
a multiome dataset, and MC2 and LSMetacell need `gex` or `all`. MetaQ under `all` trains on each modality apart,
giving `gex_counts.metaq` and `atac_counts.metaq`. MetaQ's own paired mode, which trains on both modalities at once, is
not in the pipeline.

## Each modality on its own cells

`--multiome_mode independent` embeds each modality on all of its own cells, in `S1/gex/` and `S1/atac/`. The cells
differ between the two, so there is nothing to pair: each folder's memberships are summed over its own modality only,
and under `--membership_modality gex` only the gex folder gets metacells. `--multiome_mode all` makes the shared
folder and the two own-cell folders; use `--membership_modality all` to build metacells in all three.

[Modalities](../methods/aggregation/modalities.md) has the details, and nf-sc-embedding's
[datasets guide](https://cellgeni.github.io/nf-sc-embedding/guides/datasets/#multiome-datasets) how the shared cells are
chosen.

## Checks

- **Same barcodes in both modalities.** The shared cells are the cell names both objects have; a Cell Ranger ARC
  `.h5` gives the same names, two separate objects may not.
- **Every sample of a pooled multiome dataset needs both modalities** under `shared`, or the launch stops (nf-sc-embedding's
  rule). Use `--multiome_mode all` to keep such samples in the own-cell folders.
- **The counts:** ATAC counts are read from `--atac_counts_key` (default `X`). Peak counts and a binarised matrix
  both sum; a binarised one gives, per metacell, the number of its cells in which a peak is open.
