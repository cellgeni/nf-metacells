---
title: Modalities
parent: Aggregation
grand_parent: Methods
nav_order: 2
---

# Modalities
{: .no_toc }

A membership names cells, not features, so it can sum any object of the same cells. In multiome data both
modalities are measured in the same cells: metacells found on the expression can sum the accessibility too, which
gives each metacell a paired RNA and ATAC profile. That pairing is what peak–gene linking and regulatory network
methods on metacells need.

1. TOC
{:toc}

## At a glance

| Parameter | Default | |
|---|---|---|
| `membership_modality` | `gex` | the modality whose embeddings the methods run on: `gex`, `atac` or `all` |
| `aggregate_modalities` | `all` | which objects each membership sums: every dataset of its folder (`all`), its own dataset (`membership`) or none (`none`) |
| `multiome_mode` | `shared` | nf-sc-embedding's: how datasets with both modalities are split into folders |
| `gex_counts_key`, `atac_counts_key` | `X` | where each modality's counts are: `X`, `layers/<name>` or `raw/X` |

## How it works

nf-sc-embedding puts each dataset in a folder. With `--multiome_mode shared` (the default), a dataset with both
modalities makes one folder, `<name>/`, holding two datasets, `<name>.shared.gex` and `<name>.shared.atac`, of exactly
the same cells in the same order: the cell names the two objects have in common. Each modality has its own embeddings
there (by default the gex PCA and the atac LSI).

1. **Basis.** The methods run on every embedding of `--membership_modality`. With `gex`, a SEACells membership on
   the gex PCA; with `all`, one on the gex PCA and one on the atac LSI. A dataset name that has no dataset of the
   membership modality (an ATAC-only sample under `gex`) runs on its other modality instead, so every sample gets
   metacells.
2. **Pooling.** With `--aggregate_modalities all`, each membership sums the counts of every dataset of its folder.
   The gex PCA's membership in a shared folder gives `<id>.gex.aggregate.h5ad` and `<id>.atac.aggregate.h5ad`, the
   same metacells in both modalities; with `membership`, only its own modality's.
3. **Objects.** Each aggregate keeps its modality's features (genes or peaks) and its own `obs` annotation, and is
   listed in `index/metacells.csv` with its `basis` (the modality the metacells were found on) and its `modality`
   (the counts it sums).

**Which modality to build on.** Expression usually separates cell types more clearly than accessibility, whose
counts are sparser and its LSI noisier, so `gex` is the default. Building on the LSI groups cells by their chromatin
state, which can separate states the expression does not show, at the cost of noisier metacells. With `all` both are
built and both aggregated, and the [evaluation](../evaluation/index.md) and the figures show how they differ; the
metrics are measured in each membership's own embedding, so compare them within one embedding, not between the two.

## Independent folders

With `--multiome_mode independent`, each modality of a dataset is embedded on all of its own cells, in its own
folder (`<name>/gex/`, `<name>/atac/`), and the two hold different sets of cells. A folder
then holds one dataset, so `--aggregate_modalities all` sums each membership over its own modality only, and the
methods run only on `--membership_modality`'s folder: the other modality's folder gets no metacells, because its
dataset name is covered by the first. To build metacells on both, use `--membership_modality all`; to pair them,
use `shared` (or `all`, which makes both kinds of folder), where the cells are the same.

## References

- Persad, Choo, Dien et al. 2023, SEACells infers transcriptional and epigenomic cellular states from single-cell
  genomics data, *Nature Biotechnology* 41:1746, [doi:10.1038/s41587-023-01716-9](https://doi.org/10.1038/s41587-023-01716-9).
- nf-sc-embedding's [multiome datasets](https://cellgeni.github.io/nf-sc-embedding/guides/datasets/#multiome-datasets).
