---
title: Inputs
parent: Reference
nav_order: 2
---

# Inputs
{: .no_toc }

nf-metacells takes nf-sc-embedding's inputs: a samplesheet with a runs sheet, or an embeddings sheet. Their full
references are nf-sc-embedding's; this page summarises them and says what nf-metacells adds.

1. TOC
{:toc}

## Samplesheet

`--input`, a CSV with one row per sample (and per dataset it is pooled into):

```
id,dataset,gex,atac,metadata,split_by
S1,,/path/S1_gex.h5ad,/path/S1_atac.h5ad,,
S2,,/path/S2/filtered_feature_bc_matrix.h5,/path/S2/filtered_feature_bc_matrix.h5,/path/S2_metadata.csv,
S3,,/path/S3/filtered_feature_bc_matrix,,,
```

| Column | |
|---|---|
| `id` | the sample: letters, digits, `_` or `-` |
| `dataset` | optional: rows with the same `dataset` are pooled into one dataset; a row without one is a dataset of its own |
| `gex`, `atac` | an `.h5ad` or `.zarr` store, a 10x `.h5` file or a 10x mtx folder; at least one per row; a multiome `.h5` can go in both |
| `metadata` | optional: a CSV with a `barcode` column and annotations, joined to the sample's cells (both modalities) |
| `split_by` | optional: an obs column that cuts a one-row dataset into one dataset per value |

Paths are absolute or relative to the launch directory. nf-sc-embedding's
[samplesheet reference](https://cellgeni.github.io/nf-sc-embedding/reference/samplesheet/) has every rule.

**What nf-metacells reads from the cells' annotation:** `--label_key` (default `celltype`) for the figures' colours,
the evaluation's purity and the aggregates' labels, and `--constrain_by` for hierarchical metacells. Give them in the
objects' obs or through the `metadata` CSV.

## Runs sheet

`--runs`, a YAML list of the embeddings nf-sc-embedding computes for each dataset. Without it, the pipeline picks a
default from the samplesheet's modalities: `assets/runs.yml` (a gex PCA and an atac LSI), or `runs_gex.yml` or
`runs_atac.yml` when the samplesheet has one modality.

```yaml
- route: gex:pca
  hvg_n_top_genes: 2000
- route: atac:lsi
```

The methods run on every embedding of `--membership_modality`, so a grid of PCAs gives a set of memberships per PCA.
nf-sc-embedding's [runs sheet reference](https://cellgeni.github.io/nf-sc-embedding/reference/runs-sheet/) has the
routes, their parameters and grids.

## Embeddings sheet

`--embeddings`, in place of `--input` and `--runs`: a CSV with one row per existing embedding.

```
dataset,modality,run,key,embeddings,adata
S1.gex,gex,scvi,X_scVI,/path/S1_scvi.h5ad,/path/S1_gex.h5ad
```

An earlier result's `index/embeddings.csv` is such a sheet. [Starting from embeddings](../guides/from-embeddings.md)
has the columns; nf-sc-embedding's [embeddings sheet reference](https://cellgeni.github.io/nf-sc-embedding/reference/embeddings-sheet/)
every rule.
