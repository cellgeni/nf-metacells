---
title: Migrating
parent: Reference
nav_order: 5
---

# Migrating
{: .no_toc }

What the parameters and outputs of earlier versions are called now. Nextflow stops with "Parameter … is not declared"
when given a parameter the pipeline no longer has.

1. TOC
{:toc}

## From 0.1.0

0.1.0 is the last release of the legacy pipeline.

| 0.1.0 | Now |
|---|---|
| `--filelist` (`id,path`) with `--type gex\|atac` | `--input` samplesheet with `gex` and/or `atac` columns |
| `--raw` | not needed: 10x inputs are detected and converted |
| `--seacells.enabled`, `--hierarchial.enabled` | `--methods seacells,hmetacells` |
| `--seacells.gamma` | `--metacell_size` |
| `--seacells.n_cells` | `--seacells_n_metacells` |
| `--seacells.n_top_genes`, `--seacells.n_components` and the same `--hierarchial.` options | `hvg_n_top_genes`, `pca_n_comps` and `lsi_n_comps` in the runs sheet |
| `--seacells.precomputed`, `--hierarchial.precomputed` | `--embeddings` |
| `--seacells.min_iterations`, `--seacells.max_iterations` | `--seacells_min_iter`, `--seacells_max_iter` |
| `--seacells.<option>`, `--hierarchial.<option>` | `--seacells_<option>`, `--hmetacells_<option>` |
| `--hierarchial.method` (default `louvain`) | `--hmetacells_method` (default `paris`: `louvain` fragments metacells, see [Hierarchical metacells](../methods/construction/hmetacells.md)) |
| `--celltype_label` | `--constrain_by` (hierarchical metacells' groups), `--label_key` (purity, figures) |
| `--delimiter` | `--barcode_delimiter` |
| `results/<id>/…` | `results/<dataset folder>/metacells/<run>.<method>/…` |

## From the 26-336 design

The unreleased per-step design before nf-sc-embedding:

| 26-336 | Now |
|---|---|
| `id,rna,atac,metadata` samplesheet | `id,dataset,gex,atac,metadata,split_by` |
| `--membership_assay rna\|atac` | `--membership_modality gex\|atac\|all` |
| `--rna_counts_key` | `--gex_counts_key` |
| `--eval_labels` | `--label_key` |
| `--aggregate_assays` | `--aggregate_modalities` |
| `--embedding_key` | `--embeddings` |
| `--atac_embedding`, `--hvg_*`, `--pca_*`, `--lsi_*`, `--spectral_*`, `--select_*` | the runs sheet |
| `--cell_metadata` | the samplesheet's `metadata` column |
| `--gpu_steps` | `--engine` |
| `--gpuqueue` | `--gpu_queue` (with `-profile sanger`) |
| `--output_mode`, `--sparse_format`, `--allow_dtype_change` | removed |
