---
title: How it works
nav_order: 4
---

# How it works
{: .no_toc }

What the pipeline does with a samplesheet, in the order it does it, and the names it gives things on the way: datasets,
folders, spaces, memberships and aggregates. The [Methods](methods/index.md) pages explain each method; this page
explains how they are put together.

1. TOC
{:toc}

## The steps

```
samplesheet + runs sheet                 (or an embeddings sheet)
   │
   ▼  nf-sc-embedding
datasets ──► runs: embeddings, kNN graphs, UMAPs        one folder per dataset (or per multiome dataset)
   │
   ▼  STEP 1  spaces          one per dataset and run: an embedding the methods can run on
   ▼  STEP 2  memberships     each embedding method on each space of --membership_modality, each counts method on
   │                          each dataset of it: barcode,metacell
   ▼  STEP 3  evaluation      each membership measured in its space;  figures: each space's memberships on its UMAP
   ▼  STEP 4  aggregation     each membership summed over the counts of every dataset of its folder
   ▼  STEP 5  assembly        each dataset's object: counts, embeddings, one obs column per membership
```

## Datasets and folders

[nf-sc-embedding](https://cellgeni.github.io/nf-sc-embedding/) turns the samplesheet into **datasets**: a sample on
its own, samples pooled under a `dataset` name, or the parts of a dataset split by an obs column. A dataset has one
modality, and its id is `<name>.<modality>`: `S1.gex`, `all.atac`. Each dataset gets a **folder** in `--outdir`
(`samples/S1/`, `all/`).

A sample with both modalities is **multiome**. By default (`--multiome_mode shared`) its two modalities are taken on
the cells they share, as two datasets in one folder, `S1.shared.gex` and `S1.shared.atac`: the same cells in the same
order. That is what lets a membership found on one modality sum the other ([Modalities](methods/aggregation/modalities.md)).

## Runs and spaces

The runs sheet (`--runs`) names the embeddings to compute for each dataset: by default a PCA of the gex and an LSI of
the atac. nf-sc-embedding computes each, with its kNN graph and UMAP. In nf-metacells each dataset's run is a
**space**, `<dataset>.<run>` (`S1.gex.pca`): an embedding the methods can run on, the UMAP the figures draw, and the
space the evaluation measures in.

The methods run on the spaces of `--membership_modality`: `gex` (default), `atac`, or `all`. A dataset name with no
dataset of that modality, such as an ATAC-only sample under `gex`, runs on the modality it has, so every sample gets
metacells.

## Memberships

A method on a space writes a **membership**, `<space>.<method>` (`S1.gex.pca.seacells`): a `barcode,metacell` table,
one row per cell, with an empty metacell for a cell the method left out, and a JSON summary. Every method writes the
same table, so everything after it works the same whichever method made it. Methods run per space: two methods on two
embeddings make four memberships.

MC2, EpiCarousel, LSMetacell and MetaQ build their own representation from the counts, so they run once per dataset
instead, on its counts object, as if on a space named after the counts: `<dataset>.<modality>_counts.<method>`
(`S1.gex.gex_counts.mc2`). Each takes only the modalities it handles (MC2 and LSMetacell gex, EpiCarousel atac, MetaQ
both). Their memberships are measured and drawn in the dataset's first space, beside the other methods'.

Next to each membership:

- **its evaluation**, in the same space: coverage, sizes, compactness, separation and, with `--label_key`, purity
  ([Evaluation](methods/evaluation/index.md));
- **its figure**, on the space's UMAP, with every other method of that space side by side
  ([Visualisation](methods/visualisation/index.md)).

## Aggregates

Each membership is summed over the counts of every dataset of its folder (`--aggregate_modalities all`): in a shared
multiome folder over both modalities, giving paired gex and atac profiles of the same metacells. An aggregate,
`<membership>.<modality>` (`S1.shared.gex.pca.seacells.atac`), is an AnnData of metacells × features with the summed
counts in `X`, the metacells' sizes and majority labels in `obs`, and the features' annotation in `var`
([Aggregation](methods/aggregation/index.md)).

## Assembly

Each dataset finally gets one object, `<dir>/<dataset>.metacells.h5ad` (`--assemble`, on by default): its counts,
every embedding and UMAP of its folder in `obsm`, and one obs column per membership of the folder, `<run>_<method>`
(`pca_seacells`). It is the object to open to see which metacell each cell is in, next to everything else known about
the cell. In a shared folder both datasets get the same columns, since a membership labels cells.

## Ids

Every file and every row of `index/*.csv` is named by an id built from the dataset's:

| Thing | Id | Example |
|---|---|---|
| dataset | `<name>.<modality>`, or `<name>.shared.<modality>` | `pbmc10k.shared.gex` |
| space | `<dataset>.<run>` | `pbmc10k.shared.gex.pca` |
| membership | `<space>.<method>` | `pbmc10k.shared.gex.pca.seacells` |
| aggregate | `<membership>.<modality>` | `pbmc10k.shared.gex.pca.seacells.atac` |

A membership's files are in `<dir>/metacells/<run>.<method>/`, its figures in `<dir>/plots/umap/<run>.<method>.metacells.png` and `<dir>/plots/tsne/`.
[Outputs](reference/outputs.md) lists every file.

## Engines

SEACells, hierarchical metacells and the aggregation can run on a GPU. `--engine auto` (default) places each by
where it pays: SEACells on a GPU from `--seacells_gpu_cells` (100,000 cells at 75 per metacell), hierarchical
metacells on a GPU (their kNN graphs), the aggregation on the CPU. nf-sc-embedding places its own steps the same way
([GPU, engines and queues](guides/engines.md)).
