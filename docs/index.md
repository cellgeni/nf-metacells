---
title: Home
nav_order: 1
permalink: /
---

# nf-metacells

nf-metacells groups the cells of scRNA-seq (`gex`), scATAC-seq (`atac`) and multiome AnnData into metacells: small
groups of very similar cells whose summed counts are far less sparse than any one cell's. It builds them with
[SEACells](methods/construction/seacells.md) or [hierarchical metacells](methods/construction/hmetacells.md) on the
embeddings [nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding) computes, scores each partition, draws it on
the embedding's UMAP and t-SNE and sums every modality's counts over it. Steps that can use a GPU run on CPU or GPU.

```
samplesheet ──► nf-sc-embedding ──► embeddings ──► metacells ──► scores ──► figures
(samples,       (ingest, datasets,  (PCA, LSI, …,  (SEACells,    (size,     (metacells on
 datasets)       runs, UMAPs)        and UMAPs)     hierarchical) purity, …) UMAP, t-SNE)
runs sheet ─────►                                       │
                                                        └──► summed counts of every modality ──► one AnnData
                                                             (metacells × features)               per dataset
```

It includes nf-sc-embedding as a workflow: give it nf-sc-embedding's samplesheet and runs sheet and it computes the
embeddings first, or give it embeddings you already have, from an earlier run or computed elsewhere
([Starting from embeddings](guides/from-embeddings.md)).

## Quick start

```bash
module load cellgen/nextflow/26.10.7

nextflow run cellgeni/nf-metacells -profile sanger \
    --input samplesheet.csv --methods seacells --outdir results
```

`samplesheet.csv` lists the input objects, one sample per row; without `--runs`, each modality gets its default
embedding (PCA for gex, LSI for atac):

```
id,gex
pbmc1,/lustre/scratch124/.../pbmc1/filtered_feature_bc_matrix.h5
pbmc2,/lustre/scratch124/.../pbmc2.h5ad
```

Each sample gets a folder in `results/` with its embeddings, its metacells (`metacells/<run>.<method>/`: the
membership table, scores and summed counts), their figures (`plots/`) and one object holding the counts, embeddings
and a column per membership; `results/index/` lists them all. [Quickstart](quickstart.md) runs a test profile and
the PBMC10K example in a few commands.

## Where next

| Page | Read it when |
|---|---|
| [Quickstart](quickstart.md) | You want to see the pipeline run before you prepare your own data |
| [Getting started](getting-started.md) | You are running the pipeline on your data for the first time |
| [How it works](how-it-works.md) | You want to know what datasets, spaces, memberships and aggregation are |
| [Choosing methods and sizes](guides/choosing-methods.md) | You want to pick a method, a metacell size or groups to build within |
| [Multiome data](guides/multiome.md) | Your samples have both modalities and you want metacells of both |
| [Starting from embeddings](guides/from-embeddings.md) | You have embeddings already, or want to rerun the methods on a result |
| [GPU, engines and queues](guides/engines.md) | You want a step on the GPU, or GPU jobs wait too long |
| [Large datasets](guides/large-data.md) | Your datasets have 100,000 cells or more |
| [Figures](guides/figures.md) | You want to read or change the metacell figures |
| [Using the outputs](guides/using-outputs.md) | You want to load the metacells in Python and analyse them |
| [Methods](methods/index.md): construction, evaluation, aggregation, visualisation | You want to know how a method works and what it gives on PBMC10K |
| [Parameters](reference/parameters.md) | You need every parameter and what it accepts |
| [Outputs](reference/outputs.md) | You want to know what each output file is |
| [Troubleshooting](troubleshooting.md) | A run stopped with an error |
| [Developers](developers/index.md) | You are changing the pipeline or its modules |
| [Changelog](changelog.md) | You want to know what changed between releases |
