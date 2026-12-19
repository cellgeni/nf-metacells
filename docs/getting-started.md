---
title: Getting started
nav_order: 3
---

# Getting started
{: .no_toc }

Running the pipeline on your own data for the first time: what it needs, the inputs to write, the choices to make,
and what to look at in the results.

1. TOC
{:toc}

## Requirements

- **Nextflow 26.10.6 or later.** On the Sanger farm: `module load cellgen/nextflow/26.10.7`.
- **Singularity, Apptainer or Docker:** every tool runs in a pinned container. `-profile sanger` uses Singularity with
  the shared cellgeni image cache; elsewhere add `-profile singularity` (or `docker`, `apptainer`).
- **An executor:** `-profile sanger` submits to LSF and picks each task's queue; `-profile local` runs on the current
  machine.
- **A GPU is optional.** Large SEACells fits and the hierarchical metacells' kNN graphs use one under `--engine auto`;
  `--engine cpu` runs everything on CPUs ([GPU, engines and queues](guides/engines.md)).

`nextflow run cellgeni/nf-metacells` fetches the pipeline and nf-sc-embedding, which it includes as a git submodule. A
clone needs `--recurse-submodules`.

## 1. The samplesheet

One row per sample, nf-sc-embedding's format:

```
id,dataset,gex,atac,metadata
S1,,/path/S1/filtered_feature_bc_matrix.h5,/path/S1/filtered_feature_bc_matrix.h5,/path/S1_celltypes.csv
S2,,/path/S2.h5ad,,
```

- **Inputs:** an `.h5ad` or `.zarr` store, a 10x `.h5` file or a 10x mtx folder, with raw counts (in `X` unless
  `--gex_counts_key`/`--atac_counts_key` say otherwise). Give filtered, QC-ed cells: the pipeline does no QC.
- **Pooling:** rows with the same `dataset` are pooled into one dataset; leave it empty for a sample on its own.
- **Labels:** a `celltype` column, in the objects or in a `metadata` CSV (`barcode,celltype`), colours the figures,
  gives the evaluation's purity, and is what hierarchical metacells are built within.

[Inputs](reference/inputs.md) has every column.

## 2. The embeddings

By default each dataset gets nf-sc-embedding's default embeddings: a PCA of the 5,000 most variable genes for gex, an
LSI for atac. To change them, write a runs sheet (`--runs`); to use embeddings you already have, an embeddings sheet
(`--embeddings`, [Starting from embeddings](guides/from-embeddings.md)).

## 3. The methods

| You want | Parameters |
|---|---|
| metacells of about 75 cells, no labels needed | `--methods seacells` (the default) |
| another size | `--metacell_size 50` |
| metacells within cell types | `--methods hmetacells --constrain_by celltype --hmetacells_n_min 25 --hmetacells_n_max 100` |
| both, to compare | `--methods seacells,hmetacells` with the above |
| multiome metacells built on the ATAC | `--membership_modality atac` |

[Choosing methods and sizes](guides/choosing-methods.md) has the trade-offs.

## 4. Run

```bash
nextflow run cellgeni/nf-metacells -r <release> -profile sanger \
    --input samplesheet.csv --methods seacells,hmetacells --constrain_by celltype \
    --hmetacells_n_min 25 --hmetacells_n_max 100 --outdir results
```

Run it from a head job or a `screen`/`tmux` session: it lasts as long as its longest task. `-resume` after a failure or
a change reuses every finished task. `-r <release>` pins a release; without it, Nextflow runs the default branch.

## 5. The results

```
results/
  <dataset folder>/
    <dataset>.metacells.h5ad        counts, embeddings, UMAPs, and a column per membership (pca_seacells, …)
    metacells/pca.seacells/         the membership, its scores, and its summed counts per modality
    plots/umap/pca.compare.metacells.png  every method on the UMAP (and plots/tsne/ on the t-SNE)
  index/                            every dataset, membership, score file, aggregate and figure
```

Look at, in order:

1. **The figures,** `plots/umap/<run>.compare.metacells.png` and `plots/tsne/…`: metacells should cover every group of cells, coloured like
   the cells around them.
2. **The scores,** `metacells/<run>.<method>/*.evaluate.json`: purity close to 1, sizes near the target
   ([Evaluation](methods/evaluation/index.md)).
3. **The summaries,** `*.seacells.json`: `converged`; `*.hmetacells.json`: `below_n_min`.

Then load the aggregates ([Using the outputs](guides/using-outputs.md)). [Outputs](reference/outputs.md) lists every
file.
