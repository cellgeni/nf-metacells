---
title: Quickstart
nav_order: 2
---

# Quickstart
{: .no_toc }

Two runs to see the pipeline work before you prepare your own data: a test profile on synthetic data (a few minutes),
then PBMC10K, the public multiome dataset behind the method pages' figures (under an hour on the CPU).

1. TOC
{:toc}

## A test profile

The test profiles run on small synthetic objects in `tests/data/`, whose samplesheets use paths relative to the
repository, so clone it, with nf-sc-embedding's submodule, and run from its root:

```bash
git clone --recurse-submodules https://github.com/cellgeni/nf-metacells.git
cd nf-metacells
module load cellgen/nextflow/26.10.7
nextflow run . -profile test,sanger
```

Off the Sanger farm, use `-profile test,singularity,local` (or `docker`). `test` builds SEACells and hierarchical
metacells of two RNA samples, each on its own and pooled:

```
results/
  all/                       the two samples pooled
    all.gex.metacells.h5ad   counts, embeddings and UMAPs, and a column per membership
    metacells/pca.seacells/  the membership, its scores and its summed counts
    metacells/pca.hmetacells/
    plots/umap/pca.compare.metacells.png, plots/tsne/pca.compare.metacells.png
  samples/S1/, samples/S2/   each sample on its own, the same files
  index/                     every dataset, embedding, membership, score file, aggregate and figure
```

The other profiles show other inputs: `test_atac` (one ATAC sample), `test_multiome` (a multiome sample's shared
cells and an RNA-only sample), `test_10x` (10x `.h5` and mtx inputs) and `test_embeddings` (starting from existing
embeddings).

## PBMC10K

10x Genomics' "10k Human PBMCs, Multiome v1.0, Chromium X" (Cell Ranger ARC 2.0.0): one `.h5` file with the RNA
counts and the ATAC peak counts of the same cells.

**1. Download the filtered matrix:**

```bash
wget https://cf.10xgenomics.com/samples/cell-arc/2.0.0/10k_PBMC_Multiome_nextgem_Chromium_X/10k_PBMC_Multiome_nextgem_Chromium_X_filtered_feature_bc_matrix.h5
```

**2. Write a samplesheet.** The same file goes in both modality columns: the pipeline reads the gene counts for `gex`
and the peak counts for `atac`.

```
id,gex,atac
pbmc10k,10k_PBMC_Multiome_nextgem_Chromium_X_filtered_feature_bc_matrix.h5,10k_PBMC_Multiome_nextgem_Chromium_X_filtered_feature_bc_matrix.h5
```

**3. Run it:**

```bash
nextflow run cellgeni/nf-metacells -profile sanger \
    --input samplesheet.csv --methods seacells --membership_modality all --engine cpu --outdir results
```

SEACells runs on the gex PCA and on the atac LSI of the cells both modalities share, and each membership is summed
over both modalities:

```
results/
  pbmc10k/
    pbmc10k.shared.gex.metacells.h5ad    the RNA counts, embeddings and UMAPs, and the columns pca_seacells, lsi_seacells
    pbmc10k.shared.atac.metacells.h5ad   the ATAC counts of the same cells, with the same columns
    metacells/pca.seacells/
      pbmc10k.shared.gex.pca.membership.csv              barcode,metacell
      pbmc10k.shared.gex.pca.seacells.json               the fit: iterations, convergence, sizes, timings
      pbmc10k.shared.gex.pca.seacells.evaluate.csv, .json  scores per metacell, and their medians
      pbmc10k.shared.gex.pca.seacells.gex.aggregate.h5ad   metacells × genes, summed RNA counts
      pbmc10k.shared.gex.pca.seacells.atac.aggregate.h5ad  metacells × peaks, summed ATAC counts
    metacells/lsi.seacells/              the same, from the LSI
    plots/umap/pca.seacells.metacells.png, lsi.seacells.metacells.png, and the same in plots/tsne/
  index/
```

With cell labels, add them as a `metadata` CSV (a `barcode` column and a `celltype` column) in the samplesheet: the
figures and the metacells are then coloured by label, the evaluation reports purity, and hierarchical metacells can
run within the labels (`--methods seacells,hmetacells --constrain_by celltype --hmetacells_n_min 25
--hmetacells_n_max 100`). The method pages' run uses [CellTypist](https://www.celltypist.org/)'s `Immune_All_Low`
labels; `docs/_scripts/pbmc10k/` in the repository holds its samplesheet and config.

{% assign run = site.data.pbmc10k.runs.pca %}
{% if run %}
![SEACells metacells of PBMC10K on the UMAP of the gex PCA, coloured by CellTypist label]({{ run.figures.knn.seacells | relative_url }})

SEACells on the gex PCA: {{ run.methods.seacells.n_metacells }} metacells of {% include num.html n=site.data.pbmc10k.n_obs %} cells, a
median of {{ run.methods.seacells.size.median }} cells each, in {{ run.methods.seacells.runtime_s | round }} s on the
{{ run.methods.seacells.device | upcase }}.
{% endif %}

Next: [Getting started](getting-started.md) for your own data.
