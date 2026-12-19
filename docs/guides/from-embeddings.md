---
title: Starting from embeddings
parent: Guides
nav_order: 3
---

# Starting from embeddings
{: .no_toc }

The methods need an embedding of the cells, not the steps that made it. With `--embeddings`, the pipeline skips
nf-sc-embedding's computation and runs the methods, scores, figures and aggregation on embeddings you already have:
an earlier run's, an scVI latent space, or any other obsm.

1. TOC
{:toc}

## The embeddings sheet

`--embeddings` replaces `--input` and `--runs`. It is nf-sc-embedding's embeddings sheet, one row per embedding:

```
dataset,modality,run,key,embeddings,adata
S1.gex,gex,scvi,X_scVI,/path/S1_scvi.h5ad,/path/S1_gex.h5ad
S1.gex,gex,pca,X_pca,/path/S1_gex.h5ad,/path/S1_gex.h5ad
```

| Column | |
|---|---|
| `dataset` | the dataset id, `<name>.<modality>`; rows of one dataset share a folder |
| `modality` | `gex` or `atac` |
| `run` | the name of this embedding, used in file names (`metacells/<run>.<method>/`) |
| `key` | the obsm key of the embedding in `embeddings` |
| `embeddings` | the object holding it (`.h5ad` or `.zarr`) |
| `adata` | the dataset's counts object, of the same cells in the same order; the aggregation sums its counts |

Optional columns (`route`, `dir`, `params`) keep what an earlier run recorded. nf-sc-embedding's
[embeddings sheet reference](https://cellgeni.github.io/nf-sc-embedding/reference/embeddings-sheet/) has every rule.
Each embedding gets a kNN graph and a UMAP, computed again as nf-sc-embedding computes them; a UMAP already in the
files is ignored.

## Rerunning the methods on a result

Every result, nf-metacells' or nf-sc-embedding's, lists its embeddings in `index/embeddings.csv`, in the sheet's
format. Give it back to change the methods without computing the embeddings again:

```bash
nextflow run cellgeni/nf-metacells -profile sanger --embeddings results/index/embeddings.csv \
    --methods seacells,hmetacells --constrain_by celltype --hmetacells_n_min 25 --hmetacells_n_max 100 \
    --metacell_size 50 --outdir results_size50
```

Use a new `--outdir`, so the new memberships do not mix with the old ones. Rerunning the same launch with `-resume`
instead reuses every task whose inputs did not change, so changing a method's parameter reruns only that method, its
scores, its figures and its aggregates.

## Your own embedding

Any cells × dimensions matrix in obsm works: an integrated latent space (scVI, Harmony), a PCA of other genes, a
multimodal embedding (WNN, MultiVI). Two things to check:

- **Distances must mean something.** SEACells and hierarchical metacells use Euclidean distances in the embedding;
  scVI's latent space and PCA qualify, a UMAP or t-SNE does not (it distorts distances).
- **The cells must match the counts object,** in the same order, since the memberships are summed over its counts.
