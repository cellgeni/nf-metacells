# nf-metacells

Metacells of scRNA-seq, scATAC-seq and multiome AnnData: groups of similar cells whose summed counts are less sparse
than the cells', for single samples or pooled datasets. Each method runs on every embedding of a modality, or on
each dataset's counts; its memberships are scored, drawn on an embedding's UMAP and t-SNE and summed over every
modality of the same cells.

The embeddings come from [nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding), which nf-metacells includes
(the git submodule `pipelines/nf-sc-embedding`): it takes the same samplesheet and computes the embeddings a runs
sheet asks for, or starts from embeddings you already have.

| Step | In the pipeline | Planned |
|---|---|---|
| Construction | on an embedding: `seacells` (kernel archetypal analysis), `hmetacells` (a balanced cut of a Paris hierarchy within labels), `supercell` (walktrap of a kNN graph); on the counts: `mc2` (Metacell-2, gex), `epicarousel` (walktrap in chunks, atac), `lsmetacell` (equal library sizes within labels, gex), `metaq` (quantised autoencoder, gex or atac) | k-means |
| Evaluation | size, coverage, compactness, separation, purity | mcRigor |
| Aggregation | `sum`, `mean`, `count_nonzero`, `var` of each metacell's counts, in every modality of its cells | |

**Documentation: <https://cellgeni.github.io/nf-metacells/>**: a quickstart, getting started, guides, how each method
works with examples on PBMC10K, and the reference. The same pages are in [`docs/`](docs/).

## Quick start

On the Sanger farm, with nf-sc-embedding's samplesheet of input objects:

```bash
module load cellgen/nextflow/26.10.7
nextflow run cellgeni/nf-metacells -profile sanger \
    --input samplesheet.csv --methods seacells,hmetacells \
    --constrain_by celltype --hmetacells_n_min 25 --hmetacells_n_max 100 --outdir results
```

```csv
id,dataset,gex,atac,metadata,split_by
S1,,/path/S1_gex.h5ad,/path/S1_atac.h5ad,,
S2,,/path/S2/filtered_feature_bc_matrix.h5,/path/S2/filtered_feature_bc_matrix.h5,/path/S2_celltypes.csv,
```

The default runs sheet computes a gex PCA and an ATAC LSI; `--runs` gives your own, and `--embeddings` starts from
existing embeddings, such as a previous result's `index/embeddings.csv`. `nextflow run` fetches the submodule; in a
clone, run `git submodule update --init`. Elsewhere, use `-profile docker`, `singularity` or `apptainer` with your own
executor settings. `--help` lists the main parameters and `--help <param>` explains one.

To see it run on synthetic data first, clone the repository and run `nextflow run . -profile test,docker` from its
root. [Quickstart](https://cellgeni.github.io/nf-metacells/quickstart/) then runs PBMC10K, and
[Getting started](https://cellgeni.github.io/nf-metacells/getting-started/) walks through a run on your own data.

## Upgrading from 0.1.0

The inputs and parameters have changed: `--filelist` is now a samplesheet, the embeddings a runs sheet, and
`--seacells.<option>` is `--seacells_<option>`. [Migrating](https://cellgeni.github.io/nf-metacells/reference/migrating/)
maps every old parameter to its replacement, and [CHANGELOG.md](CHANGELOG.md) lists the changes. Nextflow stops with
"Parameter … is not declared" when given a parameter it no longer has.

## Citing

[CITATIONS.md](CITATIONS.md) lists the tools to cite; a run's `pipeline_info/software_versions.yml` has their versions.
