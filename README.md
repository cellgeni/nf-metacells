# nf-metacells

Nextflow pipeline that builds metacells from single-cell RNA, ATAC and multiome AnnData:
[SEACells](https://github.com/dpeerlab/SEACells) and hierarchical metacells built within groups (e.g. cell types).
The embeddings the methods run on come from [nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding), which
nf-metacells includes as a workflow (the git submodule `pipelines/nf-sc-embedding`): it takes the same samplesheet,
computes the embeddings a runs sheet asks for, or starts from embeddings you already have.

See [docs/architecture.md](docs/architecture.md) for the design and roadmap, and [CHANGELOG.md](CHANGELOG.md) for
what has changed since 0.1.0.

## Quick start (Sanger farm)

```bash
module load cellgen/nextflow/26.10.7
nextflow run cellgeni/nf-metacells -profile sanger --input samplesheet.csv --methods seacells --outdir results
```

`nextflow run` fetches the submodule. In a clone, run `git submodule update --init` (or clone with
`--recurse-submodules`). `-profile sanger` submits to LSF, picks each task's queue by its time, requests GPUs for GPU
tasks and runs the tools in Singularity containers; `-profile local` runs everything on the current machine, and
`-profile docker` or `singularity` picks a container engine. `--help` lists the main parameters, `--help <param>`
explains one, `--helpFull` lists all of them.

## Input

### Samplesheet

nf-sc-embedding's samplesheet: one row per sample (and per dataset it is pooled into).

```csv
id,dataset,gex,atac,metadata,split_by
S1,,/path/S1_gex.h5ad,/path/S1_atac.h5ad,,
S2,,/path/S2/filtered_feature_bc_matrix.h5,/path/S2/filtered_feature_bc_matrix.h5,/path/S2_metadata.csv,
S3,,/path/S3/filtered_feature_bc_matrix,,,
```

- `id`: the sample; letters, digits, `_` or `-`.
- `dataset` (optional): rows with the same `dataset` are pooled into one dataset; a row without one is a dataset of
  its own. A sample can be in several datasets, and is ingested once.
- `gex`, `atac`: an `.h5ad` or `.zarr` store, a 10x `.h5` file or a 10x mtx folder; at least one per row. A multiome
  `.h5` can be given for both.
- `metadata` (optional): a CSV with a barcode column and annotations, joined to that sample's cells.
- `split_by` (optional): an obs column that cuts a one-row dataset into one dataset per value.

Paths may be absolute or relative to the launch directory. The samplesheet's full reference is
[nf-sc-embedding's](https://cellgeni.github.io/nf-sc-embedding/).

### Runs sheet

`--runs` lists the embeddings nf-sc-embedding computes for every dataset (YAML; routes, their parameters and grids:
see its [runs sheet reference](https://cellgeni.github.io/nf-sc-embedding/reference/runs-sheet/)). The default is
[assets/runs.yml](assets/runs.yml), a gex PCA and an ATAC LSI with nf-sc-embedding's parameters (`runs_gex.yml` or
`runs_atac.yml` for a samplesheet of one modality). The methods run on every embedding of the
`--membership_modality`, so a runs sheet with a grid of PCAs gives a set of metacells per PCA.

```yaml
- route: gex:pca
  hvg_n_top_genes: 2000
  pca_n_comps: 50
- route: atac:lsi
```

### From existing embeddings

`--embeddings` replaces `--input` and `--runs` with nf-sc-embedding's embeddings sheet: one row per embedding, an
obsm key of an `.h5ad` or `.zarr` (such as an scVI latent space), with the dataset's counts object.

```csv
dataset,modality,run,key,embeddings,adata
S1.gex,gex,scvi,X_scVI,/path/S1_scvi.h5ad,/path/S1_gex.h5ad
```

A previous nf-metacells or nf-sc-embedding result's `index/embeddings.csv` works as it is, so the methods can run
again with other settings without computing the embeddings again.

## Main parameters

| Parameter | Default | Description |
|---|---|---|
| `--input` | – | Samplesheet (or `--embeddings`) |
| `--runs` | `assets/runs.yml` | Runs sheet: the embeddings to compute from `--input` |
| `--embeddings` | – | Embeddings sheet, in place of `--input` and `--runs` |
| `--outdir` | `results` | Output directory |
| `--methods` | `seacells` | Comma-separated: `seacells`, `hmetacells` |
| `--membership_modality` | `gex` | Modality whose embeddings the methods run on: `gex`, `atac` or `all`; a dataset name without it uses the one it has |
| `--metacell_size` | `75` | Target cells per metacell (SEACells); `--seacells_n_metacells` sets the number instead |
| `--constrain_by` | – | obs column to build metacells within (required by `hmetacells`) |
| `--label_key` | `celltype` | obs column of cell labels: the figures' colour, the purity the evaluation reports, carried onto the metacell objects |
| `--aggregate_modalities` | `all` | Datasets each membership is summed over: every dataset of its folder (`all`: a multiome dataset's shared cells have both modalities), its own (`membership`) or `none` |
| `--aggregate_funcs` | `sum` | Aggregations of each metacell's counts (`sum`, `mean`, `count_nonzero`, `var`); the first becomes `X`, the rest layers |
| `--aggregate_carry_obs` | `--constrain_by`, `--label_key` | obs columns carried onto the metacell object by majority vote |
| `--assemble` | `true` | Write each dataset's metacells object: its counts, embeddings and one obs column per membership |
| `--plot` | `true` | Draw every method's metacells on the UMAP of the embedding they ran on |
| `--plot_placement` | `knn` | Where a metacell goes on the UMAP: the median position of the 10 cells nearest its centroid in the embedding (`knn`, as Kobak and Berens 2019 place new cells), the mean position of its cells (`mean`, as SEACells draws them), or its centroid placed by UMAP's `transform` |
| `--engine` | `auto` | Where GPU-capable steps run: `cpu`, `gpu` or `auto`; `--seacells_engine`, `--hmetacells_engine` and `--aggregate_engine` override it for the methods |
| `--seacells_gpu_cells` | `100000` | Under `auto`, SEACells runs on a GPU from this many cells (at 75 cells per metacell), where a CPU fit would take 2–3 h or more; never with `--seacells_use_sparse`, a CPU-only backend |
| `--multiome_mode` | `shared` | Datasets with both modalities: their shared cells in one folder (`shared`), each modality on its own cells (`independent`), or `all` |
| `--gex_counts_key`, `--atac_counts_key` | `X` | Where the counts are: `X`, `layers/<name>` or `raw/X` |
| `--barcode_delimiter` | – | Rename barcodes to `<barcode><delimiter><id>`, so samples that share barcodes can be pooled |
| `--seed` | `0` | Random seed of the methods, the figures, and nf-sc-embedding's embeddings and UMAPs |

SEACells options start with `seacells_` (`n_metacells`, `n_waypoint_eigs`, `convergence_epsilon`, `min_iter`,
`max_iter`, `use_sparse`, `fw`) and hierarchical-metacell options with `hmetacells_` (`n_min`, `n_max`, `method`,
`n_neighbors`); `--helpFull` describes them all. With `-profile sanger`, `--gpu_queue`, `--gpu_gmem` and `--costcode`
set the GPU requests.

nf-sc-embedding turns the samplesheet into datasets (single samples, pooled samples, split parts and, for multiome
samples, the cells both modalities share) and computes every run of the runs sheet on each, with its kNN graph and
UMAP. Each run of the `--membership_modality` is a space the methods run on. Their memberships are scored in that
space (compactness, separation and, with labels, purity), drawn on its UMAP, and summed over every dataset of the
folder, so a multiome dataset's shared cells are pooled consistently in both modalities. Each dataset then gets a
metacells object: its counts, its embeddings and one obs column per membership of its folder.

## Outputs

The layout is nf-sc-embedding's, with a folder per dataset (`dir`: the dataset's name, under `samples/` when any
row names a dataset), so a result is also an nf-sc-embedding result.

```
results/
├── samples/S1/                         a dataset's folder (S1's shared cells: S1.shared.gex and S1.shared.atac)
│   ├── S1.shared.gex.metacells.h5ad    each dataset's metacells object: counts, embeddings and UMAPs (obsm), and one
│   │                                   obs column per membership of the folder, <run>_<method> (--assemble)
│   ├── S1.gex.embeddings.h5ad          the slim object of a folder's embeddings (none in a shared folder)
│   ├── embeddings/ neighbors/ umap/    each run's embedding, kNN graph and UMAP as numpy files, with listings
│   ├── obs_names.txt                   the cells, in the order of every numpy file's rows
│   ├── metacells/<run>.<method>/       <dataset>.<run>.membership.csv (barcode,metacell),
│   │                                   <dataset>.<run>.<method>.json (the method's summary),
│   │                                   <dataset>.<run>.<method>.evaluate.csv and .json (metrics per metacell), and
│   │                                   <dataset>.<run>.<method>.<modality>.aggregate.h5ad (metacells x features,
│   │                                   float32, sparse CSR for sparse counts), one per dataset of the folder
│   └── plots/                          <run>.<method>.metacells.png: each method's metacells on the run's UMAP,
│                                       <run>.compare.metacells.png side by side; nf-sc-embedding's UMAP figures
├── index/                              datasets.csv (each dataset's object: its metacells object, or its counts),
│                                       embeddings.csv (an --embeddings sheet for a rerun), memberships.csv,
│                                       metrics.csv, metacells.csv, plots.csv
├── runs.csv                            what each run name stands for
└── pipeline_info/software_versions.yml
```

With `--assemble false`, each dataset's counts object is copied into its folder (`<dataset>.h5ad`) instead.

## Test profiles

Synthetic data in [tests/data](tests/data); run from the repository root:

```bash
nextflow run . -profile test,local              # two gex samples, each on its own and pooled; SEACells and hmetacells
nextflow run . -profile test_atac,local         # one ATAC sample
nextflow run . -profile test_multiome,local     # a multiome sample's shared cells and a gex-only sample
nextflow run . -profile test_10x,local          # 10x multiome .h5 and mtx folder inputs
nextflow run . -profile test_embeddings,local   # from existing embeddings (an embeddings sheet)
```

## Migrating

From 0.1.0, the last release:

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
| `--celltype_label` | `--constrain_by` (hmetacells groups), `--label_key` (purity, figures) |
| `--delimiter` | `--barcode_delimiter` |
| `results/<id>/…` | `results/<dataset folder>/metacells/<run>.<method>/…` |

From the unreleased 26-336 design (the per-step modules, before nf-sc-embedding):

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

Nextflow stops with "Parameter … is not declared" when given a parameter it no longer has.
