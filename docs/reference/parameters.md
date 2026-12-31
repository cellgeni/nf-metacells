---
title: Parameters
parent: Reference
nav_order: 1
---

# Parameters
{: .no_toc }

Every parameter of the pipeline, grouped as `--helpFull` groups them. `--help <parameter>` prints one parameter's
details. nf-sc-embedding's embedding parameters (`--pca_*`, `--lsi_*`, `--umap_*`, …) are set in the runs sheet, not
here: see its [runs sheet reference](https://cellgeni.github.io/nf-sc-embedding/reference/runs-sheet/).

1. TOC
{:toc}

## Input/output options

The samplesheet and runs sheet, or the embeddings sheet, and where the results go.

| Parameter | Default | Values | Description |
|---|---|---|---|
| `--input` |  | string | Samplesheet (nf-sc-embedding's): id, dataset, gex, atac, metadata, split_by. Or give --embeddings instead. Rows with the same `dataset` are pooled into one dataset; a row without one is a dataset of its own. gex and atac take an .h5ad or .zarr store, a 10x .h5 file or a 10x mtx folder; every row needs at least one. metadata is a CSV of cell annotations with a barcode column. A sample listed in several datasets is ingested once. split_by cuts a one-row dataset into one dataset per value of an obs column. |
| `--embeddings` |  | string | Start from existing embeddings instead of --input and --runs: dataset, modality, run, key, embeddings, adata, and optionally route, dir and params (nf-sc-embedding's embeddings sheet). Each row is obsm[key] of the file `embeddings` (an .h5ad or .zarr, e.g. a slim object of embeddings), an embedding named `run` of the dataset <name>.<modality> whose counts object is `adata`. Embeddings hold the dataset's cells, matched by name. params gives the run's parameters (key=value pairs joined by ';'), which the listings show as in a full run. A previous run's index/embeddings.csv works as it is, parameters included. UMAPs, figures and the slim objects are made as in a full run. A previous nf-metacells or nf-sc-embedding result's index/embeddings.csv reruns the methods without computing the embeddings again. |
| `--runs` |  | string | Runs sheet (YAML/JSON): the embeddings to compute from --input. Default: assets/runs.yml (gex PCA, ATAC LSI). One entry per route: `route`, an optional `name` and `datasets` (glob patterns of dataset names), `normalize`, `select` and `select_on` (the steps before the embedding, defaults per route), and step parameters by their pipeline names. A list value is a grid axis (the entry runs the cartesian product), a scalar is fixed, a missing key takes the pipeline parameter. See https://cellgeni.github.io/nf-sc-embedding/reference/runs-sheet/. |
| `--outdir` | `results` | string | Output directory. |
| `--publish_mode` | `copy` | `copy`, `copyNoFollow`, `link`, `move`, `rellink`, `symlink` | How outputs are published to the output directory. |
| `--barcode_column` | `obs_names` | string | obs column matched to the metadata barcodes (obs_names: the obs index). |
| `--barcode_delimiter` |  | string | Rename barcodes to <barcode><delimiter><sample id> at ingest, and add the batch column. Makes barcodes unique across samples, so samples that share barcodes can be pooled. Barcodes change once, at ingest, so every dataset refers to the same cell names. The original names are kept in the obs column --original_names_key. |
| `--gex_counts_key` | `X` | string | Where the RNA counts are: X, layers/<name> or raw/X. They must be whole numbers. |
| `--atac_counts_key` | `X` | string | Where the ATAC counts are: X, layers/<name> or raw/X. |
| `--batch_key` | `sample` | string | obs column holding the batch: integration, batch-aware scores and the default plot colour. Pooling adds it with the samplesheet ids, unless every pooled object already has it. A dataset with one batch value gets no scib scores. |
| `--label_key` | `celltype` | string | obs column holding cell labels: the colour of the figures, the purity the evaluation reports, and carried onto the metacell objects. Datasets without it are evaluated without purity. |
| `--multiome_mode` | `shared` | `shared`, `independent`, `all` | Datasets and samples with both modalities: embed gex and atac on the cells they share (shared), each on its own cells (independent), or both (all). Applies only to a dataset or sample whose rows give both gex and atac. shared puts the runs of both modalities, on the cells they share, in its folder; independent puts each modality's runs, on its own cells, in <folder>/gex and <folder>/atac; all does both. shared needs every sample of such a dataset to give both modalities; all leaves the others out of the shared cells, with a warning. A dataset or sample with one modality runs on its own cells in its folder, whatever the mode. |

## Methods

| Parameter | Default | Values | Description |
|---|---|---|---|
| `--methods` | `seacells` | string | Metacell methods to run, comma-separated: seacells, hmetacells, supercell (on an embedding); mc2, epicarousel, lsmetacell, metaq (on the counts). The embedding methods run on each basis space; the counts methods on each basis dataset of a modality they take (mc2 and lsmetacell: gex; epicarousel: atac; metaq: both), under the run gex_counts or atac_counts, and are measured and drawn in the dataset's first space. |
| `--membership_modality` | `gex` | `gex`, `atac`, `all` | Modality whose embeddings and counts the methods run on: gex, atac, or all of them. A dataset name without that modality uses the one it has. With a multiome dataset's shared cells (--multiome_mode shared, the default), the memberships label the cells of both modalities, and each is summed over both modalities' counts. |
| `--metacell_size` | `75` | integer | Target number of cells per metacell (SEACells, unless --seacells_n_metacells is set; SuperCell's and EpiCarousel's graining level; MC2's and MetaQ's target size; LSMetacell's target library in median libraries of its group). |
| `--constrain_by` |  | string | obs column to build metacells within, e.g. cell types (required by hmetacells and lsmetacell). |
| `--seed` | `0` | integer | Random seed of the methods, the figures and nf-sc-embedding's embeddings and UMAPs. |
| `--plot` | `true` | boolean | Draw every method's metacells on the 2-D layouts of the embedding they ran on (--lowdim), coloured by --label_key. One figure per method, plus a side-by-side comparison when several methods ran, in `<dir>/plots/umap/` and `<dir>/plots/tsne/`, named after the run. |
| `--lowdim` | `umap,tsne` | `umap`, `tsne`, both comma-separated, or `none` | The 2-D layouts of each embedding. The figures draw on them. nf-sc-embedding computes the UMAPs, and leaves them out without `umap`. The t-SNE is computed by the figure task from the embedding (scikit-learn's Barnes-Hut t-SNE, perplexity 30, PCA initialisation), until nf-sc-embedding draws one; it takes about a minute at 10,000 cells and grows faster than the cells. |
| `--plot_placement` | `knn` | `mean`, `knn`, `transform` | Where the figures put each metacell: the median position of the 10 cells nearest its centroid in the embedding (`knn`), the mean position of its cells (`mean`), or, on a UMAP, its centroid placed by UMAP's transform (a t-SNE uses `knn` instead). A metacell's centroid is the mean of its cells in the embedding the methods ran on. `mean` (as SEACells' plot_2D) can put a metacell whose cells lie in separate parts of the layout between them, away from every cell; `knn` (Kobak and Berens, 2019) and `transform` (umap-learn) put it among the cells nearest its centroid. `transform` adds a minute or two to each figure task. |
| `--aggregate_modalities` | `all` | `all`, `membership`, `none` | Datasets to sum each membership over: every dataset of its folder (all; a shared folder holds both modalities of the same cells), its own (membership), or none. |
| `--aggregate_funcs` | `sum` | string | Aggregations of each metacell's counts, comma-separated; the first becomes X and the rest layers. |
| `--aggregate_carry_obs` |  | string | obs columns carried onto the metacell object by majority vote (default: --constrain_by and --label_key). |

## Output objects

| Parameter | Default | Values | Description |
|---|---|---|---|
| `--assemble` | `true` | boolean | Write each dataset's metacells object: its counts, its embeddings and UMAPs, and one obs column per membership of its folder (<run>_<method>). Published as `<dir>/<dataset>.metacells.h5ad`, in place of the copy of the counts object. |
| `--adata_format` | `h5ad` | `h5ad`, `zarr` | Format of the metacells objects and the aggregated metacells. |

## SEACells

| Parameter | Default | Values | Description |
|---|---|---|---|
| `--seacells_n_metacells` |  | integer | Number of metacells of each embedding (overrides --metacell_size). |
| `--seacells_n_waypoint_eigs` | `10` | integer | Number of eigenvectors for the waypoint initialisation. |
| `--seacells_convergence_epsilon` | `1e-05` | number | Convergence threshold, relative to the initial residual sum of squares. |
| `--seacells_min_iter` | `10` | integer | Minimum number of iterations. |
| `--seacells_max_iter` | `50` | integer | Maximum number of iterations. |
| `--seacells_use_sparse` |  | boolean | Use SEACells' legacy sparse CPU backend. It has no GPU path: --engine auto keeps such fits on the CPU, and --seacells_engine gpu is refused. |
| `--seacells_fw` | `exact` | `exact`, `incremental` | Frank-Wolfe updates of the SEACells fit: exact (upstream's arithmetic, bitwise) or incremental (carried-forward products, faster). `exact` gives upstream SEACells' A, B, RSS and labels bit for bit, by construction. `incremental` is several times faster and takes upstream's steps except at exact ties, which upstream breaks by the rounding of its matrix products: there it can pick the other vertex, and the fit may then follow a different, equally valid path (see the seacells module README). |
| `--seacells_gpu_cells` | `100000` | integer | Under auto, SEACells runs on a GPU from this many cells. A SEACells iteration costs cells × metacells², so the count is scaled to 75 cells per metacell: 60k cells in metacells of 30 count as 110k. Fits have converged in 23-44 iterations; at 100k cells an iteration takes about 250 s on 16 CPU cores and 50 s on an A100, so a CPU fit takes 1.5-3 h (up to twice that on a loaded node) against 20-40 min on the GPU, plus its queue wait. From about 150k cells a CPU fit risks the normal queue's 12 h limit. |

## Hierarchical metacells

| Parameter | Default | Values | Description |
|---|---|---|---|
| `--hmetacells_n_min` |  | integer | Minimum number of cells per metacell (required by hmetacells). |
| `--hmetacells_n_max` |  | integer | Maximum number of cells per metacell (required by hmetacells). |
| `--hmetacells_method` | `paris` | `paris`, `louvain` | Hierarchy the balanced cut makes metacells from. paris merges cells two at a time by similarity, so the cut follows the kNN graph. louvain returns each Louvain community as a chain of cells in no particular order, which the cut breaks into fragments: keep it only to reproduce earlier results. |
| `--hmetacells_n_neighbors` | `15` | integer | Number of neighbours of the kNN graph. |

## SuperCell

| Parameter | Default | Values | Description |
|---|---|---|---|
| `--supercell_k` | `5` | integer | Neighbours per cell in the kNN graph, the cell itself included. |
| `--supercell_steps` | `4` | integer | Length of walktrap's random walks. |
| `--supercell_n_dims` |  | integer | Use the first n columns of the embedding (default: all). |
| `--supercell_approx_cells` | `100000` | integer | Above this many cells, run walktrap on a seeded sample of that many and give every other cell the metacell of its nearest sampled cell (0: never). SuperCell's approximation. Walktrap's cost grows faster than the cells: the full graph of 100,000 cells takes about 4 minutes and 3 GB. |

## MC2 (Metacell-2)

| Parameter | Default | Values | Description |
|---|---|---|---|
| `--mc2_target_umis` | `160000` | integer | Target total UMIs per metacell. |
| `--mc2_min_cell_umis` | `800` | integer | Exclude cells with fewer UMIs (left unassigned). MC2's vignette value. Nuclei and small cells can fall under it: lower it for single-nucleus data. |
| `--mc2_max_cell_umis` | `20000` | integer | Exclude cells with more UMIs (left unassigned). |

## EpiCarousel

| Parameter | Default | Values | Description |
|---|---|---|---|
| `--epicarousel_chunk_size` | `10000` | integer | Cells per chunk: the cells are cut into balanced chunks of consecutive cells, each processed on its own. |

## LSMetacell

| Parameter | Default | Values | Description |
|---|---|---|---|
| `--lsmetacell_n_top_genes` | `2000` | integer | Highly variable genes of each group the similarity is computed on (0: all). |
| `--lsmetacell_max_group` | `20000` | integer | Largest --constrain_by group, in cells: a group's dense similarity matrix takes 4 bytes per pair of cells (1.6 GB at 20,000). |

## MetaQ

| Parameter | Default | Values | Description |
|---|---|---|---|
| `--metaq_train_epoch` | `300` | integer | Maximum training epochs. |
| `--metaq_batch_size` | `512` | integer | Cells per mini-batch. |

## Compute engine

| Parameter | Default | Values | Description |
|---|---|---|---|
| `--engine` | `auto` | `cpu`, `gpu`, `auto` | Where GPU-capable steps run: cpu, gpu, or auto (per step, the measured winner). For nf-sc-embedding's steps, auto puts lsi, spectral, neighbors and umap on the GPU and pca on the CPU. For the methods, auto puts hmetacells and MetaQ on the GPU, SEACells from --seacells_gpu_cells, and the aggregation on the CPU; SuperCell, MC2, EpiCarousel and LSMetacell run on the CPU only. --seacells_engine, --hmetacells_engine, --metaq_engine and --aggregate_engine override it. GPU steps need an A100 or H100 (CUDA 12). |
| `--seacells_engine` |  | `cpu`, `gpu`, `auto` | Engine of SEACells, overriding --engine. |
| `--hmetacells_engine` |  | `cpu`, `gpu`, `auto` | Engine of hmetacells (its kNN graph), overriding --engine. |
| `--metaq_engine` |  | `cpu`, `gpu`, `auto` | Engine of MetaQ, overriding --engine (auto: the GPU). |
| `--aggregate_engine` |  | `cpu`, `gpu`, `auto` | Engine of the aggregation, overriding --engine. |

## Sanger farm (-profile sanger)

| Parameter | Default | Values | Description |
|---|---|---|---|
| `--gpu_queue` | `gpu` | string | LSF queue of GPU tasks: gpu, tiger22-inference or cub22-inference (the last two with --costcode s4690). |
| `--gpu_gmem` | `40000` | integer | GPU memory (MB) requested per GPU task; 8000 more on each retry. >= 40000 keeps RAPIDS jobs off V100s. |
| `--costcode` |  | string | LSF cost code (-G) for GPU queues that need one: s4690 for tiger22-inference and cub22-inference. |

Nextflow's own options take one dash: `-profile`, `-resume`, `-c <config>`, `-w <work dir>`. Give `--outdir` on
the command line: an `outdir` set in a `-c` config file does not move the outputs (they publish to `results`).
