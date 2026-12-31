---
title: Architecture
parent: Developers
nav_order: 1
redirect_from:
  - /architecture/
---

# Architecture
{: .no_toc }

Why nf-metacells is built as it is: the layers, how it includes nf-sc-embedding, the modules, the records, the I/O
contract, CPU and GPU, and the outputs. Code changes keep to it. Phases 0 to 6 of the redesign (started November
2026) are released: phase 6 takes the embeddings from [nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding),
included as a git submodule, and was released as `26-353` (`0.1.0` is the last legacy release). The [roadmap](roadmap.md) tracks what
exists and what comes next.

1. TOC
{:toc}

## Why the redesign

The legacy `SEACELLS` and `HMETACELLS` modules each ran their own preprocessing inside one Python script
(normalize → log1p → HVG → PCA, or TF-IDF → LSI), CPU only, and wrote whole AnnData copies. The redesign gives
every step its own module with a CPU and a GPU path, keeps intermediate outputs small, and separates *which cells
form a metacell* (membership) from *what gets summed* (aggregation), so new metacell methods are cheap to add.

Phases 1 and 4 built the ingestion and representation steps here. In December 2026 they moved into nf-sc-embedding,
which computes and compares embeddings (PCA, LSI, scVI, …) for any downstream use, and nf-metacells now starts
from its output: it builds, scores, sums and assembles metacells.

## Layers

```
--input (nf-sc-embedding's samplesheet: id, dataset, gex, atac, metadata, split_by) + runs sheet
   or --embeddings (its embeddings sheet, e.g. a previous result's index/embeddings.csv)
 ├─ EMBED      nf-sc-embedding         ingest → datasets → runs (pca, lsi, …) → UMAP per run          CPU|GPU
 ├─ SPACES     one per dataset × run   the object holding the embedding (slim, or the shared folder's
 │                                     dataset object), its key and its UMAP key
 ├─ CONSTRUCT  one task per method ×   SEACELLS, HMETACELLS, SUPERCELL on the space                   CPU|GPU
 │             basis space, or per     MC2, EPICAROUSEL, LSMETACELL, METAQ on the dataset's counts
 │             counts method × basis   (run <modality>_counts)
 │             dataset                 → each emits a membership table and nothing else is required
 ├─ EVALUATE   per membership          size, coverage, compactness, separation, purity, in its space   CPU
 │                                     (a counts membership: its dataset's reference space)
 ├─ PLOT       per space (--plot)      every method's metacells on the run's UMAP and t-SNE           CPU
 ├─ AGGREGATE  method-agnostic         membership × each counts dataset of its folder → AnnData       CPU|GPU
 └─ ASSEMBLE   on by default           counts + the folder's embeddings + one column per membership    CPU
```

- **Datasets and folders.** nf-sc-embedding's datasets are `<name>.<modality>` (gex or atac), each in its own folder
  (`dir`). A multiome dataset in `--multiome_mode shared` (the default) has `<name>.shared.gex` and
  `<name>.shared.atac` in one folder, with the same cells in the same order.
- **Basis.** Memberships are built on the spaces of each dataset name's `--membership_modality` (default gex; `all`
  uses every space). A name without that modality uses its other one, so an ATAC-only sample still gets metacells.
  The counts methods take the datasets by the same rule, each only those of a modality it takes (MC2 and LSMetacell
  gex, EpiCarousel atac, MetaQ both); a requested one with none gets a warning.
- **Counts memberships.** A counts method's membership has the run `<modality>_counts` (`gex_counts`,
  `atac_counts`), so ids, folders and columns work as for a space (`S1.gex.gex_counts.mc2`,
  `metacells/gex_counts.mc2/`, `gex_counts_mc2`). nf-sc-embedding's run names are unique across modalities, and
  these are too: MetaQ on both modalities of a shared folder gives two memberships. Both names are reserved, and a
  runs sheet that uses one fails. The method task starts as soon as its dataset exists; once every space is known,
  the membership is placed in its dataset's reference space, its first run in `runs.csv` order (a dataset with no
  run of its own takes its folder's first), where it is measured and drawn. The evaluation release will measure
  every membership in each modality's reference space (`--eval_reference`).
- **Aggregation** sums each membership over every counts dataset of its folder (`--aggregate_modalities all`), so
  paired multiome cells are pooled consistently; `membership` sums its own dataset only, `none` skips the step.
- A pooled dataset's embedding is never sliced per sample: a dataset is the unit everything runs on.

## nf-sc-embedding, as included

- `main.nf` includes `workflow as SC_EMBEDDING` from `pipelines/nf-sc-embedding/main.nf` and calls it with a record
  of its params (missing ones take their defaults): the forwarded ingestion settings (`barcode_column`,
  `barcode_delimiter`, the counts keys, `batch_key`, `label_key`, `multiome_mode`), `engine` and `seed`, plus
  `umap: true`, `scib: false`, `assemble: false`. The result is a record of channels.
- It does not validate `--input` rows when included, so `main.nf` reads both sheets with `samplesheetToList`
  against the submodule's `assets/schema_input.json` and `schema_embeddings.json`.
- What nf-metacells uses, from its `workflows/types.nf`:
  - `DatasetRow`: the counts object (`adata`, a Path; in a shared folder it holds that modality's obsm too),
    `n_obs`, `name`, `modality`, `dir`.
  - `EmbeddingRow`: per run, `dataset`, `dir`, `modality`, `run`, `key` (`X_<run>`), `umap_key`. Its `embeddings`
    and `adata` fields are Strings that point where outputs *would* be published, so they are never task inputs.
  - `Master`: per folder, `embeddings`, the slim object (obs plus obsm `X_<run>` and `X_umap_<run>`, no var); null in
    a shared folder.
- It refuses a runs sheet with routes for a modality no samplesheet row has, so the default runs sheet depends on the
  samplesheet: `assets/runs_gex.yml` or `runs_atac.yml` for one modality, `assets/runs.yml` for both.
- Config: `nextflow.config` includes its `conf/base.config` and `conf/modules.config`, then ours. Its `withName`
  selectors must not match one of our processes, nor ours one of its own (a match would replace its record
  arguments), so ours are exact process names. `-profile sanger` includes its `conf/sanger.config`.
- `versions` collects the global `versions` topic, our processes included, into `software_versions.yml`.
- With Nextflow 27 the submodule becomes a registry pipeline module; until then, bump the pin with the submodule's
  release tags (`git submodule update --remote`, then commit the new pointer).

## Modules

Source lives in `modules/cellgeni/<tool>/<step>/` and is published to the `cellgeni` namespace on
registry.nextflow.io.

| Module | Version | CPU | GPU (`task.accelerator`) | Output field |
|---|---|---|---|---|
| seacells | 0.1.0 | SEACells' model with a faster Frank-Wolfe step (same result) | the same updates in float64 on CuPy | `membership` |
| hmetacells | 0.1.0 | per-group kNN + Paris hierarchy (sknetwork), balanced cut | per-group kNN on GPU | `membership` |
| supercell | 0.1.0 | kNN graph + walktrap (igraph), cut at n / γ; seeded sample above `--approx-n` | – | `membership` |
| mc2 | 0.1.0 | metacells 0.9.5 `divide_and_conquer_pipeline` on the UMI counts | – | `membership` |
| epicarousel | 0.1.0 | per chunk: binarise, TF-IDF, PCA, kNN, walktrap (one thread per chunk) | – | `membership` |
| lsmetacell | 0.1.0 | per group: library-size-stabilised growth on HVG similarities | – | `membership` |
| metaq | 0.1.0 | MetaQ's quantised autoencoder (vendored at 9289d5d) on torch CPU | the same on CUDA | `membership` |
| scanpy/aggregate | 0.1.0 | indicator matrix × counts (scipy, sparse stays sparse) | `rsc.get.aggregate` (sparse output) | `metacells` |
| metacells/evaluate | 0.1.0 | QC metrics | – | `metrics` |
| metacells/plot | 0.1.0 | metacells on the run's UMAP (or one computed from the embedding): at their cells' mean, their centroid's nearest cells' median, or by UMAP transform | – | `plots` |
| metacells/assemble | 0.1.0 | copy the counts once, write elements and membership columns | – | `assembled` |

`metacells/assemble` replaces `anndata/assemble`, a name nf-sc-embedding also uses in the `cellgeni` namespace.

## Records

```groovy
record Space       { id; dataset; name; modality; dir; run; key; umap_key?; object; n_obs }  // an embedding to run on
record Membership  { id; dataset; modality; dir; run; method; membership }                // one method run's partition
record Metrics     { id; dataset; dir; run; method; metrics }                             // its per-metacell scores
record Metacells   { id; dataset; dir; run; method; basis; modality; metacells }          // one aggregated object
record Assembled   { id; dir; assembled? }                                                // a dataset's final object
record MethodFiles { id; dir; run; method; files }                                        // extras a method writes
record Plots       { id; dataset; dir; run; plots }                                       // a space's figures
record DatasetResult { DatasetRow's fields; copy?; metacells? }                           // a row of datasets.csv
```

- Every channel item has a unique `id`, built from nf-sc-embedding's dataset id: `S1.gex.pca` for a space,
  `S1.gex.pca.seacells` for a membership and its metrics (`S1.gex.gex_counts.mc2` for one built on the counts),
  `S1.gex.pca.seacells.atac` for an aggregated object, and the dataset id itself for its assembled object. Joins between kinds of items use `dataset`, `dir` or the space.
- `modality` on a `Membership` is the modality the membership was built on. `Metacells` keeps both: `basis` is the
  modality the membership came from, `modality` the one whose counts were summed.
- A step filters the items that need it, runs, and joins its output back by `id`. Records only grow: a step added
  later adds nullable fields rather than changing the ones already there.
- Modules declare their record input inline; pipeline types live in `workflows/types.nf`. From the submodule, include
  only `Row`, `EmbeddingInput`, `DatasetRow`, `EmbeddingRow` and `Master`: its `Plots` and `Assembled` would clash
  with ours, and included types cannot be aliased.
- Empty channels: `collect()` of an empty channel emits nothing, `toList()` emits `[]`. Assembly gathers the
  memberships with `toList()`, so every dataset still comes out when no method ran.

## I/O contract

- A method writes `<id>.membership.csv` (`barcode,metacell`; an empty metacell is an unassigned cell) and a JSON
  summary. Later steps need nothing else.
- Every step writes one object, `.h5ad` or `.zarr` (`--adata_format`). Steps never change n_obs or n_vars and never
  overwrite the counts.
- Step scripts read and write through `shared/python/scio.py` (2.0.0), which `scripts/sync_shared.sh` copies into each
  module: `Reader(base, sources)` finds an element in the given sources, then in the base object, and refuses sources
  whose cells differ from the base, or whose features differ when both have features (a slim object has none);
  `Writer(reader, step, prefix)` writes the base object plus the new elements. Raw directories (`--output_mode raw`)
  and slim outputs were dropped with the representation steps.

## CPU and GPU

- Modules switch container and code path on `task.accelerator`; they never set it.
- `--engine auto|cpu|gpu` (default auto) is forwarded to nf-sc-embedding for its steps. For ours, the workflow
  resolves `--seacells_engine`, `--hmetacells_engine` and `--aggregate_engine` (default: `--engine`) into each task's
  `meta.engine`, and `conf/modules.config` turns that into `accelerator` for these three processes (nf-sc-embedding's
  own GPU steps are separate modules that set theirs). nf-sc-embedding's `process_gpu` settings pass the GPU to the
  container (Singularity `--nv`), and `-profile sanger` adds the LSF `-gpu` options, the GPU queue (`--gpu_queue`)
  and `gpu_gmem`.
- Under `auto`: hmetacells runs on a GPU (its per-group kNN graphs gain the most), the aggregation on the CPU
  (seconds either way), SEACells by size.
- Farm constraints: driver 550 (CUDA 12.4) → CUDA 12 builds only; rapids-singlecell ≥ 0.15 lacks V100 kernels
  → `gpu_gmem` ≥ 40000 MB so jobs land on A100/H100. A GPU task waits 12–52 minutes in the farm's `gpu` queue, so a
  step earns a GPU only when it saves far more than that at scale.
- SEACells goes to the GPU from `--seacells_gpu_cells` (100k) cells. The cell count comes from `DatasetRow.n_obs`;
  a fit's iteration costs cells × metacells² (dense n·k² products), so the count is scaled to 75 cells per metacell
  first (`seacellsEngine` in `workflows/metacells.nf`). `conf/modules.config` sizes the task from `meta.n_obs`:
  memory follows the dense cells × metacells matrices (12 of them in float64, at least 8 GB), time covers
  `--seacells_max_iter` iterations three times over (at least 4 h), so `-profile sanger` sends a long CPU fit to a
  longer queue. Seconds per iteration of the `exact` fit, 16 cores, `.dev/seacells-fit`:

  | cells (metacells) | CPU | A100 / H100 | L40S | CPU memory | 35 iterations on CPU |
  |---|---|---|---|---|---|
  | 55k (739) | 41–48 | – | 7.9 | 4.6 GB | 25 min |
  | 115k (1,540) | 304–1,256 (390 on a quiet node) | 80 (A100) | 122 | 15 GB | 3.8 h |
  | 231k (3,080) | 2,120–3,212 | 223 (H100) | 611 | 54 GB | 26 h |
  | 346k (4,603) | 4,817–12,912 | 540 (H100) | 2,330 | 118 GB | 60 h |

  The CPU times follow n³ up to 115k and vary up to 4× with the node's load; a GPU's do not. The L40S is weak in
  float64, the fit's precision: 1.5× an A100's time at 115k cells, 2.7× an H100's at 231k and 4.3× at 346k, so use
  A100/H100 (`--gpu_queue gpu`). Setup (kernel and initial archetypes) takes 1–4 min up to 346k cells. The fits in
  `.dev/seacells-fit` converged in 23–44 iterations, but two real fits (55k and 115k cells) used all 50 of
  `--seacells_max_iter` without converging: 36 min on 16 CPU cores and 67 min on an A100. So 100k cells is 1.5–3.5 h on
  a quiet CPU node and 20–45 min on an A100, and from about 150k a CPU fit risks the normal queue's 12 h limit.

## Outputs

The layout follows nf-sc-embedding's `dir`, so a result is also a valid nf-sc-embedding result, and
`--embeddings <outdir>/index/embeddings.csv` reruns the methods without computing the embeddings again (its
`embeddings` and `adata` columns point at the objects nf-metacells publishes):

```
<dir>/  nf-sc-embedding's files: <dataset>.embeddings.h5ad, embeddings/, neighbors/, umap/, listings, obs_names.txt
        <dataset>.metacells.h5ad       with --assemble (default): counts, embeddings, a column per membership
        <dataset>.h5ad                 the counts copy, only without a metacells object
        metacells/<run>.<method>/      membership.csv, the method's and the evaluation's JSON, metrics,
                                       <id>.<modality>.aggregate.h5ad
        plots/umap/, plots/tsne/       <run>.<method>.metacells.png, <run>.compare.metacells.png
index/  datasets.csv embeddings.csv memberships.csv metrics.csv metacells.csv plots.csv
runs.csv   pipeline_info/software_versions.yml
```
