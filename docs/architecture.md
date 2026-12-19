# nf-metacells architecture

Status: phases 0 to 5 of the redesign are implemented (started November 2026). Phase 6, on branch `composition`,
takes the embeddings from [nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding), included as a git
submodule, and leads to the first tagged calendar release (`26-336` was never tagged: `main` is still at `0.1.0`,
the last legacy release). Publishing the modules to the registry is phase 7, new metacell methods phase 8. This
page describes the design the code follows and that new code must keep to; the roadmap at the end tracks what exists.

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
 ├─ CONSTRUCT  one task per method ×   SEACELLS, HMETACELLS (more to come)                            CPU|GPU
 │             basis space             → each emits a membership table and nothing else is required
 ├─ EVALUATE   per membership          size, coverage, compactness, separation, purity                CPU
 ├─ PLOT       per space (--plot)      every method's metacells on the run's UMAP                     CPU
 ├─ AGGREGATE  method-agnostic         membership × each counts dataset of its folder → AnnData       CPU|GPU
 └─ ASSEMBLE   on by default           counts + the folder's embeddings + one column per membership    CPU
```

- **Datasets and folders.** nf-sc-embedding's datasets are `<name>.<modality>` (gex or atac), each in its own folder
  (`dir`). A multiome dataset in `--multiome_mode shared` (the default) has `<name>.shared.gex` and
  `<name>.shared.atac` in one folder, with the same cells in the same order.
- **Basis.** Memberships are built on the spaces of each dataset name's `--membership_modality` (default gex; `all`
  uses every space). A name without that modality uses its other one, so an ATAC-only sample still gets metacells.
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
| seacells | 2.1.0 | SEACells' model with a faster Frank-Wolfe step (same result) | the same updates in float64 on CuPy | `membership` |
| hmetacells | 2.1.0 | per-group kNN + sknetwork hierarchy | per-group kNN on GPU | `membership` |
| scanpy/aggregate | 1.2.0 | indicator matrix × counts (scipy, sparse stays sparse) | `rsc.get.aggregate` (sparse output) | `metacells` |
| metacells/evaluate | 1.0.0 | QC metrics | – | `metrics` |
| metacells/plot | 1.0.0 | metacells on the run's UMAP (or one computed from the embedding): at their cells' mean, their centroid's nearest cells' median, or by UMAP transform | – | `plots` |
| metacells/assemble | 1.0.0 | copy the counts once, write elements and membership columns | – | `assembled` |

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
  `S1.gex.pca.seacells` for a membership and its metrics, `S1.gex.pca.seacells.atac` for an aggregated object, and
  the dataset id itself for its assembled object. Joins between kinds of items use `dataset`, `dir` or the space.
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
        plots/                         <run>.<method>.metacells.png, <run>.compare.metacells.png
index/  datasets.csv embeddings.csv memberships.csv metrics.csv metacells.csv plots.csv
runs.csv   pipeline_info/software_versions.yml
```

## Adding a metacell method

1. A module `cellgeni/<method>` taking `record(id, adata, embedding?, embedding_key, meta?, …)` and writing
   `<id>.membership.csv` (`barcode,metacell`; empty metacell = unassigned) plus a JSON summary.
2. In `workflows/metacells.nf`, a call on `basis` filtered on `methods`, with `meta.engine` resolved like the others,
   and its outputs mixed into `runs` — the shape SEACELLS and HMETACELLS already follow.
3. A `<method>_*` parameter group in `nextflow_schema.json` and `params {}`, its engine override, and its `ext.args`
   built in `conf/modules.config` under its exact process name.
4. A test run on `tests/data` and a README row. Aggregation, evaluation, plots, assembly and publishing need no
   change, since they all work from the membership table.

Labels have two roles: `--constrain_by` (build metacells within groups) and `--label_key` (purity and plot colours;
skipped, with a warning, for a dataset without that column). `--metacell_size` sets a shared target granularity so
methods can be compared fairly.

## Roadmap

| Phase | Scope | State |
|---|---|---|
| 0 | Legacy close-out (seacells 1.1.0, tag 0.1.0), Nextflow 26.10.7, test data, spikes, CI | done |
| 1 | adata-cli ingestion (`adata/convert`, `adata/attachobs`) | done; moved to nf-sc-embedding in phase 6 |
| 2 | Typed pipeline skeleton, nf-schema, output block | done |
| 3 | Containers, GPU plumbing, shared I/O helper | done: CPU images from Seqera Containers (Wave), CUDA images on quay.io |
| 4 | Representation modules (CPU + GPU) | done; moved to nf-sc-embedding in phase 6 |
| 5 | SEACells/hmetacells 2.0, aggregate, evaluate, assemble | done: both methods read the embedding, `scanpy/aggregate` sums each membership, `metacells/evaluate` scores it in its space |
| 6 | Embeddings from nf-sc-embedding (submodule), scio 2.0, `metacells/assemble`, plots; first tagged calendar release | in progress on `composition`; the release waits for nf-sc-embedding's |
| 7 | Registry publishing of the six modules | – |
| 8 | New methods: k-means, MetaQ, SuperCell, MC2, mcRigor, EpiCarousel, LSMetacell | – |
| – | Nextflow 27: nf-sc-embedding as a registry pipeline module instead of a submodule; the farm test setup, shared with nf-sc-embedding | – |
