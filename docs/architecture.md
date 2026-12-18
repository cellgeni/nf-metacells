# nf-metacells architecture

Status: phases 0 to 5 of the redesign are implemented (started November 2026) and `26-336` is the first calendar
release; publishing the modules to the registry is what remains of phase 6, new metacell methods phase 7. Tag
`0.1.0` is the last legacy release. This page describes the design the code follows and that new code must keep
to; the roadmap at the end tracks what exists.

## Why the redesign

The legacy `SEACELLS` and `HMETACELLS` modules each ran their own preprocessing inside one Python script
(normalize → log1p → HVG → PCA, or TF-IDF → LSI), CPU only, and wrote whole AnnData copies. The redesign splits
every processing step into its own module with a CPU (scanpy/snapATAC2) and a GPU (rapids-singlecell, cuML,
CuPy) path, keeps intermediate outputs small, and separates *which cells form a metacell* (membership) from
*what gets summed* (aggregation), so new metacell methods are cheap to add.

## Layers

```
samplesheet: one row per sample (id, rna?, atac?, metadata?, optional precomputed step outputs)
 ├─ INGEST     adata-cli               ADATA_CONVERT → ADATA_ATTACHOBS                               CPU
 ├─ REPRESENT  only the steps that     RNA : NORMALIZETOTAL → LOG1P → HVG → PCA                      CPU|GPU
 │             the methods need        ATAC: TFIDF → LSI      and/or   SELECTFEATURES → SPECTRAL     CPU|GPU
 │                                     NEIGHBORS on the chosen embedding when a method needs a graph CPU|GPU
 ├─ CONSTRUCT  one task per method×run SEACELLS, HMETACELLS (more to come)                           CPU|GPU
 │                                     → each emits a membership table and nothing else is required
 ├─ AGGREGATE  method-agnostic         membership × every assay of the sample → metacell AnnData     CPU|GPU
 ├─ EVALUATE   method-agnostic         size, coverage, compactness, separation, purity               CPU
 └─ ASSEMBLE   on by default           base object + step outputs + membership columns (one copy)    CPU
```

Membership comes from one assay (`--membership_assay rna|atac`; joint later) and is applied to every assay of
the sample, so paired multiome cells are pooled consistently.

## Modules

Source lives in `modules/cellgeni/<tool>/<step>/` and is published to the `cellgeni` namespace on
registry.nextflow.io.

| Module | CPU | GPU (`task.accelerator`) | Output field |
|---|---|---|---|
| adata/convert | `adata convert` | – | `adata` |
| adata/attachobs | adata-cli export → duckdb join → subset → import | – | `adata` |
| scanpy/normalizetotal | `sc.pp.normalize_total` | `rsc.pp.normalize_total` | `normalized` |
| scanpy/log1p | `sc.pp.log1p` | `rsc.pp.log1p` | `log1p` |
| scanpy/hvg | `sc.pp.highly_variable_genes` (mask only) | `rsc.pp.highly_variable_genes` | `hvg` |
| scanpy/pca | `sc.pp.pca` on the HVG mask (`--scale` scales those genes in memory first) | `rsc.pp.pca` | `pca` |
| scanpy/neighbors | `sc.pp.neighbors` | `rsc.pp.neighbors` | `neighbors` |
| atac/tfidf | muon's formula, idf = 0 for empty peaks | same code on CuPy | `tfidf` |
| atac/lsi | sparse SVD + muon's ordering and scaling | CuPy sparse SVD | `lsi` |
| snapatac2/selectfeatures | `snap.pp.select_features` (mask only) | – | `selected` |
| snapatac2/spectral | `snap.tl.spectral` | CuPy port of the same algorithm | `spectral` |
| seacells | SEACells dense or sparse | SEACells unified GPU model | `membership` |
| hmetacells | per-group kNN + sknetwork hierarchy | per-group kNN on GPU | `membership` |
| scanpy/aggregate | `sc.get.aggregate` | `rsc.get.aggregate` | `metacells` |
| metacells/evaluate | QC metrics | – | `metrics` |
| metacells/plot | UMAP of the embedding (`sc.pp.neighbors`, `sc.tl.umap`) + matplotlib | – | `plots` |
| anndata/assemble | copy base once, write elements | – | `final` |

## Records

```groovy
record Sample      { id; rna?; atac?; metadata? }                   // one samplesheet row
record AssayState  { id; sample; assay; adata }                     // one assay, ingested and ready
record StepOutput  { id; sample; assay; step; output }              // one representation step's output
record Embedding   { id; sample; assay; key; adata; embedding? }    // the space the methods run in
record Membership  { id; sample; assay; method; membership }        // one method run's partition
record Metrics     { id; sample; assay; method; metrics }           // its per-metacell scores
record Metacells   { id; sample; basis; assay; method; metacells }  // one aggregated metacell object
record Assembled   { id; sample; assay; assembled }                 // one assay's final object
record MethodFiles { id; sample; method; files }                    // extras a method writes
record Plots       { id; sample; assay; plots }                     // every method's metacells on a UMAP
```

- Every channel item has a unique `id`, built from the sample: `S1.rna` for an assay state and its final object,
  `S1.rna.pca` for a step output, `S1.rna.seacells` for a membership and its metrics, `S1.rna.seacells.atac` for
  an aggregated object. Joins between different kinds of items use `sample`.
- `assay` is the assay an item belongs to; on a `Membership` or `Metrics` it is the assay the membership was
  built on. `Metacells` keeps both: `basis` is the assay the membership came from, `assay` the one whose counts
  were summed.
- A step filters the items that need it, runs, and joins its output back by `id`. Records only grow: a step
  added later adds nullable fields rather than changing the ones already there.
- Modules declare their record input inline; pipeline types live in `workflows/types.nf`.

## I/O contract

| `--output_mode` | What a step writes |
|---|---|
| `raw` (default) | `<id>.<step>.raw/` laid out like the AnnData store (`obsm/X_pca.npy`, `varm/PCs.npy`, `uns/pca.json`, `layers/log1p.npz`, `var/…csv`, `obsp/connectivities.npz`) plus `manifest.json` |
| `slim` | `<id>.<step>.h5ad\|.zarr` with obs/var names and only the new elements |
| `attach` | `<id>.<step>.h5ad\|.zarr` = input object + new elements (one full copy per step) |

- Formats: dense `.npy`; sparse `.npz` (uncompressed) or `.mtx` with `--sparse_format mtx`; tables `.csv`;
  dicts `.json`; objects `.h5ad` or `.zarr` (`--adata_format`).
- `manifest.json` records n_obs, n_vars and digests of the obs/var names; loaders refuse misaligned inputs.
- Any element input may be a raw directory, a slim object or a full object. Steps never change n_obs or n_vars
  (feature selection is a mask) and never overwrite the counts.
- Each output index holds its record's own fields (`ingested.csv`: id, sample, assay, adata), not the
  samplesheet's columns, so a finished run cannot yet be handed back as the next run's `--input`.
- Step scripts implement this contract through `shared/python/scio.py`, which `scripts/sync_shared.sh` copies into
  each module: `Reader(base, sources)` finds an element in the given step outputs, then in the base object, and
  refuses sources whose cells or features differ from the base; `Writer(reader, step, prefix, mode)` writes the new
  elements in any mode. Slim and attach objects keep the manifest in `uns['nf_metacells'][<step>]`.

## CPU and GPU

- Modules switch container and code path on `task.accelerator`; they never set it.
- `--gpu_steps none|auto|all|<list>` sets `accelerator` per process; LSF ignores `accelerator`, so the
  pipeline config adds `-gpu "mode=shared:j_exclusive=yes:gmem=…:num=1"`, the GPU queue and Singularity `--nv`.
- Farm constraints: driver 550 (CUDA 12.4) → CUDA 12 builds only; rapids-singlecell ≥ 0.15 lacks V100 kernels
  → `gpu_gmem` ≥ 40000 MB so jobs land on A100/H100.
- `auto` is `neighbors,lsi,spectral,hmetacells`, plus `seacells` for large fits: the steps whose GPU gain is
  large and grows with the data. A GPU task waits 12–52 minutes in the farm's `gpu` queue, so a step earns a GPU only when it saves far
  more than that at scale. Measured on an H100 (synthetic 20k cells × 3000 genes, 20k × 50k peaks) and on
  tic-4677 (6–9k cells × 36.6k genes, 1.3–9.1k × 1.15M peaks):

  | step | CPU | GPU | |
  |---|---|---|---|
  | `neighbors` | 28–118 s | 0.3–0.5 s | 65–246×, the largest gain of any step |
  | `lsi` | 68 s / 16 min | 2–3 s / 15 s | 22–31× at 50k peaks, 64× at 1.15M |
  | `spectral` | 33–37 s | 1.1–1.9 s | 19–30× |
  | `pca` | 10 s / 12 s | 1.1–4.2 s / 16 s | 2.4–9.4×, and nothing on real data: it runs on the HVG subset, so it stays small |
  | `tfidf` | 3.5 s / 36 s | 3.4–4.2 s / 19 s | 1.9× at best |
  | `normalizetotal`, `log1p`, `hvg` | 0.4–20 s | 0.3–14 s | seconds either way |

  The ranges are two H100 runs of the same check: CPU times move a lot with node load (`neighbors` 118 s and
  28 s on the same data), GPU times hardly at all, so treat the speed-ups as lower bounds on a loaded farm.

  Of those five, only `neighbors` is not wired: it has a module but no caller, because `hmetacells` builds its
  per-group graphs itself. `lsi`, `spectral`, `seacells` and `hmetacells` all respond to `--gpu_steps`. `--gpu_steps all` is a trap: the four RNA steps then spend 6 h 15 of queue wait between them and a
  20-minute CPU run does not finish in 1 h 30.
- SEACells goes to the GPU by size: under `auto`, from `--seacells_gpu_cells` (100k) cells. The workflow reads each
  object's cell count with nf-anndata (on the head node, from the file's metadata) into the record's `meta.n_obs`,
  and the `process_gpu` settings read it. A fit's iteration costs cells × metacells² (dense n·k² products), so the
  count is scaled to 75 cells per metacell first; the memory request follows the dense cells × metacells matrices
  (12 of them in float64, at least 8 GB). Seconds per iteration of the `exact` fit, 16 cores, `.dev/seacells-fit`:

  | cells (metacells) | CPU | A100 / H100 | L40S | CPU memory | 35 iterations on CPU |
  |---|---|---|---|---|---|
  | 55k (739) | 41–48 | – | 7.9 | 4.6 GB | 25 min |
  | 115k (1,540) | 304–1,256 (390 on a quiet node) | 80 (A100) | 122 | 15 GB | 3.8 h |
  | 231k (3,080) | 2,120–3,212 | 223 (H100) | 611 | 54 GB | 26 h |
  | 346k (4,603) | 4,817–12,912 | 540 (H100) | 2,330 | 118 GB | 60 h |

  The CPU times follow n³ up to 115k and vary up to 4× with the node's load; a GPU's do not. The L40S is weak in
  float64, the fit's precision: 1.5× an A100's time at 115k cells, 2.7× an H100's at 231k and 4.3× at 346k, so use
  A100/H100 (`--gpuqueue gpu`). Setup (kernel and initial archetypes) takes 1–4 min up to 346k cells. Fits have
  converged in 23–44 iterations (`--seacells_max_iter` 50), so 100k cells is 1.5–3 h on a quiet CPU node and 20–40 min
  on an A100, and from about 150k a CPU fit risks the normal queue's 12 h limit.
- One module per step costs about 20 s of scheduling and 1.5 GB of I/O per sample over the RNA chain (each step
  re-reads ~300 MB and writes ~220 MB). Against a method step of 19–43 minutes that is noise, so the RNA steps
  stay separate; fusing them would only pay off if they ran on a GPU, which these timings say they should not.

## Adding a metacell method

1. A module `cellgeni/<method>` taking the inputs it needs (embedding, graph, counts, labels) and writing
   `<id>.membership.csv` (`barcode,metacell`; empty metacell = unassigned) plus optional extras.
2. In `workflows/metacells.nf`, a filter on `methods`, the call on the embedding channel, a join back by `id`
   and a `Membership` in `runs` — the shape SEACELLS and HMETACELLS already follow.
3. A `<method>_*` parameter group in `nextflow_schema.json` and `params {}`, with its `ext.args` built in
   `conf/modules.config`.
4. A test run on `tests/data` and a README row. Aggregation, evaluation, assembly and publishing need no
   change, since they all work from the membership table.

Labels have two roles: `--constrain_by` (build metacells within groups) and `--eval_labels` (purity only).
`--metacell_size` sets a shared target granularity so methods can be compared fairly.

## Roadmap

| Phase | Scope | State |
|---|---|---|
| 0 | Legacy close-out (seacells 1.1.0, tag 0.1.0), Nextflow 26.10.7, test data, spikes, CI | done |
| 1 | adata-cli ingestion (`adata/convert`, `adata/attachobs`) | done |
| 2 | Typed pipeline skeleton, nf-schema, output block | done: the v1 SEACells/hmetacells modules still preprocess internally |
| 3 | Containers, GPU plumbing, shared I/O helper | done: CPU images from Seqera Containers (Wave), CUDA images on quay.io |
| 4 | Representation modules (CPU + GPU) | done: the v1 methods read the computed embedding until phase 5; CPU/GPU parity within thresholds on an H100, and the timings above set `--gpu_steps auto` |
| 5 | SEACells/hmetacells 2.0, aggregate, evaluate, assemble | done: both methods are 2.0 and read the embedding step output, so the assemble bridge is gone; `scanpy/aggregate` sums each membership over every assay of the sample, `metacells/evaluate` scores each partition in the embedding it was built in, and `anndata/assemble` writes each assay's final object |
| 6 | Registry publishing, docs, first calendar release | docs and release `26-336` done; publishing the 17 modules to the `cellgeni` namespace is outstanding |
| 7 | New methods: k-means, MetaQ, SuperCell, MC2, mcRigor, EpiCarousel, LSMetacell | – |
