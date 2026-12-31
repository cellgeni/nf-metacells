# Changelog

All notable changes to nf-metacells. Pipeline releases and modules each have their own semantic versions, at 0.x
for now: a breaking change bumps the minor version, anything else the patch. Modules have theirs in `meta.yml`.
26-353 is the only calendar version.

## Unreleased

### Breaking

- **The metacell figures move into a folder per layout,** `<dir>/plots/umap/` and `<dir>/plots/tsne/` (file names
  unchanged), and `index/plots.csv` gains a `layout` column, one row per run and layout. `cellgeni/metacells/plot`
  0.2.0 takes `layout`, `coords` and `coords_key` in place of `umap` and `umap_key`.

### Added

- **t-SNE beside UMAP:** `--lowdim` (default `umap,tsne`; `umap`, `tsne` or `none`) picks the 2-D layouts each
  method's metacells are drawn on. nf-sc-embedding computes the UMAPs as before, and none without `umap`. The t-SNE is
  computed by the figure task (scikit-learn's Barnes-Hut t-SNE of the embedding, perplexity 30, PCA initialisation,
  seeded) until nf-sc-embedding draws one. `--plot_placement transform` stays a UMAP placement: t-SNE figures use
  `knn` then.
- **Five construction methods** (`--methods`):
  - `supercell` runs on an embedding, as SEACells and hmetacells do. It is a Python port of SuperCell that gives the
    R package's partition. Above `--supercell_approx_cells` cells (default 100,000) it uses SuperCell's
    approximation.
  - `mc2` (Metacell-2, gex), `epicarousel` (atac), `lsmetacell` (gex, within `--constrain_by` groups) and `metaq` (gex
    or atac; CPU or GPU, `--metaq_engine`, `auto` uses the GPU) run on a dataset's counts.
  - A membership built on counts takes the run `gex_counts` or `atac_counts`:
    `<dir>/metacells/gex_counts.mc2/`, column `gex_counts_mc2` in the metacells object. Both names are reserved in
    runs sheets.
  - It is measured and drawn in its dataset's first space (the order of `runs.csv`), next to the other methods.
  - A counts method runs on the datasets of `--membership_modality` that are of a modality it takes. Otherwise it
    warns and does not run.
  - Each method's settings are `supercell_*`, `mc2_*`, `epicarousel_*`, `lsmetacell_*` and `metaq_*`. The modules
    are `cellgeni/supercell`, `mc2`, `epicarousel`, `lsmetacell` and `metaq`, at 0.1.0 and not yet published.
  - The test profiles run every method, and `test_multiome` now builds memberships on both modalities.
- **Docs:** [Visualisation](https://cellgeni.github.io/nf-metacells/methods/visualisation/) describes both layouts and
  shows PBMC10K's metacells on a t-SNE. The PBMC10K figures and numbers come from a new run, whose gex PCA differs
  from the last one's in float rounding only, enough to shift SEACells and hierarchical metacells slightly.

### Changed

- **Versions:** pipeline releases and modules use semantic versions at 0.x, as nf-sc-embedding's do. The six modules
  are 0.1.0 and published to the `cellgeni` namespace of the Nextflow registry; the module versions 26-353 names
  below (`seacells` 2.1.0 and the others) were never published.

## [26-353] - 2026-12-19

The first release built on [nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding): metacells on its
embeddings, scored, drawn on its UMAPs and summed over every modality of their cells, with a documentation site at
<https://cellgeni.github.io/nf-metacells/>. [Migrating](docs/reference/migrating.md) maps the parameters of 0.1.0 and
26-336 to the new ones.

### Breaking

- **The embeddings come from nf-sc-embedding** 0.1.1, which nf-metacells includes as a workflow from a git
  submodule, `pipelines/nf-sc-embedding` (`nextflow run cellgeni/nf-metacells` fetches it; a clone needs
  `--recurse-submodules`). nf-metacells no longer ingests inputs or computes representations: its ingest and
  representation subworkflows are gone, with their modules (`adata/convert`, `adata/attachobs`,
  `scanpy/{normalizetotal,log1p,hvg,pca,neighbors}`, `atac/{tfidf,lsi}`, `snapatac2/{selectfeatures,spectral}`) and
  the snapATAC2 image.
- **Input:** nf-sc-embedding's samplesheet (`id,dataset,gex,atac,metadata,split_by`: rows with the same `dataset`
  are pooled, and `split_by` cuts a dataset by an obs column) with a runs sheet of the embeddings to compute
  (`--runs`; by default `assets/runs.yml`, a gex PCA and an ATAC LSI with nf-sc-embedding's parameters), or its
  embeddings sheet (`--embeddings`), such as a previous result's `index/embeddings.csv`.
- **The methods run on each embedding of a dataset's `--membership_modality`** (`gex`, `atac` or `all`; a dataset
  name without that modality uses the one it has). A multiome dataset's shared cells (nf-sc-embedding's default
  `--multiome_mode shared`) are one folder: its memberships label the cells of both modalities and are summed over
  both modalities' counts.
- **Outputs follow nf-sc-embedding's layout**, a folder per dataset, so a result is also an nf-sc-embedding result:
  - `<dir>/<dataset>.metacells.h5ad` (the counts, the embeddings and UMAPs, and one obs column per membership of the
    folder, `<run>_<method>`) replaces `<sample>/<sample>.<assay>.assemble.h5ad`;
  - each method run's files are in `<dir>/metacells/<run>.<method>/`, its figures in `<dir>/plots/`;
  - the slim object of embeddings, the embeddings, kNN graphs and UMAPs as numpy files and nf-sc-embedding's
    figures are published as nf-sc-embedding publishes them;
  - index files are in `index/`, with `runs.csv` and `pipeline_info/software_versions.yml`.
- **Parameters** ([Migrating](docs/reference/migrating.md) has the table): `--membership_assay rna|atac` is `--membership_modality gex|atac|all`,
  `--rna_counts_key` is `--gex_counts_key`, `--eval_labels` is `--label_key` (default `celltype`; a dataset
  without the column is evaluated without purity), `--aggregate_assays` is `--aggregate_modalities` (which adds
  `none`) and `--gpuqueue` is `--gpu_queue`. Removed: `--cell_metadata` (the samplesheet's `metadata` column),
  `--allow_dtype_change`, `--embedding_key` (use `--embeddings`), `--atac_embedding` and every representation
  parameter (use the runs sheet), `--output_mode`, `--sparse_format` and `--gpu_steps` (use `--engine`).
- **Run options are nf-sc-embedding's:** `-profile sanger` asks LSF for queues and GPUs (LSF and Singularity are no
  longer the defaults), and `--engine auto|cpu|gpu` places nf-sc-embedding's steps and the methods, with
  `--seacells_engine`, `--hmetacells_engine` and `--aggregate_engine` for the methods. Under `auto`, hmetacells runs
  on a GPU, SEACells from `--seacells_gpu_cells`, and the aggregation on the CPU.
- **Modules:** `cellgeni/metacells/assemble` 1.0.0 replaces `cellgeni/anndata/assemble` (nf-sc-embedding has a
  module of that name); `cellgeni/hmetacells` 2.1.0 and `cellgeni/scanpy/aggregate` 1.2.0 take an optional `meta`,
  which the configuration reads the engine from. The shared I/O helper `scio.py` 2.0.0 drops raw step folders and
  reads a slim object (cells, no features) beside a full one.
- **Hierarchical metacells default to the Paris hierarchy** (`--hmetacells_method paris`; `cellgeni/hmetacells`
  2.1.0 `--method paris`). scikit-network's `LouvainHierarchy`, the old default, returns each Louvain community as a
  chain that joins one cell at a time in no particular order, so the balanced cut kept one run of up to
  `--hmetacells_n_max` cells of each large community and broke the rest into fragments: on PBMC10K with
  `--hmetacells_n_max 100`, a median of 4 cells per metacell. Paris merges by similarity and gives about 60.
  `louvain` stays available, to reproduce earlier results.
- **CI** lints the pipeline and runs the Python tests; module nf-tests and the test profiles (`test`, `test_atac`,
  `test_multiome`, `test_10x`, `test_embeddings`) run on the farm by hand until a farm test setup.

### Added

- **Docs:** a documentation site in `docs/` (Jekyll, just-the-docs; GitHub Pages from `dev:/docs`): quickstart,
  getting started, how it works, guides, a Methods section with a page per construction method (planned ones
  marked), the evaluation metrics, the aggregation and the plot placements, each with formulas and PBMC10K figures
  (`docs/_scripts/pbmc10k/`), the reference, troubleshooting and developer pages. `docs/architecture.md` moved to
  `docs/developers/architecture.md`; the README is now an overview, and `CITATIONS.md` lists the tools to cite.
- `cellgeni/metacells/plot` 1.0.0 draws metacells on a UMAP of the cells: one figure per method, and one with the
  methods side by side, each metacell sized by its cell count and coloured by its cells' majority label. The pipeline
  runs it per embedding the methods ran on, on nf-sc-embedding's UMAP of it, into `<dir>/plots/`; `--plot false`
  skips it. `--plot_placement` sets where a metacell goes: the median position of the 10 cells nearest its centroid
  in the embedding (`knn`, the default, as Kobak and Berens 2019 place new cells on a t-SNE), the mean position of
  its cells (`mean`, as SEACells draws them), or its centroid embedded by UMAP's `transform`. Under `mean`, a
  metacell whose cells lie in separate parts of the UMAP lands between them, away from every cell.
- `--seacells_fw exact|incremental` picks the SEACells Frank-Wolfe updates (below). Default `exact`.
- SEACells logs one line per iteration (RSS and seconds) as it goes, so a killed task shows how far it got, and
  `<prefix>.seacells.json` gains `n_iterations`, `fw`, `refresh` and `timings` (kernel, archetypes, fit and each
  iteration, in seconds).

### Changed

- `cellgeni/seacells` 2.1.0: a faster fit with upstream SEACells' results. A and B keep at most 50 non-zeros per
  column, so the matrix products skip the zeros, and they run on every core.
  - `exact` (the default) keeps upstream's operations and their order: A, B, the RSS and the labels are identical to
    upstream bit for bit, by construction.
  - `incremental` also carries the gradients' products forward between steps instead of recomputing them. It
    takes upstream's steps except at exact ties, which upstream breaks by the rounding of its BLAS products;
    there it can pick the other vertex. In one of five 20k-cell test fits that sent the fit down a different,
    equally valid path; in one of four 55k-cell fits it was back on upstream's path one iteration later.
  - Per iteration at 55k cells on 16 CPU cores: upstream 23–26 min, `exact` 40–56 s, `incremental` 5–9 s.
  - On a GPU the kernel and the initial archetypes are built on the CPU and the updates run in float64, so the GPU
    gives the CPU's partition instead of a different one.
  - The input record takes an optional `meta`, passed through to the output unchanged, for a pipeline config to
    route or size the task on.
- `--engine auto` sends SEACells to a GPU only from `--seacells_gpu_cells` cells (default 100,000, counted at 75
  cells per metacell, since an iteration costs cells × metacells²). Smaller fits stay on the CPU, where they take up
  to 2–3 h, and skip the GPU queue. The cell count comes from nf-sc-embedding's datasets. Fits with
  `--seacells_use_sparse`, a CPU-only backend, always stay on the CPU under `auto`.
- SEACells asks for memory by its cells and metacells (12 dense cells × metacells float64 matrices, at least 8 GB)
  instead of a fixed 64 GB, which a 300k-cell fit outgrows.
- `cellgeni/scanpy/aggregate` 1.2.0 writes float32, and sparse counts give a sparse (CSR) object instead of a dense
  float64 one: on CPU each aggregation is a product of a metacells × cells indicator matrix with the counts, on GPU
  rapids-singlecell's sparse aggregate. A 55k-cell ATAC aggregate (739 metacells, 2.3M bins) shrinks from 14 GB to
  1.2 GB and its task's peak memory from 15.7 GB to 5.7 GB, where the task asks for 16 GB. A metacell
  of one cell has a variance of 0 instead of NaN, and the `versions` topic names scipy on CPU.

### Fixed

- `cellgeni/scanpy/aggregate`: a metacell made only of cells without a value in a carried column (unannotated cells,
  under the default carried `celltype`) stopped the task; its value is now missing.
- SEACells: cells with 7 or more exact copies in the embedding give a zero kernel bandwidth, which fills the kernel
  with NaN and collapses the fit into one metacell. The preflight that adds a small jitter counted stored neighbours,
  which scanpy 1.12 keeps at distance zero, so it never fired; it now counts the copies. A NaN gradient stops the
  fit with an error.

## [26-336] - 2026-12-02

Redesign into per-step CPU/GPU modules — see [docs/developers/architecture.md](docs/developers/architecture.md). [Migrating](docs/reference/migrating.md) has
a table of the renamed parameters.

### Added

- Samplesheet input (`--input`: `id,rna,atac,metadata`) checked with nf-schema 3.1.0, and parameter validation;
  `--help`, `--help <param>` and `--helpFull`.
- Samples can have RNA, ATAC or both; `--membership_assay` picks the assay the methods run on in paired samples.
- Per-sample cell metadata (samplesheet `metadata` column); its `sample_id` column is optional.
- `memberships.csv` and `ingested.csv` output indexes and `pipeline_info/versions.csv`.
- Profiles `local`, `docker`, `test`, `test_atac`, `test_paired` and `test_10x`.
- Modules `cellgeni/adata/convert` and `cellgeni/adata/attachobs` (adata-cli 0.17.7), with nf-tests.
- `--allow_dtype_change` to accept a categorical obs column losing its type when metadata is attached;
  without it the run stops. adata-cli 0.17.7 keeps digit-only labels such as leiden categorical
  (cellgeni/adata-cli#124), so the flag is no longer needed for them.
- `CLAUDE.md` maintainer notes and `docs/architecture.md` (design contracts and roadmap).
- Synthetic test data and its generator (`tests/data/make_test_data.py`): paired RNA+ATAC sample, a second RNA
  sample with overlapping barcodes, counts in `layers/counts`, a 10x multiome `.h5`, a 10x mtx folder and cell
  metadata.
- nf-test configuration and a CI workflow that lints the pipeline with Nextflow 26.10.7.
- GPU job settings `--gpu_steps`, `--gpuqueue`, `--gpu_gmem` and `--costcode`. `--gpu_steps auto` runs the steps
  whose GPU gain is large and grows with the data (`neighbors`, `lsi`, `spectral`, `seacells`, `hmetacells`); the
  rest take seconds either way and would only pay the 12–52 minute GPU queue wait.
- Images for the per-step modules, all on Python 3.12 (`docker/`): Seqera Containers (Wave) builds of conda
  environment files with pip packages for the CPU stacks (scanpy 1.12.6; snapATAC2 2.10.0), and Dockerfiles and
  lock files for the quay.io images rapids-singlecell 0.18.1 (CUDA 12) and SEACells a1173c8 (CPU and GPU); GPU
  smoke tests for the farm (`tests/gpu/`).
- `cellgeni/scanpy/aggregate`: sums the cells of each metacell into a `metacells x features` object
  (`<sample>.<assay>.<method>.<summed assay>.aggregate.h5ad`), on CPU with `sc.get.aggregate` and on GPU with
  rapids-singlecell. The membership of one assay is summed over every assay of the sample, so paired cells are
  pooled consistently; `--aggregate_assays membership` keeps it to the assay the membership was built on.
  `--aggregate_funcs` picks the aggregations and `--aggregate_carry_obs` the obs columns carried over by majority
  vote, defaulting to `--constrain_by` and `--eval_labels`; columns an object does not have are skipped. Indexed
  in `metacells.csv`.
- `cellgeni/metacells/evaluate`: metrics of each partition, a row per metacell in
  `<sample>.<assay>.<method>.evaluate.csv` (cell count, compactness, separation and, with `--eval_labels`, the
  majority label and purity) beside a run summary in `.evaluate.json` (coverage, metacell sizes, the median of
  each metric). Everything is measured in the embedding the method ran on, so two methods on one sample can be
  compared; `--eval_labels` now drives this as well as the carried column. Indexed in `metrics.csv`.
- The final object of each assay: `cellgeni/anndata/assemble` writes `<sample>.<assay>.assemble.h5ad`, a copy of
  the ingested object with that assay's step outputs written in and one obs column per method run of the sample,
  since one membership labels the same cells in every assay. On by default; `--assemble false` turns it off.
  Indexed in `assembled.csv`.
- `scio.py`, the input/output helper of the step modules (raw directories, slim and attach objects), with tests in
  CI. CI runs the Python tests inside the CPU images, the module nf-tests with Docker, and `nextflow module
  validate` over every module spec.
- Representation modules with CPU and GPU paths, tested against the v1 in-memory preprocessing (scanpy, muon,
  snapATAC2): `scanpy/normalizetotal`, `scanpy/log1p`, `scanpy/hvg`, `scanpy/pca` (with an in-memory `--scale`
  instead of a separate scale step, which would write a dense layer), `scanpy/neighbors`, `atac/tfidf`, `atac/lsi`,
  `snapatac2/selectfeatures` (CPU) and `snapatac2/spectral` (CuPy port of the cosine embedding on GPU), and
  `anndata/assemble` (a base object plus step outputs in one copy).
- `cellgeni/scanpy/neighbors`, with CPU and GPU paths and nf-tests. No pipeline step calls it yet: hmetacells
  builds its own per-group kNN graphs, so naming `neighbors` in `--gpu_steps` (or using `auto`, which lists it)
  has no effect. It is published for methods that take a graph.
- `--atac_embedding lsi|spectral`: ATAC methods can run on snapATAC2's spectral embedding.
- `--rna_counts_key`, `--atac_counts_key` (counts in `X`, `layers/<name>` or `raw/X`), representation options
  (`--normalize_target_sum`, `--hvg_flavor`, `--hvg_batch_key`, `--pca_scale`, `--tfidf_scale_factor`,
  `--lsi_drop_first`, `--select_*`, `--spectral_*`, `--seed`) and step output formats (`--output_mode`,
  `--adata_format`, `--sparse_format`).
- Representation step outputs under `<sample>/<assay>/` and their index `representations.csv`.

### Changed

- Flat parameters: `--methods seacells,hmetacells` instead of `--seacells.enabled`/`--hierarchial.enabled`,
  `--metacell_size` (was `--seacells.gamma`), `--seacells_<option>`, `--hmetacells_<option>`, shared
  `--hvg_n_top_genes`/`--pca_n_comps`/`--lsi_n_comps`/`--embedding_key`, `--constrain_by` and `--eval_labels`
  (were `--celltype_label`), `--barcode_delimiter` (was `--delimiter`).
- 10x inputs (`.h5` files, mtx folders) are detected and converted with adata-cli, replacing
  `ToH5ad`/`AttachCellMetadata`; ATAC keeps its peaks. A bare `.mtx` file is no longer accepted; give its folder.
- Barcode suffixes are applied once, at ingestion (raw inputs used to be suffixed twice).
- The membership assay's embedding is computed by the representation modules, one step per task, and SEACells and
  hmetacells read it (`--precomputed`) instead of preprocessing internally; on the test data hmetacells gives the
  same metacells as 0.1.0.
- `cellgeni/seacells` 2.0.0 takes the embedding step output and writes a membership table
  (`<id>.membership.csv`, `barcode,metacell`) and a JSON summary (convergence, RSS, metacell sizes, backend,
  jitter, seed, versions). It is seeded through `np.random`, jitters exact ties in the embedding so the kNN graph
  cannot collapse, runs the unified model on a GPU when the task has an accelerator (`--gpu_steps seacells`),
  falls back to the CPU once on a cuSPARSE failure, and reports non-convergence in the summary instead of
  failing — with a seed a retry would only repeat it.
- `cellgeni/hmetacells` 2.0.0 takes the same embedding step output and writes the same pair of files. Within each
  group of `--constrain_by` it cuts a kNN graph of the embedding with a scikit-network hierarchy into balanced
  metacells of at most `--hmetacells_n_max` cells; the graph is built with rapids-singlecell when the task has an
  accelerator (`--gpu_steps hmetacells`). Metacells below `--hmetacells_n_min` are counted in the summary rather
  than merged away, cells whose group is missing are left unassigned, and the neighbourhood shrinks to fit a
  group smaller than it.
- Both methods now read the embedding step output directly, so no full copy of the object is assembled between
  the representation steps and the methods.
- Outputs go to `<outdir>/<sample>/<method>/` (Nextflow output block, copied by default; `--publish_mode`), run
  reports to `<outdir>/pipeline_info/`.
- Typed Nextflow (records, typed parameters, strict configuration); requires Nextflow 26.10.6 or later.
- `.gitignore` is now tracked, with general patterns (Nextflow runtime, local results, logs, `.dev/` scratch).

### Removed

- `--filelist`, `--type`, `--raw`, `--celltype_label`, `--delimiter` and the nested `--seacells.*` and
  `--hierarchial.*` parameters.
- `bin/convert_to_h5ad.py`, `bin/attach_annotation.py`, `modules/utils` and `configs/` (now `conf/`).
- SEACells no longer writes the metacell `.h5ad`, soft assignments, weights, the model pickle or QC plots:
  aggregation and evaluation become their own steps, and the membership table is the method's only contract.
- The assemble bridge: `anndata/assemble` no longer runs between the representation steps and the methods, which
  read the step output directly. It runs once at the end instead, as each assay's final object.

## [0.1.0] - 2026-11-26

Last release of the legacy pipeline; baseline for regression checks during the redesign.

- `SEACELLS` (`cellgeni/seacells` 1.1.0 on the registry: tie jitter for zero-distance neighbours,
  waypoint-eigenvector clamp, soft assignments for fewer than five metacells, NaN purity for unlabelled
  metacells) and `HMETACELLS` (`cellgeni/hmetacells` 1.0.0), each with in-script preprocessing.
- `ToH5ad` and `AttachCellMetadata` ingestion scripts.
- Module `meta.yml` output names changed from globs to identifiers to pass the current module/v1 schema.
