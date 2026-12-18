# nf-metacells — maintainer notes

Nextflow pipeline that builds metacells (SEACells, hierarchical; more methods planned) from scRNA-seq and
scATAC-seq AnnData. It is being redesigned into per-step CPU/GPU modules: the contracts and the roadmap are in
[docs/architecture.md](docs/architecture.md). Tag `0.1.0` is the last release of the legacy pipeline and the
regression baseline.

## Environment (Sanger farm)

```bash
module load cellgen/nextflow/26.10.7 cellgen/nf-test cellgen/uv
```

- GPU jobs: LSF queue `gpu` (A100-80GB, H100-80GB, V100); driver 550 = CUDA 12.4. rapids-singlecell ≥ 0.15
  wheels have no sm_70 kernels, so GPU requests ask for `gmem` ≥ 40000 MB, which only A100/H100 satisfy.
- GitHub CLI: `/software/cellgen/cellgeni/github-cli/2.93.0/bin/gh` (not on PATH).
- Registry: `nextflow module validate|publish modules/cellgeni/<name>` (needs `NXF_REGISTRY_TOKEN`);
  `nextflow module spec` needs `-namespace cellgeni`.
- Scratch work (spikes, GPU smoke jobs, baselines) goes in `.dev/` — git-ignored and on lustre, so GPU nodes see it.
- The login node is CPU-throttled (NumPy runs ~100x slower): run anything heavier than a unit test on a compute
  node, e.g. `bsub -Is -q cpu-interactive -n 4 -M 32000 -R "select[mem>32000] rusage[mem=32000]" <script>`.
- An LSF job's `-o` file exists from the job's start: wait for its "Successfully completed" or "Exited with"
  footer, not for the file. `bpeek` fails for jobs on `tiger22-inference`.

## Commands

- Lint: `nextflow lint .` — must report 0 errors (it also lints `.dev/`, so delete broken scratch scripts).
  When the desktop app has left a `.claude/` here, its `.cc-writes` is unreadable and lint stops at it; add
  `-exclude .claude` **and** the defaults that flag replaces: `-exclude .git -exclude .lineage -exclude
  .nextflow -exclude .nf-test -exclude nf-test.config -exclude work`. CI has no `.claude/` and is unaffected.
- Module tests: `nf-test test modules/cellgeni/<tool>/<step> --profile singularity`.
- Pipeline: `nextflow run . -profile test,local` (also `test_atac`, `test_paired`, `test_10x`; add `-stub-run` for a
  quick wiring check). Test samplesheets use paths relative to the repository root, so run from there.
- Test data: `tests/data/make_test_data.py` (its header has the `uv run` command). Synthetic only — never
  commit real data.
- Python tests run inside the CPU images, as in CI: `pytest shared/python tests/python` in the scanpy image,
  `tests/python/test_snapatac2.py` in the snapatac2 one (pytest is not in the images: `pip install --target` it
  into `.dev/` and add that to `PYTHONPATH`; run on a compute node).
- GPU images: `tests/gpu/run_smoke.sh` (one LSF job per GPU model); building and tagging rules in `docker/README.md`.

## Conventions

- Every new Nextflow script uses strict syntax and `nextflow.enable.types = true`. A typed process takes one
  record and emits one record; records are declared inline in modules (included types cannot be aliased),
  pipeline record types live in `workflows/types.nf`.
- Every channel item has a unique `id` (`<sample>.<assay>[.<method>.<run>]`); joins across items use `sample`.
- One output field per processing step. In raw mode a step writes `<id>.<step>.raw/`, laid out like the AnnData
  store (`obsm/X_pca.npy`, `uns/pca.json`, …) plus `manifest.json`; slim/attach modes write one `.h5ad|.zarr`.
- GPU: modules branch on `task.accelerator` (container + `--gpu` flag) and never set it. GPU-capable processes
  carry `label 'process_gpu'`; `conf/base.config` sets `accelerator` when `--gpu_steps` names the process' step
  (the last part of its name, lower-cased: `SCANPY_PCA` → `pca`) and adds LSF `-gpu` options and `--nv`.
- Step scripts read and write elements through `scio.py`: edit `shared/python/scio.py` only, then run
  `scripts/sync_shared.sh` (it copies the file into each module's `resources/usr/bin/`; CI checks the copies).
- Containers: CPU images are Seqera Containers (Wave) builds of `docker/<image>/environment.yml` (Python packages
  from pip), pinned by their `community.wave.seqera.io/library/…:<hash>` tag; CUDA and SEACells images are pinned
  `quay.io/cellgeni/*` tags, with Dockerfiles and lock files in `docker/<image>/`. Never `latest`, and no
  `docker://` prefix (the Docker engine rejects it; Singularity adds it itself). Wave images set no environment,
  so module scripts export `PYTHONNOUSERSITE=1` and put `NUMBA_CACHE_DIR` and `MPLCONFIGDIR` under `$TMPDIR`.
- Versions: `topic:` records, `record(process: task.process, tool: '…', version: eval('…')) >> 'versions'`. Step
  modules call `eval("scio.py version <distribution>")`; every `eval()` in a topic runs, so pick the distribution
  inside one call (`${task.accelerator ? 'rapids-singlecell-cu12' : 'scanpy'}`), never in a ternary of two calls.
- Step modules: input `record(id, adata, <step outputs>?, output_prefix?)`, output
  `record(id, <field>: file("${prefix}.<step>.*"))` (the glob matches raw, h5ad and zarr), mode and formats from
  `ext.output_mode|adata_format|sparse_format`. nf-tests chain modules with `setup { run('PROCESS') { … } }`.
- Params are flat (`seacells_min_iter`, not `seacells.min_iter`), typed in `main.nf` `params {}` and documented in
  `nextflow_schema.json`. Params that only config settings use (`outdir`, `publish_mode`, the GPU settings) live in
  `nextflow.config`. Module nf-tests load the pipeline config (`conf/*.config`) but not `main.nf`: closures that read
  `main.nf` params must cope with null (`params.x ? "--x ${params.x}" : ''`).
- Layout: `main.nf` (params, entry workflow, output block) → `workflows/metacells.nf` → `subworkflows/local/*`;
  records in `workflows/types.nf`; `conf/base.config` (defaults), `conf/modules.config` (ext.args from params),
  `conf/test*.config`.
- meta.yml input/output names must be identifiers; the module/v1 schema rejects glob names like `'*.csv'`.

## Known gotchas

- `join(by: 'id')` warns "Join fields … overwritten" when a step fills a field the state already has (as
  null). That is the intended right-wins update; don't "fix" it with `subMap`, which loses static types.
- Untyped workflows can call typed processes only by passing `record(...)` values — maps fail at runtime. Typed
  workflows call untyped processes with tuples (`tuple(meta, path)`), which is how the v1 SEACELLS/HMETACELLS run
  until phase 5.
- Typed workflow bodies cannot `return`: use `exit(status, message)`. Scripts cannot have top-level variables:
  use a function. Typed functions read `def name(arg: Type) -> Type { … }`.
- Dynamic process directives need no closure (`container task.accelerator ? GPU_IMAGE : CPU_IMAGE`); `mix` takes
  one channel; a process called with plain values returns a `Value`, which channel operators such as `mix` refuse.
- Params declared only in `nextflow.config` (untyped) are Strings when given on the command line: `--gpu_gmem
  50000` made `params.gpu_gmem + 0` the string `"500000"`. Cast them in config closures (`as Integer`).
- Config closures (`ext.args`) see the script's params at task time, but in scripts the linter only knows params
  declared in `params {}`.
- nf-schema 3.1.0: its functions take no `workflow` argument (`paramsSummaryLog()`); `samplesheetToList` returns
  rows in the property order of the schema, with empty cells as `[]`; `help` is a `String?` param so that
  `--help <param>` works.
- `nextflow module spec` regenerates glob output names that `nextflow module validate` then rejects.
- adata-cli 0.17.7: bare `.mtx` files are refused (10x folders work); no `.npz` import/export; never use
  `--inplace` on Nextflow-staged inputs (it follows the symlink). `import dataframe --categorical` keeps
  digit-only labels (e.g. leiden) categorical (cellgeni/adata-cli#124, fixed in 0.17.7), but a forced column of
  more than 65,536 distinct values is written as strings. `convert --feature-type` takes a 10x input that records
  no feature types as gene expression (cellgeni/adata-cli#127, fixed in 0.17.7), so a Cell Ranger 2 `.h5` works;
  it is still refused for an mtx folder whose features file is a three-column `genes.tsv` (that column is not
  read, as in scanpy), which is why `subworkflows/local/ingest` passes it only for `.h5` files and `features.tsv`
  folders. The flag is ignored, not refused, on an AnnData input, which never reaches ADATA_CONVERT anyway.
- SEACells: pin commit a1173c8 (unified GPU model, `use_unified=True`); `use_sparse` is CPU-only; its `gpu` extra
  pins CUDA 13 packages, so images install the cu12 RAPIDS stack instead. It imports IPython without declaring it.
  Non-convergence raises `RuntimeWarning` after the labels are set; randomness comes from the global `np.random`.
  - Upstream recomputes K·B (sparse n×n times dense n×k, one thread) in each of 50 Frank-Wolfe steps: 23–26 min per
    iteration at 55k cells. The module's `seacells_fit.py` subclass gives the same A, B and labels bit for bit;
    `tests/python/test_seacells_fit.py` compares it with upstream, so re-run it (and redo the subclass if needed)
    whenever the SEACells pin moves. The fit runs the updates on the GPU in float64 from a CPU-built kernel, so
    CPU and GPU give one partition; upstream's own GPU model (float32 B) and its legacy backends give different
    ones.
  - A cell with 7 or more exact copies gets a zero kernel bandwidth (its 7th of 15 neighbours), a NaN kernel and
    one metacell. The preflight jitters then; it counts `distances > 0`, since scanpy 1.12 stores zero distances.
  - It reports iterations with `print()`, which a killed job's stdout buffer loses, so the module exports
    `PYTHONUNBUFFERED=1`. Its progress bar of (metacells − waypoints + 10) steps is the greedy archetype
    initialisation, not training, which has no bar.
  - An iteration costs cells × metacells², about n³ at a fixed metacell size. CPU times vary up to 4× with node
    load. The fit is float64, in which the L40S (tiger22-inference) is weak, so large fits want A100/H100
    (`--gpuqueue gpu`); timings in `docs/architecture.md`. `--gpu_steps auto` routes on `meta.n_obs`, which the
    workflow reads with nf-anndata.
- nf-anndata reads `n_obs` from an object's metadata on the head node. 0.3.x fails on `.zarr` ("Failed to read
  from address: 0x0"), hence the 0.5.5 pin. A stub run's objects are empty placeholders, so `cellCount` skips them.
- snapATAC2's Rust backend takes CSR only: `snap.tl.spectral` on a CSC matrix raises `Cannot convert
  CscMatrix(F64) to DynCsrMatrix`, on big inputs only after an hour or two of work. Real ATAC files are often
  stored CSC (every tic-4677 one is) while the synthetic test data is CSR, so convert before calling it.
- cuSPARSE/cupyx use int32 indices: matrices with ≥ 2^31 non-zeros silently truncate on GPU — check before
  moving data to the device.
- pandas 3 makes anndata ≥ 0.12 write string indices/columns as `nullable-string-array`, which older anndata
  (e.g. the legacy 0.9.2 images) and other readers can't open. Images and the test-data generator pin
  `pandas<3` (snapATAC2 2.10 requires it anyway) until the ecosystem catches up.
- A Wave image tag is a hash of the whole environment file: any edit, even to a comment, needs a rebuild
  (`docker/README.md`) and new container lines. PyPI has macs3 (snapATAC2) as source only, so the snapatac2
  environment carries conda-forge `gcc`, `conda-gcc-specs` and `zlib` for pip to compile it.
- `cellgen/nextflow/26.10.7` is the small launcher, which downloads the framework into `~/.nextflow` on first use.
  A new shell finds Nextflow 25.04.4 first: load 26.10.7 in the same shell, or `nextflow lint` dies with a
  NullPointerException in `CmdLint.printErrors` instead of listing the errors.

## Git and releases

- One branch per phase or feature, merged into `dev`; `main` only moves at releases (fast-forward).
- Commits are atomic (one concern each) with short, to-the-point one-line messages.
- Pipeline releases use calendar versions (`YY-DDD`, as nf-cellbender); modules use semver and are published
  from `modules/cellgeni/` to the `cellgeni` registry namespace. Published versions are never changed — bump.
- Record every user-visible change in `CHANGELOG.md`.
