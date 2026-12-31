# nf-metacells — maintainer notes

Nextflow pipeline that builds metacells (SEACells, hierarchical; more methods planned) on the embeddings
[nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding) computes from scRNA-seq and scATAC-seq AnnData. It
includes nf-sc-embedding as a git submodule, `pipelines/nf-sc-embedding`, until Nextflow 27 makes it a registry
pipeline module. The contracts are in [docs/developers/architecture.md](docs/developers/architecture.md), the roadmap in
[docs/developers/roadmap.md](docs/developers/roadmap.md). Tag `0.1.0` is the
last release of the legacy pipeline and the regression baseline.

## Environment (Sanger farm)

```bash
module load cellgen/nextflow/26.10.7 cellgen/nf-test cellgen/uv
```

- GPU jobs: LSF queue `gpu` (A100-80GB, H100-80GB, V100); driver 550 = CUDA 12.4. rapids-singlecell ≥ 0.15
  wheels have no sm_70 kernels, so GPU requests ask for `gmem` ≥ 40000 MB, which only A100/H100 satisfy. The
  `s4690` cost code (`--costcode`) is for `tiger22-inference` and `cub22-inference` only: the `gpu` queue's esub
  refuses it ("not an AI acceleration queue"). `tiger22-inference` forwards to a remote cluster that can stay
  congested for hours.
- GitHub CLI: `/software/cellgen/cellgeni/github-cli/2.93.0/bin/gh` (not on PATH).
- Registry: `nextflow module validate|publish modules/cellgeni/<name>` (needs `NXF_REGISTRY_TOKEN`);
  `nextflow module spec` needs `-namespace cellgeni`.
- Scratch work (spikes, GPU smoke jobs, baselines) goes in `.dev/` — git-ignored and on lustre, so GPU nodes see it.
- The login node is CPU-throttled (NumPy runs ~100x slower): run anything heavier than a unit test on a compute
  node, e.g. `bsub -Is -q cpu-interactive -n 4 -M 32000 -R "select[mem>32000] rusage[mem=32000]" <script>`.
- An LSF job's `-o` file exists from the job's start: wait for its "Successfully completed" or "Exited with"
  footer, not for the file. `bpeek` fails for jobs on `tiger22-inference`.

## Commands

- Submodule: clone with `--recurse-submodules`, or run `git submodule update --init` (Nextflow fetches it itself:
  `manifest.recurseSubmodules`). Never edit files under `pipelines/`: changes go to nf-sc-embedding, then bump the
  pin (`git -C pipelines/nf-sc-embedding checkout <tag>`, commit the new pointer), to its release tags only.
- Lint: `nextflow lint . -exclude pipelines -exclude .git -exclude .lineage -exclude .nextflow -exclude .nf-test
  -exclude nf-test.config -exclude work` — must report 0 errors. The submodule has its own lint and CI; any
  `-exclude` replaces the defaults, hence the list. Lint also covers `.dev/`, so delete broken scratch scripts. When
  the desktop app has left a `.claude/` here, its `.cc-writes` is unreadable and lint stops at it: add
  `-exclude .claude` (CI has no `.claude/`).
- Module tests: `nf-test test modules/cellgeni/<tool>/<step> --profile singularity`.
- Pipeline: `nextflow run . -profile test,singularity,local` (also `test_atac`, `test_multiome`, `test_10x`,
  `test_embeddings`; add `-stub-run` for a quick wiring check), on a compute node. Test samplesheets use paths
  relative to the repository root, so run from there. Module nf-tests and test profiles run on the farm, by hand:
  GitHub CI runs lint, the sync check, module validation and the Python tests only.
- Test data: `tests/data/make_test_data.py` (its header has the `uv run` command). Synthetic only — never
  commit real data.
- Python tests run inside the CPU images, as in CI: `pytest shared/python tests/python` in the scanpy image,
  `tests/python/test_seacells_fit.py` in the SEACells CPU one (pytest is not in the images: `pip install --target`
  it into `.dev/` and add that to `PYTHONPATH`; run on a compute node).
- GPU images: `tests/gpu/run_smoke.sh` (one LSF job per GPU model); building and tagging rules in `docker/README.md`.
- Docs site: `docs/` (Jekyll, just-the-docs; GitHub Pages from `dev:/docs`, so a push to `dev` updates it). Build it
  with `.dev/jekyll/build.sh` on a compute node (Ruby container; copied from nf-sc-embedding's `.dev/jekyll/`, not
  committed) and check it with `python3 .dev/jekyll/check_site.py .dev/jekyll/site docs` (pages, links, anchors,
  formulas, includes). `docs/_scripts/pbmc10k/run.sh` reruns PBMC10K and rewrites `docs/assets/pbmc10k/` and
  `docs/_data/pbmc10k.json`; the pages' prose about the figures is written by hand, so reread it after a rerun.

## Conventions

- Every new Nextflow script uses strict syntax and `nextflow.enable.types = true`. A typed process takes one
  record and emits one record; records are declared inline in modules (included types cannot be aliased),
  pipeline record types live in `workflows/types.nf`.
- Every channel item has a unique `id`, built on nf-sc-embedding's dataset id (`<name>.<modality>`, or
  `<name>.shared.<modality>`): `<dataset>.<run>` for a space, `.<method>` for a membership, `.<modality>` for an
  aggregated object. Joins across items use `dataset` or `dir` (a dataset's folder; a shared multiome folder holds
  two datasets of the same cells). Counts methods (MC2, EpiCarousel, LSMetacell, MetaQ) take the run
  `<modality>_counts` (`S1.gex.gex_counts.mc2`): run names are unique across modalities in nf-sc-embedding, and
  `gex_counts`/`atac_counts` are reserved (`unreserved` in `workflows/metacells.nf`).
- One output field per processing step, written as one `.h5ad|.zarr` object (scio 2.0 has no raw or slim mode).
- GPU: modules branch on `task.accelerator` (container + `--gpu` flag) and never set it. GPU-capable processes
  carry `label 'process_gpu'` and take `meta: Record?`. The workflow resolves each method's engine (`--engine`,
  `--<method>_engine`) into `meta.engine`, and `conf/modules.config` turns that into `accelerator` with a `withName`
  of our GPU-capable processes (never `withLabel: 'process_gpu'`: nf-sc-embedding's GPU modules carry the label,
  have no `meta` and set their own). nf-sc-embedding's `conf/base.config` passes the GPU to the container (`--nv`),
  and its `conf/sanger.config` (`-profile sanger`) adds the LSF `-gpu` options.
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
- Step modules: input `record(id, adata, <inputs>?, meta?, output_prefix?)`, output
  `record(id, <field>: file("${prefix}.<step>.*"))` (the glob matches h5ad and zarr), format from
  `ext.adata_format`. nf-tests read embeddings from the slim objects in `tests/data` (`*.embeddings.h5ad`) and chain
  modules with `setup { run('PROCESS') { … } }`.
- Params are flat (`seacells_min_iter`, not `seacells.min_iter`), typed in `main.nf` `params {}` and documented in
  `nextflow_schema.json`. Params that only config settings use (`outdir`, `publish_mode`, and `gpu_queue`, `gpu_gmem`,
  `costcode` for nf-sc-embedding's `conf/sanger.config`) live in `nextflow.config`. Module nf-tests load the pipeline config (`conf/*.config`) but not `main.nf`: closures that read
  `main.nf` params must cope with null (`params.x ? "--x ${params.x}" : ''`).
- Layout: `main.nf` (params, the sheets, the `SC_EMBEDDING` call, output block) → `workflows/metacells.nf`; records
  in `workflows/types.nf`; `nextflow.config` includes nf-sc-embedding's `conf/base.config` and `conf/modules.config`,
  then `conf/modules.config` (ext.args from params, resources), and `conf/test*.config`. Selectors name our processes
  exactly: none may match an nf-sc-embedding process (it would replace its arguments), nor one of theirs ours.
- From the submodule's `workflows/types.nf`, include only `Row`, `EmbeddingInput`, `DatasetRow`, `EmbeddingRow` and
  `Master`: its `Plots` and `Assembled` clash with ours, and included types cannot be aliased.
- meta.yml input/output names must be identifiers; the module/v1 schema rejects glob names like `'*.csv'`.
- Every new method, or user-visible step, gets its page in `docs/methods/` in the layout of the others (At a
  glance, How it works, In the pipeline, On PBMC10K, References, every reference checked against its DOI), its row in
  `docs/methods/index.md` and the README's table, and a rerun of PBMC10K. A planned method's page opens with
  `{: .planned }`. New parameters go into `docs/reference/parameters.md` too.

## Known gotchas

- `join(by: 'id')` warns "Join fields … overwritten" when a step fills a field the state already has (as
  null). That is the intended right-wins update; don't "fix" it with `subMap`, which loses static types.
- Untyped workflows can call typed processes only by passing `record(...)` values — maps fail at runtime. Typed
  workflows call untyped processes with tuples (`tuple(meta, path)`).
- Typed workflow bodies cannot `return`: use `exit(status, message)`. Scripts cannot have top-level variables:
  use a function. Typed functions read `def name(arg: Type) -> Type { … }`.
- Dynamic process directives need no closure (`container task.accelerator ? GPU_IMAGE : CPU_IMAGE`); `mix` takes
  one channel; a process called with plain values returns a `Value`, which channel operators such as `mix` refuse.
- Params declared only in `nextflow.config` (untyped) are Strings when given on the command line: `--gpu_gmem
  50000` made `params.gpu_gmem + 0` the string `"500000"`. Cast them in config closures (`as Integer`); nf-sc-embedding's
  `conf/sanger.config` does not yet, so `--gpu_gmem` on the command line is wrong under `-profile sanger` until it does.
- `outdir` set in a `-c` config file does not move the outputs: `nextflow.config` resolves `outputDir =
  params.outdir` (and the report paths) before it reads `-c` files, so they publish to the default `results`. Give
  `--outdir` on the command line. nf-sc-embedding's `examples/req85978.config` has the same trap.
- nf-sc-embedding, when included:
  - it refuses a runs sheet with routes for a modality no samplesheet row has, so `main.nf` picks the default runs
    sheet from the samplesheet (`assets/runs_gex.yml`, `runs_atac.yml` or `runs.yml`);
  - `EmbeddingRow.embeddings` and `.adata` are Strings (where its outputs would be published), not task inputs: join
    `EmbeddingRow` to `DatasetRow` (by dataset) and `Master` (by dir) for the Paths;
  - `Master.embeddings` (the slim object) is null in a shared multiome folder, whose dataset objects hold the obsm.
- `collect()` of an empty channel emits nothing; `toList()` emits `[]` (and lint warns about it). Use `toList()` when
  every item must still come out with nothing to gather.
- The output block builds every target path, even for a null file: guard fields of nullable paths
  (`${d.copy?.extension}`).
- Config closures (`ext.args`) see the script's params at task time, but in scripts the linter only knows params
  declared in `params {}`.
- nf-schema 3.1.0: its functions take no `workflow` argument (`paramsSummaryLog()`); `samplesheetToList` returns
  rows in the property order of the schema, with empty cells as `[]`; `help` is a `String?` param so that
  `--help <param>` works.
- `nextflow module spec` regenerates glob output names that `nextflow module validate` then rejects.
- scikit-network's `LouvainHierarchy` joins each Louvain community's cells in a chain, which `cut_balanced` breaks
  into fragments (a median of 4 cells under a bound of 100 on PBMC10K): hmetacells defaults to Paris, and `louvain`
  stays only to reproduce the legacy pipeline.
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
    (`--gpu_queue gpu`); timings in `docs/developers/architecture.md`. `--engine auto` routes on `DatasetRow.n_obs`
    (`seacellsEngine` in `workflows/metacells.nf`).
- cuSPARSE/cupyx use int32 indices: matrices with ≥ 2^31 non-zeros silently truncate on GPU — check before
  moving data to the device.
- pandas 3 makes anndata ≥ 0.12 write string indices/columns as `nullable-string-array`, which older anndata
  (e.g. the legacy 0.9.2 images) and other readers can't open. Images and the test-data generator pin
  `pandas<3` until the ecosystem catches up.
- A Wave image tag is a hash of the whole environment file: any edit, even to a comment, needs a rebuild
  (`docker/README.md`) and new container lines.
- Wave builds environments with pip packages only with a Seqera access token (`TOWER_ACCESS_TOKEN`), which this
  farm account has not set: "Missing user access token - pip packages require an authenticated user". conda-forge-only
  environments (`docker/igraph`) build without one, and each image has its own `docker/wave/<image>.nf`.
- `cellgen/nextflow/26.10.7` is the small launcher, which downloads the framework into `~/.nextflow` on first use.
  A new shell finds Nextflow 25.04.4 first: load 26.10.7 in the same shell, or `nextflow lint` dies with a
  NullPointerException in `CmdLint.printErrors` instead of listing the errors.

## Git and releases

- One branch per phase or feature, merged into `dev`; `main` only moves at releases (fast-forward).
- Commits are atomic (one concern each) with short, to-the-point one-line messages.
- Pipeline releases and modules use semver at 0.x (the maintainer's rule, as nf-sc-embedding): a breaking change
  bumps the minor version (0.1.2 to 0.2.0), anything else the patch, and nothing goes to 1.0.0 until the maintainer
  says so. `26-353` is the only calendar tag; leave it and `0.1.0` (legacy) as they are. Modules are published from
  `modules/cellgeni/` to the `cellgeni` registry namespace. Published versions are never changed — bump. The
  registry also holds the legacy pipeline's `seacells` 1.0.0 and 1.1.0, `hmetacells` 1.0.0 and `scanpy/aggregate`
  1.0.0 (tuple inputs).
- Record every user-visible change in `CHANGELOG.md`.
