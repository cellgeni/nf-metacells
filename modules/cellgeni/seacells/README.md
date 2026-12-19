# cellgeni/seacells

SEACells metacells from a precomputed embedding: a membership table and a JSON summary. The unified SEACells model
(commit a1173c8) runs with faster Frank-Wolfe updates (`seacells_fit.py`) that give upstream's numbers: the same
A, B, RSS at every iteration and the same labels. The kernel and the initial archetypes are built on the CPU; when
the task has an accelerator, the Frank-Wolfe updates run on the device, in float64.

```nextflow
nextflow.enable.types = true
include { SEACELLS } from 'cellgeni/seacells'

SEACELLS(channel.of(record(id: 'S1.gex.pca', adata: file('S1.gex.embeddings.h5ad'), embedding: null,
                           embedding_key: 'obsm/X_pca', output_prefix: null, meta: null)))
```

## Input record

| Field | Type | Description |
|---|---|---|
| `id` | String | Item id; default output prefix |
| `adata` | Path | Base AnnData object (`.h5ad` or `.zarr`), staged under `input/`; supplies the barcodes |
| `embedding` | Path? | Object holding the embedding, of the same cells (default: `adata`) |
| `embedding_key` | String? | Element key of the embedding (default `obsm/X_pca`) |
| `output_prefix` | String? | Output prefix (default `id`) |
| `meta` | Record? | Passed through unchanged; not read by the script, but a pipeline config can route on it (nf-metacells reads `meta.n_obs`) |

An `embedding` object must hold the same cells as `adata`, in the same order; it may have no features, as a slim object has none.

## Output record

`record(id, meta, membership, summary)`:

- `<prefix>.membership.csv` — `barcode,metacell`, one row per cell; an empty `metacell` means unassigned.
- `<prefix>.seacells.json` — `converged`, `n_iterations`, `n_cells`, `n_metacells`, `requested_metacells`,
  `metacell_size` (min/median/max), `rss`, `embedding_key`, `backend`, `fw`, `refresh`, `gpu`, `gpu_fallback`,
  `jitter`, `seed`, `max_iter`, `timings` (seconds: `kernel`, `archetypes`, `fit` and one per `iterations`) and
  tool versions. `gpu` is the device that ran the Frank-Wolfe updates, not the one asked for: a cuSPARSE
  fallback sets `gpu: false` and `gpu_fallback: true`.

## Options

- `ext.args`: one of `--n-metacells <int>` or `--gamma <int>` (cells per metacell) is **required**. Also
  `--fw exact|incremental` (default `exact`), `--refresh` (default 0), `--n-waypoint-eigs` (default 10),
  `--n-neighbors` (default 15), `--convergence-epsilon` (default 1e-5), `--min-iter` (10), `--max-iter` (50),
  `--use-sparse` and `--seed` (default 0).
- `--fw exact` performs upstream's operations in upstream's order and only skips the products with exact zeros
  (A and B keep at most 50 non-zeros per column), so its results are upstream's bit for bit, by construction.
- `--fw incremental` also carries the gradients' matrix products forward with rank-one updates instead of
  recomputing them, which is 5–8 times faster again. A and B are still built from the vertex each step picks, and
  it picks upstream's vertex except at exact ties: two vertices whose gradients are equal in exact arithmetic,
  which upstream decides by how its BLAS product happens to round. There it can pick the other vertex (in the
  case traced it kept the tie and took the lower index, as argmin does on exact values). In the tests (400 to 55k
  cells, CPU and GPU) that happened in two fits. In a 20k-cell fit it then followed a different, equally valid
  path: 18% of the cells ended in a different metacell than upstream's, at an RSS 0.004% higher. In a 55k-cell
  fit it was back on upstream's path one iteration later, with upstream's labels. Use `exact` when results must
  match upstream SEACells. `--refresh <n>` recomputes the carried products every n steps, which sums in yet another
  order: with `--refresh 10`, two of four 55k-cell fits left upstream's path, one of them for good.
- `--use-sparse` selects the legacy sparse CPU backend; SEACells refuses to combine it with the unified model, so
  it cannot be given together with an accelerator.
- GPU: give the task an accelerator (`accelerator = 1`; on LSF also request the GPU, e.g. with clusterOptions).
  The GPU path needs an A100, H100 or L40S (CUDA 12). Because the kernel and the initial archetypes come from
  the CPU and the updates run in float64, the GPU gives the CPU's partition. A cuSPARSE failure falls back to the
  CPU once, and the summary records the CPU as the device.

## Behaviour worth knowing

- **Exact copies are jittered.** SEACells takes a cell's kernel bandwidth from its 7th neighbour (with 15
  neighbours) and Palantir from its 10th, so a cell with 7 or more exact copies gets a zero bandwidth: the kernel
  fills with NaN and SEACells collapses into one metacell. A deterministic jitter is applied only when a preflight
  graph shows that many copies, and its scale is recorded in the summary. (2.0 counted stored neighbours, which
  scanpy 1.12 keeps at distance zero, so it never jittered.) A NaN gradient now stops the fit with an error.
- **Progress is logged.** One line per iteration (RSS, seconds), unbuffered, so a killed job shows how far it got.
- **Non-convergence is reported, not raised.** SEACells sets the labels and only then complains, so the partition
  is usable; `converged: false` in the summary is the signal. With a seed a retry reproduces the same partition,
  so retrying non-convergence cannot help — raise `--max-iter` instead.
- **Randomness is global.** SEACells draws from `np.random`, so `--seed` fixes a run, on either device.

Containers: `quay.io/cellgeni/seacells:a1173c8-cpu`, `quay.io/cellgeni/seacells:a1173c8-gpu`. Versions are emitted
on the `versions` topic.
