# cellgeni/scanpy/aggregate

Aggregate the cells of each metacell into one object. The membership table is the method's contract, so the same
module aggregates any method's output.

```nextflow
nextflow.enable.types = true
include { SCANPY_AGGREGATE } from 'cellgeni/scanpy/aggregate'

SCANPY_AGGREGATE(channel.of(record(id: 'S1.rna.seacells', adata: file('S1_rna.h5ad'),
                                   membership: file('S1.rna.seacells.membership.csv'),
                                   counts_key: null, output_prefix: null)))
```

## Input record

| Field | Type | Description |
|---|---|---|
| `id` | String | Item id; default output prefix |
| `adata` | Path | Base AnnData object (`.h5ad` or `.zarr`), staged under `input/`; supplies the counts, barcodes and features |
| `membership` | Path | The method's `barcode,metacell` table |
| `counts_key` | String? | Element to aggregate: `X`, `layers/<name>` or `raw/X` (default `X`) |
| `output_prefix` | String? | Output prefix (default `id`) |

## Output record

`record(id, metacells)`:

- `<prefix>.aggregate.<h5ad|zarr>` — metacells x features. `X` holds the first `--funcs` aggregation and any
  further ones become layers; `obs` holds `n_cells` and every `--carry-obs` column; `var` is the features of the
  input, in order, with their annotation; `uns['nf_metacells']['aggregate']` records the parameters, the cell counts and tool versions.

## Options

- `ext.args`: `--funcs` (default `sum`; also `mean`, `count_nonzero`, `var`, comma-separated) and `--carry-obs
  <columns>` (comma-separated obs columns, carried over by majority vote).
- `ext.adata_format`: `h5ad` (default) or `zarr`.
- GPU: give the task an accelerator (`accelerator = 1`; on LSF also request the GPU, e.g. with clusterOptions).
  The GPU path needs an A100 or H100 (CUDA 12). A sparse group-sum is quick on either device, so this step is
  not in `--gpu_steps auto`.

## Behaviour worth knowing

- **Unassigned cells are left out.** A cell with an empty `metacell`, or one the table does not mention at all,
  takes no part in any metacell. `uns` records how many there were.
- **It writes a new object, not a step output.** Its cells are metacells, so there is no raw mode, nothing is
  attached to the input and nothing is aligned against it. This is the one module whose output has a different
  `n_obs` from its input.
- **Counts are cast to float32** before summing, as everywhere else in the pipeline.
- **A majority vote breaks ties by sort order**, which is what pandas' `mode` returns.

Containers: `community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90` (CPU),
`quay.io/cellgeni/rapids-singlecell:0.18.1` (GPU). Versions are emitted on the `versions` topic.
