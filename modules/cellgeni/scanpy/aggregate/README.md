# cellgeni/scanpy/aggregate

Aggregate the cells of each metacell into one object. The membership table is the method's contract, so the same
module aggregates any method's output.

```nextflow
nextflow.enable.types = true
include { SCANPY_AGGREGATE } from 'cellgeni/scanpy/aggregate'

SCANPY_AGGREGATE(channel.of(record(id: 'S1.gex.pca.seacells', adata: file('S1.gex.h5ad'),
                                   membership: file('S1.gex.pca.seacells.membership.csv'),
                                   counts_key: null, output_prefix: null, meta: null)))
```

## Input record

| Field | Type | Description |
|---|---|---|
| `id` | String | Item id; default output prefix |
| `adata` | Path | Base AnnData object (`.h5ad` or `.zarr`), staged under `input/`; supplies the counts, barcodes and features |
| `membership` | Path | The method's `barcode,metacell` table |
| `counts_key` | String? | Element to aggregate: `X`, `layers/<name>` or `raw/X` (default `X`) |
| `output_prefix` | String? | Output prefix (default `id`) |
| `meta` | Record? | Passed through unchanged; not read by the script, but a pipeline config can route on it (nf-metacells sets `meta.engine`) |

## Output record

`record(id, meta, metacells)`:

- `<prefix>.aggregate.<h5ad|zarr>` — metacells x features, in float32: sparse (CSR) when the counts are sparse,
  dense when they are dense. `X` holds the first `--funcs` aggregation and any further ones become layers; `obs` holds `n_cells` and every `--carry-obs` column; `var` is the features of the
  input, in order, with their annotation; `uns['nf_metacells']['aggregate']` records the parameters, the cell counts and tool versions.

## Options

- `ext.args`: `--funcs` (default `sum`; also `mean`, `count_nonzero`, `var`, comma-separated) and `--carry-obs
  <columns>` (comma-separated obs columns, carried over by majority vote; columns the object does not have are
  skipped).
- `ext.adata_format`: `h5ad` (default) or `zarr`.
- GPU: give the task an accelerator (`accelerator = 1`; on LSF also request the GPU, e.g. with clusterOptions).
  The GPU path needs an A100 or H100 (CUDA 12). A sparse group-sum is quick on either device, so nf-metacells'
  `--engine auto` keeps it on the CPU.

## Behaviour worth knowing

- **Any object whose cells the table names can be summed.** A membership built on one assay pools the same
  cells in the sample's other assays: point `adata` at each in turn. Each object keeps its own features and its
  own obs annotation, and `--carry-obs` columns an object does not have are skipped (`uns` lists them), so one
  setting serves every assay.
- **Unassigned cells are left out.** A cell with an empty `metacell`, or one the table does not mention at all,
  takes no part in any metacell. `uns` records how many there were.
- **It writes a new object.** Its cells are metacells, so nothing is attached to the input and nothing is aligned
  against it. This is the one module whose output has a different `n_obs` from its input.
- **Sparse counts stay sparse.** On CPU each aggregation is a product of a metacells x cells indicator matrix with
  the counts (scipy), on GPU rapids-singlecell's `get.aggregate` with sparse output, so no dense metacells x
  features array is built: for 739 metacells of 55k cells over 2.3M ATAC bins that array would be 14 GB in
  float64. Both give scanpy's `get.aggregate` values.
- **Counts are cast to float32** before summing, as everywhere else in the pipeline; the sums run in float64 and
  are written in float32.
- **A metacell of one cell has a variance of 0.** scanpy's `get.aggregate` gives NaN there, which a sparse matrix
  cannot hold in its implicit entries.
- **A majority vote breaks ties by sort order**, which is what pandas' `mode` returns. Missing values do not vote,
  and a metacell whose cells all lack a value (unannotated cells) gets a missing value.

Containers: `community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90` (CPU),
`quay.io/cellgeni/rapids-singlecell:0.18.1` (GPU). Versions are emitted on the `versions` topic.
