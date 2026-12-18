# cellgeni/metacells/evaluate

Metrics of one metacell partition. The membership table is the method's contract, so the same module evaluates
any method's partition, and everything is measured in the embedding the method ran on — which is what keeps two
methods on one sample comparable.

```nextflow
nextflow.enable.types = true
include { METACELLS_EVALUATE } from 'cellgeni/metacells/evaluate'

METACELLS_EVALUATE(channel.of(record(id: 'S1.gex.pca.seacells', adata: file('S1.gex.embeddings.h5ad'),
                                     membership: file('S1.gex.pca.membership.csv'),
                                     embedding: null, embedding_key: 'obsm/X_pca',
                                     output_prefix: null)))
```

## Input record

| Field | Type | Description |
|---|---|---|
| `id` | String | Item id; default output prefix |
| `adata` | Path | Base AnnData object (`.h5ad` or `.zarr`), staged under `input/` |
| `membership` | Path | The method's `barcode,metacell` table |
| `embedding` | Path? | Object holding the embedding, of the same cells (default: `adata`) |
| `embedding_key` | String? | Element key of the embedding (default `obsm/X_pca`) |
| `output_prefix` | String? | Output prefix (default `id`) |

## Output record

`record(id, metrics, summary)`:

- `<prefix>.evaluate.csv` — one row per metacell: `metacell`, `n_cells`, `compactness`, `separation`, and with
  `--labels` also `label` and `purity` (left out, with a warning, when the object has no such column).
- `<prefix>.evaluate.json` — `n_cells`, `n_assigned`, `coverage`, `n_metacells`, metacell sizes, the median of
  each metric, the embedding key and its variance, and tool versions.

## The metrics

| Metric | Definition |
|---|---|
| `compactness` | the metacell's mean variance over the embedding's dimensions, as a fraction of the same quantity for all assigned cells: 0 is a point, 1 is no tighter than the data as a whole |
| `separation` | the distance from its centroid to the nearest other metacell's centroid, in the embedding |
| `purity` | the share of its labelled cells carrying its majority `--labels` value |

## Options

- `ext.args`: `--labels <obs column>` (purity; without it the two label columns are left out) and `--n-dims <n>`
  (use only the first n columns of the embedding).

## Behaviour worth knowing

- **It measures in the space it is given.** Compactness and separation describe the partition in that embedding
  only; two runs are comparable when they were measured in the same one. Point it at a different
  `embedding_key` to measure elsewhere.
- **Undefined is reported empty, not guessed.** A metacell of one cell has no variance and a partition of one
  metacell has nothing to be separated from; a metacell with no labelled cell has no purity.
- **Unassigned cells take no part.** Cells with an empty `metacell`, or absent from the table, are counted in
  `coverage` and otherwise left out.

Container: `community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90`. Versions are
emitted on the `versions` topic.
