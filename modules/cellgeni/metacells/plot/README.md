# cellgeni/metacells/plot

Metacells drawn on a UMAP of the cells. The membership tables are the methods' contract, so the same module draws
any method's partition. All the memberships of one embedding go into one task, which draws them on one layout.

```nextflow
nextflow.enable.types = true
include { METACELLS_PLOT } from 'cellgeni/metacells/plot'

METACELLS_PLOT(channel.of(record(id: 'S1.gex.pca', adata: file('S1.gex.embeddings.h5ad'),
                                 embedding: null, embedding_key: 'obsm/X_pca',
                                 umap: file('S1.gex.embeddings.h5ad'), umap_key: 'obsm/X_umap_pca',
                                 memberships: [file('seacells/S1.gex.pca.membership.csv'),
                                               file('hmetacells/S1.gex.pca.membership.csv')],
                                 names: ['seacells', 'hmetacells'], output_prefix: null)))
```

## Input record

| Field | Type | Description |
|---|---|---|
| `id` | String | Item id, usually the embedding's (`<sample>.<assay>`); default output prefix |
| `adata` | Path | Base AnnData object (`.h5ad` or `.zarr`), staged under `input/` |
| `embedding` | Path? | Object holding the embedding, of the same cells (default: `adata`) |
| `embedding_key` | String? | Element key of the embedding (default `obsm/X_pca`) |
| `umap` | Path? | Object with a 2-D UMAP of the same cells; without it one is computed |
| `umap_key` | String? | Element key of the UMAP (default `obsm/X_umap`) |
| `memberships` | List<Path> | The methods' `barcode,metacell` tables (staged one per directory, so they may share a name) |
| `names` | List<String> | A name per membership, in the same order; it names the figure |
| `output_prefix` | String? | Output prefix (default `id`) |

## Output record

`record(id, plots)`: `<prefix>.<name>.metacells.png` per membership and, with more than one,
`<prefix>.compare.metacells.png` with a panel each.

## What is drawn

- **Cells:** small points, coloured by `--labels` when given (grey otherwise). Cells a method leaves unassigned
  are drawn too.
- **Metacells:** a larger point at the mean UMAP position of the metacell's cells, as SEACells' `plot_2D` draws
  them. Its size follows its cell count, and its colour is its cells' majority label (ties go to the first label
  in sort order, as `metacells/evaluate` reports them).
- **The layout:** without `umap`, a kNN graph and a UMAP of the embedding, seeded, computed once per task. Every
  membership of the task is drawn on that one layout.

## Options

`ext.args`: `--labels <obs column>` (a column the object lacks is skipped with a warning), `--n-neighbors`
(default 15), `--min-dist` (default 0.5), `--seed` (default 0), `--dpi` (default 150).

Container: the scanpy Wave image (CPU). Versions are emitted on the `versions` topic.
