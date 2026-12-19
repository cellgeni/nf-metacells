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
- **Metacells:** a larger point, sized by its cell count and coloured by its cells' majority label (ties go to the
  first label in sort order, as `metacells/evaluate` reports them). `--placement` puts it on the layout:
  - `mean` (default): the mean UMAP position of its cells, as SEACells' `plot_2D` draws them. A metacell whose
    cells lie in separate parts of the UMAP lands between them, away from every cell.
  - `knn`: the median UMAP position of the `--knn-k` (10) cells nearest its centroid in the embedding, as Kobak and
    Berens ([2019](https://doi.org/10.1038/s41467-019-13056-x)) position new cells on a t-SNE atlas.
  - `transform`: its centroid embedded by umap-learn's `transform`, started from the weighted mean position of its
    `--n-neighbors` nearest cells and optimised with the cells held in place. The UMAPs of nf-sc-embedding (scanpy's
    and rapids-singlecell's) embed a kNN graph and keep no model, so the script fits one on the embedding without
    layout epochs and gives it the UMAP's positions; `--n-neighbors`, `--min-dist` and `--seed` should be the
    UMAP's. It adds 1–2 minutes to a task (on REQ-85978: 2.5 min at 4,500 cells, most of it numba compiling
    umap-learn; 1 min at 15,600 cells once compiled), where `mean` and `knn` take seconds.

  A metacell's centroid is the mean of its cells' rows of the embedding: in a PCA, the projection of their mean
  profile.
- **The layout:** without `umap`, a kNN graph and a UMAP of the embedding, seeded, computed once per task. Every
  membership of the task is drawn on that one layout.

## Options

`ext.args`: `--labels <obs column>` (a column the object lacks is skipped with a warning), `--placement
mean|knn|transform` (default `mean`), `--knn-k` (default 10), `--n-neighbors` (default 15) and `--min-dist` (default
0.5) of the UMAP computed or transformed onto, `--seed` (default 0), `--dpi` (default 150).

Container: the scanpy Wave image (CPU). Versions are emitted on the `versions` topic.
