# cellgeni/supercell

SuperCell metacells of a precomputed embedding (Bilous et al. 2022). An exact kNN graph of the embedding is cut by
igraph's walktrap into `round(cells / gamma)` metacells. The module follows the R package SuperCell's
`SCimplify_from_embedding` step for step, and gives its partition: the tests compare the two on fixtures.

```nextflow
nextflow.enable.types = true
include { SUPERCELL } from 'cellgeni/supercell'

SUPERCELL(channel.of(record(id: 'S1.gex.pca', adata: file('S1.gex.embeddings.h5ad'), embedding: null,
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
| `meta` | Record? | Passed through unchanged; not read by the script, but a pipeline config can read it |

## Output record

`record(id, meta, membership, summary)`:

- `<prefix>.membership.csv`: `barcode,metacell`, one row per cell, every cell in a metacell named
  `SuperCell-<n>`.
- `<prefix>.supercell.json`: `n_cells`, `n_metacells`, `requested_metacells`, `unassigned`, `metacell_size`
  (min/median/max), `gamma`, `k`, `steps`, `n_dims`, `embedding_key`, `approx`, `approx_n`, `sampled_cells`,
  `graph` (`edges`, `components`), `seed`, `runtime_s` (the script's wall time), `peak_rss_mb` and tool versions.

## Options

`ext.args`: `--gamma <cells per metacell>` is **required**. Also:

- `--k` (default 5): neighbours per cell, the cell itself included, as SuperCell's `k.knn`;
- `--steps` (default 4): the length of walktrap's random walks;
- `--n-dims`: use the first n columns of the embedding (default: all; SuperCell's own pipeline uses 10 PCs);
- `--approx-n` (default 0, never): above this many cells, SuperCell's approximation (below);
- `--seed` (default 0): the approximation's sample.

## Behaviour worth knowing

- **The partition is SuperCell's.** The graph joins each cell to its `k - 1` nearest other cells (an exact search,
  as `RANN::nn2`), undirected, unweighted, without loops or repeated edges; walktrap and the cut are igraph's, the
  library the R package calls. Cells keep the object's order, which walktrap's ties depend on.
- **The cut fixes the number of metacells, not their sizes,** which follow the dendrogram: walktrap merges by
  random-walk distance, not by size.
- **More components than metacells:** when the kNN graph falls apart into more pieces than `round(cells / gamma)`,
  no cut can join them, so the module cuts at the number of components and logs a warning.
- **The approximation** (SuperCell's `do.approx`): walktrap runs on a seeded sample of `--approx-n` cells (at
  least as many as metacells) and is cut into `round(cells / gamma)` metacells over all the cells; every other cell
  joins the metacell whose centroid in the embedding is nearest. The sample comes from NumPy, not R, so it is not
  the R package's sample.
- **CPU only.** Walktrap has no GPU implementation; the kNN search uses `OMP_NUM_THREADS` threads, walktrap one.

Container: `community.wave.seqera.io/library/python_python-igraph_anndata_pandas_pruned:a71d574c6420826e`
([`docker/igraph`](https://github.com/cellgeni/nf-metacells/blob/main/docker/igraph/environment.yml)). Versions
are emitted on the `versions` topic.

## References

- Bilous, Tran, Cianciaruso et al. 2022, Metacells untangle large and complex single-cell transcriptome networks,
  *BMC Bioinformatics* 23:336, [doi:10.1186/s12859-022-04861-1](https://doi.org/10.1186/s12859-022-04861-1).
- Pons & Latapy 2006, Computing communities in large networks using random walks, *Journal of Graph Algorithms and
  Applications* 10(2):191–218, [doi:10.7155/jgaa.00124](https://doi.org/10.7155/jgaa.00124).
