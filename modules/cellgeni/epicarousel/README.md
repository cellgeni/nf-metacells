# cellgeni/epicarousel

EpiCarousel metacells of scATAC-seq counts (Li et al. 2024). The cells are split into chunks. Each chunk gets its own
embedding: binarised counts, TF-IDF and PCA. Its UMAP connectivity graph is then cut by igraph's walktrap into
`int(cells / gamma)` metacells. The module makes EpiCarousel's own calls for each chunk, so it gives the package's
partition of each chunk: the tests compare the two on a fixture.

```nextflow
nextflow.enable.types = true
include { EPICAROUSEL } from 'cellgeni/epicarousel'

EPICAROUSEL(channel.of(record(id: 'S1.atac.counts.epicarousel', adata: file('S1.atac.h5ad'), counts_key: 'X',
                              output_prefix: null, meta: null)))
```

## Input record

| Field | Type | Description |
|---|---|---|
| `id` | String | Item id; default output prefix |
| `adata` | Path | AnnData object (`.h5ad` or `.zarr`) with the cell-by-peak counts, staged under `input/`; supplies the barcodes |
| `counts_key` | String? | Element key of the counts: `X`, `layers/<name>` or `raw/X` (default `X`) |
| `output_prefix` | String? | Output prefix (default `id`) |
| `meta` | Record? | Passed through unchanged; not read by the script, but a pipeline config can read it |

## Output record

`record(id, meta, membership, summary)`:

- `<prefix>.membership.csv`: `barcode,metacell`, one row per cell. Metacells are named `EpiCarousel-<n>`. With
  `--constrain-by`, a cell that has no group gets an empty metacell and stays unassigned.
- `<prefix>.epicarousel.json`: `n_cells`, `n_metacells`, `requested_metacells`, `unassigned`, `metacell_size`
  (min/median/max), `gamma`, `counts_key`, `constrain_by`, `chunk_size`, `chunks` (`n`, and min/max `cells` and
  `peaks`; `components`), `steps`, `min_cells_fraction`, `n_comps`, `n_neighbors`, `shuffle`, `seed`, `runtime_s`
  (the script's wall time), `peak_rss_mb` and tool versions.

## Options

`ext.args`: `--gamma <cells per metacell>` is **required**. Also:

- `--chunk-size` (default 10000): the most cells in a chunk;
- `--constrain-by <obs column>`: chunk each group of this column apart, so metacells never mix groups;
- `--steps` (default 4): the length of walktrap's random walks;
- `--min-cells-fraction` (default 0.01): keep the peaks open in at least this fraction of a chunk's cells;
- `--n-comps` (default 50): principal components of a chunk;
- `--n-neighbors` (default 15): neighbours of a cell in a chunk's graph;
- `--shuffle`: chunk the cells in a random order, seeded by `--seed` (default 0), instead of the object's order.

The module passes `--jobs ${task.cpus}`, so it processes that many chunks at once, in separate processes, each on
one thread.

## Behaviour worth knowing

- **Each chunk's partition is EpiCarousel's** for the same library versions and thread count. The module makes the
  same calls as EpiCarousel's `preprocess.py` and `identify_metacells.py`, through episcanpy's wrappers, with the
  same settings:
  1. counts binarised;
  2. scanpy's `filter_genes(min_cells=ceil(0.01 × cells))`;
  3. scikit-learn's `TfidfTransformer(smooth_idf=False, norm="l2")` with 1 taken off the idf;
  4. scanpy's ARPACK PCA (seed 0);
  5. scanpy's UMAP connectivities;
  6. igraph's weighted walktrap.
  
  Above 4,096 cells, scanpy finds the neighbours with pynndescent, seeded.
- **One thread per chunk.** Walktrap amplifies rounding differences into other partitions. Multithreaded BLAS
  rounds the PCA differently: on PBMC10K's first 10,000 ATAC cells, the partitions at 1 and 4 BLAS threads agree with
  an adjusted Rand index (ARI) of only 0.79, in EpiCarousel as in the module. Library versions matter just as much: the module on scanpy 1.12.5 and EpiCarousel on
  scanpy 1.9.8 agree with an ARI of 0.78. So each chunk runs on one BLAS and numba thread, and the partition does not
  depend on `task.cpus` or `--jobs`. It still depends on the image.
- **Metacells never cross chunks.** Cells of one state that fall into different chunks end up in different metacells,
  as in EpiCarousel.
- **Chunks are balanced.** EpiCarousel takes chunks of exactly `--chunk-size` cells and leaves the rest in a last
  chunk, which can hold a handful of cells. The module splits the cells into `ceil(cells / chunk size)` chunks of
  near-equal sizes instead. 25,000 cells give 8,334, 8,333 and 8,333, where EpiCarousel gives 10,000, 10,000 and
  5,000.
- **The number of metacells is truncated, not rounded**: `int(cells / gamma)` per chunk, at least 1.
- **Small chunks.** A chunk that asks for a single metacell becomes one, without a graph. Smaller chunks take fewer
  components, at most `cells − 1`. When a chunk's graph falls apart into more pieces than its metacells, the cut is
  made at the number of pieces, with a warning.
- **Counts are binarised before anything else,** so their size does not matter. EpiCarousel casts them to int8
  first, which wraps counts above 127, but its binarisation then hides that.
- **CPU only.** Walktrap has no GPU implementation. On one thread, a chunk of 10,000 PBMC10K cells (111,743 peaks)
  takes about two minutes; all 10,970 PBMC10K cells in three chunks take 97 s with three jobs.

Container: `community.wave.seqera.io/library/python_python-igraph_scanpy_anndata_pruned:f3ed81f62305813f`
([`docker/igraph`](https://github.com/cellgeni/nf-metacells/blob/main/docker/igraph/environment.yml)). Versions
of scanpy and igraph are emitted on the `versions` topic.

## References

- Li, Li, Sun et al. 2024, EpiCarousel: memory- and time-efficient identification of metacells for atlas-level
  single-cell chromatin accessibility data, *Bioinformatics* 40(4):btae191,
  [doi:10.1093/bioinformatics/btae191](https://doi.org/10.1093/bioinformatics/btae191).
- Pons & Latapy 2006, Computing communities in large networks using random walks, *Journal of Graph Algorithms and
  Applications* 10(2):191–218, [doi:10.7155/jgaa.00124](https://doi.org/10.7155/jgaa.00124).
