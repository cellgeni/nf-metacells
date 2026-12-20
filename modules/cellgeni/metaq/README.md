# cellgeni/metaq

MetaQ metacells from raw counts. MetaQ (Li et al. 2025) trains a quantised autoencoder on the counts: each cell's
code is replaced by its nearest codebook entry, which must reconstruct the cell's counts, so the entries become
metacells. The module trains on one modality (RNA or ATAC) on the CPU or, when the task has an accelerator, on CUDA.

```nextflow
nextflow.enable.types = true
include { METAQ } from 'cellgeni/metaq'

METAQ(channel.of(record(id: 'S1.gex.counts.metaq', adata: file('S1.gex.h5ad'), counts_key: 'X',
                        output_prefix: null, meta: null)))
```

## Input record

| Field | Type | Description |
|---|---|---|
| `id` | String | Item id; default output prefix |
| `adata` | Path | AnnData object (`.h5ad` or `.zarr`) holding the raw counts, staged under `input/`; supplies the barcodes |
| `counts_key` | String? | Element key of the raw counts: `X`, `raw/X` or `layers/<name>` (default `X`) |
| `output_prefix` | String? | Output prefix (default `id`) |
| `meta` | Record? | Passed through unchanged; not read by the script, but a pipeline config can route on it (the modality for `--data-type`, a cell count for the engine) |

## Output record

`record(id, meta, membership, summary)`:

- `<prefix>.membership.csv` — `barcode,metacell`, one row per cell in the input's order. Metacells are named
  `MetaQ-<entry>` after their codebook entry; every cell has one, so none is unassigned.
- `<prefix>.metaq.json` — `n_cells`, `n_metacells` (entries with cells), `requested_metacells` (codebook entries),
  `metacell_size` (min/median/max), `data_type`, `counts_key`, `n_features` (features into the model), `epochs`,
  `early_stopped`, `train_seconds`, the final training losses (`loss_rec_q`, `loss_codebook_train`), MetaQ's
  inference metrics (`rec_q_percent`, `delta_confidence`, `codebook_loss`), `batch_size`, `gpu`, `device`, `seed`,
  `runtime_s`, `peak_rss_mb`, `peak_gpu_mb` and versions.

## Options

- `ext.args`: `--data-type RNA|ATAC` (default `RNA`); `--metacell-size` (cells per metacell, default 75) or
  `--n-metacells`; MetaQ's `--train-epoch` (300), `--batch-size` (512) and `--converge-threshold` (10); `--num-workers`
  (0) and `--seed` (0).
- GPU: give the task an accelerator (`accelerator = 1`; on LSF also request the GPU, e.g. with clusterOptions). The
  GPU image has PyTorch 2.6.0 built for CUDA 12.4, which the Sanger farm's driver 550 runs.

## Behaviour worth knowing

- **MetaQ's code is vendored, unchanged.** `model.py`, `engine.py`, `data_utils.py` and `streaming_data.py` are
  MetaQ's at commit 9289d5d (MIT, `METAQ_LICENSE`) below a two-line header; the Python tests check them against
  upstream's hashes. The driver, `metaq_membership.py`, replaces upstream's command line (`MetaQ.py`), whose
  `AnnData(dtype=)` call fails under anndata 0.13, and whose PyPI release (MetaQ-sc 1.0.6) pins PyTorch
  2.1.1, which has no Python 3.12 wheels.
- **Upstream's partition, on the CPU.** The driver seeds, preprocesses, batches and trains as `MetaQ.py` does for one
  modality with the default random codebook, so a seeded CPU run gives upstream's partition (on PBMC10K at 8
  threads, adjusted Rand index 1).
- **Partitions depend on the device and the threads.** The thread count (`task.cpus`) changes the order of sums: on
  PBMC10K, 4 and 8 threads gave different partitions (adjusted Rand index 0.08). A GPU run draws from CUDA's random
  streams and gives yet another partition; two runs on one A100 gave the same one.
- **Preprocessing is MetaQ's.** Library-size normalisation and log1p, then for RNA the 3,000 most variable genes when
  there are more than 5,000 (all genes otherwise), for ATAC the 30,000 most variable peaks, then scaling. The model
  sees those features densely: memory grows with cells × features (about 1.2 GB per 100,000 cells for RNA, 12 GB for
  ATAC, per copy).
- **At least two metacells, at most one batch of all the cells.** MetaQ's assignment confidence compares a cell's two
  nearest entries, so the codebook has at least 2. Upstream drops incomplete mini-batches and so cannot train on fewer
  cells than a batch (512): the driver shrinks the batch to the number of cells.
- **Entries can stay empty.** MetaQ revives rarely used entries during training, but some can end without cells:
  `n_metacells` can be below `requested_metacells`.
- **Not yet:** MetaQ's paired mode (RNA + ATAC of the same cells into one membership), its k-means and geometric
  codebook initialisations, and its out-of-core Zarr path.

Containers: `community.wave.seqera.io/library/python_pytorch_einops_scanpy_pruned:6e339df6fb0b923f` (CPU),
`quay.io/cellgeni/metaq:9289d5d-gpu` (GPU). Versions are emitted on the `versions` topic: MetaQ's vendored commit
and PyTorch.
