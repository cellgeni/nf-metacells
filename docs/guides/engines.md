---
title: GPU, engines and queues
parent: Guides
nav_order: 4
---

# GPU, engines and queues
{: .no_toc }

SEACells, hierarchical metacells and the aggregation run on CPU or GPU. The result is the same up to floating-point
rounding; what changes is the time, and on a shared farm the time a GPU job waits for a GPU.

1. TOC
{:toc}

## Choosing the engine

`--engine cpu|gpu|auto` (default `auto`) sets every GPU-capable step, nf-sc-embedding's included. A per-method
parameter overrides it:

| Step | Parameter | `auto` | CPU | GPU |
|---|---|---|---|---|
| SEACells | `--seacells_engine` | GPU from `--seacells_gpu_cells` | the module's Frank-Wolfe updates, numba | the same updates, CuPy, float64 |
| Hierarchical metacells | `--hmetacells_engine` | GPU | scanpy kNN graphs | rapids-singlecell kNN graphs (exact) |
| MetaQ | `--metaq_engine` | GPU | PyTorch on 4 threads (37 min at 10,849 cells) | PyTorch on CUDA 12.4 (1.6 min on an A100); a different partition from the CPU's |
| SuperCell, MC2, EpiCarousel, LSMetacell | none | CPU | igraph, metacells, scanpy, NumPy | |
| Aggregation | `--aggregate_engine` | CPU | SciPy sparse products | rapids-singlecell `get.aggregate` |
| Evaluation, figures, assembly | none | CPU | NumPy, scikit-learn, matplotlib | |

nf-sc-embedding's steps (PCA, LSI, UMAP, …) follow its own rules under `auto`: see its
[engines guide](https://cellgeni.github.io/nf-sc-embedding/guides/engines/).

## SEACells under `auto`

A SEACells iteration costs cells × metacells², so the GPU pays off only for large fits. `auto` sends a fit to the GPU
when it costs as much as `--seacells_gpu_cells` (100,000) cells at 75 per metacell: from 100,000 cells at the default
size, from fewer with smaller metacells (more of them), and from more with larger ones (about 160,000 at 150 cells per
metacell). Below that, a CPU fit is short enough that a GPU job's wait for a GPU would cost most of what it saves.
The GPU gives the CPU's partition: the kernel and the initial archetypes come from the CPU and the updates run in
float64 ([SEACells](../methods/construction/seacells.md#in-the-pipeline)). Fits with `--seacells_use_sparse` always
stay on the CPU: SEACells' legacy sparse backend has no GPU path, and `--seacells_engine gpu` with it is refused.

## On the Sanger farm

`-profile sanger` sends GPU tasks to `--gpu_queue` with an LSF GPU request:

| Parameter | Default | |
|---|---|---|
| `--gpu_queue` | `gpu` | `gpu` (A100 and H100 at `--gpu_gmem` 40000 or more), `tiger22-inference` or `cub22-inference` (L40S) |
| `--gpu_gmem` | 40000 | GPU memory in MB; 8,000 more on each retry. 40,000 or more keeps jobs off the V100s, which RAPIDS no longer supports |
| `--costcode` | | `s4690` for `tiger22-inference` and `cub22-inference`; the `gpu` queue refuses it |

- **Use `gpu` for SEACells.** Its fit runs in float64, in which the L40S is several times slower than an A100 or
  H100 (1.5× at 115,000 cells, 4× at 346,000).
- **Waiting:** a GPU job waited 12–52 minutes in the `gpu` queue in our tests; `tiger22-inference` forwards jobs to a
  remote cluster that can stay busy for hours. For small data, `--engine cpu` finishes first.
- **`--gpu_gmem` on the command line** is read as a string under `-profile sanger` until nf-sc-embedding casts it;
  set it in a config file instead (`params.gpu_gmem = 50000`).

Off the farm, a GPU task gets `accelerator = 1`; give your executor the GPU request it needs, as nf-sc-embedding's
`conf/sanger.config` does for LSF.
