---
title: Large datasets
parent: Guides
nav_order: 5
---

# Large datasets
{: .no_toc }

What changes from about 100,000 cells: SEACells' time and memory, which grow faster than the cells, and the size of
the aggregates of ATAC data. The embeddings' own costs are in nf-sc-embedding's
[large data guide](https://cellgeni.github.io/nf-sc-embedding/guides/large-data/).

1. TOC
{:toc}

## SEACells

An iteration of the fit costs cells × metacells², so at a fixed metacell size it grows as cells³, and its memory as
cells × metacells (a dozen dense float64 matrices). Seconds per iteration of the `exact` fit at 75 cells per metacell,
16 CPU cores:

| Cells (metacells) | CPU | A100 / H100 | L40S | CPU memory |
|---|---|---|---|---|
| 55k (739) | 41–48 | | 7.9 | 4.6 GB |
| 115k (1,540) | 304–1,256 (390 on a quiet node) | 80 (A100) | 122 | 15 GB |
| 231k (3,080) | 2,120–3,212 | 223 (H100) | 611 | 54 GB |
| 346k (4,603) | 4,817–12,912 | 540 (H100) | 2,330 | 118 GB |

A fit takes 10 to 50 iterations (`--seacells_min_iter`, `--seacells_max_iter`), and real data often uses all 50. CPU
times vary up to 4× with the node's load; a GPU's do not. So:

- **Up to about 100,000 cells,** the CPU is fine: 1.5–3.5 hours at 100,000 cells on a quiet node.
- **From 100,000 cells,** `--engine auto` fits on a GPU: 20–45 minutes at 100,000 cells on an A100, hours where the
  CPU would take days. Use A100 or H100 GPUs (`--gpu_queue gpu`): the fit runs in float64, in which the L40S is slow.
- **Larger metacells** cut the cost by their size squared: 150 cells per metacell is a quarter of the time of 75.
- **Split the data** when it allows: SEACells per sample or per tissue (`split_by` in the samplesheet) costs the sum of
  the parts' cubes, far less than the whole's.

The pipeline sizes SEACells tasks from the cell count: 12 dense cells × metacells float64 matrices of memory (at least
8 GB) and time for `--seacells_max_iter` iterations three times over (at least 4 hours), so `-profile sanger` sends a
long CPU fit to the `long` or `basement` queue. `--seacells_fw incremental` is 5–8 times faster than `exact` but can
leave upstream SEACells' path at exact ties ([SEACells](../methods/construction/seacells.md#in-the-pipeline)).

## Hierarchical metacells

Each label's cells get their own kNN graph and hierarchy, so the cost follows the largest label, not the dataset. On
the CPU, scanpy searches a label's neighbours approximately above 4,096 cells; under `auto` the graphs are built on a
GPU, exactly.

## Aggregation

The sums stay sparse, so an aggregate costs about what the counts' non-zeros do. ATAC aggregates are the large ones:
summing makes most peaks non-zero in each metacell (60% on PBMC10K, against 8% in a cell), so a metacells × peaks
matrix is far denser than the cells'. At
739 metacells over 2.3 million genome bins, a dense array would be 14 GB; the sparse one holds only the bins each
metacell has reads in. `--aggregate_modalities membership` skips the other modality's aggregates when you do not need
them.

## Before you launch

- **Check the cell counts** in `index/datasets.csv` of an nf-sc-embedding run of the same samplesheet.
- **Test the settings on one sample** with `--engine cpu` before the whole dataset.
- **Keep the embeddings:** a later run with other method settings can start from `index/embeddings.csv`
  ([Starting from embeddings](from-embeddings.md)).
