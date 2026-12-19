---
title: Aggregation functions
parent: Aggregation
grand_parent: Methods
nav_order: 1
---

# Aggregation functions
{: .no_toc }

`--aggregate_funcs` says what to compute over each metacell's cells: the sum of the counts by default, and also their
mean, the number of cells with a non-zero count, and their variance. The first function fills `X` of the metacell
object and every further one a layer of its name, so `--aggregate_funcs sum,count_nonzero` gives the sums in `X` and
the detection counts in `layers['count_nonzero']`.

1. TOC
{:toc}

## At a glance

| Function | Metacell $$m$$, feature $$g$$ | Use |
|---|---|---|
| `sum` (default) | $$S_{mg} = \sum_{i \in C_m} X_{ig}$$ | pseudobulk counts: normalise, then analyse as cells |
| `mean` | $$S_{mg} / n_m$$ | expression per cell, comparable across metacell sizes |
| `count_nonzero` | $$\lvert \{ i \in C_m : X_{ig} \neq 0 \} \rvert$$ | detection: in how many of its cells a gene or peak is seen |
| `var` | $$\frac{1}{n_m - 1} \left( \sum_{i \in C_m} X_{ig}^2 - S_{mg}^2 / n_m \right)$$ | spread within the metacell, e.g. a dispersion check |

$$n_m = \lvert C_m \rvert$$ is the metacell's number of cells, written to `obs['n_cells']`.

## How it works

Every function is a product with the metacells × cells indicator matrix $$G$$ ($$G_{mi} = 1$$ when cell $$i$$ is in
metacell $$m$$), of the counts or of a function of them:

- `sum`: $$G X$$;
- `mean`: $$G X$$ with each row divided by $$n_m$$;
- `count_nonzero`: $$G \, \mathbb{1}[X \neq 0]$$, the counts' non-zero pattern;
- `var`: $$G (X \circ X)$$ and $$G X$$, combined as $$\mathrm{E}[x^2] - \mathrm{E}[x]^2$$ and scaled by
  $$n_m / (n_m - 1)$$, the sample variance with one degree of freedom, as scanpy computes it.

Each product keeps sparse counts sparse: a metacell row has a non-zero only for a feature some of its cells have.
The pipeline does not build a dense metacells × features array at any point.

**Precision.** The counts are cast to float32 when read, as everywhere in the pipeline, the products run in float64,
and the results are written in float32 (CSR without stored zeros when sparse). Float32 holds whole numbers exactly up
to $$2^{24} \approx 16.8$$ million, far above a gene's summed counts in a metacell.

**Edge cases.**

- A metacell of one cell has no sample variance: its `var` row is 0 rather than scanpy's NaN, which a sparse
  matrix cannot hold in its implicit entries.
- The CPU and the GPU (rapids-singlecell's `get.aggregate`) give scanpy's `get.aggregate` values.

## Carried annotation

`obs` of the metacell object has `n_cells` and the columns of `--aggregate_carry_obs` (default: `--constrain_by`
and `--label_key`), each by majority vote over the metacell's cells:

- missing values do not vote, and a metacell with no annotated cell gets a missing value;
- ties go to the first value in sort order, as pandas' `mode` returns;
- a column the object does not have is skipped and listed in `uns['nf_metacells']['aggregate']`, so one setting
  serves objects of every modality.

The vote says what most cells are, not that all are: the [evaluation](../evaluation/index.md)'s purity says how
mixed each metacell is.

## References

- Source: [`scanpy_aggregate.py`](https://github.com/cellgeni/nf-metacells/blob/main/modules/cellgeni/scanpy/aggregate/resources/usr/bin/scanpy_aggregate.py);
  scanpy [`get.aggregate`](https://scanpy.readthedocs.io/en/stable/generated/scanpy.get.aggregate.html).
