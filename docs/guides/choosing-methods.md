---
title: Choosing methods and sizes
parent: Guides
nav_order: 1
---

# Choosing methods and sizes
{: .no_toc }

Which method to run, how large to make the metacells, and how to tell from the outputs whether the choice was good.

1. TOC
{:toc}

## Methods

| | [SEACells](../methods/construction/seacells.md) | [Hierarchical metacells](../methods/construction/hmetacells.md) |
|---|---|---|
| Needs | an embedding | an embedding and a label column (`--constrain_by`) |
| Size set by | a number of metacells (`--metacell_size` cells each, or `--seacells_n_metacells`) | a largest size (`--hmetacells_n_max`) |
| Crosses labels | yes, if the cells are alike | never |
| Sizes | uneven: on PBMC10K, 20 to 154 cells for 80% of them at 75 per metacell | even: on PBMC10K, 46 to 79 cells for half of them under a bound of 100 |
| Cost | grows as cells³ at a fixed size: minutes at 10,000 cells, hours from 100,000 | seconds to minutes, per label |
| GPU | the fit, from 100,000 cells under `auto` | the kNN graphs |

- **SEACells** is the general method: no labels needed, metacells spread over all cell states, rare ones included,
  and every cell assigned. It is the default (`--methods seacells`).
- **Hierarchical metacells** fit annotated data, when metacells must not mix labels, as for differential expression
  between cell types, or when SEACells is too slow. Their quality depends on the labels: errors in them become errors
  in the metacells.
- **Both** (`--methods seacells,hmetacells`) cost little extra and give two partitions of each embedding, scored and
  drawn side by side.

## Sizes

`--metacell_size` (default 75) sets SEACells' granularity: $$n / 75$$ metacells for $$n$$ cells. Hierarchical
metacells take a bound instead: `--hmetacells_n_max` of 1.5 to 2 times the median size you want gives metacells near
it, and `--hmetacells_n_min` reports the ones far below it.

- **Smaller metacells** (20–50 cells) keep rare and transitional states apart but sum fewer counts, so their profiles
  are noisier. Choose them for rare populations and trajectories.
- **Larger metacells** (75–150 cells) give smoother profiles for gene–gene correlation or regulatory networks, but can
  merge neighbouring states. Sparse data such as ATAC peaks needs them most: PBMC10K's ATAC metacells of about 60
  cells still have no reads in about 40% of the peaks.
- **A rule of thumb** from Bilous et al. (2024): at least ten times as many metacells as the cell types or states you
  expect, so each is covered by several.

## Building within labels

`--constrain_by <column>` names the obs column hierarchical metacells are built within: cell types, or cell types
crossed with samples (a column you make, such as `celltype_donor`) when metacells should not pool donors. A cell with
no value in the column is left unassigned. The labels can come with the inputs, or through the samplesheet's
`metadata` CSV.

`--label_key` (default `celltype`) is separate: the column the figures are coloured by, the evaluation's purity is
measured against, and the aggregates carry by majority vote. Purity against `--constrain_by` is 1 by construction, so
for hierarchical metacells set `--label_key` to another, finer column if you have one.

## Reading the scores

`<dir>/metacells/<run>.<method>/*.evaluate.json` has the medians; `.evaluate.csv` has a row per metacell
([Evaluation](../methods/evaluation/index.md)). Compare methods on the same embedding:

- **Purity** close to 1 for nearly every metacell: low-purity metacells sum different cell types. Look at the lowest
  rows of the CSV, not just the median.
- **Sizes** close to the target, without a long tail: a few very large metacells usually hide a region the method
  could not split.
- **Compactness** lower and **separation** higher are better, but they trade off with size: compare at one
  granularity.
- **The figure:** metacells should cover every group of cells on the UMAP, rare ones included.

## References

- Bilous, Hérault, Gabriel et al. 2024, Building and analyzing metacells in single-cell genomics data, *Molecular
  Systems Biology* 20:744, [doi:10.1038/s44320-024-00045-6](https://doi.org/10.1038/s44320-024-00045-6).
