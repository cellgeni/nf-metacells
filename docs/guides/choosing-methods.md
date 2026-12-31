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

| Method | Runs on | Size set by | Crosses labels | Sizes on PBMC10K: middle half (largest) | Time on PBMC10K | GPU |
|---|---|---|---|---|---|---|
| [SEACells](../methods/construction/seacells.md) | an embedding | a number of metacells | yes | 35–109 cells (233) | 5 min | the fit, from 100,000 cells under `auto` |
| [Hierarchical metacells](../methods/construction/hmetacells.md) | an embedding, within labels | a largest size | never | 47–75 (100) | under 1.5 min | the kNN graphs |
| [SuperCell](../methods/construction/supercell.md) | an embedding | a number of metacells | yes | 12–57 (1,377) | under 30 s | no |
| [MC2](../methods/construction/mc2.md) | gex counts | a size and a UMI target | yes | 39–63 (148); 10% of cells left out | 37 min | no |
| [EpiCarousel](../methods/construction/epicarousel.md) | atac counts | a number of metacells per chunk | yes | 23–89 (467) | 2.6 min | no |
| [LSMetacell](../methods/construction/lsmetacell.md) | gex counts, within labels | a target count | never | 68–75 (112) | 21 s | no |
| [MetaQ](../methods/construction/metaq.md) | gex or atac counts | a number of metacells | yes | 29–96 (392); atac: one of 2,477 | 1.5–2.2 h on 4 CPUs | the training, by default |

Sizes and times are at the defaults, one metacell per 75 cells, on the CPU, on the gex PCA or counts (EpiCarousel:
atac counts); [Construction methods](../methods/construction/index.md#on-pbmc10k) compares them.

- **SEACells** is the general method: no labels needed, metacells spread over all cell states, rare ones included,
  and every cell assigned. It is the default (`--methods seacells`). Its cost grows as cells³ at a fixed size:
  minutes at 10,000 cells, hours from 100,000.
- **Hierarchical metacells** fit annotated data, when metacells must not mix labels, as for differential expression
  between cell types, or when SEACells is too slow. Their quality depends on the labels: errors in them become errors
  in the metacells.
- **LSMetacell** also builds within labels, but evens out the metacells' total counts rather than their cell
  numbers, for profiles of equal depth. It never sees the embedding, so its metacells sit loosely in it.
- **SuperCell** and **EpiCarousel** are fast, but their sizes have a long tail: a few metacells of hundreds of cells
  where cells form a continuum. EpiCarousel works on ATAC counts in chunks, which bounds its memory.
- **MC2** works on gex counts with its own gene selection, and leaves out cells outside its UMI bounds and the
  outliers it finds.
- **MetaQ** wants a GPU: on the CPU it took hours on PBMC10K, and gave the least pure metacells there.
- **Several** (`--methods seacells,hmetacells,…`) give one partition each, scored and drawn side by side: a counts
  method's metacells are drawn in its dataset's first space.

## Sizes

`--metacell_size` (default 75) sets every method's granularity, in the method's own unit: $$n / 75$$ metacells for
$$n$$ cells (SEACells, SuperCell, MetaQ, and EpiCarousel per chunk), MC2's target size, and LSMetacell's target count
of 75 times a label's median library size. Hierarchical metacells take a bound instead: `--hmetacells_n_max` of 1.5
to 2 times the median size you want gives metacells near it, and `--hmetacells_n_min` reports the ones far below it.

- **Smaller metacells** (20–50 cells) keep rare and transitional states apart but sum fewer counts, so their profiles
  are noisier. Choose them for rare populations and trajectories.
- **Larger metacells** (75–150 cells) give smoother profiles for gene–gene correlation or regulatory networks, but can
  merge neighbouring states. Sparse data such as ATAC peaks needs them most: PBMC10K's ATAC metacells of about 60
  cells still have no reads in about 40% of the peaks.
- **A rule of thumb** from Bilous et al. (2024): at least ten times as many metacells as the cell types or states you
  expect, so each is covered by several.

## Building within labels

`--constrain_by <column>` names the obs column hierarchical metacells and LSMetacell are built within: cell types,
or cell types crossed with samples (a column you make, such as `celltype_donor`) when metacells should not pool
donors. A cell with no value in the column is left unassigned. The labels can come with the inputs, or through the
samplesheet's `metadata` CSV.

`--label_key` (default `celltype`) is separate: the column the figures are coloured by, the evaluation's purity is
measured against, and the aggregates carry by majority vote. Purity against `--constrain_by` is 1 by construction, so
for hierarchical metacells and LSMetacell set `--label_key` to another, finer column if you have one.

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
