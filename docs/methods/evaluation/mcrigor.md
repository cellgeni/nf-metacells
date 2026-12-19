---
title: mcRigor
parent: Evaluation
grand_parent: Methods
nav_order: 1
---

# mcRigor
{: .no_toc }

{: .planned }
Not in the pipeline yet. This page describes the method; it gains its parameters and its PBMC10K numbers when it
is implemented.

mcRigor checks each metacell of any method for heterogeneity: whether its cells look like samples of one state or a
mix of several. It flags the dubious metacells, and by comparing partitions at several sizes, or from several
methods, it picks the granularity and the method that leave the fewest dubious cells without averaging away too
much.

1. TOC
{:toc}

## At a glance

| Step | none yet |
|---|---|
| Input | one or more memberships; log-normalised counts of the 2,000 most variable genes |
| Tools | the R package [mcRigor](https://github.com/JSB-UCLA/mcRigor) |
| Output | a dubious flag per metacell; a score per partition, to choose a granularity or a method |

## How it works

1. **Divergence.** Within a homogeneous metacell, genes vary independently from cell to cell, so their correlation
   matrix is close to the identity. mcRigor measures each metacell's deviation from it, mcDiv: the Frobenius norm of
   its gene–gene correlation matrix minus the identity, normalised by the same for the metacell's values permuted
   within each gene.
2. **Null.** Permuting the counts within each cell (which keeps its library size) and then within each gene makes
   metacells with no structure; their mcDiv values give a null distribution for each metacell size.
3. **Test.** A metacell is dubious when its mcDiv is above the 95th percentile of the null for its size.
4. **Tuning.** For a series of partitions, a score balances the share of cells in dubious metacells against the
   share of zeros left in the metacells' profiles: larger metacells have fewer zeros but more dubious cells.

## References

- Liu & Li 2025, mcRigor: a statistical method to enhance the rigor of metacell partitioning in single-cell data
  analysis, *Nature Communications* 16:8602, [doi:10.1038/s41467-025-63626-5](https://doi.org/10.1038/s41467-025-63626-5).
