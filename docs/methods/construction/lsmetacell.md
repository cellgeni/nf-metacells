---
title: LSMetacell
parent: Metacell construction
grand_parent: Methods
nav_order: 8
---

# LSMetacell
{: .no_toc }

{: .planned }
Not in the pipeline yet. This page describes the method; it gains its parameters and its PBMC10K figure when it is
implemented.

LSMetacell (library size-stabilised metacells) builds metacells of nearly equal total counts within an annotated
cell type, for gene co-expression networks such as WGCNA. Correlations between metacells are biased when some
metacells hold many more counts than others; equal library sizes remove that bias.

1. TOC
{:toc}

## At a glance

| Step | none yet |
|---|---|
| Input | counts and cell-type labels (it runs within each label, optionally within each donor), with a similarity matrix of the cells |
| Tools | the R package [lsmetacell](https://github.com/SofiaTianjiaoZhang/lsmetacell) |
| Output | a membership, metacells within labels |

## How it works

Within one cell type, with $$\mu_L$$ the library size each metacell aims at:

1. **Seed** a metacell with the unassigned cell of the smallest library.
2. **Grow** it: draw a candidate cell with a probability proportional to its mean similarity to the metacell's cells
   (Pearson correlation by default), and add it only if that brings the metacell's total count closer to
   $$\mu_L$$.
3. Start the next metacell from the next seed. The metacells' counts are summed, then normalised.

- **Within labels,** like [hierarchical metacells](hmetacells.md), so it needs `--constrain_by`.
- **Cost:** the similarity matrix makes it quadratic in the cells of a label.

## References

- Zhang & Zhu 2025, Library size-stabilized metacells construction enhances co-expression network analysis in
  single-cell data, *PLoS Computational Biology* 21:e1013697,
  [doi:10.1371/journal.pcbi.1013697](https://doi.org/10.1371/journal.pcbi.1013697).
