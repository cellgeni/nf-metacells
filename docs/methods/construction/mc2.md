---
title: MC2
parent: Metacell construction
grand_parent: Methods
nav_order: 5
---

# MC2 (Metacell-2)
{: .no_toc }

{: .planned }
Not in the pipeline yet. This page describes the method; it gains its parameters and its PBMC10K figure when it is
implemented.

Metacell-2 scales MetaCell's graph partition to millions of cells by divide and conquer: it partitions random piles
of cells, then re-piles the cells by the groups the first pass found and partitions again. It works from the counts
themselves, with its own gene selection and correlation graph, rather than from an embedding, and it sizes metacells
by their total UMIs rather than by their number of cells.

1. TOC
{:toc}

## At a glance

| Step | none yet |
|---|---|
| Input | UMI counts (gex); MC2 selects its own feature genes and needs no embedding |
| Tools | the Python package [metacells](https://github.com/tanaylab/metacells), on AnnData |
| Output | a membership, plus cells MC2 calls outliers (left unassigned) |

## How it works

1. **Piles.** Split the cells at random into piles of about 10,000.
2. **Partition each pile.** Select feature genes in the pile, build a balanced kNN graph from the correlations of
   the cells' feature-gene profiles, and cut it into metacells of a target total UMI count.
3. **Second pass.** Group the first pass's metacells into metagroups of similar ones, build new piles from them, and
   partition again, so cells of one state that the random piles separated end up together.
4. **Rare states and outliers.** Gene modules expressed in only a few cells are detected and their cells kept
   together; cells that still fit no metacell are called outliers and left out.

- **The graph is MC2's own:** an embedding computed by [nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding)
  would not be used, so in the pipeline MC2 would run on the counts of each dataset.

## References

- Ben-Kiki, Bercovich, Lifshitz et al. 2022, Metacell-2: a divide-and-conquer metacell algorithm for scalable
  scRNA-seq analysis, *Genome Biology* 23:100, [doi:10.1186/s13059-022-02667-1](https://doi.org/10.1186/s13059-022-02667-1).
- Baran, Bercovich, Sebe-Pedros et al. 2019, MetaCell: analysis of single-cell RNA-seq data using K-nn graph
  partitions, *Genome Biology* 20:206, [doi:10.1186/s13059-019-1812-2](https://doi.org/10.1186/s13059-019-1812-2).
