---
title: LSMetacell
parent: Metacell construction
grand_parent: Methods
nav_order: 8
---

# LSMetacell
{: .no_toc }

LSMetacell (library size-stabilised metacells) builds metacells of nearly equal total counts within an annotated
cell type, for gene co-expression networks such as WGCNA. Correlations between metacells are biased when some
metacells hold many more counts than others; equal library sizes remove that bias. Each metacell grows from a seed
cell by drawing transcriptionally similar cells at random, and keeps a cell only if it brings the metacell's total
count closer to a common target.

1. TOC
{:toc}

## At a glance

| Step | Metacell construction, `--methods lsmetacell` |
|---|---|
| Input | the dataset's counts and an obs column to build within, `--constrain_by` (required); no embedding |
| CPU | NumPy, with scanpy for the normalisation and each group's highly variable genes; written from the paper's algorithm |
| GPU | none: the growth is one draw at a time |
| Output | `metacells/gex_counts.lsmetacell/<dataset>.gex_counts.membership.csv` (metacells named `<group>_<n>`; cells with no group unassigned), `<dataset>.gex_counts.lsmetacell.json` (sizes, library sizes, runtime, memory) |
| Deterministic | yes, given the seed |

## How it works

Within one group $$G$$ of `--constrain_by` (a cell type, or a cell type within a donor), let $$\ell_i$$ be cell
$$i$$'s library size (its total count) and $$s$$ the metacell size. The target library size of a metacell is

$$\mu_L = s \cdot \operatorname{median}_{i \in G} \ell_i ,$$

so a metacell holds about $$s$$ cells of median depth. Cells are compared by the Pearson correlation $$r_{ij}$$ of
their log-normalised expression, $$\log(1 + 10^4\, x_{ig} / \ell_i)$$, over the group's 2,000 most variable genes
(scanpy's `seurat` flavour, chosen within the group); a negative correlation counts as no affinity,
$$w_{ij} = \max(r_{ij}, 0)$$. Starting with every cell of $$G$$ unassigned, the set $$U$$:

1. **Seed** a metacell $$M$$ with the unassigned cell of the smallest library, and let $$S = \ell_{\text{seed}}$$.
2. **Grow** it while $$S < \mu_L$$. The cells that would bring the total closer to the target (or leave it as close),
   $$\lvert S + \ell_j - \mu_L \rvert \le \lvert S - \mu_L \rvert$$, are those with $$\ell_j \le 2(\mu_L - S)$$. Draw
   one of them, $$j$$, with probability proportional to its mean affinity to the metacell,

   $$p_j \propto \frac{1}{\lvert M \rvert} \sum_{i \in M} w_{ij} ,$$

   (uniformly when none has any), add it to $$M$$ and $$S \mathrel{+}= \ell_j$$. Stop when $$S \ge \mu_L$$ or no
   such cell is left.
3. **Next seed,** until every cell of $$G$$ is in a metacell.

Seeding from the smallest libraries lets shallow cells gather into full metacells first; deeper cells, left for
later, need fewer companions. A cell whose library alone reaches $$\mu_L$$ is a metacell of its own. The last
metacell of a group takes the cells left over and usually falls short of the target, as does a group whose cells
hold less than one target in all: these few metacells, one or so per group, set most of the spread of library sizes.

- **Within labels,** like [hierarchical metacells](hmetacells.md): the method assumes a transcriptionally
  homogeneous group, so it needs `--constrain_by`. The paper recommends building within each donor as well.
- **Sizes are set in counts, not cells.** A metacell holds fewer deep cells or more shallow ones. The target follows
  each group's median depth, so metacells are equalised within a group rather than across groups.
- **Cost:** the similarity matrix of a group is dense, so memory and time are quadratic in the group's size: 4 bytes
  per pair of cells, 1.6 GB for 20,000 cells, the default bound.
- **Cells without a group** (a missing `--constrain_by` value) are left unassigned.

## In the pipeline

LSMetacell runs once per gex dataset of `--membership_modality`, on its counts object (`--gex_counts_key`), under
the run `gex_counts` (`metacells/gex_counts.lsmetacell/`). Its metacells are measured and drawn in the dataset's first
embedding, its first run in `runs.csv` (the gex PCA by default).

| Parameter | Default | |
|---|---|---|
| `constrain_by` | | obs column whose groups metacells are built within; required |
| `metacell_size` | 75 | the target library size, in median library sizes of the group: about 75 cells of median depth |
| `lsmetacell_n_top_genes` | 2000 | highly variable genes of each group the correlations use; 0 for every gene with counts in the group |
| `lsmetacell_max_group` | 20000 | largest group; a larger one stops the run with a message, as its similarity matrix would not fit |
| `seed` | 0 | the draws; each group has its own generator, so its metacells do not depend on the other groups |

The module is written from the paper's Algorithm 1, not translated from the authors' R package, whose repository
has no licence file. Where they differ:

- **The draw, without rejections.** The paper draws a candidate from every unassigned cell and rejects one that
  would take the total farther from $$\mu_L$$; the module draws among the cells that would be kept, which gives the
  same distribution and stops where the paper says to, once no suitable cell remains. The R package instead adds
  the drawn cell whatever its library and stops at the first that crosses $$\mu_L$$, dropping it if it overshoots
  more than the total fell short, so more of its metacells stop short of the target. On PBMC10K's labels at 20
  cells per metacell, a quarter of the R package's metacells hold less than 0.98 of the target, against 1.00 for
  the module's; the module makes 561 metacells and the R package 568, of the same numbers of cells. At 75 cells per
  metacell both make 157, and the quartiles of their library sizes agree to 1%.
- **The similarity.** The R package correlates $$\log_2(x + 10^{-5})$$ over every gene, so zeros dominate the
  correlations of sparse cells; the module correlates the log-normalised expression of the group's highly variable
  genes, as the paper's preprocessing does.
- **Negative correlations.** The R package replaces them with a tiny positive value; the module treats them as no
  affinity, and draws uniformly when no candidate has any.
- **Every cell is kept.** The R package drops cells with a library above 1.5 times a metacell's; at the default size
  these are rare. The module keeps them, as the paper does, each a metacell of its own, counted in the summary
  (`singletons`).
- **The target.** The R package derives $$\mu_L$$ from a number of metacells shared out between groups in proportion
  to their total counts, one target for every group; the module sets it from `--metacell_size` and each group's
  median depth.

The JSON summary records each metacell's total count against its group's target (`library_to_target`, with its
coefficient of variation, the stability the method aims at), the number of single-cell metacells, and the run's
time and peak memory.

## On PBMC10K

LSMetacell within the CellTypist labels at the defaults, on the gex counts, measured and drawn on the gex PCA.

{% include pbmc10k.md run="pca" methods="lsmetacell" %}

LSMetacell builds within the 16 CellTypist labels, so purity is 1 by construction, and its metacells are the most even
of all the methods here: half hold 68 to 75 cells and 80% 61 to 78, around a median of 72. Each metacell takes cells
while they bring its total count closer to its target, 75 times its label's median library size, and lands on it: the
median metacell's count is 1.00 times its target (coefficient of variation 0.19). The smallest, 3 cells, is what a label
has left at the end. Labels whose cells together hold less than one target make one metacell each: the 28 HSC/MPP, 39
plasma and 49 pDC cells. It took 21 seconds. Candidates are drawn by their Pearson similarity on 2,000 highly variable
genes, not by distance in the PCA, so a metacell's cells come from across its label: in the PCA, LSMetacell's metacells
are the loosest here (compactness 0.48, against 0.33 for hierarchical metacells within the same labels), and only 8% of
their dots fall on one of their own cells in the figure.

## References

- Zhang & Zhu 2025, Library size-stabilized metacells construction enhances co-expression network analysis in
  single-cell data, *PLoS Computational Biology* 21(11):e1013697,
  [doi:10.1371/journal.pcbi.1013697](https://doi.org/10.1371/journal.pcbi.1013697).
- Langfelder & Horvath 2008, WGCNA: an R package for weighted correlation network analysis, *BMC Bioinformatics*
  9:559, [doi:10.1186/1471-2105-9-559](https://doi.org/10.1186/1471-2105-9-559).
- Satija, Farrell, Gennert et al. 2015, Spatial reconstruction of single-cell gene expression data, *Nature
  Biotechnology* 33:495, [doi:10.1038/nbt.3192](https://doi.org/10.1038/nbt.3192) (the `seurat` selection of
  highly variable genes).
- Wolf, Angerer & Theis 2018, SCANPY: large-scale single-cell gene expression data analysis, *Genome Biology* 19:15,
  [doi:10.1186/s13059-017-1382-0](https://doi.org/10.1186/s13059-017-1382-0).
- Source: [`lsmetacell_membership.py`](https://github.com/cellgeni/nf-metacells/blob/main/modules/cellgeni/lsmetacell/resources/usr/bin/lsmetacell_membership.py);
  the authors' R package, [lsmetacell](https://github.com/SofiaTianjiaoZhang/lsmetacell).
