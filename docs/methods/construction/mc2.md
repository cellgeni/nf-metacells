---
title: MC2
parent: Metacell construction
grand_parent: Methods
nav_order: 5
---

# MC2 (Metacell-2)
{: .no_toc }

Metacell-2 scales MetaCell's graph partition to millions of cells by divide and conquer: it partitions random piles
of cells, then re-piles the cells by the groups the first pass found and partitions again. It works from the counts
themselves, with its own gene selection and correlation graph, rather than from an embedding, and it sizes
metacells by their total UMIs as well as by their number of cells. Cells that fit no metacell are called outliers
and left out.

1. TOC
{:toc}

## At a glance

| Step | Metacell construction, `--methods mc2` |
|---|---|
| Input | a dataset's UMI counts (gex); MC2 selects its own feature genes and needs no embedding |
| CPU | the Python package [metacells](https://github.com/tanaylab/metacells) 0.9.5, whose C++ extension needs AVX2 |
| GPU | none |
| Output | `metacells/gex_counts.mc2/<dataset>.gex_counts.membership.csv` (metacells named `M<n>`; excluded and outlier cells unassigned), `<dataset>.gex_counts.mc2.json` (sizes, excluded cells, outliers, gene counts) |
| Deterministic | yes, given the seed, on any CPU |

## How it works

The module follows the metacells vignette, on the counts of one dataset.

1. **Clean the data.** Exclude genes by name (`XIST`, `MALAT1`, `NEAT1` and the mitochondrial `MT-.*`), genes with
   no UMIs, and "bursty lonely" genes, whose variance far exceeds their mean but which correlate with no other
   gene. Then exclude cells
   with fewer than 800 or more than 20,000 UMIs, or with more than a quarter of their UMIs in excluded genes.
2. **Lateral and noisy genes.** Lateral genes are never selected as features, so they cannot pull cells together,
   but cells in a metacell must still agree on them. By default they are the cell-cycle genes of Tirosh et al. and
   the ribosomal `RP[LS].*`. Noisy genes get more leeway in step 6 (none by default).
3. **Rare gene modules.** Genes expressed in at most 0.1% of the cells, but strongly there (7 UMIs or more in some
   cell), are clustered into modules by their correlation.
   The cells expressing a module are partitioned on their own, so random piles do not scatter a rare state.
4. **Piles.** The rest of the cells are split at random into piles big enough for about 100 metacells: the larger
   of 100 times the target cells per metacell and 100 times the cells that reach the UMI target at the mean depth,
   kept between 8,000 and 24,000 cells. Data that fits in one pile is partitioned directly.
5. **Partition a pile.** Downsample the cells to a common total and select feature genes by their relative variance
   (lateral genes never). Correlate the cells' $$\log_2$$ feature profiles, with $$1/7$$ UMI added, and keep a
   balanced kNN graph: an edge only where each cell ranks the other among its nearest, with in- and out-degrees
   bounded. Cut the graph into communities that maximise the chance that a random step along an edge stays inside
   its community, relative to chance. A community that reaches twice the target cells or twice the target UMIs is
   split; one at or below half of both, or under 12 cells, is dissolved into its neighbours.
6. **Outliers.** Within each metacell, sort the cells by each gene's expression: a gap of 3 (in $$\log_2$$, so
   8-fold; 5 for noisy genes) between a few cells and the rest makes those few deviants. Deviants and the cells of
   dissolved metacells are partitioned again with the other piles' outliers, recursively; what still fits nowhere is
   an outlier.
7. **Second pass.** The first pass's metacells are grouped into metagroups of similar ones, the cells re-piled by
   metagroup, and steps 5 and 6 run again: cells of one state that random piles separated now share a pile. Its
   metacells are the result.

- **Two size targets.** `--metacell_size` (cells) and `--mc2_target_umis` (UMIs, 160,000 by default) bound a
  metacell together: at 2,000 to 4,000 UMIs per cell the UMI target binds first, at 40 to 80 cells.
- **The UMI floor is for whole cells.** The vignette's 800 UMIs suit cells; nuclei (multiome gex) and small cells
  such as naive T cells often have fewer, and are then left unassigned.
- **The graph is MC2's own.** An embedding computed by [nf-sc-embedding](https://github.com/cellgeni/nf-sc-embedding)
  would not be used, so in the pipeline MC2 runs once per dataset, on its counts.
- **Lateral genes are dataset-specific.** MC2's authors find them by correlation with known cell-cycle, stress and
  other "lateral" genes and iterate; the built-in list is a start that covers the cell cycle and ribosome only.

## In the pipeline

| Parameter | Default | |
|---|---|---|
| `metacell_size` | 75 | target cells per metacell |
| `mc2_target_umis` | 160000 | target total UMIs per metacell |
| `mc2_min_cell_umis`, `mc2_max_cell_umis` | 800, 20000 | cells with fewer or more UMIs are excluded and left unassigned; lower the floor for nuclei |
| `seed` | 0 | the piles, downsampling and partitions |

MC2 runs once per gex dataset of `--membership_modality`, on its counts object (`--gex_counts_key`), under the run
`gex_counts` (`metacells/gex_counts.mc2/`). Its metacells are measured and drawn in the dataset's first embedding, its
first run in `runs.csv` (the gex PCA by default). The module takes files of lateral, noisy and excluded genes; the
pipeline uses its default lists. Where the module differs from the vignette:

- **Default gene lists.** The vignette's lateral and noisy genes come from its bone-marrow data, found by iterating.
  The module's default lateral genes are the cell cycle (97 genes of Tirosh et al. 2016, three of them under both
  their old and current symbols) and the ribosomal pattern, and it marks no noisy genes. Its options take a file of
  either.
- **Gene symbols.** The lists match `var/gene_symbols` when the counts have that column (nf-sc-embedding writes it
  for 10x input, whose var names are Ensembl ids), and the var names otherwise.
- **Seed 0 is reproducible.** MC2 reads `random_seed` 0 as "not reproducible" and then sums its correlations in
  parallel, in any order. The module passes seed + 1, so every seed gives one partition.
- **One partition on every CPU.** numpy's AVX-512 kernels round differently from its AVX2 ones, and MC2's partition
  follows: on PBMC10K the farm's Intel Xeons gave 173 metacells and its AMD EPYCs 176 (ARI 0.29). The module keeps
  numpy on its AVX2 kernels (`NPY_DISABLE_CPU_FEATURES`), so both give the same partition.
- **Memory.** MC2 sizes its parallel piles to the machine's memory; the module bounds them by the task's.

## On PBMC10K

MC2 at the defaults on the gex counts, measured and drawn on the gex PCA.

{% include pbmc10k.md run="pca" methods="mc2" %}

MC2 left 1,078 cells (10%) unassigned. It excludes 1,061 before grouping: 974 with fewer than 800 UMIs (835 of them
naive helper T cells), 12 with more than 20,000, and 75 that lose too much to the excluded genes (mitochondrial, MALAT1,
NEAT1, XIST); 17 more are outliers it places in no metacell. Rare types lose most: 21 of the 39 plasma cells and 12 of
the 28 HSC/MPP cells are unassigned. The 9,771 cells it kept make 176 metacells, half of them of 39 to 63 cells around a
median of 49, none above 148; among the types with several metacells, from a median of 42 cells for naive helper T cells
to 116 for memory B cells. The median purity is 0.84; 7 of the 11 metacells below 0.5 are mostly naive helper T cells.
MC2 groups cells on its own genes, not on the PCA, so its metacells sit less tightly in the PCA than SEACells'
(compactness 0.35 against 0.32), and fewer of their dots fall on one of their own cells in the figure (17% against 59%).
It took 37 minutes on 8 CPUs, with 6.5 GB of peak memory: the slowest method here after MetaQ on the CPU.

## References

- Ben-Kiki, Bercovich, Lifshitz et al. 2022, Metacell-2: a divide-and-conquer metacell algorithm for scalable
  scRNA-seq analysis, *Genome Biology* 23:100, [doi:10.1186/s13059-022-02667-1](https://doi.org/10.1186/s13059-022-02667-1).
- Baran, Bercovich, Sebe-Pedros et al. 2019, MetaCell: analysis of single-cell RNA-seq data using K-nn graph
  partitions, *Genome Biology* 20:206, [doi:10.1186/s13059-019-1812-2](https://doi.org/10.1186/s13059-019-1812-2).
- Tirosh, Izar, Prakadan et al. 2016, Dissecting the multicellular ecosystem of metastatic melanoma by single-cell
  RNA-seq, *Science* 352:189, [doi:10.1126/science.aad0501](https://doi.org/10.1126/science.aad0501).
- Source: [`mc2_membership.py`](https://github.com/cellgeni/nf-metacells/blob/main/modules/cellgeni/mc2/resources/usr/bin/mc2_membership.py);
  [metacells](https://github.com/tanaylab/metacells).
