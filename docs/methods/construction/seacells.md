---
title: SEACells
parent: Metacell construction
grand_parent: Methods
nav_order: 1
---

# SEACells
{: .no_toc }

SEACells (single-cell aggregation of cell states) finds metacells by kernel archetypal analysis. It builds an adaptive
Gaussian kernel on the cells' kNN graph and looks for $$k$$ archetypes: weighted averages of a few cells each, such
that every cell is close to a weighted average of the archetypes. A cell's metacell is the archetype it leans on
most. The adaptive kernel evens out the density of the data, so archetypes spread over the cell states rather than
crowd where cells are many: abundant, uniform populations get larger metacells, rare and transitional states small
ones of their own, and continuous states are tiled as well as discrete ones.

1. TOC
{:toc}

## At a glance

| Step | Metacell construction, `--methods seacells` (the default) |
|---|---|
| Input | an embedding: the gex PCA, the atac LSI or any other of nf-sc-embedding's runs; `--membership_modality` picks the modality |
| CPU | SEACells (commit a1173c8) with the module's exact Frank-Wolfe updates, numba |
| GPU | the same updates on CuPy in float64; the kernel and the initial archetypes stay on the CPU |
| Output | `metacells/<run>.seacells/<space>.membership.csv` (`barcode,metacell`), `<space>.seacells.json` (convergence, sizes, timings) |
| Deterministic | yes, given the seed; the CPU and the GPU give the same partition |

## How it works

Let $$x_1, \dots, x_n$$ be the cells' coordinates in the embedding and $$k$$ the number of metacells.

1. **Kernel.** Find each cell's 15 nearest neighbours and take as its bandwidth $$\sigma_i$$ the distance to the
   7th of them, so the bandwidth is small where cells are dense. Symmetrise the graph (an edge if either cell has the
   other among its neighbours, plus each cell itself) and weigh each edge by an adaptive Gaussian:

   $$M_{ij} = \exp\!\left(-\frac{\lVert x_i - x_j \rVert^2}{\sigma_i \sigma_j}\right)$$

   Each column of $$M$$ describes a cell by its similarities to the others. SEACells works with the Gram matrix
   $$K = M M^\top$$.
2. **Archetypal analysis.** Find an archetype matrix $$B$$ ($$n \times k$$) and an assignment matrix $$A$$
   ($$k \times n$$), each column a set of non-negative weights summing to one, that minimise the residual sum of
   squares

   $$\mathrm{RSS}(A, B) = \lVert M - M B A \rVert_F^2 .$$

   Column $$j$$ of $$MB$$ is archetype $$j$$, a convex combination of cells; column $$i$$ of $$MBA$$ rebuilds cell
   $$i$$ as a convex combination of archetypes. The archetypes settle on the edges of the data in kernel space,
   which is what lets $$k$$ of them cover every cell state.
3. **Initial archetypes.** $$k$$ cells spread over the data: Palantir's max-min sampling of waypoints in the first
   10 diffusion components of the embedding (`--seacells_n_waypoint_eigs`), topped up by a greedy column-subset
   selection on the kernel when the waypoints are too few. $$A$$ starts random and is fitted once to the initial
   $$B$$.
4. **Alternating Frank-Wolfe updates.** Each iteration updates $$B$$ with $$A$$ fixed, then $$A$$ with $$B$$ fixed,
   each by 50 Frank-Wolfe steps. A step computes the gradient,

   $$\nabla_A = 2\,(B^\top K B\,A - B^\top K), \qquad \nabla_B = 2\,(K B\,A A^\top - K A^\top),$$

   picks in each column the vertex of the simplex (one cell, or one archetype) with the smallest gradient, and moves
   the column a step $$2/(t+2)$$ towards it. The weights stay on the simplex without any projection.
5. **Convergence.** The fit stops when the RSS changes by less than $$\varepsilon \cdot \mathrm{RSS}_0$$ between
   two iterations ($$\varepsilon$$ = `--seacells_convergence_epsilon`, $$\mathrm{RSS}_0$$ the initial RSS), after
   at least `--seacells_min_iter` and at most `--seacells_max_iter` iterations.
6. **Hard assignment.** Each cell goes to the metacell of its largest weight in $$A$$, so every cell belongs to
   exactly one metacell.

**Cost.** An iteration costs about $$n k^2$$: at a fixed metacell size, $$k$$ grows with $$n$$ and the time with
$$n^3$$. Memory follows the dense $$n \times k$$ matrices, about 5 GB at 55,000 cells and 120 GB at 350,000
([Large datasets](../../guides/large-data.md) has the timings).

**Soft weights.** $$A$$ says how much each cell leans on each archetype, and SEACells can sum cells into metacells
with those weights. The pipeline keeps the hard assignment only
([Hard memberships](index.md#hard-memberships), [Aggregation](../aggregation/index.md)).

## In the pipeline

| Parameter | Default | |
|---|---|---|
| `metacell_size` | 75 | cells per metacell: $$k = \mathrm{round}(n / 75)$$ |
| `seacells_n_metacells` | | the number of metacells, instead of `metacell_size` |
| `seacells_n_waypoint_eigs` | 10 | diffusion components for the initial waypoints |
| `seacells_convergence_epsilon` | 1e-5 | relative change of the RSS that ends the fit (SEACells' own default is 1e-3) |
| `seacells_min_iter`, `seacells_max_iter` | 10, 50 | iterations |
| `seacells_fw` | `exact` | `exact` gives upstream's result bit for bit; `incremental` is 5–8× faster but can leave upstream's path at exact ties |
| `seacells_use_sparse` | false | SEACells' legacy sparse CPU model, which upstream's unified model replaced (CPU only) |
| `seacells_engine` | `auto` | `cpu`, `gpu`, or `auto`: the GPU from `seacells_gpu_cells` |
| `seacells_gpu_cells` | 100000 | cells at 75 per metacell from which `auto` fits on the GPU |
| `seed` | 0 | the initial archetypes and assignments |

The kernel uses 15 neighbours, as SEACells does. Where the module differs from SEACells' own code:

- **Faster updates, same numbers.** SEACells recomputes $$K B$$ (a sparse $$n \times n$$ times a dense $$n \times k$$
  product, on one thread) in each of the 50 steps of every $$B$$ update: 23–26 minutes per iteration at 55,000
  cells. $$A$$ and $$B$$ never hold more than 50 non-zeros per column, so the module multiplies by those only, in
  SciPy's order. Every skipped term is an exact zero, so $$A$$, $$B$$, the RSS and the labels are SEACells' bit for
  bit; the module's tests compare the two. An iteration at 55,000 cells takes 41–48 s on 16 cores.
- **The GPU gives the CPU's partition.** Upstream's GPU model computes in float32 and gives a different partition
  from its CPU model. Here the kernel and the initial archetypes come from the CPU, and the updates run on the GPU in
  float64, so the two devices differ by rounding only. The float64 work favours A100 and H100 GPUs over the L40S
  ([Engines and GPUs](../../guides/engines.md)).
- **Duplicate cells are jittered.** A cell with 7 or more exact copies has a zero bandwidth: its kernel row is NaN
  and SEACells puts every cell in one metacell. The module checks the kNN graph first and, only then, moves the
  coordinates by a small deterministic jitter, recorded in the summary (`jitter`).
- **Non-convergence is reported.** SEACells raises a warning after it has set the labels; the module keeps them and
  writes `converged: false`. A seeded rerun gives the same result, so raise `--seacells_max_iter` instead of
  retrying.
- **The waypoints fit the number of metacells.** Palantir needs between 2 and $$k + 1$$ diffusion components, so
  `--seacells_n_waypoint_eigs` is clamped to that range for very few metacells.

## On PBMC10K

SEACells at the defaults: one metacell per 75 cells, on the gex PCA and on the atac LSI of the same cells.

{% include pbmc10k.md run="pca" methods="seacells" %}

{% include pbmc10k.md run="lsi" methods="seacells" %}

Both fits converged on the CPU in about 30 iterations and 5 to 6 minutes. Sizes are uneven: on the gex PCA the
middle 80% of metacells hold 20 to 156 cells around a median of 59, because SEACells places its archetypes where the
cells vary, not where they are many: the 4,144 naive helper T cells get about 110 cells per metacell, the 488 NK
cells about 45. Mixed metacells are large ones: the four whose purity is below 0.5 hold 107 to 211 cells, all T-cell
subsets, which form one continuum in expression. Rare types fare unevenly: 13 of the 28 HSC/MPP cells make most of
one metacell of 19 on the gex PCA, and on the atac LSI they lead none, spread over 20 metacells of other cells.
Purity is lower on the LSI (median 0.78) because the labels come from expression: metacells built on accessibility
cut across them.

## References

- Persad, Choo, Dien et al. 2023, SEACells infers transcriptional and epigenomic cellular states from single-cell
  genomics data, *Nature Biotechnology* 41:1746, [doi:10.1038/s41587-023-01716-9](https://doi.org/10.1038/s41587-023-01716-9).
- Setty, Kiseliovas, Levine et al. 2019, Characterization of cell fate probabilities in single-cell data with
  Palantir, *Nature Biotechnology* 37:451, [doi:10.1038/s41587-019-0068-4](https://doi.org/10.1038/s41587-019-0068-4).
- Cutler & Breiman 1994, Archetypal analysis, *Technometrics* 36:338,
  [doi:10.1080/00401706.1994.10485840](https://doi.org/10.1080/00401706.1994.10485840).
- Mørup & Hansen 2012, Archetypal analysis for machine learning and data mining, *Neurocomputing* 80:54,
  [doi:10.1016/j.neucom.2011.06.033](https://doi.org/10.1016/j.neucom.2011.06.033).
- Frank & Wolfe 1956, An algorithm for quadratic programming, *Naval Research Logistics Quarterly* 3:95,
  [doi:10.1002/nav.3800030109](https://doi.org/10.1002/nav.3800030109).
- Source: [`seacells_membership.py`](https://github.com/cellgeni/nf-metacells/blob/main/modules/cellgeni/seacells/resources/usr/bin/seacells_membership.py),
  [`seacells_fit.py`](https://github.com/cellgeni/nf-metacells/blob/main/modules/cellgeni/seacells/resources/usr/bin/seacells_fit.py)
  (the updates); [SEACells](https://github.com/dpeerlab/SEACells).
