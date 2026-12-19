---
title: Aggregation
parent: Methods
nav_order: 3
has_children: true
---

# Aggregation
{: .no_toc }

Aggregation turns a membership into a metacell object: one row per metacell, holding the summed counts of its cells,
in every modality the cells were measured in. Summing is what metacells are for: it pools the sparse, noisy counts of
a few dozen similar cells into a profile deep enough for correlation, differential expression or gene regulatory
analysis that single cells are too sparse for.

1. TOC
{:toc}

## At a glance

| Step | aggregation of each membership, `--aggregate_modalities all` (the default) |
|---|---|
| Input | the membership and the counts (`--gex_counts_key`, `--atac_counts_key`; default `X`) of each dataset of its folder |
| CPU | an indicator-matrix product (SciPy), sparse in and sparse out |
| GPU | rapids-singlecell `get.aggregate` with sparse output |
| Output | `<dir>/metacells/<run>.<method>/<id>.<modality>.aggregate.h5ad`: metacells × features, float32; `index/metacells.csv` lists them |
| Deterministic | yes |

## How it works

Let $$X$$ be the cells × features counts and $$G$$ the metacells × cells indicator matrix of a membership,
$$G_{mi} = 1$$ when cell $$i$$ is in metacell $$m$$. The metacell counts are

$$Y = G X, \qquad Y_{mg} = \sum_{i \in C_m} X_{ig} .$$

$$G$$ has one non-zero per assigned cell, so the product costs as much as reading the counts once, and with sparse
counts the result is sparse: no dense metacells × features array is ever made, which matters for ATAC, where 739
metacells over 2.3 million bins would take 14 GB dense. Unassigned cells have no column in $$G$$ and add nothing.

- **The features are kept.** The aggregate has the same features as the counts, with their annotation, and every
  feature, not only the variable genes or peaks the embedding used.
- **The sums are raw counts,** as SEACells makes them and the Bilous et al. review recommends: normalise and
  log-transform the aggregate as you would cells, after summing, not before.
- **Labels come along.** `obs` holds each metacell's `n_cells` and, by majority vote, the `--constrain_by` and
  `--label_key` columns (or the `--aggregate_carry_obs` ones).
- **Other summaries** (mean, number of non-zero cells, variance) can be added as layers:
  [Aggregation functions](functions.md).
- **Other modalities:** a membership found on the gex PCA sums the atac counts of the same cells too:
  [Modalities](modalities.md).

## Hard sums and the alternatives

Methods summarise metacells in different ways, and the choice changes what the profiles mean:

| Approach | Profile of metacell $$m$$ | Used by | In the pipeline |
|---|---|---|---|
| Hard sum of raw counts | $$\sum_{i \in C_m} X_{ig}$$ | SEACells (`summarize_by_SEACell`) | yes: `sum`, the default |
| Mean of raw counts | $$\frac{1}{\lvert C_m \rvert} \sum_{i \in C_m} X_{ig}$$ | MetaQ, EpiCarousel | yes: `mean` |
| Soft, weighted by the assignment | $$\sum_i w_{mi} X_{ig} \,/\, \sum_i w_{mi}$$, with SEACells' weights $$A_{mi}$$ above 0.05 | SEACells (`summarize_by_soft_SEACell`) | no |
| Mean of normalised expression | $$\frac{1}{\lvert C_m \rvert} \sum_{i \in C_m} \tilde X_{ig}$$, $$\tilde X$$ normalised per cell | SuperCell (default) | no |
| Gene fractions | $$\sum_{i \in C_m} X_{ig} \,/\, \sum_{i \in C_m} \sum_h X_{ih}$$ | MC2 | no; normalise the sum |

Why the pipeline sums hard memberships:

- **Counts stay counts.** A sum of counts is a count, which the models of downstream tools (negative binomial
  differential expression, ATAC peak models, pseudobulk methods) expect; a mean of normalised values is not, and
  cannot be renormalised.
- **Each cell is counted once.** Soft weights let a cell add to several metacells, so neighbouring metacells share
  counts and look more alike than their cells are. They also need SEACells' assignment matrix, which no other
  method has, so the same aggregation could not serve every method.
- **Sparse is cheap.** SEACells' soft summary builds each metacell as a dense row, which is heavy at hundreds of
  thousands of ATAC bins; a hard sum stays sparse.

The mean and the gene fractions are one division away from the sum ($$Y / n_\text{cells}$$ and $$Y$$ divided by its
row sums), and `n_cells` is in `obs`, so they need no separate step.

**Weigh by size downstream.** Metacells hold different numbers of cells, so a metacell is not a sample of equal
weight: in clustering, differential expression or correlation, weigh metacells by `n_cells` where the method
allows, and count cells rather than metacells when comparing abundances (Bilous et al. 2024).

## On PBMC10K

{% assign agg = site.data.pbmc10k.aggregates %}
{%- if agg %}
Summing changes the counts' sparsity and depth. Single cells against the metacells of each method, both modalities
(medians over rows):

| Object | Rows | Features | Non-zero | Counts | Features detected |
|---|---|---|---|---|---|
{% for c in site.data.pbmc10k.cells %}{% assign v = c[1] %}| {{ c[0] }} cells | {% include num.html n=v.n_obs %} | {% include num.html n=v.n_vars %} | {{ v.density | times: 100 | round: 2 }}% | {% include num.html n=v.median_counts %} | {% include num.html n=v.median_features %} |
{% endfor %}{% for a in agg %}{% assign v = a[1] %}| `{{ a[0] }}` | {% include num.html n=v.n_obs %} | {% include num.html n=v.n_vars %} | {{ v.density | times: 100 | round: 2 }}% | {% include num.html n=v.median_counts %} | {% include num.html n=v.median_features %} |
{% endfor %}
Aggregates are named `<run>.<method>.<modality>`: `pca.seacells.atac` is the atac counts summed over the metacells
SEACells found on the gex PCA.
{% else %}
*The PBMC10K numbers come from `docs/_scripts/pbmc10k/run.sh`, which has not been run for this build.*
{% endif %}

## References

- Bilous, Hérault, Gabriel et al. 2024, Building and analyzing metacells in single-cell genomics data, *Molecular
  Systems Biology* 20:744, [doi:10.1038/s44320-024-00045-6](https://doi.org/10.1038/s44320-024-00045-6).
- Persad, Choo, Dien et al. 2023, SEACells infers transcriptional and epigenomic cellular states from single-cell
  genomics data, *Nature Biotechnology* 41:1746, [doi:10.1038/s41587-023-01716-9](https://doi.org/10.1038/s41587-023-01716-9).
- Bilous, Tran, Cianciaruso et al. 2022, Metacells untangle large and complex single-cell transcriptome networks,
  *BMC Bioinformatics* 23:336, [doi:10.1186/s12859-022-04861-1](https://doi.org/10.1186/s12859-022-04861-1).
- Ben-Kiki, Bercovich, Lifshitz et al. 2022, Metacell-2: a divide-and-conquer metacell algorithm for scalable
  scRNA-seq analysis, *Genome Biology* 23:100, [doi:10.1186/s13059-022-02667-1](https://doi.org/10.1186/s13059-022-02667-1).
- Source: [`scanpy_aggregate.py`](https://github.com/cellgeni/nf-metacells/blob/main/modules/cellgeni/scanpy/aggregate/resources/usr/bin/scanpy_aggregate.py).
