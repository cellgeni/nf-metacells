---
title: SuperCell
parent: Metacell construction
grand_parent: Methods
nav_order: 4
---

# SuperCell
{: .no_toc }

{: .planned }
Not in the pipeline yet. This page describes the method; it gains its parameters and its PBMC10K figure when it is
implemented.

SuperCell builds a sparse kNN graph of the cells and merges them bottom-up with walktrap, a community detection by
random walks, then cuts the dendrogram at the number of metacells the graining level asks for. Because the
dendrogram holds every level, one run gives metacells at any graining level.

1. TOC
{:toc}

## At a glance

| Step | none yet |
|---|---|
| Input | an embedding: by default the first 10 principal components of the variable genes |
| Tools | the R package [SuperCell](https://github.com/GfellerLab/SuperCell) (igraph's walktrap) |
| Output | a membership; SuperCell's own profiles average the normalised expression, the pipeline would sum counts |

## How it works

1. **Graph.** Connect each cell to its $$k$$ nearest neighbours in the embedding ($$k = 5$$ by default, Euclidean
   distance).
2. **Walktrap.** Random walks of a few steps from each cell give it a distribution over the cells it reaches; two
   cells, or two groups, are close when their distributions are. Walktrap starts with every cell on its own and
   repeatedly merges the two adjacent groups whose merge least increases the within-group distance, which builds a
   dendrogram.
3. **Cut.** Cut the dendrogram at $$n / \gamma$$ groups for a graining level $$\gamma$$ (cells per metacell).

- **Sizes are not bounded.** The cut fixes the number of metacells, not their sizes, which follow the dendrogram.
- **Close to [hierarchical metacells](hmetacells.md).** Both cut a hierarchy of a kNN graph; hierarchical
  metacells cut it by size within each label, SuperCell by count over all cells.

## References

- Bilous, Tran, Cianciaruso et al. 2022, Metacells untangle large and complex single-cell transcriptome networks,
  *BMC Bioinformatics* 23:336, [doi:10.1186/s12859-022-04861-1](https://doi.org/10.1186/s12859-022-04861-1).
- Pons & Latapy 2006, Computing communities in large networks using random walks, *Journal of Graph Algorithms and
  Applications* 10:191, [doi:10.7155/jgaa.00124](https://doi.org/10.7155/jgaa.00124).
- Bilous, Hérault, Gabriel et al. 2024, Building and analyzing metacells in single-cell genomics data, *Molecular
  Systems Biology* 20:744, [doi:10.1038/s44320-024-00045-6](https://doi.org/10.1038/s44320-024-00045-6).
