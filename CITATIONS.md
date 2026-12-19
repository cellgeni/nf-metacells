# Citations

Please cite the tools a run used (`software_versions.yml` in the output folder lists them). The embeddings' tools are
in [nf-sc-embedding's CITATIONS.md](https://github.com/cellgeni/nf-sc-embedding/blob/main/CITATIONS.md).

- **Nextflow:** Di Tommaso P, et al. Nextflow enables reproducible computational workflows. *Nat Biotechnol*
  35, 316–319 (2017). doi:10.1038/nbt.3820
- **nf-schema:** https://github.com/nextflow-io/nf-schema
- **nf-sc-embedding:** https://github.com/cellgeni/nf-sc-embedding
- **SEACells** (`--methods seacells`): Persad S, et al. SEACells infers transcriptional and epigenomic cellular
  states from single-cell genomics data. *Nat Biotechnol* 41, 1746–1757 (2023). doi:10.1038/s41587-023-01716-9
- **Palantir** (SEACells' waypoints): Setty M, et al. Characterization of cell fate probabilities in single-cell data
  with Palantir. *Nat Biotechnol* 37, 451–460 (2019). doi:10.1038/s41587-019-0068-4
- **scikit-network** (`--methods hmetacells`): Bonald T, et al. Scikit-network: graph analysis in Python. *J Mach
  Learn Res* 21(185), 1–6 (2020). https://jmlr.org/papers/v21/20-412.html
- **Paris** (the hierarchy of `hmetacells`): Bonald T, et al. Hierarchical graph clustering using node pair sampling.
  MLG 2018. arXiv:1806.01664
- **anndata:** Virshup I, et al. anndata: Access and store annotated data matrices. *JOSS* 9, 4371 (2024).
  doi:10.21105/joss.04371
- **scanpy:** Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis.
  *Genome Biol* 19, 15 (2018). doi:10.1186/s13059-017-1382-0
- **rapids-singlecell** (GPU runs): Dicks S, et al. rapids-singlecell. https://github.com/scverse/rapids_singlecell
- **CuPy** (GPU runs): Okuta R, et al. CuPy: A NumPy-Compatible Library for NVIDIA GPU Calculations.
  *LearningSys* (2017)
- **UMAP** (`--plot_placement transform`): McInnes L, Healy J, Melville J. UMAP: Uniform Manifold Approximation and
  Projection for Dimension Reduction. arXiv:1802.03426 (2018)
- **kNN placement** (`--plot_placement knn`): Kobak D, Berens P. The art of using t-SNE for single-cell
  transcriptomics. *Nat Commun* 10, 5416 (2019). doi:10.1038/s41467-019-13056-x
