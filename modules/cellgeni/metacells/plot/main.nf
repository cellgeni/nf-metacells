nextflow.enable.types = true

/*
 * Metacells drawn on a UMAP of the cells: `<prefix>.<name>.metacells.png` per membership and, with more than one,
 * `<prefix>.compare.metacells.png` with a panel each. Cells are small points, coloured by --labels when given; each
 * metacell is a larger point, sized by its cell count and coloured by its cells' majority label, placed (--placement)
 * at the mean UMAP position of its cells (as SEACells' plot_2D), at the median position of the cells nearest its
 * centroid in the embedding (knn), or by UMAP's transform of its centroid. The UMAP comes from `umap` (element
 * `umap_key`, default obsm/X_umap) when given; otherwise it is computed once from the embedding (kNN graph, then
 * UMAP, seeded), so every membership is drawn on the same layout. `memberships` and `names` are in the same order.
 * ext.args: --labels <obs column>, --placement mean|knn|transform (default mean), --knn-k (default 10),
 * --n-neighbors (default 15), --min-dist (default 0.5), --seed (default 0), --dpi (default 150).
 */
process METACELLS_PLOT {
    tag id
    label 'process_single'
    container 'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    input:
    record(id: String, adata: Path, embedding: Path?, embedding_key: String?, umap: Path?, umap_key: String?,
           memberships: List<Path>, names: List<String>, output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    // Methods name their tables after the embedding's id, so two methods' tables share a name
    stageAs memberships, 'membership*/*'

    output:
    record(id: id, plots: files("${output_prefix ?: id}.*.metacells.png"))

    topic:
    record(process: task.process, tool: 'scanpy', version: eval('scio.py version scanpy')) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\${TMPDIR:-/tmp}/numba MPLCONFIGDIR=\${TMPDIR:-/tmp}/matplotlib
    metacells_plot.py \\
        --adata ${adata} \\
        --prefix ${output_prefix ?: id} \\
        --membership ${memberships.join(' ')} \\
        --names ${names.join(' ')} \\
        ${embedding ? "--embedding ${embedding}" : ''} \\
        ${embedding_key ? "--embedding-key ${embedding_key}" : ''} \\
        ${umap ? "--umap ${umap}" : ''} \\
        ${umap_key ? "--umap-key ${umap_key}" : ''} \\
        ${task.ext.args ?: ''}
    """

    stub:
    def prefix = output_prefix ?: id
    def compare = names.size() > 1 ? ["${prefix}.compare.metacells.png"] : []
    def plots = names.collect { n -> "${prefix}.${n}.metacells.png" }.toList() + compare
    """
    touch ${plots.join(' ')}
    """
}
