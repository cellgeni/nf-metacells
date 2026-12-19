nextflow.enable.types = true

/*
 * Aggregate the cells of each metacell into one object: `<prefix>.aggregate.<h5ad|zarr>` (metacells x features,
 * float32; sparse CSR when the counts are sparse), summed as a sparse indicator matrix product (scipy) on CPU and
 * with rapids-singlecell's sparse aggregate when the task has an accelerator. The membership table is the method's
 * `barcode,metacell` contract; cells that are unassigned or absent from it are left out, and obs holds each
 * metacell's cell count. The counts come from counts_key of the base object (X, layers/<name> or raw/X; default X).
 * ext.args: --funcs (default sum; also mean, count_nonzero, var), --carry-obs <columns> (majority vote; columns
 * the object does not have are skipped, so one setting serves every assay of a sample).
 * Output format: ext.adata_format, h5ad (default) or zarr.
 */
process SCANPY_AGGREGATE {
    tag id
    label 'process_gpu'
    container task.accelerator ?
        'quay.io/cellgeni/rapids-singlecell:0.18.1' :
        'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    input:
    record(id: String, adata: Path, membership: Path, counts_key: String?, output_prefix: String?, meta: Record?)

    stage:
    stageAs adata, 'input/*'

    output:
    record(id: id, meta: meta, metacells: file("${output_prefix ?: id}.aggregate.*"))

    topic:
    record(
        process: task.process,
        tool: task.accelerator ? 'rapids-singlecell' : 'scipy',
        version: eval("scio.py version ${task.accelerator ? 'rapids-singlecell-cu12' : 'scipy'}")
    ) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\${TMPDIR:-/tmp}/numba MPLCONFIGDIR=\${TMPDIR:-/tmp}/matplotlib
    scanpy_aggregate.py \\
        --adata ${adata} \\
        --prefix ${output_prefix ?: id} \\
        --membership ${membership} \\
        --counts-key ${counts_key ?: 'X'} \\
        --adata-format ${task.ext.adata_format ?: 'h5ad'} \\
        ${task.accelerator ? '--gpu' : ''} \\
        ${task.ext.args ?: ''}
    """

    stub:
    def format = task.ext.adata_format ?: 'h5ad'
    def out = "${output_prefix ?: id}.aggregate.${format}"
    """
    ${format == 'zarr' ? "mkdir ${out}" : "touch ${out}"}
    """
}
