nextflow.enable.types = true

/*
 * Metrics of one metacell partition: `<prefix>.evaluate.csv` (a row per metacell) and `<prefix>.evaluate.json`.
 * The membership table is the method's `barcode,metacell` contract, so the same module evaluates any method's
 * partition, and everything is measured in the embedding the method ran on: compactness as a fraction of the
 * embedding's own variance, separation between metacell centroids, purity of the --labels column.
 * ext.args: --labels <obs column> (purity), --n-dims <n> (use the first n columns of the embedding).
 */
process METACELLS_EVALUATE {
    tag id
    label 'process_single'
    container 'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    input:
    record(id: String, adata: Path, membership: Path, embedding: Path?, embedding_key: String?,
           output_prefix: String?)

    stage:
    stageAs adata, 'input/*'

    output:
    record(
        id: id,
        metrics: file("${output_prefix ?: id}.evaluate.csv"),
        summary: file("${output_prefix ?: id}.evaluate.json")
    )

    topic:
    record(process: task.process, tool: 'scikit-learn', version: eval('scio.py version scikit-learn')) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus}
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\${TMPDIR:-/tmp}/numba MPLCONFIGDIR=\${TMPDIR:-/tmp}/matplotlib
    metacells_evaluate.py \\
        --adata ${adata} \\
        --prefix ${output_prefix ?: id} \\
        --membership ${membership} \\
        ${embedding ? "--embedding ${embedding}" : ''} \\
        ${embedding_key ? "--embedding-key ${embedding_key}" : ''} \\
        ${task.ext.args ?: ''}
    """

    stub:
    """
    touch ${output_prefix ?: id}.evaluate.csv ${output_prefix ?: id}.evaluate.json
    """
}
