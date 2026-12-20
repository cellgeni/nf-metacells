nextflow.enable.types = true

/*
 * MetaQ metacells from a dataset's raw counts: `<prefix>.membership.csv` (barcode,metacell) and `<prefix>.metaq.json`
 * (metacell sizes, training epochs and losses, run time, peak memory, versions). MetaQ (commit 9289d5d, vendored in
 * resources/usr/bin) trains a quantised autoencoder on the counts and assigns each cell to its nearest codebook
 * entry; the driver follows upstream's command line for one modality, so a seeded CPU run gives upstream's partition
 * at the same number of threads (task.cpus; another count gives another partition).
 * When the task has an accelerator, the training runs on CUDA. The element key of the counts comes from the record
 * (default X). ext.args: --data-type RNA|ATAC (default RNA), --metacell-size (cells per metacell, default 75) or
 * --n-metacells, --train-epoch (300), --batch-size (512), --converge-threshold (10), --num-workers (0), --seed (0).
 * `meta` is passed through unchanged; a pipeline config can read it (e.g. the modality or a cell count).
 */
process METAQ {
    tag id
    label 'process_gpu'
    container task.accelerator ?
        'quay.io/cellgeni/metaq:9289d5d-gpu' :
        'community.wave.seqera.io/library/python_pytorch_einops_scanpy_pruned:6e339df6fb0b923f'

    input:
    record(id: String, adata: Path, counts_key: String?, output_prefix: String?, meta: Record?)

    stage:
    stageAs adata, 'input/*'

    output:
    record(
        id: id,
        meta: meta,
        membership: file("${output_prefix ?: id}.membership.csv"),
        summary: file("${output_prefix ?: id}.metaq.json")
    )

    topic:
    record(process: task.process, tool: 'MetaQ', version: '9289d5d') >> 'versions'
    record(process: task.process, tool: 'torch', version: eval('scio.py version torch')) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} MKL_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 NUMBA_CACHE_DIR=\${TMPDIR:-/tmp}/numba MPLCONFIGDIR=\${TMPDIR:-/tmp}/matplotlib
    metaq_membership.py \\
        --adata ${adata} \\
        --prefix ${output_prefix ?: id} \\
        ${counts_key ? "--counts-key ${counts_key}" : ''} \\
        ${task.accelerator ? '--gpu' : ''} \\
        ${task.ext.args ?: ''}
    """

    stub:
    """
    printf 'barcode,metacell\\n' > ${output_prefix ?: id}.membership.csv
    printf '{"method": "metaq", "n_metacells": 0}\\n' > ${output_prefix ?: id}.metaq.json
    """
}
