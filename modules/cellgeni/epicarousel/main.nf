nextflow.enable.types = true

/*
 * EpiCarousel metacells of scATAC-seq counts: `<prefix>.membership.csv` (barcode,metacell) and
 * `<prefix>.epicarousel.json` (sizes, chunks, settings, runtime, peak memory, versions). A port of EpiCarousel's
 * metacell step: the cells split into chunks of at most --chunk-size, each chunk binarised, its rare peaks dropped,
 * TF-IDF, PCA and UMAP connectivities (scanpy), then igraph's walktrap cut into int(cells / gamma) metacells. CPU
 * only; one thread per chunk, task.cpus chunks at a time. ext.args: `--gamma <cells per metacell>` is required; also
 * --chunk-size (10000), --constrain-by <obs column> (chunk each group apart), --steps (4), --min-cells-fraction
 * (0.01), --n-comps (50), --n-neighbors (15), --shuffle and --seed (0). The counts key comes from the record.
 */
process EPICAROUSEL {
    tag id
    container 'community.wave.seqera.io/library/python_python-igraph_scanpy_anndata_pruned:f3ed81f62305813f'

    input:
    record(id: String, adata: Path, counts_key: String?, output_prefix: String?, meta: Record?)

    stage:
    stageAs adata, 'input/*'

    output:
    record(
        id: id,
        meta: meta,
        membership: file("${output_prefix ?: id}.membership.csv"),
        summary: file("${output_prefix ?: id}.epicarousel.json")
    )

    topic:
    record(process: task.process, tool: 'scanpy', version: eval('scio.py version scanpy')) >> 'versions'
    record(process: task.process, tool: 'igraph', version: eval('scio.py version igraph')) >> 'versions'

    script:
    """
    # One thread per chunk, task.cpus chunks at once: thread counts change walktrap's partition, chunks do not
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1
    # A private cache: TMPDIR is a node's shared /tmp on the farm, where another user's /tmp/numba is not writable
    cache=\$(mktemp -d)
    trap 'rm -rf "\$cache"' EXIT
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\$cache/numba MPLCONFIGDIR=\$cache/matplotlib
    epicarousel_membership.py \\
        --adata ${adata} \\
        --prefix ${output_prefix ?: id} \\
        --counts-key ${counts_key ?: 'X'} \\
        --jobs ${task.cpus} \\
        ${task.ext.args ?: ''}
    """

    stub:
    """
    printf 'barcode,metacell\\n' > ${output_prefix ?: id}.membership.csv
    printf '{"method": "epicarousel", "n_metacells": 0}\\n' > ${output_prefix ?: id}.epicarousel.json
    """
}
