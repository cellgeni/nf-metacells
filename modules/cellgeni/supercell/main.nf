nextflow.enable.types = true

/*
 * SuperCell metacells of an embedding: `<prefix>.membership.csv` (barcode,metacell) and `<prefix>.supercell.json`
 * (sizes, graph, settings, runtime, peak memory, versions). A port of SuperCell's SCimplify_from_embedding: an exact
 * kNN graph of the embedding cut by igraph's walktrap into round(cells / gamma) metacells, identical to the R
 * package's partition. CPU only. ext.args: `--gamma <cells per metacell>` is required; also --k (default 5, the
 * cell itself included), --steps (4), --n-dims, --approx-n (above this many cells, walktrap on a sample of that
 * size and the rest mapped to the nearest metacell; default 0, never) and --seed (0). The obsm key comes from the
 * record.
 */
process SUPERCELL {
    tag id
    container 'community.wave.seqera.io/library/python_python-igraph_anndata_pandas_pruned:a71d574c6420826e'

    input:
    record(id: String, adata: Path, embedding: Path?, embedding_key: String?, output_prefix: String?, meta: Record?)

    stage:
    stageAs adata, 'input/*'

    output:
    record(
        id: id,
        meta: meta,
        membership: file("${output_prefix ?: id}.membership.csv"),
        summary: file("${output_prefix ?: id}.supercell.json")
    )

    topic:
    record(process: task.process, tool: 'igraph', version: eval('scio.py version igraph')) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus}
    export PYTHONNOUSERSITE=1
    supercell_membership.py \\
        --adata ${adata} \\
        --prefix ${output_prefix ?: id} \\
        ${embedding ? "--embedding ${embedding}" : ''} \\
        ${embedding_key ? "--embedding-key ${embedding_key}" : ''} \\
        ${task.ext.args ?: ''}
    """

    stub:
    """
    printf 'barcode,metacell\\n' > ${output_prefix ?: id}.membership.csv
    printf '{"method": "supercell", "n_metacells": 0}\\n' > ${output_prefix ?: id}.supercell.json
    """
}
