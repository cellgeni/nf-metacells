nextflow.enable.types = true

/*
 * MC2 (Metacell-2, tanaylab metacells 0.9.5) metacells from a dataset's UMI counts: `<prefix>.membership.csv`
 * (barcode,metacell) and `<prefix>.mc2.json` (sizes, excluded cells, outliers, gene counts, parameters, versions,
 * runtime, peak memory). The steps of the metacells vignette: exclude genes and cells, mark lateral and noisy genes,
 * then MC2's divide-and-conquer pipeline. MC2 selects its own feature genes and builds its own graph, so it takes
 * no embedding. Cells it excludes or calls outliers are left unassigned (an empty metacell). CPU only; the counts'
 * element key comes from the record (default X). ext.args: --metacell-size (cells, default 48), --target-umis
 * (default 160000), --min-cell-umis (800), --max-cell-umis (20000), --max-excluded-fraction (0.25),
 * --excluded-genes, --lateral-genes and --noisy-genes (files, read where they are, not staged), --gene-names (the
 * var column the gene lists match, default gene_symbols when present) and --seed (default 0).
 */
process MC2 {
    tag id
    container 'community.wave.seqera.io/library/python_pip_metacells_anndata_pruned:e4bbb052d68d78a2'

    input:
    record(id: String, adata: Path, counts_key: String?, output_prefix: String?, meta: Record?)

    stage:
    stageAs adata, 'input/*'

    output:
    record(
        id: id,
        meta: meta,
        membership: file("${output_prefix ?: id}.membership.csv"),
        summary: file("${output_prefix ?: id}.mc2.json")
    )

    topic:
    record(process: task.process, tool: 'metacells', version: eval('scio.py version metacells')) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    export METACELLS_PROCESSORS_COUNT=${task.cpus}
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\${TMPDIR:-/tmp}/numba MPLCONFIGDIR=\${TMPDIR:-/tmp}/matplotlib
    mc2_membership.py \\
        --adata ${adata} \\
        --prefix ${output_prefix ?: id} \\
        ${counts_key ? "--counts-key ${counts_key}" : ''} \\
        ${task.memory ? "--max-gb ${task.memory.toGiga()}" : ''} \\
        ${task.ext.args ?: ''}
    """

    stub:
    """
    printf 'barcode,metacell\\n' > ${output_prefix ?: id}.membership.csv
    printf '{"method": "mc2", "n_metacells": 0}\\n' > ${output_prefix ?: id}.mc2.json
    """
}
