nextflow.enable.types = true

/*
 * LSMetacell (library size-stabilised metacells) within the groups of an obs column: `<prefix>.membership.csv`
 * (barcode,metacell) and `<prefix>.lsmetacell.json` (metacell sizes and library sizes, groups, unassigned cells,
 * parameters, versions, runtime and peak memory). Written from the paper's Algorithm 1 (Zhang & Zhu 2025): within a
 * group, each metacell grows from the unassigned cell of the smallest library by drawing cells in proportion to their
 * mean Pearson correlation with its cells (highly variable genes of the log-normalised counts), keeping a cell only
 * if it brings the metacell's total count closer to the target, --metacell-size times the group's median library
 * size. CPU only. The counts come from counts_key (X, layers/<name> or raw/X; default X). ext.args: `--constrain-by
 * <obs column>` is required; also --metacell-size (default 75), --n-top-genes (default 2000, 0 for all genes),
 * --max-group (default 20000: the similarity matrix of a group is dense) and --seed (default 0).
 */
process LSMETACELL {
    tag id
    label 'process_medium'
    container 'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    input:
    record(id: String, adata: Path, counts_key: String?, output_prefix: String?, meta: Record?)

    stage:
    stageAs adata, 'input/*'

    output:
    record(
        id: id,
        meta: meta,
        membership: file("${output_prefix ?: id}.membership.csv"),
        summary: file("${output_prefix ?: id}.lsmetacell.json")
    )

    topic:
    record(process: task.process, tool: 'scanpy', version: eval('scio.py version scanpy')) >> 'versions'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} NUMBA_NUM_THREADS=${task.cpus}
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\${TMPDIR:-/tmp}/numba MPLCONFIGDIR=\${TMPDIR:-/tmp}/matplotlib
    lsmetacell_membership.py \\
        --adata ${adata} \\
        --prefix ${output_prefix ?: id} \\
        --counts-key ${counts_key ?: 'X'} \\
        ${task.ext.args ?: ''}
    """

    stub:
    """
    printf 'barcode,metacell\\n' > ${output_prefix ?: id}.membership.csv
    printf '{"method": "lsmetacell", "n_metacells": 0}\\n' > ${output_prefix ?: id}.lsmetacell.json
    """
}
