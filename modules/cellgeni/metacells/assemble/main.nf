nextflow.enable.types = true

/*
 * Assemble a dataset's metacells object: a copy of its counts object (adata) with the obsm entries and other elements
 * of the sources it lacks, such as the embeddings in nf-sc-embedding's slim object, and one obs column per table of
 * barcodes, which is how each method's membership becomes a column. Sources must hold the same cells as adata, and
 * the same features unless they have none (a slim object). Their manifests go to uns['nf_metacells'].
 * obs_columns names one obs column per table in obs_tables, in the same order.
 * Output format: ext.adata_format, h5ad (default) or zarr.
 */
process METACELLS_ASSEMBLE {
    tag id
    label 'process_single'
    container 'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    input:
    record(id: String, adata: Path, sources: List<Path>, obs_columns: List<String>?, obs_tables: List<Path>?,
           output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    stageAs sources, 'source*/*'
    // The tables can share a basename (every method writes <id>.membership.csv), so each gets its own directory
    stageAs obs_tables, 'obs*/*'

    output:
    record(id: id, assembled: file("${output_prefix ?: id}.metacells.*"))

    topic:
    record(process: task.process, tool: 'anndata', version: eval('scio.py version anndata')) >> 'versions'

    script:
    def columns = obs_columns
        ? (0..<obs_columns.size()).collect { i -> "${obs_columns[i]}=${obs_tables[i]}" }.join(' ')
        : ''
    """
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\${TMPDIR:-/tmp}/numba MPLCONFIGDIR=\${TMPDIR:-/tmp}/matplotlib
    metacells_assemble.py \\
        --adata ${adata} \\
        --prefix ${output_prefix ?: id} \\
        ${sources ? "--sources ${sources.join(' ')}" : ''} \\
        ${columns ? "--add-obs ${columns}" : ''} \\
        --adata-format ${task.ext.adata_format ?: 'h5ad'}
    """

    stub:
    def format = task.ext.adata_format ?: 'h5ad'
    """
    ${format == 'zarr' ? "mkdir ${output_prefix ?: id}.metacells.zarr" : "touch ${output_prefix ?: id}.metacells.h5ad"}
    """
}
