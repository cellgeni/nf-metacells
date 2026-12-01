nextflow.enable.types = true

/*
 * Assemble a base AnnData object and step outputs (raw directories, slim or full objects) into one object: a copy
 * of the base with every element of the sources written into it (later sources win; elements the base already has
 * are kept from the base for object sources). The step manifests go to uns['nf_metacells'].
 * obs_columns names one obs column per table in obs_tables, in the same order: each is written from the table's
 * barcodes, which is how a method's membership becomes a column of the object.
 * Output format: ext.adata_format, h5ad (default) or zarr.
 */
process ANNDATA_ASSEMBLE {
    tag id
    label 'process_single'
    container 'community.wave.seqera.io/library/python_pip_scanpy_anndata_pruned:a5329e1ed934ad90'

    input:
    record(id: String, adata: Path, sources: List<Path>, obs_columns: List<String>?, obs_tables: List<Path>?,
           output_prefix: String?)

    stage:
    stageAs adata, 'input/*'
    // The tables can share a basename (every method writes <id>.membership.csv), so each gets its own directory
    stageAs obs_tables, 'obs*/*'

    output:
    record(id: id, assembled: file("${output_prefix ?: id}.assemble.*"))

    topic:
    record(process: task.process, tool: 'anndata', version: eval('scio.py version anndata')) >> 'versions'

    script:
    def columns = obs_columns
        ? (0..<obs_columns.size()).collect { i -> "${obs_columns[i]}=${obs_tables[i]}" }.join(' ')
        : ''
    """
    export PYTHONNOUSERSITE=1 NUMBA_CACHE_DIR=\${TMPDIR:-/tmp}/numba MPLCONFIGDIR=\${TMPDIR:-/tmp}/matplotlib
    anndata_assemble.py \\
        --adata ${adata} \\
        --prefix ${output_prefix ?: id} \\
        ${sources ? "--sources ${sources.join(' ')}" : ''} \\
        ${columns ? "--add-obs ${columns}" : ''} \\
        --adata-format ${task.ext.adata_format ?: 'h5ad'}
    """

    stub:
    def format = task.ext.adata_format ?: 'h5ad'
    """
    ${format == 'zarr' ? "mkdir ${output_prefix ?: id}.assemble.zarr" : "touch ${output_prefix ?: id}.assemble.h5ad"}
    """
}
