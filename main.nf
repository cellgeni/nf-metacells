nextflow.enable.types = true

/*
 * nf-metacells: metacells (SEACells, hierarchical) from scRNA-seq and scATAC-seq AnnData.
 * Design, contracts and roadmap: docs/architecture.md
 */

include { paramsHelp; paramsSummaryLog; samplesheetToList; validateParameters } from 'plugin/nf-schema'
include { METACELLS } from './workflows/metacells'
include { Assembled; AssayState; Membership; Metacells; Metrics; MethodFiles; Plots; StepOutput } from './workflows/types'

// Documented in nextflow_schema.json. Parameters that only configuration uses (`outdir`, `publish_mode` and the
// GPU settings) are declared in nextflow.config.
params {
    // Input
    input: Path?
    cell_metadata: Path?
    barcode_column: String = 'obs_names'
    barcode_delimiter: String?
    allow_dtype_change: Boolean = false
    rna_counts_key: String = 'X'
    atac_counts_key: String = 'X'

    // Methods
    methods: String = 'seacells'
    membership_assay: String = 'rna'
    metacell_size: Integer = 75
    constrain_by: String?
    eval_labels: String?

    // Aggregation of each membership into a metacell object
    aggregate_assays: String = 'all'
    aggregate_funcs: String = 'sum'
    aggregate_carry_obs: String?

    // The final object of each assay: its step outputs and the sample's memberships, in a copy of the object
    assemble: Boolean = true

    // Every method's metacells drawn on a UMAP of the cells, per sample
    plot: Boolean = true

    // Representation of the membership assay (skipped when embedding_key names an obsm key of the input)
    embedding_key: String?
    normalize_target_sum: Float = 10000.0
    hvg_flavor: String = 'seurat'
    hvg_n_top_genes: Integer = 2000
    hvg_batch_key: String?
    pca_n_comps: Integer = 50
    pca_scale: Boolean = false
    atac_embedding: String = 'lsi'
    tfidf_scale_factor: Float = 10000.0
    lsi_n_comps: Integer = 50
    lsi_drop_first: Boolean = false
    select_n_features: Integer = 500000
    select_filter_lower_quantile: Float = 0.005
    select_filter_upper_quantile: Float = 0.005
    spectral_n_comps: Integer = 30
    spectral_distance_metric: String = 'cosine'
    spectral_sample_size: Float?
    spectral_weighted_by_sd: Boolean = true
    seed: Integer = 0

    // Step outputs
    output_mode: String = 'raw'
    adata_format: String = 'h5ad'
    sparse_format: String = 'npz'

    // SEACells
    seacells_n_metacells: Integer?
    seacells_n_waypoint_eigs: Integer = 10
    seacells_convergence_epsilon: Float = 0.00001
    seacells_min_iter: Integer = 10
    seacells_max_iter: Integer = 50
    seacells_use_sparse: Boolean = false
    seacells_fw: String = 'exact'

    // Hierarchical metacells
    hmetacells_n_min: Integer?
    hmetacells_n_max: Integer?
    hmetacells_method: String = 'louvain'
    hmetacells_n_neighbors: Integer = 15

    // --help, --help <param>, --helpFull
    help: String?
    helpFull: Boolean = false
}

workflow {
    main:
    if (params.help || params.helpFull) {
        exit(0, paramsHelp(
            parameter: !params.help || params.help == 'true' ? null : params.help,
            beforeText: helpBefore(),
            command: 'nextflow run cellgeni/nf-metacells --input samplesheet.csv --methods seacells'
        ))
    }
    validateParameters()
    log.info(paramsSummaryLog())

    def methods = params.methods.tokenize(',')
    if ('hmetacells' in methods && !(params.hmetacells_n_min && params.hmetacells_n_max && params.constrain_by)) {
        error('hmetacells needs --hmetacells_n_min, --hmetacells_n_max and --constrain_by (the obs column to build metacells within)')
    }

    // Rows come in the property order of assets/schema_input.json; empty cells come as []
    samples = channel.fromList(samplesheetToList(params.input, "${projectDir}/assets/schema_input.json"))
        .map { row -> record(id: row[0], rna: row[1] ?: null, atac: row[2] ?: null, metadata: row[3] ?: null) }

    run = METACELLS(
        samples, methods, params.membership_assay, params.cell_metadata, params.barcode_delimiter,
        params.embedding_key, params.atac_embedding, params.rna_counts_key, params.atac_counts_key,
        params.aggregate_assays, params.assemble, params.plot
    )

    publish:
    ingested = run.written
    representations = run.representations
    memberships = run.memberships
    metacells = run.metacells
    metrics = run.metrics
    assembled = run.assembled
    method_files = run.extras
    plots = run.plots
    versions = channel.topic('versions').unique()
}

output {
    ingested: Channel<AssayState> {
        path { st -> "${st.sample}/ingest" }
        index {
            path 'ingested.csv'
            header true
        }
    }
    representations: Channel<StepOutput> {
        path { o -> "${o.sample}/${o.assay}" }
        index {
            path 'representations.csv'
            header true
        }
    }
    memberships: Channel<Membership> {
        path { m -> "${m.sample}/${m.method}" }
        index {
            path 'memberships.csv'
            header true
        }
    }
    metacells: Channel<Metacells> {
        path { m -> "${m.sample}/${m.method}" }
        index {
            path 'metacells.csv'
            header true
        }
    }
    metrics: Channel<Metrics> {
        path { m -> "${m.sample}/${m.method}" }
        index {
            path 'metrics.csv'
            header true
        }
    }
    assembled: Channel<Assembled> {
        path { a -> a.sample }
        index {
            path 'assembled.csv'
            header true
        }
    }
    method_files: Channel<MethodFiles> {
        path { f -> "${f.sample}/${f.method}" }
    }
    plots: Channel<Plots> {
        path { p -> "${p.sample}/plots" }
        index {
            path 'plots.csv'
            header true
        }
    }
    versions {
        index {
            path 'pipeline_info/versions.csv'
            header true
        }
    }
}

def helpBefore() -> String {
    return '''
    =============
    nf-metacells
    =============
    Metacells from scRNA-seq and scATAC-seq AnnData: SEACells and hierarchical (per-group) metacells.

    == samplesheet (comma-separated) ==
    id,rna,atac,metadata
    S1,/path/S1_gex.h5ad,/path/S1_atac.h5ad,
    S2,/path/S2/filtered_feature_bc_matrix.h5,/path/S2/filtered_feature_bc_matrix.h5,/path/S2_metadata.csv
    S3,/path/S3/filtered_feature_bc_matrix,,

    rna and atac take an .h5ad or .zarr store, a 10x .h5 file or a 10x mtx folder (a multiome .h5 may be given for
    both); every sample needs at least one of them. metadata is an optional CSV (barcode, annotations...) for that
    sample; --cell_metadata gives one for all samples (barcode, sample_id, annotations...).
    '''.stripIndent()
}
