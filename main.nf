nextflow.enable.types = true

/*
 * nf-metacells: metacells (SEACells, hierarchical, SuperCell, MC2, EpiCarousel, LSMetacell, MetaQ) from scRNA-seq,
 * scATAC-seq and multiome AnnData, built on the embeddings of nf-sc-embedding, which it includes as a workflow
 * (pipelines/nf-sc-embedding, a git submodule), or on the datasets' counts.
 * Design, contracts and roadmap: docs/developers/architecture.md and roadmap.md
 *
 *   STEP 1   SC_EMBEDDING   nf-sc-embedding: the datasets of the samplesheet and their embeddings (--input with
 *                           --runs, default assets/runs.yml), or the embeddings of --embeddings; each one's kNN graph
 *                           and UMAP, and each folder's slim object of embeddings
 *   STEP 2   METACELLS      the methods on each dataset's embeddings or counts, their metrics and figures, the
 *                           metacells summed over each modality's counts, and each dataset's metacells object
 *
 * The output is laid out as nf-sc-embedding's (a folder per dataset, `dir`), so a result is also a valid
 * nf-sc-embedding result: its index/embeddings.csv starts a new run (--embeddings) without computing them again.
 */

include { paramsHelp; paramsSummaryLog; samplesheetToList; validateParameters } from 'plugin/nf-schema'
include { workflow as SC_EMBEDDING } from './pipelines/nf-sc-embedding/main.nf'
include { METACELLS } from './workflows/metacells'
include { EmbeddingRow; Master } from './pipelines/nf-sc-embedding/workflows/types'
include { DatasetResult; Membership; Metacells; Metrics; MethodFiles; Plots } from './workflows/types'

// Documented in nextflow_schema.json. Parameters that only configuration uses (`outdir`, `publish_mode` and the
// Sanger GPU settings) are declared in nextflow.config.
params {
    // Input: nf-sc-embedding's samplesheet (pipelines/nf-sc-embedding/assets/schema_input.json) and runs sheet
    // (default: assets/runs.yml, or runs_gex.yml or runs_atac.yml for a samplesheet of one modality), or its
    // embeddings sheet (schema_embeddings.json), such as a previous run's index/embeddings.csv
    input: Path?
    embeddings: Path?
    runs: Path?
    barcode_column: String = 'obs_names'
    barcode_delimiter: String?
    gex_counts_key: String = 'X'
    atac_counts_key: String = 'X'
    batch_key: String = 'sample'
    label_key: String = 'celltype'
    multiome_mode: String = 'shared'

    // Compute engine of nf-sc-embedding's steps and of the methods; each method's own overrides it
    engine: String = 'auto'
    seacells_engine: String?
    hmetacells_engine: String?
    metaq_engine: String?
    aggregate_engine: String?

    // Methods
    methods: String = 'seacells'
    membership_modality: String = 'gex'
    metacell_size: Integer = 75
    constrain_by: String?
    seed: Integer = 0

    // Aggregation of each membership into a metacell object
    aggregate_modalities: String = 'all'
    aggregate_funcs: String = 'sum'
    aggregate_carry_obs: String?

    // Each dataset's metacells object: its counts, its embeddings and a column per membership of its folder
    assemble: Boolean = true
    adata_format: String = 'h5ad'

    // Every method's metacells drawn on the 2-D layouts (--lowdim: umap, tsne, or none) of the embedding they ran on,
    // each metacell at the median position of the cells nearest its centroid in the embedding (knn), at the mean
    // position of its cells, or by UMAP's transform (UMAP only)
    plot: Boolean = true
    lowdim: String = 'umap,tsne'
    plot_placement: String = 'knn'

    // SEACells
    seacells_n_metacells: Integer?
    seacells_n_waypoint_eigs: Integer = 10
    seacells_convergence_epsilon: Float = 0.00001
    seacells_min_iter: Integer = 10
    seacells_max_iter: Integer = 50
    seacells_use_sparse: Boolean = false
    seacells_fw: String = 'exact'
    seacells_gpu_cells: Integer = 100000

    // Hierarchical metacells
    hmetacells_n_min: Integer?
    hmetacells_n_max: Integer?
    hmetacells_method: String = 'paris'
    hmetacells_n_neighbors: Integer = 15

    // SuperCell: walktrap on a kNN graph of the embedding; above supercell_approx_cells cells, on a sample of that many
    supercell_k: Integer = 5
    supercell_steps: Integer = 4
    supercell_n_dims: Integer?
    supercell_approx_cells: Integer = 100000

    // MC2 (Metacell-2), on the gex counts
    mc2_target_umis: Integer = 160000
    mc2_min_cell_umis: Integer = 800
    mc2_max_cell_umis: Integer = 20000

    // EpiCarousel, on the atac counts, in chunks of consecutive cells
    epicarousel_chunk_size: Integer = 10000

    // LSMetacell, on the gex counts within each --constrain_by group
    lsmetacell_n_top_genes: Integer = 2000
    lsmetacell_max_group: Integer = 20000

    // MetaQ, on the gex or atac counts
    metaq_train_epoch: Integer = 300
    metaq_batch_size: Integer = 512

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
            command: 'nextflow run cellgeni/nf-metacells -profile sanger --input samplesheet.csv --methods seacells'
        ))
    }
    validateParameters()
    log.info(paramsSummaryLog())

    def methods = params.methods.tokenize(',')
    if ('hmetacells' in methods && !(params.hmetacells_n_min && params.hmetacells_n_max && params.constrain_by)) {
        error('hmetacells needs --hmetacells_n_min, --hmetacells_n_max and --constrain_by (the obs column to build metacells within)')
    }
    if ('lsmetacell' in methods && !params.constrain_by) {
        error('lsmetacell needs --constrain_by (the obs column to build metacells within)')
    }
    if (params.embeddings != null && (params.input != null || params.runs != null)) {
        error('--embeddings starts from existing embeddings, so it takes neither --input nor --runs')
    }
    if (params.embeddings == null && params.input == null) {
        error('Give --input (with --runs, or the default assets/runs.yml), or --embeddings to start from existing ones')
    }

    // The sheets' rows as nf-sc-embedding's records (Row, EmbeddingInput), checked against its schemas. Rows come in
    // the property order of the schema, with [] for an empty cell.
    def schemas = "${projectDir}/pipelines/nf-sc-embedding/assets"
    def rows = params.input == null ? [] : samplesheetToList(params.input, "${schemas}/schema_input.json")
        .collect { r -> record(id: r[0], dataset: r[1] ?: null, gex: r[2] ?: null, atac: r[3] ?: null,
                               metadata: r[4] ?: null, split_by: r[5] ?: null) }
        .toList()
    def sheet = params.embeddings == null ? [] : samplesheetToList(params.embeddings, "${schemas}/schema_embeddings.json")
        .collect { r -> record(dataset: r[0], modality: r[1], run: r[2], key: r[3], embeddings: r[4], adata: r[5],
                               route: r[6] ?: null, dir: r[7] ?: null, params: r[8] ?: null) }
        .toList()
    // The default runs sheet has a route per modality the samplesheet has: nf-sc-embedding refuses a route that no
    // row has an input for
    def modalities = ['gex', 'atac'].findAll { m -> rows.any { r -> m == 'gex' ? r.gex : r.atac } }.toList()
    def runs_sheet = params.runs ?: file("${projectDir}/assets/${modalities.size() == 1 ? "runs_${modalities[0]}" : 'runs'}.yml")

    // STEP 1: nf-sc-embedding, with UMAPs unless --lowdim leaves them out (the figures draw on them) and without
    // scores or copies of the counts objects with every embedding (each dataset's metacells object holds them)
    def lowdims = lowdimList(params.lowdim)
    emb = SC_EMBEDDING(record(
        input: params.input != null ? channel.fromList(rows) : null,
        embeddings: params.embeddings != null ? channel.fromList(sheet) : null,
        runs: params.input != null ? runs_sheet : null,
        barcode_column: params.barcode_column,
        barcode_delimiter: params.barcode_delimiter,
        gex_counts_key: params.gex_counts_key,
        atac_counts_key: params.atac_counts_key,
        batch_key: params.batch_key,
        label_key: params.label_key,
        multiome_mode: params.multiome_mode,
        engine: params.engine,
        seed: params.seed,
        umap: lowdims.contains('umap'),
        scib: false,
        assemble: false
    ))

    // STEP 2: the metacells. SEACells' sparse backend has no GPU path, so `auto` keeps it on the CPU. The run names,
    // in the order of runs.csv, pick each counts membership's reference space.
    def seacells_engine = params.seacells_engine ?: params.engine
    run = METACELLS(
        emb.datasets, emb.embeddings, emb.master, emb.runs.map { r -> r.run }, methods, params.membership_modality,
        [seacells: params.seacells_use_sparse && seacells_engine == 'auto' ? 'cpu' : seacells_engine,
         hmetacells: params.hmetacells_engine ?: params.engine,
         metaq: params.metaq_engine ?: params.engine,
         aggregate: params.aggregate_engine ?: params.engine],
        [n_metacells: params.seacells_n_metacells ?: 0, metacell_size: params.metacell_size,
         gpu_cells: params.seacells_gpu_cells],
        [gex: params.gex_counts_key, atac: params.atac_counts_key],
        params.aggregate_modalities, params.assemble, params.plot ? lowdims : []
    )

    // Each dataset with its metacells object, if it has one (with --assemble, when its folder has memberships)
    objects = emb.datasets.join(run.assembled.map { a -> record(id: a.id, metacells: a.assembled) }, by: 'id')
    // Each folder's slim object (null in a shared folder, whose datasets' own objects hold the embeddings)
    shared = emb.master.map { m -> record(dir: m.dir, shared: m.embeddings == null) }

    publish:
    // datasets: the rows of index/datasets.csv: adata is the dataset's object in the result, its metacells object, or
    // else its counts object (copied into its folder, unless it came from the embeddings sheet)
    datasets = objects.map { d ->
        record(id: d.id, name: d.name, modality: d.modality, samples: d.samples, dir: d.dir, n_obs: d.n_obs,
               n_batches: d.n_batches, adata: d.metacells ?: d.adata, summary: d.summary,
               copy: d.metacells ? null : d.copy, metacells: d.metacells)
    }
    // embeddings: the rows of index/embeddings.csv, as nf-sc-embedding's, but naming the objects this result holds: a
    // dataset's metacells object holds its counts (adata), and in a shared folder its embeddings too
    embeddings = emb.embeddings
        .join(objects.map { d -> record(dataset: d.id, metacells: d.metacells) }, by: 'dataset')
        .join(shared, by: 'dir')
        .map { e ->
            def object = e.metacells ? "${workflow.outputDir}/${e.dir}/${e.metacells.name}" : null
            record(id: e.id, run: e.run, dataset: e.dataset, modality: e.modality, route: e.route, dir: e.dir,
                   key: e.key, umap_key: e.umap_key, embeddings: e.shared && object ? object : e.embeddings,
                   embedding_npy: e.embedding_npy, connectivities_npz: e.connectivities_npz,
                   distances_npz: e.distances_npz, umap_npy: e.umap_npy, adata: object ?: e.adata, params: e.params)
        }
    runs = emb.runs
    master = emb.master
    embedding_plots = emb.plots
    memberships = run.memberships
    metrics = run.metrics
    method_files = run.method_files
    plots = run.plots
    metacells = run.metacells
    versions = emb.versions
}

// OUTPUTS: as nf-sc-embedding's, a folder per dataset (`dir`, e.g. samples/S1 for S1.gex, or for the shared cells of
// a multiome sample both S1.shared.gex and S1.shared.atac), and index files in index/. A method run's files go in
// <dir>/metacells/<run>.<method>/, e.g. samples/S1/metacells/pca.seacells/, or for a method run on a dataset's counts
// samples/S1/metacells/gex_counts.mc2/.
output {
    // index/datasets.csv, and each dataset's metacells object, <dir>/S1.gex.metacells.h5ad, or else its counts object,
    // <dir>/S1.gex.h5ad; and its summary, <dir>/S1.gex.inspect.json
    datasets: Channel<DatasetResult> {
        path { d ->
            d.metacells >> "${d.dir}/${d.metacells?.name}"
            d.copy >> "${d.dir}/${d.id}.${d.copy?.extension}"
            d.summary >> "${d.dir}/${d.id}.inspect.json"
        }
        index {
            path 'index/datasets.csv'
            header(['id', 'name', 'modality', 'samples', 'dir', 'n_obs', 'n_batches', 'adata', 'summary'])
        }
    }
    // index/embeddings.csv, and each run's embedding, kNN graph and UMAP as numpy and npz files:
    // <dir>/embeddings/runs/pca.npy, <dir>/neighbors/connectivities/pca.npz, neighbors/distances/pca.npz and
    // <dir>/umap/runs/pca.npy
    embeddings: Channel<EmbeddingRow> {
        path { e ->
            e.embedding_npy >> "${e.dir}/embeddings/runs/${e.run}.npy"
            e.connectivities_npz >> "${e.dir}/neighbors/connectivities/${e.run}.npz"
            e.distances_npz >> "${e.dir}/neighbors/distances/${e.run}.npz"
            e.umap_npy >> "${e.dir}/umap/runs/${e.run}.npy"
        }
        index {
            path 'index/embeddings.csv'
            header true
        }
    }
    // runs.csv: what each run name stands for
    runs: Channel<Map<String, String>> {
        index {
            path 'runs.csv'
            header true
        }
    }
    // each folder's slim object, <dir>/S1.gex.embeddings.h5ad (none in a shared folder), the listings of its
    // embeddings, kNN graphs and UMAPs, and its cells in order, <dir>/obs_names.txt
    master: Channel<Master> {
        path { m ->
            m.embeddings >> "${m.dir}/${m.dataset}.embeddings.h5ad"
            m.table >> "${m.dir}/embeddings/embeddings.csv"
            m.listing >> "${m.dir}/embeddings/embeddings.json"
            m.neighbors_table >> "${m.dir}/neighbors/neighbors.csv"
            m.neighbors_listing >> "${m.dir}/neighbors/neighbors.json"
            m.umap_table >> "${m.dir}/umap/umap.csv"
            m.umap_listing >> "${m.dir}/umap/umap.json"
            m.obs_names >> "${m.dir}/obs_names.txt"
        }
    }
    // nf-sc-embedding's figures of each folder's embeddings, in <dir>/plots/
    embedding_plots {
        path { p -> "${p.dir}/" }
    }
    // index/memberships.csv, and each method run's barcode,metacell table, <dir>/metacells/pca.seacells/
    memberships: Channel<Membership> {
        path { m -> "${m.dir}/metacells/${m.run}.${m.method}/" }
        index {
            path 'index/memberships.csv'
            header true
        }
    }
    // index/metrics.csv, and each method run's metrics per metacell
    metrics: Channel<Metrics> {
        path { m -> "${m.dir}/metacells/${m.run}.${m.method}/" }
        index {
            path 'index/metrics.csv'
            header true
        }
    }
    // each method run's JSON summaries, the method's and the evaluation's
    method_files: Channel<MethodFiles> {
        path { f -> "${f.dir}/metacells/${f.run}.${f.method}/" }
    }
    // index/plots.csv, and every method's metacells on each embedding's UMAP and t-SNE,
    // <dir>/plots/umap/pca.seacells.metacells.png and, with several methods, <dir>/plots/umap/pca.compare.metacells.png
    plots: Channel<Plots> {
        path { p -> "${p.dir}/plots/${p.layout}/" }
        index {
            path 'index/plots.csv'
            header true
        }
    }
    // index/metacells.csv, and each membership summed over each modality's counts of its folder,
    // <dir>/metacells/pca.seacells/S1.gex.pca.seacells.gex.aggregate.h5ad
    metacells: Channel<Metacells> {
        path { m -> "${m.dir}/metacells/${m.run}.${m.method}/" }
        index {
            path 'index/metacells.csv'
            header true
        }
    }
    // pipeline_info/software_versions.yml: every process' tools, nf-sc-embedding's and these
    versions: Channel<Path> {
        path 'pipeline_info'
    }
}

def helpBefore() -> String {
    return '''
    =============
    nf-metacells
    =============
    Metacells (SEACells, hierarchical, SuperCell, MC2, EpiCarousel, LSMetacell, MetaQ) from scRNA-seq, scATAC-seq
    and multiome AnnData, on embeddings from nf-sc-embedding or on the counts.

    == samplesheet (comma-separated; nf-sc-embedding's) ==
    id,dataset,gex,atac,metadata,split_by
    S1,,/path/S1_gex.h5ad,/path/S1_atac.h5ad,,
    S2,,/path/S2/filtered_feature_bc_matrix.h5,/path/S2/filtered_feature_bc_matrix.h5,/path/S2_metadata.csv,
    S3,,/path/S3/filtered_feature_bc_matrix,,,

    Rows with the same dataset are pooled into one dataset; a row without one is a dataset of its own. gex and atac
    take an .h5ad or .zarr store, a 10x .h5 file or a 10x mtx folder. The runs sheet (--runs, default
    assets/runs.yml: PCA of gex, LSI of ATAC) says which embeddings to compute; --embeddings starts from existing
    ones instead (dataset,modality,run,key,embeddings,adata), such as a previous run's index/embeddings.csv.
    '''.stripIndent()
}

// --lowdim as a list of layouts, in this order: umap, tsne, or none of them
def lowdimList(value: String) -> List<String> {
    return ['umap', 'tsne'].findAll { l -> l in value.tokenize(',') }.toList()
}
