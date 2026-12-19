nextflow.enable.types = true

include { SEACELLS } from '../modules/cellgeni/seacells'
include { HMETACELLS } from '../modules/cellgeni/hmetacells'
include { SCANPY_AGGREGATE } from '../modules/cellgeni/scanpy/aggregate'
include { METACELLS_ASSEMBLE } from '../modules/cellgeni/metacells/assemble'
include { METACELLS_EVALUATE } from '../modules/cellgeni/metacells/evaluate'
include { METACELLS_PLOT } from '../modules/cellgeni/metacells/plot'
include { DatasetRow; EmbeddingRow; Master } from '../pipelines/nf-sc-embedding/workflows/types'
include { Space; Membership; Metrics; Metacells; Assembled; MethodFiles; Plots } from './types'

/*
 * Metacells from nf-sc-embedding's embeddings. Every run of a dataset is a space the methods can run on; they run on
 * the spaces of each dataset name's --membership_modality (every space with `all`, and a name's other modality when
 * it has none of that one). Each method writes a `barcode,metacell` table and a JSON summary, which
 * METACELLS_EVALUATE measures in the same space and METACELLS_PLOT draws on the space's UMAP and t-SNE.
 *
 *   STEP 1   spaces               one per run of a dataset, with the object that holds its embedding and layouts
 *   STEP 2   SEACELLS, HMETACELLS  one membership per basis space and method
 *   STEP 3   METACELLS_EVALUATE   per membership; METACELLS_PLOT per space and layout, every method on one figure
 *   STEP 4   SCANPY_AGGREGATE     each membership summed over the counts of every dataset of its folder (a shared
 *                                 folder holds both modalities of the same cells), as --aggregate_modalities says
 *   STEP 5   METACELLS_ASSEMBLE   per dataset, with --assemble: its counts, its embeddings and one column per
 *                                 membership of its folder
 *
 * Engines: each method's requested engine (cpu, gpu or auto) is resolved here into meta.engine, which
 * conf/modules.config turns into an accelerator. Under auto, SEACells runs on a GPU from
 * --seacells_gpu_cells (seacellsEngine), hmetacells always does and the aggregation never does.
 */
workflow METACELLS {
    take:
    datasets: Channel<DatasetRow>          // nf-sc-embedding's datasets: each counts object and its folder
    embeddings: Channel<EmbeddingRow>      // its runs: each embedding's obsm keys
    masters: Channel<Master>               // its folders: each one's slim object of embeddings (null when shared)
    methods: List<String>                  // seacells, hmetacells
    membership_modality: String            // gex, atac or all
    engines: Map<String, String>           // the requested engine per method: seacells, hmetacells, aggregate
    sizing: Map<String, Integer>           // n_metacells (0: by metacell_size), metacell_size, gpu_cells
    counts_keys: Map<String, String>       // the counts element per modality
    aggregate_modalities: String           // all, membership or none
    assemble: Boolean
    layouts: List<String>                  // the layouts the figures draw on: umap, tsne; none without figures

    main:
    // STEP 1: the spaces. Each run is joined to its dataset (by dataset id) and to its folder (by dir): the folder's
    // slim object holds the embedding, or in a shared folder, which has none, the dataset's own object does.
    // nf-sc-embedding 0.1.1 draws no t-SNE, so METACELLS_PLOT computes one.
    spaces = embeddings
        .map { e -> record(id: e.id, dataset: e.dataset, modality: e.modality, dir: e.dir, run: e.run,
                           key: "obsm/${e.key}", umap_key: e.umap_key ? "obsm/${e.umap_key}" : null,
                           tsne_key: null) }
        .join(datasets.map { d -> record(dataset: d.id, name: d.name, adata: d.adata, n_obs: d.n_obs) },
              by: 'dataset')
        .join(masters.map { m -> record(dir: m.dir, slim: m.embeddings) }, by: 'dir')
        .map { s -> record(id: s.id, dataset: s.dataset, name: s.name, modality: s.modality, dir: s.dir, run: s.run,
                           key: s.key, umap_key: s.umap_key, tsne_key: s.tsne_key, object: s.slim ?: s.adata,
                           n_obs: s.n_obs) }

    // The spaces the methods run on: those of the membership modality at once; another modality's once every dataset
    // is known, and only for a name with no dataset of the membership modality. Every dataset maps to a value, so the
    // collected list is never empty.
    preferred = spaces.filter { s -> membership_modality == 'all' || s.modality == membership_modality }
    covered = datasets.map { d -> d.modality == membership_modality ? d.name : '' }.collect()
    fallback = spaces.filter { s -> membership_modality != 'all' && s.modality != membership_modality }
        .combine(covered)
        .filter { s, names -> !names.contains(s.name) }
        .map { s, _names -> s }
    basis = preferred.mix(fallback)

    // STEP 2: the methods, one task per basis space. meta holds what the config reads: the engine, and for SEACells
    // the cell count, from which it sizes the task.
    seacells = SEACELLS(
        basis.filter { _s -> 'seacells' in methods }.map { s ->
            record(id: s.id, adata: s.object, embedding: null, embedding_key: s.key, output_prefix: null,
                   meta: record(engine: seacellsEngine(engines.seacells, s.n_obs, sizing), n_obs: s.n_obs))
        }
    )
    hmetacells = HMETACELLS(
        basis.filter { _s -> 'hmetacells' in methods }.map { s ->
            record(id: s.id, adata: s.object, embedding: null, embedding_key: s.key, output_prefix: null,
                   meta: record(engine: engines.hmetacells == 'auto' ? 'gpu' : engines.hmetacells))
        }
    )

    // runs: one per method run, its outputs on its space (in which its partition is judged), joined by the space's id;
    // id = <space>.<method>
    runs = seacells.map { o -> record(space: o.id, method: 'seacells', membership: o.membership, summary: o.summary) }
        .mix(hmetacells.map { o -> record(space: o.id, method: 'hmetacells', membership: o.membership,
                                          summary: o.summary) })
        .join(basis.map { s -> record(space: s.id, dataset: s.dataset, modality: s.modality, dir: s.dir, run: s.run,
                                      object: s.object, key: s.key, umap_key: s.umap_key, tsne_key: s.tsne_key) },
              by: 'space')
        .map { r -> record(id: "${r.space}.${r.method}", space: r.space, dataset: r.dataset, modality: r.modality,
                           dir: r.dir, run: r.run, method: r.method, object: r.object, key: r.key,
                           umap_key: r.umap_key, tsne_key: r.tsne_key, membership: r.membership,
                           summary: r.summary) }
    memberships = runs.map { r -> record(id: r.id, dataset: r.dataset, modality: r.modality, dir: r.dir, run: r.run,
                                         method: r.method, membership: r.membership) }

    // STEP 3: every partition measured in the space its method ran on
    evaluations = runs.join(
        METACELLS_EVALUATE(
            runs.map { r -> record(id: r.id, adata: r.object, membership: r.membership, embedding: null,
                                   embedding_key: r.key, output_prefix: null) }
        ).map { e -> record(id: e.id, metrics: e.metrics, metrics_summary: e.summary) },
        by: 'id'
    )
    metrics = evaluations.map { r -> record(id: r.id, dataset: r.dataset, dir: r.dir, run: r.run, method: r.method,
                                            metrics: r.metrics) }

    // Both JSON summaries of a run, the method's and the evaluation's, published beside its membership
    extras = evaluations.map { r -> record(id: r.id, dir: r.dir, run: r.run, method: r.method,
                                           files: [r.summary, r.metrics_summary]) }

    // One figure set per space and layout: every method's metacells on the space's UMAP or t-SNE (nf-sc-embedding's;
    // one is computed from the embedding when it has none). A space has one run per method, so it is drawn as soon as
    // they are in.
    plot_in = runs.filter { _r -> !layouts.isEmpty() }
        .map { r -> tuple(r.space, methods.size(), r) }
        .groupBy()
        .flatMap { group ->
            def mine = group[1].toSorted { r -> r.method }
            def first = mine[0]
            layouts.collect { layout ->
                record(id: "${group[0]}.${layout}", dataset: first.dataset, dir: first.dir, run: first.run,
                       layout: layout, object: first.object, key: first.key,
                       coords_key: layout == 'tsne' ? first.tsne_key : first.umap_key,
                       memberships: mine.collect { r -> r.membership }.toList(),
                       names: mine.collect { r -> r.method }.toList())
            }
        }
    plots = plot_in.join(
        METACELLS_PLOT(
            plot_in.map { p -> record(id: p.id, adata: p.object, embedding: null, embedding_key: p.key,
                                      layout: p.layout, coords: p.coords_key ? p.object : null,
                                      coords_key: p.coords_key, memberships: p.memberships, names: p.names,
                                      output_prefix: p.run) }
        ),
        by: 'id'
    ).map { p -> record(id: p.id, dataset: p.dataset, dir: p.dir, run: p.run, layout: p.layout, plots: p.plots) }

    // STEP 4: each membership summed over every dataset of its folder (with --aggregate_modalities membership, over
    // its own dataset only). `combine` has no record-keyed form, so the product is filtered on the folder.
    targets = runs.filter { _r -> aggregate_modalities != 'none' }
        .combine(datasets)
        .filter { r, d -> r.dir == d.dir && (aggregate_modalities == 'all' || d.id == r.dataset) }
        .map { r, d -> record(id: "${r.id}.${d.modality}", dataset: d.id, dir: r.dir, run: r.run, method: r.method,
                              basis: r.modality, modality: d.modality, adata: d.adata, membership: r.membership) }
    metacells = targets.join(
        SCANPY_AGGREGATE(
            targets.map { t -> record(id: t.id, adata: t.adata, membership: t.membership,
                                      counts_key: counts_keys[t.modality], output_prefix: null,
                                      meta: record(engine: engines.aggregate == 'auto' ? 'cpu' : engines.aggregate)) }
        ).map { o -> record(id: o.id, metacells: o.metacells) },
        by: 'id'
    ).map { t -> record(id: t.id, dataset: t.dataset, dir: t.dir, run: t.run, method: t.method, basis: t.basis,
                        modality: t.modality, metacells: t.metacells) }

    // STEP 5: the metacells object of every dataset with memberships in its folder: its counts object, the folder's
    // slim object (none in a shared folder, whose dataset objects hold their embeddings) and one obs column per
    // membership of the folder, <run>_<method>. Memberships label cells, so a shared folder's two datasets get the
    // same columns. The memberships are gathered once they are all in (toList: an empty list when there are none, so
    // every dataset still comes out, without an object).
    folders = datasets.map { d -> record(id: d.id, dir: d.dir, adata: d.adata) }
        .join(masters.map { m -> record(dir: m.dir, slim: m.embeddings) }, by: 'dir')
        .combine(memberships.toList())
        .map { d, found ->
            def mine = found.findAll { m -> m.dir == d.dir }.toSorted { m -> "${m.run}_${m.method}" }
            record(id: d.id, dir: d.dir, adata: d.adata, slim: d.slim, assemble: assemble && !mine.isEmpty(),
                   columns: mine.collect { m -> "${m.run}_${m.method}" }.toList(),
                   tables: mine.collect { m -> m.membership }.toList())
        }
    to_assemble = folders.filter { d -> d.assemble }
    assembled = to_assemble.join(
        METACELLS_ASSEMBLE(
            to_assemble.map { d -> record(id: d.id, adata: d.adata, sources: d.slim ? [d.slim] : [],
                                          obs_columns: d.columns, obs_tables: d.tables, output_prefix: null) }
        ),
        by: 'id'
    ).map { a -> record(id: a.id, dir: a.dir, assembled: a.assembled) }
        .mix(folders.filter { d -> !d.assemble }.map { d -> record(id: d.id, dir: d.dir, assembled: null) })

    emit:
    spaces: Channel<Space> = spaces
    memberships: Channel<Membership> = memberships
    metrics: Channel<Metrics> = metrics
    method_files: Channel<MethodFiles> = extras
    plots: Channel<Plots> = plots
    metacells: Channel<Metacells> = metacells
    assembled: Channel<Assembled> = assembled  // one per dataset, its object null when it has none
}

// SEACells' engine: as requested, or under auto the GPU from --seacells_gpu_cells. An iteration costs cells x
// metacells², so a fit's size is the cell count that costs as much at 75 cells per metacell; from
// --seacells_gpu_cells such cells (default 100,000), a CPU fit would take more than about 4 h.
def seacellsEngine(requested: String, n_obs: Integer, sizing: Map<String, Integer>) -> String {
    if (requested != 'auto') {
        return requested
    }
    def n = n_obs * 1.0
    def k = sizing.n_metacells > 0 ? sizing.n_metacells * 1.0 : n / sizing.metacell_size
    def g = sizing.gpu_cells * 1.0
    return n * k * k * 75 * 75 >= g * g * g ? 'gpu' : 'cpu'
}
